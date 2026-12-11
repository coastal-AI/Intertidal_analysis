"""boundary.py: la marea en la bocana, el nivel del agua a la entrada del estuario.

Qué hace
    Da el nivel de la marea (m) en la bocana en cualquier instante. En el código, una «marea en la bocana»
    (`boundary`) es cualquier objeto con un método ``levels(times)`` que recibe instantes UTC y devuelve un array
    float de forma (instantes,) con el nivel en metros. Hay cuatro clases así:

    - ``PyTMDBoundary``: un modelo global de marea (EOT20 en la producción) en un punto, el centro de la caja del
      estuario, calculado con eo-tides y pyTMD;
    - ``GaugeBoundary``: el registro de un mareógrafo IOC, leído por interpolación lineal y solo a menos de 1 h de
      una medida (NaN más lejos);
    - ``InterpolatedGauges``: varios mareógrafos promediados con pesos 1/d²; con uno solo, que es el caso de la
      producción, devuelve su propio nivel;
    - ``EnsembleBoundary``: la media de varias fuentes en cada instante, sin contar las que no tienen dato.

    Cómo se combina EOT20 con el mareógrafo (el «consenso» de la producción):

        marea = EnsembleBoundary([EOT20, InterpolatedGauges([GaugeBoundary(mareógrafo - mediana)])])

    1. Al registro del mareógrafo (m sobre su propio cero, el cero del mareógrafo) se le resta la mediana de su
       registro limpio, para dejarlo oscilando alrededor de 0, como EOT20. Esta resta la hace la sección 8 del
       cuaderno 02, no este módulo.
    2. ``GaugeBoundary`` da NaN en los instantes que están a más de 1 h de cualquier medida (``max_gap="1h"``).
    3. ``EnsembleBoundary`` hace la media sin NaN: donde el mareógrafo tiene dato, el nivel es
       (EOT20 + mareógrafo) / 2; donde no lo tiene, EOT20 solo.

    Sin mareógrafo (``gauge = ''`` en el cuaderno), la marea en la bocana es EOT20 solo.

Dónde encaja
    Sección 3 «Zona de estudio» del cuaderno 02: ``box_centre`` (el punto donde se lee EOT20) y ``nearest_gauges``
    (los mareógrafos más cercanos y la distancia al elegido). Sección 8 «Marea en la bocana»: monta la marea en la
    bocana con las clases de aquí. Después, ``levels`` se llama en la sección 9 «Hora de paso y marea de cada
    escena» (el nivel en cada hora de paso), en ``marea.delay_bank`` (sección 12, el banco de mareas desplazadas),
    en ``marea.invert_with_delays`` (sección 14) y en la sección 17 «Alturas sobre el NMMA» (EOT20 y el mareógrafo
    en la ventana de 25 h). ``gauges.despike`` usa ``PERIODS_H`` y ``hours_since_epoch``.

    Aquí no se descarga nada: los registros de los mareógrafos se leen de una copia local
    (``pyintertidal.gauges.load_cached_ioc``) y EOT20 de la carpeta del modelo (``tide_model_dir`` del cuaderno).

Contenido
    EPOCH               instante de referencia de las fases armónicas (1992-01-01 00:00 UTC)
    PERIODS_H           periodos (h) de las 12 componentes de marea del ajuste de ``gauges.despike``
    model_tides         ``eo_tides.model.model_tides`` con la salida estándar restaurada después de cada llamada
    hours_since_epoch   horas desde EPOCH de cada instante
    box_centre          centro (lat, lon) de la caja: el punto donde se lee EOT20
    _naive_utc          instantes como DatetimeIndex sin zona horaria (UTC)
    PyTMDBoundary       EOT20 (u otro modelo de pyTMD) en un punto
    GaugeBoundary       un mareógrafo, interpolado, con NaN a más de 1 h de una medida
    EnsembleBoundary    media de varias fuentes sin contar las que no tienen dato (el consenso)
    InterpolatedGauges  varios mareógrafos con pesos 1/d² (con uno solo: su nivel)
    nearest_gauges      los n mareógrafos IOC más cercanos a un punto

Comportamientos que se mantienen a propósito
    - EOT20 se lee exactamente en el centroide del polígono de la caja que calcula shapely, que puede diferir de
      (sur + norte) / 2 en los últimos decimales (``box_centre``): es el punto que usó la producción.
    - EOT20 extrapola desde la celda de mar más cercana sin límite de distancia (``extrapolate=True``,
      ``cutoff=inf``), porque el centro de la caja de un estuario cae a menudo en tierra en la rejilla del modelo.
    - La regla de 1 h del mareógrafo mira la distancia a la medida más cercana, antes o después: en la primera y
      en la última hora de un hueco del registro el valor se lee sobre la recta entre las dos medidas que bordean
      el hueco; el resto del hueco queda en NaN.

Más detalle: docs/METODO.md, secciones 3.1 y 3.2 (y 8 para el cero del mareógrafo); valores fijos en
docs/PARAMETROS.md, sección 3.
"""

from __future__ import annotations   # anotaciones de tipo como texto (compatibilidad entre versiones de Python)

import sys                           # los flujos estándar que eo-tides envuelve (ver model_tides)

import numpy as np                   # arrays; pandas, shapely y eo-tides se importan dentro de las funciones

#: El instante de referencia fijo de todas las fases de este paquete (1992-01-01 00:00 UTC). Las fases del ajuste
#: armónico de ``gauges.despike`` se cuentan desde aquí; no tiene significado físico, solo tiene que ser siempre el mismo.
EPOCH = np.datetime64("1992-01-01T00:00:00")

#: Periodos de las componentes de marea (h), el conjunto principal de Doodson: ocho astronómicas (semidiurnas M2, S2,
#: N2, K2; diurnas K1, O1, P1, Q1) y cuatro de aguas someras (M4, M6, MS4, MN4). Los usa ``gauges.despike`` para
#: ajustar la marea propia de un registro y detectar las mesetas de un sensor atascado.
PERIODS_H = {
    "M2": 12.4206012, "S2": 12.0000000, "N2": 12.6583475, "K2": 11.9672348,   # semidiurnas
    "K1": 23.9344697, "O1": 25.8193417, "P1": 24.0658902, "Q1": 26.8683567,   # diurnas
    "M4": 6.2103006, "M6": 4.1402004, "MS4": 6.1033393, "MN4": 6.2691739,     # aguas someras
}


def model_tides(**kwargs):
    """``eo_tides.model.model_tides`` con ``sys.stdout`` y ``sys.stderr`` restaurados después de cada llamada.

    eo-tides envuelve los flujos estándar (con colorama) en cada llamada; después de muchas llamadas, el siguiente
    ``print`` falla con RecursionError. Por eso se guardan los flujos antes de llamar y se vuelven a poner después.
    La predicción en sí no se toca.

    Parámetros
    ----------
    **kwargs : los argumentos de ``eo_tides.model.model_tides`` tal cual (x, y, time, model, directory...).

    Devuelve
    --------
    Lo que devuelva eo-tides: una tabla de pandas con una fila por instante y punto y la columna ``tide_height`` (m).

    Quién la llama: ``PyTMDBoundary.levels``.
    """
    # se importa aquí para que importar el paquete no cargue eo-tides (es lento)
    from eo_tides.model import model_tides as eo_model_tides

    # los flujos estándar tal como están antes de la llamada
    stdout, stderr = sys.stdout, sys.stderr
    try:                                                # la llamada, protegida
        # la predicción, sin cambiar nada
        return eo_model_tides(**kwargs)
    finally:                                            # se ejecuta también si eo-tides lanza un error
        # pase lo que pase (también si eo-tides falla), se vuelven a poner los flujos originales
        sys.stdout, sys.stderr = stdout, stderr


def hours_since_epoch(times):
    """Horas (float) desde ``EPOCH`` hasta cada uno de ``times`` (UTC sin zona horaria).

    Parámetros
    ----------
    times : cualquier cosa que entienda ``pandas.to_datetime`` (lista, array, DatetimeIndex), en UTC.

    Devuelve
    --------
    float64 (instantes,): horas desde 1992-01-01 00:00 UTC (negativas antes de esa fecha).

    Quién la llama: ``gauges.despike``, para las fases del ajuste armónico.
    """
    import pandas as pd                                 # se importa aquí para que el paquete cargue rápido

    # un DatetimeIndex, sea cual sea la forma en que lleguen los instantes
    index = pd.DatetimeIndex(pd.to_datetime(times))
    # con zona horaria: se quita conservando la hora de reloj (en el proyecto todo llega ya en UTC)
    if index.tz is not None:
        index = index.tz_localize(None)                 # DatetimeIndex sin zona
    # diferencia con EPOCH (timedelta64 en ns) dividida por una hora: horas en coma flotante
    return (index.values - EPOCH) / np.timedelta64(1, "h")


def box_centre(west, south, east, north):
    """El centro (lat, lon) de una caja en grados: el punto donde se lee el modelo de marea.

    Es el centroide del polígono de la caja tal como lo calcula shapely, que es lo que usó la producción; puede
    diferir de (sur + norte) / 2 en los últimos decimales, y el modelo de marea se lee exactamente ahí.

    Parámetros
    ----------
    west, south, east, north : bordes de la caja en grados (longitud oeste y este, latitud sur y norte, WGS84).

    Devuelve
    --------
    (lat, lon) : float, float, en grados.

    Quién la llama: la sección 3 «Zona de estudio» del cuaderno 02; el punto se pasa a ``PyTMDBoundary`` en la
    sección 8 y a ``nearest_gauges`` en la sección 3.
    """
    from shapely.geometry import box                    # el rectángulo como polígono

    # el centroide del rectángulo; shapely devuelve un punto con x = longitud, y = latitud
    centre = box(west, south, east, north).centroid
    # se devuelve en el orden (lat, lon)
    return centre.y, centre.x


def _naive_utc(times):
    """``times`` como un DatetimeIndex de pandas sin zona horaria (UTC).

    Parámetros
    ----------
    times : instantes en cualquier forma que entienda ``pandas.to_datetime``.

    Devuelve
    --------
    pandas.DatetimeIndex sin zona horaria. Si los instantes traían zona, se quita conservando la hora de reloj
    (en el proyecto todos los instantes están en UTC).

    Quién la llama: las clases de este módulo, al recibir instantes.
    """
    import pandas as pd                                 # se importa aquí para que el paquete cargue rápido

    # un DatetimeIndex a partir de lo que llegue
    index = pd.DatetimeIndex(pd.to_datetime(times))
    # sin zona horaria: la comparación con los instantes del modelo y del mareógrafo se hace siempre sin zona
    return index.tz_localize(None) if index.tz is not None else index


class PyTMDBoundary:
    """Un modelo global de marea oceánica (EOT20 en la producción) en un punto, a través de eo-tides.

    Parámetros
    ----------
    model : str, el nombre del modelo tal como lo conoce pyTMD ("EOT20").
    lat, lon : float, el punto de la predicción (grados); en la producción, ``box_centre`` de la caja.
    directory : str, la carpeta que contiene la carpeta del modelo (para EOT20: la carpeta que tiene EOT20/).

    La predicción extrapola desde la celda de mar más cercana (``extrapolate=True``, sin distancia máxima), porque
    el centro de la caja de un estuario cae a menudo en tierra en la rejilla del modelo.

    Quién la crea: la sección 8 «Marea en la bocana» del cuaderno 02.
    """

    def __init__(self, model, lat, lon, directory="tide_models"):
        """Guarda el modelo, el punto y la carpeta; no lee nada hasta la primera llamada a ``levels``."""
        # nombre para imprimir (aparece en summary.json como parte de la marea en la bocana)
        self.name = model
        # nombre del modelo para pyTMD
        self.model = model
        # el punto de la predicción, en grados
        self.lat = float(lat)                           # latitud (grados)
        self.lon = float(lon)                           # longitud (grados)
        # la carpeta que contiene EOT20/
        self.directory = directory

    def levels(self, times):
        """La marea (m) en ``times``, en orden temporal (la entrada tiene que venir ordenada).

        Parámetros
        ----------
        times : instantes UTC ordenados de menor a mayor (DatetimeIndex, lista de datetime...).

        Devuelve
        --------
        float64 (instantes,): el nivel de la marea en metros, sobre el nivel medio del modelo (el cero de EOT20).
        La salida va ordenada por tiempo; si la entrada no lo estuviera, no coincidiría con su orden (el cuaderno
        comprueba que los instantes estén ordenados antes de llamar).
        """
        # instantes sin zona horaria, en UTC
        index = _naive_utc(times)
        # un solo punto (x = lon, y = lat en grados, EPSG:4326); extrapola desde el mar más próximo sin límite de
        # distancia (cutoff infinito); sin paralelismo para que el resultado no dependa de los hilos
        frame = model_tides(x=[self.lon], y=[self.lat], time=index, model=self.model,
                            directory=self.directory, crs="EPSG:4326", extrapolate=True,   # lon/lat; mar más próximo
                            cutoff=np.inf, parallel=False)                                 # sin límite; un solo hilo
        # eo-tides devuelve una tabla indexada por (time, x, y): se pasa el índice a columnas, se ordena por tiempo y
        # se toma la altura de la marea como array float
        return frame.reset_index().sort_values("time")["tide_height"].to_numpy(float)

    def __repr__(self):
        """Texto corto para imprimir: el nombre del modelo."""
        return f"<PyTMDBoundary {self.name!r}>"


class GaugeBoundary:
    """Un registro medido del nivel (un mareógrafo), leído por interpolación lineal.

    Parámetros
    ----------
    times, levels : las medidas: instantes UTC y niveles (m), de la misma longitud. En la producción, ``levels`` es
        el registro limpio del mareógrafo menos su mediana (sección 8 del cuaderno 02).
    name : str, nombre para imprimir (el código IOC del mareógrafo).
    max_gap : str de pandas (``"1h"``). Un instante que está más lejos que esto de las dos medidas vecinas, la
        anterior y la siguiente, da NaN: así un hueco largo del registro no se rellena con una recta. Ojo: basta
        con estar a menos de 1 h de una de las dos medidas vecinas para tener valor, y ese valor se lee sobre la
        recta entre ellas; en la primera y la última hora de un hueco largo el valor sale, por tanto, de la recta que
        cruza el hueco.

    Quién la crea: la sección 8 «Marea en la bocana» del cuaderno 02. En la sección 9 se usa también sola, para
    saber en qué escenas lee el mareógrafo, y en la sección 17 para llevarlo a la ventana de 25 h.
    """

    def __init__(self, times, levels, name="gauge", max_gap="1h"):
        """Ordena las medidas por tiempo y guarda el hueco máximo en segundos."""
        import pandas as pd                             # para leer max_gap como intervalo de tiempo

        # instantes sin zona horaria (UTC)
        index = _naive_utc(times)
        # orden temporal de las medidas (la interpolación necesita los instantes crecientes)
        order = np.argsort(index.values)
        # instantes y niveles (m) en ese orden
        self.times = index[order]                       # DatetimeIndex (medidas,), creciente
        self.values = np.asarray(levels, dtype=float)[order]   # float64 (medidas,), m
        # nombre para imprimir
        self.name = name
        # el hueco máximo (1 h en la producción), en segundos
        self.max_gap_s = float(pd.Timedelta(max_gap).total_seconds())

    def levels(self, times):
        """El nivel (m) en ``times``; NaN fuera del registro o lejos de toda medida.

        Parámetros
        ----------
        times : instantes UTC (cualquier orden).

        Devuelve
        --------
        float64 (instantes,): el nivel interpolado linealmente entre las dos medidas vecinas, en las mismas unidades
        que ``levels`` del constructor (m). NaN antes de la primera medida, después de la última y donde la medida
        más cercana está a más de ``max_gap``.
        """
        # instantes pedidos, sin zona horaria
        index = _naive_utc(times)
        # medidas y consultas en segundos desde 1970 (los int64 de pandas son nanosegundos)
        sample_s = self.times.view("int64").astype(float) / 1e9       # seconds since 1970
        query_s = index.view("int64").astype(float) / 1e9
        # interpolación lineal; fuera del registro, NaN (left/right)
        out = np.interp(query_s, sample_s, self.values, left=np.nan, right=np.nan)
        # para cada consulta, la posición de la primera medida que no es anterior a ella (la vecina siguiente)
        after = np.searchsorted(sample_s, query_s)
        # la vecina anterior, recortada para no salir del array
        before = np.clip(after - 1, 0, len(sample_s) - 1)
        # la vecina siguiente, recortada igual (las consultas después del final ya son NaN por np.interp)
        after = np.clip(after, 0, len(sample_s) - 1)
        # distancia (s) a la medida más cercana de las dos vecinas
        gap = np.minimum(np.abs(query_s - sample_s[before]), np.abs(sample_s[after] - query_s))
        # más de max_gap de la medida más cercana: sin dato
        out[gap > self.max_gap_s] = np.nan
        return out                                      # float64 (instantes,), m

    def __repr__(self):
        """Texto corto para imprimir: el nombre del mareógrafo."""
        return f"<GaugeBoundary {self.name!r}>"


class EnsembleBoundary:
    """La media de varias fuentes de marea (las que no tienen dato en un instante no cuentan en ese instante).

    Es el consenso de la producción: ``EnsembleBoundary([EOT20, mareógrafo])`` da (EOT20 + mareógrafo) / 2 donde
    el mareógrafo lee y EOT20 solo donde el mareógrafo es NaN.

    Parámetros
    ----------
    providers : lista de objetos con ``levels(times)`` (por ejemplo ``PyTMDBoundary`` e ``InterpolatedGauges``).
    name : str, nombre para imprimir (en el cuaderno, «consensus EOT20 + <código>»).

    Quién la crea: la sección 8 «Marea en la bocana» del cuaderno 02, cuando hay mareógrafo.
    """

    def __init__(self, providers, name="ensemble"):
        """Guarda las fuentes y el nombre."""
        # las fuentes, en una lista (por si llega un generador)
        self.providers = list(providers)
        # nombre para imprimir
        self.name = name

    def levels(self, times):
        """La media sin NaN (m) de los niveles de las fuentes en ``times``.

        Parámetros
        ----------
        times : instantes UTC; cada fuente los recibe tal cual (para EOT20 tienen que venir ordenados).

        Devuelve
        --------
        float64 (instantes,): la media de las fuentes con dato en cada instante; NaN solo si ninguna tiene dato
        (numpy avisa entonces con un RuntimeWarning).
        """
        # una fila por fuente: forma (fuentes, instantes)
        stack = np.vstack([provider.levels(times) for provider in self.providers])
        # media por columna ignorando NaN: donde una fuente no tiene dato, la media es la de las demás
        return np.nanmean(stack, axis=0)

    def __repr__(self):
        """Texto corto para imprimir: el nombre del consenso."""
        return f"<EnsembleBoundary {self.name!r}>"


class InterpolatedGauges:
    """Mareógrafos combinados con pesos inversos al cuadrado de la distancia (con un mareógrafo: su propio nivel).

    En cada instante, los mareógrafos sin dato no cuentan en la media, y los pesos de los demás se reparten de
    nuevo para que sumen 1.

    Parámetros
    ----------
    gauges : lista de ``GaugeBoundary`` (u objetos con ``levels``).
    distances_km : la distancia (km) de cada mareógrafo al punto de la marea; las menores de 1 km cuentan como 1 km.
    name : str, nombre para imprimir.

    Quién la crea: la sección 8 «Marea en la bocana» del cuaderno 02, con un solo mareógrafo y su distancia al
    centro de la caja (o 1 km si no se conoce); con uno solo, la distancia no cambia nada.
    """

    def __init__(self, gauges, distances_km, name="gauges"):
        """Calcula los pesos 1/d² normalizados para que sumen 1."""
        # los mareógrafos, en una lista
        self.gauges = list(gauges)
        # distancias (km), como mínimo 1 km para que un mareógrafo en el mismo punto no tenga peso infinito
        distance = np.maximum(np.asarray(distances_km, float), 1.0)
        # pesos 1/d², divididos por su suma: forma (mareógrafos,)
        self.weights = (1.0 / distance ** 2) / np.sum(1.0 / distance ** 2)
        # nombre para imprimir
        self.name = name

    def levels(self, times):
        """El nivel medio ponderado (m) de los mareógrafos que tienen dato en cada instante.

        Parámetros
        ----------
        times : instantes UTC.

        Devuelve
        --------
        float64 (instantes,): la media ponderada de los mareógrafos con dato; NaN donde ninguno lo tiene.
        """
        # una fila por mareógrafo: forma (mareógrafos, instantes), con NaN donde no hay dato
        stack = np.vstack([gauge.levels(times) for gauge in self.gauges])
        # el peso de cada mareógrafo en cada instante, 0 donde no tiene dato: forma (mareógrafos, instantes)
        weight = self.weights[:, None] * np.isfinite(stack)
        # suma de nivel x peso (los NaN pasan a 0, y además pesan 0)
        numerator = np.nansum(np.nan_to_num(stack) * weight, axis=0)
        # suma de los pesos de los mareógrafos con dato en cada instante
        denominator = weight.sum(axis=0)
        # media ponderada donde algún mareógrafo tiene dato; NaN donde ninguno (el 1e-12 solo evita dividir por 0)
        return np.where(denominator > 0, numerator / np.maximum(denominator, 1e-12), np.nan)

    def __repr__(self):
        """Texto corto para imprimir: el nombre del grupo de mareógrafos."""
        return f"<InterpolatedGauges {self.name!r}>"


def nearest_gauges(lat, lon, n, stations_path, max_km=400.0):
    """Las ``n`` estaciones IOC más cercanas a (lat, lon), a ``max_km`` o menos.

    La distancia es la del círculo máximo (fórmula del haversine, radio de la Tierra 6371 km), no la distancia por
    el agua.

    Parámetros
    ----------
    lat, lon : float, el punto en grados (en el cuaderno, el centro de la caja).
    n : int, cuántas estaciones devolver como mucho.
    stations_path : ruta de la lista de estaciones IOC (``ioc_stations.json`` de la copia local de mareógrafos):
        una lista de diccionarios con ``Code``, ``Location``, ``Lat`` y ``Lon``, o un diccionario con esa lista en
        la clave ``stations``.
    max_km : float, distancia máxima (km).

    Devuelve
    --------
    Lista de tuplas (código, nombre, km) ordenada por distancia, con ``n`` elementos como mucho.

    Quién la llama: la sección 3 «Zona de estudio» del cuaderno 02 (lista las seis más cercanas y da la distancia
    al mareógrafo elegido, que luego se pasa a ``InterpolatedGauges``).
    """
    import json                                         # la lista de estaciones es un JSON

    # la lista de estaciones de la copia local
    with open(stations_path, encoding="utf-8") as handle:
        stations = json.load(handle)                    # lista o diccionario
    # el fichero puede ser la lista directamente o un diccionario que la guarda en "stations"
    rows = stations if isinstance(stations, list) else stations.get("stations", stations)
    out = []                                            # tuplas (código, nombre, km)
    for station in rows:                                # una estación cada vez
        # estaciones sin coordenadas válidas se saltan
        try:
            station_lat, station_lon = float(station["Lat"]), float(station["Lon"])   # grados
        except (KeyError, TypeError, ValueError):       # falta la clave, o no es un número
            continue                                    # estación sin coordenadas: se salta
        # diferencias de latitud y longitud en radianes
        dlat = np.radians(station_lat - lat)
        dlon = np.radians(station_lon - lon)            # radianes
        # haversine: sen²(dlat/2) + cos(lat1) cos(lat2) sen²(dlon/2)
        haversine = (np.sin(dlat / 2) ** 2
                     + np.cos(np.radians(lat)) * np.cos(np.radians(station_lat)) * np.sin(dlon / 2) ** 2)   # sin unidades
        # distancia del círculo máximo: 2 R arcsen(raíz(haversine)), con R = 6371 km
        km = 2 * 6371.0 * np.arcsin(np.sqrt(haversine))
        # solo las que están a max_km o menos; el nombre es Location, o el código si no lo hay
        if km <= max_km:
            out.append((station["Code"], station.get("Location", station["Code"]), float(km)))   # (código, nombre, km)
    # de la más cercana a la más lejana
    out.sort(key=lambda row: row[2])
    # las n primeras
    return out[:int(n)]
