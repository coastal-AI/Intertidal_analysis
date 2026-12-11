"""overpass.py: la hora de paso de cada escena Sentinel-2, el instante real en que se tomó.

Qué hace
    El método necesita la marea en el momento en que se tomó cada imagen, así que la fecha no basta: la marea
    cambia hasta 1,3 cm por minuto. ``get_overpass_times`` pregunta al catálogo STAC de Copernicus (solo
    metadatos, gratis, no gasta créditos de openEO) y lee la hora del nombre del producto
    (``S2A_MSIL2A_20240104T110421_...`` es el 4 de enero de 2024 a las 11:04:21 UTC), porque el campo
    ``datetime`` del catálogo viene a veces puesto a medianoche. La hora del nombre es el inicio de la toma
    (datatake), que es también lo que guardan los ficheros overpass_times.json que se dejan junto a los almacenes.
    ``load_overpass`` lee uno de esos ficheros y corrige los errores conocidos que lista
    configs/overpass_corrections.json.

Dónde encaja
    ``get_overpass_times`` lo llama la descarga del cuaderno 01: ``download/plan.py`` para el plan (sección 3) y
    ``download/jobs.py``, ``update_overpass``, para añadir las horas a overpass_times.json junto a los almacenes
    antes de convertir cada año (sección 8). Es la única función que sale a internet, y usa
    ``net.use_system_certificates`` para las llamadas HTTPS.
    ``load_overpass`` lo llama la sección 9 «Hora de paso y marea de cada escena» del cuaderno 02: con esas horas
    se lee la marea en la bocana de cada escena. Solo lee ficheros del disco.

Contenido
    STAC_SEARCH            dirección de búsqueda del catálogo STAC de Copernicus
    CORRECTIONS            ruta de configs/overpass_corrections.json
    PAGE_SIZE, MAX_PAGES   productos por página del catálogo y páginas máximas por búsqueda
    utm_zone               zona UTM (1-60) de una longitud
    _tile_zone             zona UTM de un producto, sacada de la tesela MGRS de su nombre
    load_overpass          lee un overpass_times.json y corrige los errores conocidos
    _session_with_retries  sesión HTTP que reintenta las llamadas fallidas
    get_overpass_times     hora UTC de cada escena L2A sobre una caja, del catálogo

Comportamientos que se mantienen a propósito
    - Si un día tiene varios productos, se queda el primero que devuelve el catálogo (no necesariamente el más
      temprano del día).
    - Se descartan los productos cuya tesela MGRS está a más de una zona UTM de la caja: una vez el catálogo
      devolvió para una caja de Urdaibai una tesela junto al antimeridiano, y su hora (22:26) entró en el
      fichero. Ese caso está corregido en configs/overpass_corrections.json.
    - El fichero de horas nunca se reescribe al corregirlo: la corrección se aplica al leerlo.

Más detalle: docs/METODO.md, sección 2.6; valores fijos en docs/PARAMETROS.md, sección 1 (hora de cada escena).
"""

from __future__ import annotations   # anotaciones de tipo como texto (compatibilidad entre versiones de Python)

import json                          # los ficheros de horas y de correcciones son JSON
import os                            # rutas
import re                            # expresiones regulares sobre los nombres de producto
from datetime import datetime        # el instante leído del nombre

#: Dirección de búsqueda STAC del Copernicus Data Space (solo metadatos, sin coste).
STAC_SEARCH = "https://stac.dataspace.copernicus.eu/v1/search"
#: Errores conocidos de los ficheros de horas de paso, que se corrigen al leer los ficheros:
#: 1_codigo/configs/overpass_corrections.json (dos carpetas por encima de este módulo, en configs/).
CORRECTIONS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                           "configs", "overpass_corrections.json")   # 1_codigo/configs/...
#: Productos por página del catálogo y páginas máximas leídas en una búsqueda (100 x 50 = 5.000 productos).
PAGE_SIZE, MAX_PAGES = 100, 50


def utm_zone(lon):
    """La zona UTM (1-60) de una longitud en grados.

    Parámetros
    ----------
    lon : float, longitud en grados (-180 a 180).

    Devuelve
    --------
    int de 1 a 60. Cada zona mide 6 grados; la zona 1 empieza en -180. La costa cantábrica está en la 29 y la 30.

    Quién la llama: ``get_overpass_times``, para saber qué teselas son razonables para la caja.
    """
    # zona = parte entera de (lon + 180) / 6, más 1; el % 60 lleva lon = 180 a la zona 1
    return int((float(lon) + 180.0) // 6.0) % 60 + 1


def _tile_zone(name):
    """La zona UTM de un producto Sentinel-2, sacada de la tesela MGRS de su nombre (``_T30TWP_``), o None.

    Parámetros
    ----------
    name : str, el nombre (título) del producto, por ejemplo
        ``S2B_MSIL2A_20190216T111129_N0500_R137_T30TWP_20221129T174552``.

    Devuelve
    --------
    int (las dos cifras que siguen a ``_T``), o None si el nombre no tiene tesela.

    Quién la llama: ``get_overpass_times``.
    """
    # _T, dos cifras (la zona UTM), tres letras (banda de latitud y cuadrado de 100 km), _
    match = re.search(r"_T(\d{2})[A-Z]{3}_", name)
    return int(match.group(1)) if match else None              # la zona, o None


def load_overpass(path, corrections=CORRECTIONS):
    """Las horas de paso de un fichero, con los errores conocidos corregidos, y las correcciones: ``(times, changed)``.

    ``corrections`` (configs/overpass_corrections.json) lista, por fichero, las fechas cuyo instante guardado está
    mal, con el instante equivocado (``was``) y el bueno (``time``). Cada fichero se reconoce por el final de su
    ruta (por ejemplo ``products_urdaibai_10m/overpass_times.json``). El fichero de horas nunca se reescribe. Si el
    instante equivocado que lista la corrección no es el que hay en el fichero, se lanza ValueError: así una
    corrección no puede caer sobre un fichero que ha cambiado.

    Parámetros
    ----------
    path : str, ruta de un overpass_times.json (un diccionario {"AAAA-MM-DD": "AAAA-MM-DDTHH:MM:SS"}, en UTC).
    corrections : str o None, ruta del fichero de correcciones; None o un fichero inexistente: sin correcciones.

    Devuelve
    --------
    ``(times, changed)``: ``times`` es {fecha 'AAAA-MM-DD': pandas.Timestamp UTC sin zona} y ``changed`` es
    ``{fecha: (equivocado, bueno)}`` con las correcciones aplicadas (vacío si no hubo ninguna).

    Quién la llama: la sección 9 «Hora de paso y marea de cada escena» del cuaderno 02.
    """
    import pandas as pd                                        # los instantes como Timestamp

    # el fichero de horas: {fecha: instante}
    with open(path, encoding="utf-8") as handle:
        times = {day: pd.Timestamp(value) for day, value in json.load(handle).items()}   # {'AAAA-MM-DD': Timestamp}
    # las correcciones que tocan a este fichero ({} si no hay ninguna)
    fixes = {}
    if corrections and os.path.exists(corrections):            # sin fichero de correcciones: nada que corregir
        with open(corrections, encoding="utf-8") as handle:
            table = json.load(handle)                          # {fichero: {fecha: {was, time, why, source}}}
        # la ruta del fichero con barras normales, para compararla con las claves de la tabla en cualquier sistema
        key = os.path.normpath(path).replace(os.sep, "/")
        # la primera entrada cuyo nombre es el final de la ruta; las claves que empiezan por "_" son notas
        fixes = next((entry for name, entry in table.items()
                      if not name.startswith("_") and key.endswith(name)), {})   # {fecha: {was, time...}}
    # se aplican las correcciones de las fechas que están en el fichero
    changed = {}
    for day, fix in fixes.items():                             # una corrección por fecha
        if day not in times:
            continue                                           # la fecha no está en este fichero: nada que corregir
        # el instante equivocado tiene que ser exactamente el que hay en el fichero
        if times[day] != pd.Timestamp(fix["was"]):
            raise ValueError(f"{path} {day}: the correction expects {fix['was']}, the file holds {times[day]}")   # el fichero cambió
        # se apunta el cambio (equivocado, bueno) y se pone el instante bueno
        changed[day] = (times[day], pd.Timestamp(fix["time"]))
        times[day] = pd.Timestamp(fix["time"])                  # solo en memoria; el fichero no se toca
    return times, changed                                      # horas corregidas y lista de cambios


def _session_with_retries():
    """Una sesión de requests que reintenta las llamadas al catálogo rechazadas por exceso o fallidas.

    Cinco reintentos (seis peticiones como mucho) ante las respuestas HTTP 429 (demasiadas peticiones), 500, 502,
    503 y 504 (fallos del propio catálogo). Con ``backoff_factor=2`` el primer reintento es inmediato y los
    siguientes esperan 4, 8, 16 y 32 s; si la respuesta trae la cabecera Retry-After (sobre todo en 429 y 503), se
    espera lo que pida. Los certificados se comprueban contra el almacén del sistema operativo
    (``net.use_system_certificates``).

    Devuelve
    --------
    requests.Session lista para usar; quien la abre la cierra.

    Quién la llama: ``get_overpass_times``, una vez por intento de búsqueda.
    """
    import requests                                            # cliente HTTP
    from requests.adapters import HTTPAdapter                  # dónde se enchufa la regla de reintentos
    from urllib3.util.retry import Retry                       # la regla de reintentos

    from .net import use_system_certificates                   # certificados del sistema (redes con inspección TLS)

    # Python usa el almacén de certificados del sistema operativo (no hace nada si truststore no está instalado)
    use_system_certificates()
    session = requests.Session()                               # una sesión reutiliza la conexión entre páginas
    # 5 reintentos, espera exponencial, solo ante esos códigos; POST incluido (la búsqueda STAC es un POST, y
    # urllib3 no reintenta los POST si no se le dice)
    retry = Retry(total=5, backoff_factor=2, status_forcelist=[429, 500, 502, 503, 504],
                  allowed_methods=["POST"])                    # reintentar también los POST
    adapter = HTTPAdapter(max_retries=retry)                   # el adaptador que aplica la regla
    # la misma regla para https y http
    session.mount("https://", adapter)
    session.mount("http://", adapter)
    return session                                             # quien la usa la cierra


def get_overpass_times(bbox, time_extent, verbose=True, retries=4):
    """La hora UTC de adquisición de cada escena Sentinel-2 L2A sobre una caja.

    Parámetros
    ----------
    bbox : dict con west, south, east, north (grados, WGS84).
    time_extent : (inicio, fin) como 'AAAA-MM-DD', los dos días incluidos.
    verbose : bool, avisa cuando el catálogo no devuelve nada o cuando hay un reintento.
    retries : int, intentos de la búsqueda entera; cualquier página fallida hace empezar la búsqueda desde el
        principio, y tras el último fallo la función lanza un error en vez de devolver una respuesta a medias.

    Devuelve
    --------
    ``{'AAAA-MM-DD': datetime}`` ordenado por fecha, con el instante UTC sin zona horaria. Cuando un día tiene
    varios productos se queda el primero que devuelve el catálogo. Solo se guardan productos L2A (``MSIL2A`` en el
    título), y se ignora un producto cuya tesela MGRS está a más de una zona UTM de la caja (el catálogo devolvió
    una vez una tesela junto al antimeridiano para una caja española).

    Errores
    -------
    ValueError si a la caja le falta un borde o no es un número. RuntimeError cuando la búsqueda llega a
    ``MAX_PAGES`` páginas y aún quedan más (``PAGE_SIZE`` x ``MAX_PAGES`` = 5.000 productos): hay que pedir un
    periodo más corto, por ejemplo un año. RuntimeError también si el catálogo no responde en ``retries`` intentos.

    Quién la llama: la descarga (``download/plan.py`` y ``download/jobs.py``), año a año.
    """
    import time                                                # las pausas entre intentos

    import requests                                            # para reconocer sus errores de red

    # la caja como lista [oeste, sur, este, norte] en grados, el orden de STAC
    try:
        bbox_list = [float(bbox["west"]), float(bbox["south"]), float(bbox["east"]), float(bbox["north"])]
    except (KeyError, ValueError, TypeError) as exc:           # falta un borde o no es un número
        raise ValueError(f"invalid bbox: {exc}") from exc       # error claro para quien llama
    # zonas UTM de los bordes oeste y este de la caja, y sus vecinas (con la vuelta de la 60 a la 1)
    zones = {utm_zone(bbox_list[0]), utm_zone(bbox_list[2])}
    near_zones = {(zone + step - 1) % 60 + 1 for zone in zones for step in (-1, 0, 1)}   # zona -1, zona, zona +1
    # la primera petición: colección L2A, la caja, el periodo de 00:00:00 del primer día a 23:59:59 del último
    first_body = {"collections": ["sentinel-2-l2a"], "bbox": bbox_list,
                  "datetime": f"{time_extent[0]}T00:00:00Z/{time_extent[1]}T23:59:59Z",   # intervalo UTC
                  "limit": PAGE_SIZE}                       # productos por página

    overpass = {}                                              # {fecha: datetime}, el resultado
    for attempt in range(max(1, int(retries))):
        # cada intento empieza de cero: sin resultados a medias, una sesión nueva, desde la página 1
        overpass.clear()
        session = _session_with_retries()                     # sesión con reintentos por petición
        url, body = STAC_SEARCH, dict(first_body)          # cada intento empieza en la página 1
        failed = False
        try:                                                   # la sesión se cierra en el finally
            page = 0                                           # páginas leídas
            while url and page < MAX_PAGES:
                # una página del catálogo; un fallo de red (tras los reintentos de la sesión) invalida el intento
                try:
                    response = session.post(url, json=body, timeout=120)   # espera máxima de 120 s por página
                    response.raise_for_status()                # un código HTTP de error se convierte en excepción
                    data = response.json()                     # la página como diccionario (GeoJSON)
                except requests.exceptions.RequestException as exc:   # red caída, tiempo agotado o error HTTP
                    if verbose:
                        print(f"[overpass] STAC request failed (page {page + 1}): {exc}")
                    failed = True                           # una página perdida son escenas perdidas
                    break
                page += 1                                      # una página más leída
                features = data.get("features", [])           # los productos de esta página
                # nada en la primera página: no hay escenas en esa caja y periodo; se devuelve {}
                if not features and page == 1:
                    if verbose:
                        print(f"[overpass] no scenes found for {bbox_list} in {time_extent}")
                    url = None                                 # sin página siguiente: no es un fallo
                    break
                for feature in features:                       # un producto cada vez
                    # el nombre del producto: el título, o el identificador si no hay título
                    title = feature["properties"].get("title", "") or feature.get("id", "")
                    # solo productos de nivel 2A
                    if "MSIL2A" not in title:
                        continue                               # no es L2A: se salta
                    # teselas de zonas UTM lejanas a la caja: un error del catálogo, se ignoran
                    zone = _tile_zone(title)
                    if zone is not None and zone not in near_zones:
                        continue                               # tesela lejana: se salta
                    # la primera fecha-hora del nombre, _AAAAMMDDTHHMMSS_: el inicio de la toma, en UTC
                    match = re.search(r"_(\d{8}T\d{6})_", title)
                    if not match:
                        continue                               # nombre sin fecha-hora: se salta
                    instant = datetime.strptime(match.group(1), "%Y%m%dT%H%M%S")   # datetime sin zona, UTC
                    # un instante por día: el primero que llega se queda (setdefault no sobrescribe)
                    overpass.setdefault(instant.strftime("%Y-%m-%d"), instant)
                # la página siguiente: STAC da un enlace "next" con su dirección y el cuerpo de la petición
                # (con la marca de paginación); sin enlace, se acabó
                following = next((link for link in data.get("links", []) if link.get("rel") == "next"), None)
                url = following.get("href", STAC_SEARCH) if following else None   # None termina el bucle
                body = following.get("body", body) if following else body         # cuerpo de la página siguiente
        finally:
            session.close()                                    # la sesión se cierra siempre
        # intento fallido: pausa de 30, 60, 90... s y otro intento (si quedan)
        if failed:
            if attempt + 1 < retries:
                pause = 30 * (attempt + 1)                     # s
                if verbose:
                    print(f"[overpass] retrying in {pause} s ({attempt + 2}/{retries})")
                time.sleep(pause)
            continue                                           # al siguiente intento
        # quedan páginas tras MAX_PAGES: la lista estaría cortada, mejor parar
        if url:
            raise RuntimeError(f"[overpass] more than {PAGE_SIZE * MAX_PAGES} products for {bbox_list} in "
                               f"{time_extent}: the list would be cut; query a shorter period")
        # búsqueda completa: el resultado ordenado por fecha
        return dict(sorted(overpass.items()))
    # todos los intentos fallaron
    raise RuntimeError(f"[overpass] the Sentinel-2 catalogue did not answer after {retries} attempts")
