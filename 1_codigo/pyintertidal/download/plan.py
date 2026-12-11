# -*- coding: utf-8 -*-
"""plan.py: planificar una descarga antes de pagarla: imágenes por año, marco de la caja y créditos.

Qué hace
    Pregunta al catálogo STAC de Copernicus en qué fechas hay imagen sobre la caja, calcula el
    marco UTM que openEO construirá con esa caja y estima los créditos de openEO de cada año.
    Nada de aquí crea un trabajo de openEO ni gasta créditos: la consulta al catálogo es gratis.

Dónde encaja
    Lo usa la sección 3 del cuaderno 01 (``planner.predict_grid`` y ``planner.plan_years``). El
    plan que devuelve decide qué partes pide después ``jobs.fetch_part`` y con qué estimación
    reserva ``credits.reserve``. Depende de ``pyintertidal.overpass`` (la consulta al catálogo)
    y de pyproj (la proyección a UTM).

Contenido
    estimate_credits   créditos de un trabajo según el modelo de coste
    predict_grid       el marco UTM que openEO construye con una caja lon/lat
    megapixels         millones de píxeles de 10 m de ese marco
    image_dates        fechas con imagen Sentinel-2 L2A sobre la caja en un año
    window_of          la ventana temporal de openEO de unos meses de un año (fin excluido)
    split_year         los trabajos de un año: el reparto más grueso que no pase del tamaño máximo
    plan_years         el plan de varios años: imágenes, trabajos y créditos de cada uno

El modelo de coste
    Un trabajo anual de las tres bandas B03, B08 y SCL, entregado en netCDF, cuesta aproximadamente

        créditos = 3,3 + 9,2 × Mpx × imágenes / 100

    donde Mpx es el marco de la caja en millones de píxeles de 10 m e imágenes es el número de
    fechas con imagen Sentinel-2 sobre la caja dentro de la ventana del trabajo. Es una recta
    ajustada: 3,3 créditos fijos por trabajo más 0,092 créditos por cada megapíxel-fecha (un
    millón de píxeles en una fecha). Se ajustó sobre 53 trabajos anuales de noviembre de 2026
    (diez estuarios de Galicia y Cantabria): dio 890 créditos para 796 reales, pero cada trabajo
    suelto costó entre 0,4 y 1,5 veces la fórmula (``COST_SPREAD``). Por eso el libro de créditos
    no reserva la estimación tal cual, sino multiplicada por un margen (véase ``credits.py``).

Cajas grandes
    Un trabajo de más de ``MAX_MPX_DATES`` megapíxeles-fecha (Mpx × imágenes) se parte en ventanas
    menores que un año (semestres, trimestres o meses), cada una su propio trabajo, para que
    ningún trabajo sea demasiado grande para el backend de openEO. Cada ventana se llama «parte»
    (``2024_H1``, ``2024_Q3``...); las partes de un año se juntan después en un único almacén Zarr.

Más detalle: docs/CAMPANA.md, secciones 2 y 7.
"""
# math: floor y ceil para ajustar el marco a la rejilla de 10 m
import math

# numpy: los puntos del contorno de la caja que se proyectan a UTM
import numpy as np

#: el modelo de coste ajustado: créditos = INTERCEPT + SLOPE × Mpx × imágenes
COST_INTERCEPT = 3.3                    # créditos fijos de cada trabajo
COST_SLOPE = 9.2 / 100.0                # créditos por megapíxel-fecha (9,2 por cada 100)
#: coste real de un trabajo suelto como múltiplo de la fórmula (el más bajo y el más alto de 53 trabajos)
COST_SPREAD = (0.4, 1.5)
#: el trabajo más grande, en megapíxeles-fecha; un año mayor se parte en ventanas menores que un año
MAX_MPX_DATES = 600.0
#: resolución de la rejilla en metros
RESOLUTION_M = 10
#: las ventanas menores que un año que se prueban, de la más gruesa a la más fina:
#: etiqueta -> (primer mes, último mes), los dos incluidos
SPLITS = (
    {"": (1, 12)},                                                  # el año entero, sin etiqueta
    {"H1": (1, 6), "H2": (7, 12)},                                  # semestres
    {"Q1": (1, 3), "Q2": (4, 6), "Q3": (7, 9), "Q4": (10, 12)},     # trimestres
    {f"M{month:02d}": (month, month) for month in range(1, 13)},    # meses, de M01 a M12
)


def estimate_credits(megapixels, images):
    """Créditos de un trabajo según el modelo ajustado.

    Parámetros
    ----------
    megapixels : float, millones de píxeles de 10 m del marco (véase ``megapixels``).
    images : int, número de fechas con imagen en la ventana del trabajo.

    Devuelve
    --------
    float, créditos estimados: 3,3 + 0,092 × megapixels × images.
    """
    # la recta del modelo de coste: parte fija + parte proporcional a píxeles × fechas
    return COST_INTERCEPT + COST_SLOPE * float(megapixels) * float(images)


def predict_grid(box, resolution=RESOLUTION_M):
    """El marco UTM que openEO construye con una caja lon/lat, antes de lanzar ningún trabajo.

    openEO toma la zona UTM del centro de la caja, proyecta la caja y ajusta su envolvente hacia
    fuera a la rejilla de 10 m. Repetir aquí ese cálculo da el tamaño exacto del marco (y con él
    los créditos) antes de pagar. Este cálculo coincidió con los marcos de todos los cubos
    descargados hasta ahora.

    Parámetros
    ----------
    box : dict con ``west``, ``south``, ``east``, ``north`` en grados (lon/lat, WGS84).
    resolution : int, tamaño del píxel en metros (10).

    Devuelve
    --------
    dict ``{"epsg", "shape": [filas, columnas], "x_edges": [x0, x1], "y_edges": [y0, y1]}``: el
    código EPSG de la zona UTM (int), el tamaño del marco en píxeles y sus bordes en metros.

    Quién la llama: ``megapixels`` y la sección 3 del cuaderno 01 (que imprime el marco).
    """
    # pyproj solo se importa aquí, para que importar el módulo no la exija
    from pyproj import Transformer

    # el centro de la caja decide la zona UTM, como hace openEO
    lon_centre = (box["west"] + box["east"]) / 2.0
    lat_centre = (box["south"] + box["north"]) / 2.0
    # zonas de 6° de longitud numeradas desde −180°; EPSG 326xx al norte del ecuador, 327xx al sur
    zone = int((lon_centre + 180.0) // 6.0) + 1                     # zona UTM del centro
    epsg = (32600 if lat_centre >= 0 else 32700) + zone             # hemisferio norte o sur
    # transformador de lon/lat a metros de esa zona; always_xy: el orden es siempre (lon, lat)
    to_utm = Transformer.from_crs("EPSG:4326", f"EPSG:{epsg}", always_xy=True)
    # el contorno de la caja con 100 puntos por lado: un paralelo es recto en grados pero curvo
    # en UTM, y su punto más al norte o al sur puede caer en medio del lado, no en una esquina
    points = 100                                                    # puntos en cada lado
    # los cuatro lados en orden: sur (oeste -> este), este (sur -> norte), norte (este -> oeste)
    # y oeste (norte -> sur); lon y lat son arrays de 400 puntos
    lon = np.r_[np.linspace(box["west"], box["east"], points), np.full(points, box["east"]),
                np.linspace(box["east"], box["west"], points), np.full(points, box["west"])]
    # las latitudes de esos mismos 400 puntos, en el mismo orden
    lat = np.r_[np.full(points, box["south"]), np.linspace(box["south"], box["north"], points),
                np.full(points, box["north"]), np.linspace(box["north"], box["south"], points)]
    easting, northing = to_utm.transform(lon, lat)                  # en metros
    # la envolvente del contorno, ajustada hacia fuera a múltiplos de 10 m (bordes de píxel)
    x0 = math.floor(easting.min() / resolution) * resolution        # hacia fuera
    x1 = math.ceil(easting.max() / resolution) * resolution
    y0 = math.floor(northing.min() / resolution) * resolution
    y1 = math.ceil(northing.max() / resolution) * resolution
    # filas = alto / 10 m y columnas = ancho / 10 m; round evita que 914.9999 se quede en 914
    return {"epsg": epsg,
            "shape": [int(round((y1 - y0) / resolution)), int(round((x1 - x0) / resolution))],
            "x_edges": [x0, x1], "y_edges": [y0, y1]}


def megapixels(box):
    """Millones de píxeles de 10 m del marco que openEO construye con ``box``.

    Parámetros
    ----------
    box : dict con ``west``, ``south``, ``east``, ``north`` en grados.

    Devuelve
    --------
    float, filas × columnas / 10⁶ (el Mpx del modelo de coste).
    """
    # el tamaño del marco en píxeles, calculado sin pedir nada a openEO
    rows, cols = predict_grid(box)["shape"]
    return rows * cols / 1e6


def image_dates(box, year):
    """Las fechas ('AAAA-MM-DD') con imagen Sentinel-2 L2A sobre ``box`` en ``year``.

    Una consulta gratuita al catálogo por año. La búsqueda del catálogo se corta a las 50
    páginas de 100 productos (``overpass.get_overpass_times`` da error si quedan más), y un año
    sobre un estuario queda muy por debajo (unos pocos cientos de productos).

    Parámetros
    ----------
    box : dict con ``west``, ``south``, ``east``, ``north`` en grados.
    year : int, año natural.

    Devuelve
    --------
    list de str, las fechas ordenadas; un día con varios productos cuenta una vez.
    """
    # importación relativa: overpass está en el paquete pyintertidal, un nivel por encima
    from .. import overpass

    # el periodo del catálogo incluye sus dos extremos (al contrario que las ventanas de openEO)
    times = overpass.get_overpass_times(box, (f"{year}-01-01", f"{year}-12-31"), verbose=False)
    # times es {fecha: hora de paso}; aquí solo interesan las fechas
    return sorted(times)


def window_of(year, first_month, last_month):
    """La ventana temporal de openEO de los meses ``first_month``..``last_month`` de ``year``.

    El final es el primer día después de la ventana, porque openEO excluye el último día de una
    ventana temporal: el año 2024 se pide como ``["2024-01-01", "2025-01-01"]``.

    Parámetros
    ----------
    year : int; first_month, last_month : int de 1 a 12, los dos incluidos.

    Devuelve
    --------
    (inicio, fin) como texto 'AAAA-MM-DD'; el fin no entra en la ventana.
    """
    # el primer día del primer mes
    start = f"{year:04d}-{first_month:02d}-01"
    # el primer día del mes siguiente al último; si el último es diciembre, el 1 de enero siguiente
    end = f"{year + 1:04d}-01-01" if last_month == 12 else f"{year:04d}-{last_month + 1:02d}-01"
    return start, end


def split_year(year, dates, frame_mpx, max_mpx_dates=MAX_MPX_DATES):
    """Los trabajos de un año: el reparto más grueso cuyas ventanas no pasan de ``max_mpx_dates``.

    Se prueban por orden el año entero, los semestres, los trimestres y los meses (``SPLITS``),
    y se queda el primero en el que ninguna ventana pasa del límite. Si ni los meses lo
    cumplen, se usan los meses igualmente (es el reparto más fino que hay).

    Parámetros
    ----------
    year : int.
    dates : list de str 'AAAA-MM-DD', las fechas con imagen del año (de ``image_dates``).
    frame_mpx : float, megapíxeles del marco (de ``megapixels``).
    max_mpx_dates : float, el tamaño máximo de un trabajo en megapíxeles-fecha (600).

    Devuelve
    --------
    list de ``{"part", "window", "images", "credits"}``, uno por trabajo. ``part`` es el año
    ("2024") o el año y la etiqueta de la ventana ("2024_H1"); ``window`` es [inicio, fin) con el
    fin excluido; ``images`` las fechas dentro de la ventana; ``credits`` la estimación del
    modelo, redondeada a 0,1. Las ventanas sin imágenes no aparecen.
    """
    for split in SPLITS:                                     # del año entero a los meses
        jobs = []
        for label, (first_month, last_month) in split.items():
            start, end = window_of(year, first_month, last_month)
            # las fechas son texto 'AAAA-MM-DD', así que se comparan bien como cadenas
            images = sum(1 for day in dates if start <= day < end)   # fechas dentro de la ventana
            jobs.append({"part": f"{year}_{label}" if label else str(year),
                         "window": [start, end], "images": images,
                         "credits": round(estimate_credits(frame_mpx, images), 1)})
        # el primer reparto en el que todas las ventanas caben es el bueno
        if all(frame_mpx * job["images"] <= max_mpx_dates for job in jobs):
            return [job for job in jobs if job["images"] > 0]    # una ventana vacía no cuesta nada
    # ningún reparto cabe: se quedan los meses (jobs es el último reparto probado)
    return [job for job in jobs if job["images"] > 0]           # meses: el reparto más fino


def plan_years(box, years, log=print):
    """El plan de cada año de ``years``, del más reciente al más antiguo (como va la descarga).

    Hace una consulta al catálogo por año e imprime una línea por año con las imágenes, los
    trabajos y los créditos estimados (con su horquilla de 0,4 a 1,5 veces).

    Parámetros
    ----------
    box : dict con ``west``, ``south``, ``east``, ``north`` en grados.
    years : iterable de int; se ordenan del más reciente al más antiguo.
    log : función que recibe cada línea de texto (``print`` por defecto).

    Devuelve
    --------
    list de ``{"year", "images", "jobs", "credits", "low", "high"}``: el número de imágenes del
    catálogo, los trabajos (véase ``split_year``), la estimación de créditos del año y su
    horquilla (``COST_SPREAD`` × estimación).

    Quién la llama: la sección 3 del cuaderno 01, con los años del actual a ``oldest_year``.
    """
    # el marco es el mismo todos los años: se calcula una vez
    frame_mpx = megapixels(box)
    plan = []                                                # un dict por año
    for year in sorted(years, reverse=True):                 # el más reciente primero
        dates = image_dates(box, year)                       # una consulta gratuita al catálogo
        jobs = split_year(year, dates, frame_mpx)            # uno o varios trabajos
        credits = round(sum(job["credits"] for job in jobs), 1)   # suma de las partes del año
        plan.append({"year": year, "images": len(dates), "jobs": jobs, "credits": credits,
                     "low": round(COST_SPREAD[0] * credits, 1),      # 0,4 × estimación
                     "high": round(COST_SPREAD[1] * credits, 1)})    # 1,5 × estimación
        # una línea por año; el texto se queda en inglés como el resto de mensajes de la librería
        log(f"{year}: {len(dates)} images, {len(jobs)} job(s), about {credits:.0f} credits "
            f"({plan[-1]['low']:.0f}-{plan[-1]['high']:.0f})")
    return plan
