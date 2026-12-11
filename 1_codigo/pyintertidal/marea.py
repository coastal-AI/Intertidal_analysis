"""marea.py: el mapa MAREA de un estuario, de las imágenes a la cota.

Qué hace
    MAREA (Mudflat Altimetry via Remotely-Estimated tides from the Archive) convierte el registro de miradas
    mojadas y secas de Sentinel-2 de cada píxel intermareal en una cota (m). A cada mirada le da el nivel de
    la marea en la bocana leído con un retardo que crece tierra adentro, y a cada píxel le ajusta la curva
    NDWI = a + b·Φ((h − z)/σ); la cota es el punto medio z (lectura V0) o el cruce con NDWI = 0 (MAREA-0).

Dónde encaja
    Lo usa el cuaderno notebooks/02_marea_map.ipynb, función a función (secciones 7 y 10-15). `reconstruct`
    encadena los mismos pasos en una sola llamada (tests/test_reconstruct.py comprueba, sobre un cubo
    sintético pequeño y sin bootstrap, que da lo mismo que llamar a las funciones una a una). Depende
    de geometry (bocana y distancia), tide_estimators (retardo de cada tramo), elevation (ajuste de la curva)
    y, solo en `reconstruct`, de hypsometry y provenance. El cubo que recibe `extract` es un
    zarr_cube.ZarrCube.

Pasos, en el orden en que los ejecuta el cuaderno 02
    1. `extract` (sección 7): la máscara intermareal (píxeles mojados en el 10-90 % de más de 30 miradas
       despejadas) y el NDWI y la marca de mirada despejada de cada píxel de la máscara en cada escena;
    2. `record_arrays` (sección 10): las escenas del registro y su hora de paso;
    3. `mouth_distance` (sección 11): la distancia de cada píxel de la máscara a la bocana, por el agua;
    4. `delay_bank` y `fit_section_delays` (sección 12): el retardo de cada tramo de 3 km, por verosimilitud de
       Bernoulli perfilada, con un intervalo por remuestreo de escenas (bootstrap);
    5. `pixel_delays` (sección 13): el retardo de cada píxel, del perfil de los tramos suavizado;
    6. `invert_with_delays` (sección 14): la cota (lectura V0, el punto medio de la curva de NDWI ajustada)
       con la regla de calidad, y `reading_at_ndwi_zero` (sección 15): la lectura MAREA-0.
    `reconstruct` ejecuta los pasos 2-6 en una llamada.

Contenido
    SG_GRID ... M2_CONFIG   las constantes del método (ver sus comentarios)
    extract                 máscara intermareal y NDWI de sus píxeles en cada escena (dos pasadas por el cubo)
    invert_series           cota y anchura de cada píxel para una serie de niveles, con guardas y regla de calidad
    reading_at_ndwi_zero    lectura MAREA-0: cruce de la curva ajustada con NDWI = 0
    delay_taus              los retardos del banco de mareas desplazadas (min)
    record_arrays           el registro como arrays listos para los ajustes
    mouth_distance          distancia de cada píxel a la bocana por el agua (km)
    delay_bank              el banco de mareas desplazadas
    load_delay_settings     lee configs/m2.yaml
    fit_section_delays      retardo de cada tramo y su intervalo bootstrap
    pixel_delays            retardo de cada píxel (perfil suavizado, minutos enteros)
    invert_with_delays      lectura V0: cota de cada píxel con la marea leída a su propio retardo
    reconstruct             los pasos 2-6 en una llamada
    save_json               escribe un JSON de forma atómica

Comportamientos que se mantienen a propósito, para que cada cifra sea igual a la de la producción del
23-11-2026 (cambiarlos cambia los mapas):
    - las miradas despejadas del método son las clases SCL ``CLEAR = (4, 5, 6, 7)`` (vegetación, suelo sin
      vegetación, agua, sin clasificar); el cribado de escenas (``pyintertidal.stability``, que usa
      ``pyintertidal.water``) vota con otro conjunto, (4, 5, 6, 12);
    - la pasada de la máscara cuenta una mirada como mojada cuando (B03 − B08)/max(B03 + B08, 1) > 0, mientras
      que la serie de NDWI es (B03 − B08)/(B03 + B08). Los valores difieren donde B03 + B08 < 1; el signo, y
      por tanto mojada o seca, solo donde B03 + B08 ≤ 0 (reflectancias negativas en escenas oscuras), porque
      el denominador recortado es siempre positivo;
    - un NDWI que es NaN en una mirada despejada (B03 + B08 = 0 o una banda sin dato) pasa a 0 en el
      registro (``record_arrays``): en el retardo cuenta como seca (mojada es NDWI > 0), y en el ajuste de
      la curva entra como NDWI = 0, no en el nivel seco ``a``;
    - un píxel sin camino de agua hasta la bocana (distancia NaN) recibe retardo 0;
    - una cota se guarda solo con al menos ``QUALITY_MIN_BRACKET`` = 3 miradas despejadas con el nivel por
      debajo de ella y 3 por encima (la regla de calidad).

Más detalle: docs/METODO.md, secciones 2.5-7 y 11; valores fijos en docs/PARAMETROS.md, secciones 2 y 4-8.
"""

from __future__ import annotations   # anotaciones de tipo como texto (compatibilidad)

import json                          # save_json
import os                            # rutas (M2_CONFIG) y el cambio de nombre atómico de save_json
import time                          # duraciones (bootstrap, reconstruct)

import numpy as np                   # todos los cálculos con arrays

from . import geometry                   # bocana y distancia por el agua
from . import tide_estimators as te       # banco de mareas desplazadas, tramos, retardos
from .elevation import _fit_block         # el barrido (cota, anchura) de la curva de NDWI

#: Las anchuras σ (m) de la curva de NDWI de cada píxel que prueba la inversión (8 valores; METODO.md, sección 6).
SG_GRID = (0.03, 0.06, 0.1, 0.15, 0.22, 0.32, 0.45, 0.65)
#: Clases SCL que cuentan como mirada despejada en el método: 4 vegetación, 5 suelo sin vegetación, 6 agua,
#: 7 sin clasificar (ver la cabecera del módulo).
CLEAR = (4, 5, 6, 7)
#: Fechas que se leen por bloque al recorrer el cubo en ``extract`` (solo cambia la memoria, no los resultados).
T_CHUNK = 40
#: La regla de calidad: miradas despejadas que hacen falta con el nivel por debajo y por encima de una cota.
QUALITY_MIN_BRACKET = 3
#: Los retardos del banco de mareas desplazadas (min): de -45 a 180 cada 15 min (16 series). El banco de
#: 300 min (estuarios muy largos) sale de ``delay_taus(300)``.
BANK_TAUS = [-45.0, -30.0, -15.0, 0.0, 15.0, 30.0, 45.0, 60.0,
             75.0, 90.0, 105.0, 120.0, 135.0, 150.0, 165.0, 180.0]   # igual a delay_taus(180)
#: Los límites del retardo ajustado (min), los extremos de ``BANK_TAUS``. ``te.m2a_rasch`` solo usa el máximo:
#: cada incremento de retardo entre dos tramos consecutivos va de 0 a 180 min.
TAU_BOUNDS = (-45.0, 180.0)
#: El fichero de ajustes del retardo (claves: seed, sigma0_m, sigma_perfil_m, z_puntos, max_px_banda):
#: 1_codigo/configs/m2.yaml, dos carpetas por encima de este módulo y luego configs/.
M2_CONFIG = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                         "configs", "m2.yaml")   # .../1_codigo/configs/m2.yaml


# Paso 1 (sección 7 del cuaderno 02): la máscara intermareal y el NDWI de sus píxeles en cada escena.
def extract(cube):
    """La máscara intermareal de un cubo y el NDWI de sus píxeles en cada escena.

    Recorre el cubo dos veces, de ``T_CHUNK`` (40) fechas en 40, para no tener nunca el cubo entero en
    memoria. Usa todas las escenas del cubo, antes del cribado (METODO.md, sección 2.5).

    Pasada 1: cuenta, para cada píxel, sus miradas despejadas (SCL en ``CLEAR``) y cuántas de ellas son
    mojadas ((B03 − B08)/max(B03 + B08, 1) > 0). Un píxel con más de 30 miradas despejadas es intermareal si
    está mojado en más del 10 % y menos del 90 % de ellas, y mar permanente si lo está en el 90 % o más.

    Pasada 2: lee, para cada píxel intermareal y cada fecha, el NDWI (B03 − B08)/(B03 + B08) (NaN donde
    B03 + B08 = 0 o falta una banda) y si la mirada es despejada.

    Parámetros
    ----------
    cube : pyintertidal.zarr_cube.ZarrCube
        O cualquier objeto con ``dates``, ``shape``, ``grid``, ``stream(chunk)`` y (opcional) ``crs_wkt``.
        ``stream`` entrega bloques ``(slice de fechas, {banda: array (fechas del bloque, filas, columnas)})``;
        las bandas B03 y B08 (reflectancia × 10000) y SCL llegan como float, con NaN donde no hay dato.

    Devuelve
    --------
    dict con
        Y : float32 (fechas, píxeles), el NDWI de cada píxel de la máscara en cada fecha (NaN sin dato);
        C : bool (fechas, píxeles), True si la mirada es despejada;
        keep : int64 (píxeles,), los índices planos (fila * columnas + columna) de los píxeles de la máscara,
            en orden de fila; es el orden de las columnas de Y y C y de todos los arrays por píxel posteriores;
        dates : array de str 'YYYY-MM-DD' (fechas,);
        shape : (filas, columnas) de la rejilla;
        sea, inter : bool (filas, columnas), el mar permanente y la máscara intermareal;
        bbox : la extensión de la rejilla en grados, dict con west, south, east, north y crs ('EPSG:4326');
        crs_wkt : el sistema de coordenadas de la rejilla en texto WKT.

    Quién la llama: la sección 7 del cuaderno 02 («Frecuencia de agua y píxeles intermareales»).
    """
    import pyproj   # para pasar la extensión de la rejilla a grados

    n_dates = len(cube.dates)                                  # todas las escenas del cubo, sin cribar
    rows_total, cols_total = cube.shape                        # tamaño de la rejilla en píxeles
    dates = np.array([str(day) for day in cube.dates])         # (fechas,) 'YYYY-MM-DD'

    # Pasada 1: miradas mojadas y miradas despejadas de cada píxel, sumadas bloque a bloque.
    wet_count = np.zeros((rows_total, cols_total), np.int32)    # (filas, columnas) miradas mojadas
    clear_count = np.zeros((rows_total, cols_total), np.int32)  # (filas, columnas) miradas despejadas
    # block: slice de las fechas del bloque; bands: {banda: (fechas del bloque, filas, columnas)}
    for block, bands in cube.stream(T_CHUNK):
        green = np.asarray(bands["B03"]).astype(np.float32)   # verde, reflectancia × 10000, NaN sin dato
        nir = np.asarray(bands["B08"]).astype(np.float32)     # infrarrojo cercano, igual
        clear = np.isin(bands["SCL"], CLEAR)                   # mirada despejada; un SCL NaN nunca lo es
        with np.errstate(invalid="ignore", divide="ignore"):
            # El denominador se recorta a 1, así que el signo del cociente es siempre el de B03 − B08: una
            # mirada oscura (B03 + B08 < 1) es mojada solo si B03 > B08 por la diferencia simple. Una mirada
            # despejada con una banda NaN cuenta como despejada y seca (NaN > 0 es False).
            wet = clear & ((green - nir) / np.maximum(green + nir, 1) > 0)
        wet_count += wet.sum(axis=0, dtype=np.int32)           # suma sobre las fechas del bloque
        clear_count += clear.sum(axis=0, dtype=np.int32)
    # Frecuencia de agua de cada píxel: mojadas / despejadas, solo con más de 30 miradas despejadas (NaN si no)
    wet_fraction = np.where(clear_count > 30, wet_count / np.maximum(clear_count, 1), np.nan)
    # intermareal: frecuencia estrictamente entre 0,10 y 0,90; mar permanente: 0,90 o más
    inter = np.isfinite(wet_fraction) & (wet_fraction > 0.10) & (wet_fraction < 0.90)
    sea = np.isfinite(wet_fraction) & (wet_fraction >= 0.90)    # (filas, columnas) bool
    # keep: índices planos de los píxeles intermareales (en orden de fila), y su fila y columna
    keep = np.where(inter.ravel())[0]
    rows, cols = keep // cols_total, keep % cols_total          # (píxeles,) cada uno

    # Pasada 2: el NDWI y la marca de mirada despejada de cada píxel de la máscara en cada fecha.
    Y = np.full((n_dates, len(keep)), np.nan, np.float32)      # (fechas, píxeles) NDWI
    C = np.zeros((n_dates, len(keep)), bool)                   # (fechas, píxeles) mirada despejada
    for block, bands in cube.stream(T_CHUNK):
        # las mismas bandas y la misma marca de mirada despejada que en la pasada 1
        green = np.asarray(bands["B03"]).astype(np.float32)
        nir = np.asarray(bands["B08"]).astype(np.float32)       # (fechas del bloque, filas, columnas)
        clear = np.isin(bands["SCL"], CLEAR)                    # (fechas del bloque, filas, columnas)
        with np.errstate(invalid="ignore", divide="ignore"):    # sin avisos por 0/0 o NaN
            # el NDWI de verdad, sin recortar el denominador; NaN donde B03 + B08 = 0 (y donde falta una banda)
            ndwi = np.where(green + nir != 0, (green - nir) / (green + nir), np.nan)
        # solo los píxeles de la máscara: (fechas del bloque, píxeles), en las filas de este bloque
        Y[block] = ndwi[:, rows, cols]
        C[block] = clear[:, rows, cols]                         # (fechas del bloque, píxeles)

    # El sistema de coordenadas y la extensión de la rejilla en grados.
    transform, crs = cube.grid          # transformación afín (origen: esquina superior izquierda) y CRS
    # el WKT que guarda el cubo; si no lo tiene, el del CRS de rasterio
    wkt = getattr(cube, "crs_wkt", None) or crs.to_wkt()
    crs_cube = pyproj.CRS.from_wkt(wkt)                         # el CRS del cubo para pyproj
    # de las coordenadas del cubo (m) a grados; always_xy: el orden es (x, y) = (longitud, latitud)
    to_degrees = pyproj.Transformer.from_crs(crs_cube, 4326, always_xy=True)
    # Los centros de los píxeles extremos, como los daban las coordenadas del netCDF: x de la primera y la
    # última columna, y de la última y la primera fila (transform.e es negativo: la y baja al bajar de fila).
    # Se transforman dos puntos, el centro del píxel inferior izquierdo y el del superior derecho.
    x_centres = [transform.c + 0.5 * transform.a, transform.c + (cols_total - 0.5) * transform.a]
    y_centres = [transform.f + (rows_total - 0.5) * transform.e, transform.f + 0.5 * transform.e]   # (m)
    lons, lats = to_degrees.transform(x_centres, y_centres)    # dos longitudes y dos latitudes (grados)
    # la caja en grados: mínimos y máximos de los dos puntos
    bbox = {"west": float(min(lons)), "south": float(min(lats)),
            "east": float(max(lons)), "north": float(max(lats)), "crs": "EPSG:4326"}   # crs: lon/lat WGS84
    # las claves se explican en la docstring
    return dict(Y=Y, C=C, keep=keep, dates=dates, shape=(rows_total, cols_total), sea=sea,
                inter=inter, bbox=bbox, crs_wkt=str(crs_cube.to_wkt()))   # crs_wkt: el WKT de pyproj


# Paso 6 (sección 14 del cuaderno 02), para una sola serie de niveles: el ajuste de la curva y sus filtros.
def invert_series(Y, C, h, lo=None, hi=None, mu_points=50, chunk=4000, min_obs=8,
                  min_b=0.15, max_b=2.5, max_a=2.5, min_bracket=0, return_amplitudes=False):   # guardas; regla 0
    """Cota y anchura de cada píxel a partir de su serie de NDWI y de una serie de niveles.

    El NDWI de cada píxel se ajusta con NDWI(h) = a + b·Φ((h − z)/σ), con Φ la función de distribución normal
    estándar: z en ``mu_points`` (50) niveles entre ``lo`` y ``hi``, σ en ``SG_GRID`` (8 valores), a y b por
    mínimos cuadrados en forma cerrada (``elevation._fit_block``), de ``chunk`` píxeles en ``chunk``. El
    ajuste se queda cuando el píxel tiene al menos ``min_obs`` miradas despejadas, ``min_b`` < b < ``max_b``
    y |a| < ``max_a`` (las guardas) y, con ``min_bracket`` > 0 (la regla de calidad), al menos
    ``min_bracket`` miradas despejadas con el nivel por debajo de z y otras tantas por encima.

    Todos los píxeles que se pasan comparten la misma serie de niveles ``h``; por eso ``invert_with_delays``
    agrupa los píxeles por retardo y llama a esta función una vez por grupo.

    Parámetros
    ----------
    Y : float (escenas, píxeles), el NDWI de cada mirada, sin NaN (quien llama pone los NaN a 0).
    C : (escenas, píxeles), mirada despejada (bool o float 0/1); hace de peso en el ajuste.
    h : float (escenas,), el nivel de la marea en cada escena (m).
    lo, hi : float, el intervalo de la rejilla de cotas (m); por defecto, el mínimo y el máximo de ``h``.
    mu_points : int, número de cotas de la rejilla.
    chunk : int, píxeles por bloque; solo cambia la memoria, no los resultados.
    min_obs, min_b, max_b, max_a : las guardas (8 miradas, 0,15 < b < 2,5, |a| < 2,5).
    min_bracket : int, la regla de calidad; 0 (el valor por defecto aquí y el de las validaciones) la
        desactiva; la producción usa ``QUALITY_MIN_BRACKET`` = 3.
    return_amplitudes : bool, devolver también los a y b ajustados (antes de las guardas).

    Devuelve
    --------
    (z, sigma) : float64 (píxeles,) en m, NaN donde el ajuste se rechaza; con ``return_amplitudes``,
    (z, sigma, a, b), donde a y b son los valores del ajuste para todos los píxeles, también los rechazados.

    Quién la llama: ``invert_with_delays`` (sección 14 del cuaderno 02, «Cota V0 y regla de calidad»); esa
    sección la llama además directamente para la cota sin retardo.
    """
    # La rejilla de cotas va, por defecto, de la marea más baja a la más alta de la serie.
    lo = float(np.min(h)) if lo is None else lo
    hi = float(np.max(h)) if hi is None else hi               # (m)
    n_pixels = Y.shape[1]                                     # columnas de Y
    # Las salidas (píxeles,), NaN hasta que se rellenan bloque a bloque.
    z = np.full(n_pixels, np.nan)             # cota (m)
    sigma = np.full(n_pixels, np.nan)         # anchura (m)
    offset = np.full(n_pixels, np.nan)        # nivel seco a
    amplitude = np.full(n_pixels, np.nan)     # salto b
    level_grid = np.linspace(lo, hi, mu_points)   # (mu_points,) cotas candidatas (m), extremos incluidos
    # De chunk en chunk píxeles, para limitar la memoria (cada píxel se ajusta por su cuenta).
    for start in range(0, n_pixels, chunk):
        part = slice(start, min(start + chunk, n_pixels))   # las columnas de este bloque
        # El barrido de (cota, anchura) con a y b cerrados por mínimos cuadrados; la rmse no se usa.
        a, b, mu, sg, _, n_obs = _fit_block(np.asarray(Y[:, part], np.float64),
                                            np.asarray(C[:, part], np.float64),   # pesos 0/1
                                            h, level_grid, SG_GRID)   # niveles, 50 cotas × 8 anchuras
        # Las guardas: al menos min_obs miradas despejadas, min_b < b < max_b y |a| < max_a (estrictas
        # salvo la primera). Un píxel sin ninguna pareja resoluble llega con b = 0 y cae por min_b.
        ok = (n_obs >= min_obs) & (b > min_b) & (b < max_b) & (np.abs(a) < max_a)
        # La regla de calidad: miradas despejadas con el nivel estrictamente por debajo y por encima de la
        # cota ajustada; una mirada con el nivel justo en la cota no cuenta en ninguno de los dos lados.
        if min_bracket:
            clear = np.asarray(C[:, part]) > 0                  # (escenas, píxeles del bloque)
            levels = np.asarray(h, float)[:, None]              # (escenas, 1), se compara con cada píxel
            below = (clear & (levels < mu[None, :])).sum(axis=0)   # (píxeles del bloque,)
            above = (clear & (levels > mu[None, :])).sum(axis=0)   # (píxeles del bloque,)
            ok &= (below >= min_bracket) & (above >= min_bracket)
        # Cota y anchura solo donde el ajuste pasa; a y b se guardan siempre.
        z[part] = np.where(ok, mu, np.nan)
        sigma[part] = np.where(ok, sg, np.nan)                 # (m)
        offset[part], amplitude[part] = a, b                   # sin filtrar
    # (z, sigma) o, si se piden, también (a, b); todos (píxeles,)
    if return_amplitudes:
        return z, sigma, offset, amplitude                     # a y b para MAREA-0
    return z, sigma                                            # solo la cota y la anchura


# Paso 6, segunda lectura (sección 15 del cuaderno 02): MAREA-0, sobre el mismo ajuste que V0.
def reading_at_ndwi_zero(z, sigma, a, b):
    """Lectura MAREA-0: el nivel (m) en que la curva de NDWI ajustada de un píxel cruza NDWI = 0.

    Con NDWI(h) = a + b·Φ((h − z)/σ), el cruce es h0 = z + σ·Φ⁻¹(−a/b). Solo existe donde la curva cruza
    el 0, es decir donde 0 < −a/b < 1, y solo donde existe z (la lectura V0, que ya pasó las guardas y la
    regla de calidad). Como las guardas exigen b > 0,15, esa condición equivale a a < 0 < a + b: el nivel
    seco por debajo de 0 y el inundado por encima (METODO.md, sección 7). Es la lectura de la enmienda 27 bis
    de la validación (notebooks/validation/v3_common_threshold_4m.ipynb, ``lecturas``, en el repositorio
    original), la lectura común en NDWI = 0 de las validaciones.

    Parámetros: z, sigma, a, b, arrays (píxeles,): z y sigma en m (NaN donde no hay V0), a y b en unidades
    de NDWI. Devuelve h0, float64 (píxeles,) en m, NaN donde no hay cruce.

    Quién la llama: la sección 15 del cuaderno 02 («Lectura en NDWI = 0 (MAREA-0)») y ``reconstruct``.
    """
    from scipy.special import ndtri   # ndtri = Φ⁻¹, la inversa de la distribución normal estándar

    z, sigma, a, b = (np.asarray(v, float) for v in (z, sigma, a, b))   # (píxeles,) float64 cada uno
    with np.errstate(invalid="ignore", divide="ignore"):    # b = 0 o NaN dan inf o NaN sin aviso
        # a + b·Φ(x) = 0  =>  Φ(x) = −a/b: el valor de Φ((h0 − z)/σ) en el cruce
        quantile = -a / b
    # hay cruce si existe V0 y −a/b está estrictamente entre 0 y 1 (Φ⁻¹ de 0 o 1 sería infinito)
    crosses = np.isfinite(z) & np.isfinite(quantile) & (quantile > 0) & (quantile < 1)
    h0 = np.full(len(z), np.nan)                             # (píxeles,) NaN donde no hay cruce
    # h0 = z + σ·Φ⁻¹(−a/b); por debajo de z si −a/b < 0,5, por encima si −a/b > 0,5
    h0[crosses] = z[crosses] + sigma[crosses] * ndtri(quantile[crosses])
    return h0                                                # (píxeles,) m


# Paso 4 (sección 12 del cuaderno 02): la rejilla de retardos del banco de mareas desplazadas.
def delay_taus(max_delay_min=TAU_BOUNDS[1]):
    """Los retardos del banco de mareas desplazadas (min): de −45 a ``max_delay_min``, cada 15 min.

    180 da ``BANK_TAUS`` (16 retardos); 300 (24 retardos) es el banco de los estuarios muy largos. Si
    ``max_delay_min`` no cae en un múltiplo de 15 contado desde −45, el último retardo es el anterior.
    """
    # el + 1 incluye max_delay_min en el arange
    return [float(tau) for tau in np.arange(-45.0, float(max_delay_min) + 1.0, 15.0)]


# Paso 2 (sección 10 del cuaderno 02): el registro de miradas mojadas y secas.
def record_arrays(extraction, overpass_times, min_scenes=80):
    """El registro del método como arrays: las escenas que tienen hora de paso.

    Parámetros
    ----------
    extraction : dict de ``extract``, con las filas (Y, C, dates) ya limitadas a las escenas del registro
        (las cribadas que tienen nivel de marea; la sección 10 del cuaderno 02 hace ese recorte).
    overpass_times : dict {fecha 'YYYY-MM-DD': instante} con la hora de paso de cada adquisición (en UTC;
        cualquier valor que entienda ``pandas.Timestamp``).
    min_scenes : int, el mínimo de escenas con hora de paso (80 por defecto; 40 en las producciones).

    Devuelve
    --------
    dict con
        have : bool (fechas de extraction,), True si la fecha tiene hora de paso;
        t_real : pandas.DatetimeIndex (escenas,), la hora de paso en UTC, sin zona horaria;
        Y : float64 (escenas, píxeles), el NDWI con los NaN puestos a 0;
        C : float64 (escenas, píxeles), 1 en las miradas despejadas y 0 en las demás;
        wet : bool (escenas, píxeles), mirada mojada: despejada y NDWI > 0;
    o None cuando menos de ``min_scenes`` escenas tienen hora de paso. Aquí «escenas» son las fechas con
    have = True, en el mismo orden.

    Quién la llama: la sección 10 del cuaderno 02 («Registro de miradas mojadas y secas») y ``reconstruct``.
    """
    import pandas as pd   # fechas y horas

    # las horas de paso como datetime de Python, por fecha en texto
    times = {str(day): pd.Timestamp(t).to_pydatetime() for day, t in dict(overpass_times).items()}
    # una marca por fecha de la extracción: ¿tiene hora de paso?
    have = np.array([day in times for day in extraction["dates"]])
    # registro demasiado corto: no hay mapa (quien llama decide qué hacer con el None)
    if have.sum() < min_scenes:
        return None   # sin registro
    # las horas de paso de las fechas que la tienen, en el orden de la extracción, sin zona horaria
    t_real = pd.DatetimeIndex(pd.to_datetime(
        [times[day] for day in extraction["dates"][have]])).tz_localize(None)   # (escenas,) UTC
    # un NDWI NaN en una mirada despejada pasa a 0: seca en el retardo, NDWI = 0 en el ajuste de la curva
    # (comportamiento que se mantiene a propósito; ver la cabecera del módulo)
    Y = np.nan_to_num(extraction["Y"][have], nan=0.0).astype(np.float64)   # (escenas, píxeles)
    C = (extraction["C"][have]).astype(np.float64)                         # (escenas, píxeles) 0/1
    # mirada mojada: despejada y NDWI > 0 (con el NDWI de la pasada 2, no con el de denominador recortado)
    wet = (C > 0) & (Y > 0)
    return dict(have=have, t_real=t_real, Y=Y, C=C, wet=wet)   # las claves, en la docstring


# Paso 3 (sección 11 del cuaderno 02): la distancia de cada píxel a la bocana.
def mouth_distance(sea, inter, keep, mouth_side="any", pixel_m=10.0):
    """La distancia (km) de cada píxel de la máscara a la bocana, por el agua.

    La bocana es el mar permanente que toca el borde o los bordes ``mouth_side`` de la imagen
    (``geometry.mouth_seeds``); la distancia viaja solo por píxeles de mar permanente e intermareales
    (``geometry.along_distance``). NaN para un píxel sin camino de agua hasta la bocana, y para todos los
    píxeles cuando el mar no toca el borde elegido.

    Parámetros
    ----------
    sea, inter : bool (filas, columnas), el mar permanente y la máscara intermareal de ``extract``.
    keep : int (píxeles,), los índices planos de los píxeles de la máscara.
    mouth_side : str, "north", "south", "west", "east", varios unidos con "+", o "any" (los cuatro).
    pixel_m : float, el tamaño del píxel (m).

    Devuelve float64 (píxeles,) en km, en el orden de ``keep``.

    Quién la llama: la sección 11 del cuaderno 02 («Bocana, distancia y tramos») y ``reconstruct``.
    """
    try:   # mouth_seeds lanza ValueError cuando no hay bocana
        # la bocana (filas, columnas); ValueError si el mar no toca el borde elegido
        seeds = geometry.mouth_seeds(sea, side=mouth_side)
        # el agua puede pasar por el mar permanente y por la máscara intermareal (sin limpiar); (filas, columnas) m
        distance_m = geometry.along_distance(sea | inter, seeds, pixel_m)
        # solo los píxeles de la máscara, en el orden de keep, de m a km
        return distance_m.ravel()[keep] / 1000.0
    except ValueError:   # sin bocana
        # sin bocana no hay distancia: todo NaN (y fit_section_delays pondrá un solo tramo con retardo 0)
        return np.full(len(keep), np.nan)


# Paso 4 (sección 12 del cuaderno 02): la marea en la bocana con cada retardo de la rejilla.
def delay_bank(boundary, t_real, taus):
    """El banco de mareas desplazadas: la marea en la bocana leída ``tau`` minutos antes, para cada tau (min).

    Se calcula una sola vez para que el ajuste del retardo no tenga que pedir la marea a ``boundary`` en cada
    paso de la búsqueda; entre dos retardos del banco, ``ShiftBank.at`` interpola linealmente.

    Parámetros
    ----------
    boundary : la marea en la bocana, cualquier objeto con ``levels(instantes)`` en m (pyintertidal.boundary).
    t_real : pandas.DatetimeIndex (escenas,), las horas de paso del registro (UTC, en orden).
    taus : lista de float, los retardos del banco (min), p. ej. ``delay_taus(180)``.

    Devuelve un ``tide_estimators.ShiftBank`` (niveles en m, una fila por retardo y una columna por escena).

    Quién la llama: la sección 12 del cuaderno 02 («Retardo de cada tramo») y ``reconstruct``.
    """
    import pandas as pd   # Timedelta

    # Un retardo positivo es la marea de la bocana de un instante anterior: el agua de dentro va por detrás.
    return te.ShiftBank(taus, [np.asarray(boundary.levels(t_real - pd.Timedelta(minutes=tau)), float)
                               for tau in taus])   # una serie (escenas,) en m por retardo


# Los ajustes fijos del retardo (semilla, rejillas, tamaño de las muestras), leídos de configs/m2.yaml.
def load_delay_settings(path=M2_CONFIG):
    """Los ajustes del ajuste del retardo, de configs/m2.yaml, como dict.

    Claves que se usan: seed, sigma0_m, sigma_perfil_m, z_puntos y max_px_banda (ver ese fichero y
    docs/PARAMETROS.md, secciones 5 y 11).
    """
    import yaml   # PyYAML

    # safe_load: solo datos (dict, listas, números, texto), nunca objetos de Python
    with open(path, encoding="utf-8") as handle:
        return yaml.safe_load(handle)   # dict con las claves de m2.yaml


# Paso 4 (sección 12 del cuaderno 02): el retardo de cada tramo de 3 km y su intervalo.
def fit_section_delays(wet, clear, bank, s_km, band_km=3.0, min_px_band=500, n_boot=30,
                       tau_bounds=TAU_BOUNDS, settings=None, verbose=True):   # límites: los del banco
    """El retardo de cada tramo a lo largo del estuario, con su intervalo bootstrap.

    Los tramos miden ``band_km`` (3 km) de distancia a la bocana y tienen al menos ``min_px_band`` (500)
    píxeles (``te.make_bands_fixed``). Los retardos se ajustan por la verosimilitud de Bernoulli perfilada
    (``te.m2a_rasch``), monótonos tierra adentro y con el tramo de la bocana fijo en 0; ``n_boot`` (30)
    remuestreos de las escenas (``te.bootstrap_lags``) dan el intervalo del 95 %. Solo hay tramos cuando más
    de 5.000 píxeles tienen distancia; si no, hay un solo tramo con retardo 0. Los retardos negativos se
    ponen a 0 (un retardo es un tiempo de propagación y no puede ser negativo).

    Parámetros
    ----------
    wet, clear : bool (escenas, píxeles), mirada mojada y mirada despejada del registro.
    bank : te.ShiftBank, el banco de mareas desplazadas de la marea en la bocana.
    s_km : float (píxeles,), la distancia a la bocana (km), NaN sin camino de agua.
    band_km, min_px_band : la longitud del tramo (km) y los píxeles mínimos por tramo.
    n_boot : int, remuestreos bootstrap; 0 los omite (intervalo NaN).
    tau_bounds : (mínimo, máximo) en min; ``te.m2a_rasch`` solo usa el máximo, que limita cada incremento de
        retardo entre dos tramos consecutivos.
    settings : el dict de configs/m2.yaml (se lee si es None).
    verbose : bool, escribe cuánto tardó el bootstrap.

    Devuelve
    --------
    dict con
        centres_km : float (tramos,), el centro de cada tramo: la mediana de las distancias de sus píxeles (km);
        section : int (píxeles,), el tramo de cada píxel (−1 sin distancia; todo 0 cuando no hay tramos);
        tau_fit_min : float (tramos,), el retardo ajustado (min);
        tau_used_min : float (tramos,), el retardo que se aplica (min): el ajustado, con −0 escrito como +0 y
            los negativos puestos a 0;
        tau_lo_min, tau_hi_min : float (tramos,), el intervalo del 95 %, percentiles 2,5 y 97,5 del bootstrap
            (min; NaN sin bootstrap);
        tau_boot_min : float (n_boot, tramos), los retardos de cada remuestreo (min), o None;
        clipped : bool, True si algún retardo ajustado era negativo y se puso a 0.

    Quién la llama: la sección 12 del cuaderno 02 («Retardo de cada tramo») y ``reconstruct``.
    """
    n_pixels = wet.shape[1]                                # columnas del registro
    # Solo se estiman retardos con más de 5.000 píxeles con distancia a la bocana.
    if np.isfinite(s_km).sum() > 5000:
        # los ajustes de configs/m2.yaml, si quien llama no los da
        settings = load_delay_settings() if settings is None else settings
        # Los tramos de band_km (3 km) con al menos min_px_band (500) píxeles; section es −1 sin distancia.
        # Ojo: si todos los píxeles caen en un solo tramo (un estuario de menos de 3 km con más de 5.000
        # píxeles, o uno en el que todo lo que queda más allá del primer tramo suma menos de 500 píxeles),
        # te.m2a_rasch no tiene ningún parámetro libre y scipy falla con ValueError.
        _, centres, section = te.make_bands_fixed(s_km, band_km, min_px_band)
        n_sections = len(centres)                          # cuántos tramos (lo decide la longitud del estuario)
        # Opciones comunes al ajuste y al bootstrap, de configs/m2.yaml: sigma0 (0,20 m, no se usa porque
        # hay rejilla de anchuras), las 6 anchuras perfiladas, los límites, las 60 cotas perfiladas y los
        # 1.200 píxeles por tramo como mucho.
        fit_options = dict(sigma0=settings["sigma0_m"], sg_grid=tuple(settings["sigma_perfil_m"]),
                           tau_bounds=tau_bounds, z_points=settings["z_puntos"],   # límites (min); 60 cotas
                           max_px_band=settings["max_px_banda"]["m2a"])            # 1.200 píxeles por tramo
        # El ajuste: la submuestra de píxeles de cada tramo sale de la semilla base + 31 (20260850).
        fit = te.m2a_rasch(wet, clear, bank, section, centres, n_sections,
                           rng=np.random.default_rng(settings["seed"] + 31), **fit_options)   # dict tau, nll...
        tau_fit = np.asarray(fit["tau"], float)            # (tramos,) min, el de la bocana es 0
        if n_boot:
            started = time.time()                          # para escribir cuánto tarda
            # El bootstrap: n_boot remuestreos de escenas con la semilla base, y como mucho 600 píxeles por
            # tramo (la mitad que en el ajuste) para que sea más rápido.
            boot = te.bootstrap_lags(wet, clear, bank, section, centres, n_sections,
                                     n_boot=n_boot, seed=settings["seed"],          # semilla base, 20260819
                                     **{**fit_options, "max_px_band": 600})         # (n_boot, tramos) min
            # el intervalo del 95 % de cada tramo: percentiles 2,5 y 97,5 de sus n_boot retardos
            tau_lo = np.nanpercentile(boot, 2.5, axis=0)
            tau_hi = np.nanpercentile(boot, 97.5, axis=0)  # (tramos,) min
            if verbose:   # el mensaje se deja en inglés (los textos de la biblioteca no se traducen)
                print(f"bootstrap of {n_boot} scene resamples [{time.time() - started:.0f} s]", flush=True)
        else:   # n_boot = 0
            # sin bootstrap: intervalo NaN (tau_lo y tau_hi son el mismo array; no modificar uno en sitio)
            boot = None
            tau_lo = tau_hi = np.full(n_sections, np.nan)  # (tramos,) NaN
    else:   # 5.000 píxeles con distancia o menos (o ninguno: sin bocana)
        # Sin distancia utilizable a la bocana: un solo tramo, el 0, para todos los píxeles, con retardo 0.
        centres = np.array([0.0])                          # un centro ficticio en la bocana
        section = np.zeros(n_pixels, int)                  # todos en el tramo 0, también los sin distancia
        tau_fit = np.array([0.0])                          # retardo 0
        boot = None                                        # sin bootstrap
        tau_lo = tau_hi = np.array([np.nan])               # sin intervalo
    # Un retardo ajustado de exactamente 0 (o −0) se escribe +0, como hacía la producción (un NaN también
    # pasaría a 0, porque abs(NaN) > 0 es False).
    tau_used = np.where(np.abs(tau_fit) > 0.0, tau_fit, 0.0)
    # Causalidad: un retardo de tramo negativo se pone a 0, tramo a tramo. Con los incrementos no negativos
    # de te.m2a_rasch no puede salir ninguno; la línea queda como seguro.
    tau_used = np.where(tau_used < 0, 0.0, tau_used)
    # las claves se explican en la docstring
    return dict(centres_km=np.asarray(centres, float), section=section, tau_fit_min=tau_fit,
                tau_used_min=tau_used, tau_lo_min=np.asarray(tau_lo, float),   # (tramos,) min
                tau_hi_min=np.asarray(tau_hi, float), tau_boot_min=boot,       # (tramos,); (n_boot, tramos) o None
                clipped=bool((tau_fit < 0).any()))                             # ¿se recortó algún negativo?


# Paso 5 (sección 13 del cuaderno 02): del retardo de cada tramo al de cada píxel.
def pixel_delays(centres_km, tau_used_min, s_km, band_km=3.0):
    """El retardo de cada píxel, en minutos enteros.

    Los retardos de los tramos, con un ancla de 0 min en la bocana (0 km), se suavizan a lo largo de la
    distancia con un núcleo gaussiano de desviación ``band_km`` (3 km), se obligan a no bajar tierra adentro
    y a no ser negativos (``te.smooth_lag_profile``) y se redondean al minuto. Un píxel sin distancia a la
    bocana recibe 0 (comportamiento que se mantiene a propósito; ver la cabecera del módulo); con un solo
    tramo, todos los píxeles reciben 0.

    Parámetros
    ----------
    centres_km : float (tramos,), los centros de los tramos (km).
    tau_used_min : float (tramos,), el retardo aplicado de cada tramo (min).
    s_km : float (píxeles,), la distancia a la bocana (km), NaN sin camino de agua.
    band_km : float, la desviación del núcleo gaussiano (km), la misma que la longitud del tramo.

    Devuelve float64 (píxeles,), el retardo de cada píxel en minutos enteros.

    Quién la llama: la sección 13 del cuaderno 02 («Retardo de cada píxel») y ``reconstruct``.
    """
    if len(centres_km) > 1:   # varios tramos
        # el perfil suavizado, monótono y no negativo (min), NaN donde no hay distancia
        tau_px = te.smooth_lag_profile(centres_km, tau_used_min, s_km, bandwidth_km=band_km)
    else:   # un solo tramo
        # un solo tramo (su retardo es siempre 0): ningún píxel lleva retardo
        tau_px = np.zeros(len(s_km))
    # Redondeo al minuto (np.round lleva los ,5 exactos al par más cercano) y 0 donde no hay distancia.
    return np.where(np.isfinite(tau_px), np.round(tau_px), 0.0)


# Paso 6 (sección 14 del cuaderno 02): la lectura V0 con la marea retrasada de cada píxel.
def invert_with_delays(Y, C, boundary, t_real, tau_px, lo, hi, min_bracket=QUALITY_MIN_BRACKET):
    """Lectura V0: la cota de cada píxel con la marea leída a su propio retardo.

    Los píxeles que comparten retardo (en minutos enteros) comparten la serie de niveles
    ``boundary.levels(t_real − retardo)``; la serie del retardo 0 es la marea en la bocana en la hora de paso.
    Cada grupo se invierte con ``invert_series`` sobre la rejilla de cotas [lo, hi] (el intervalo de niveles
    del registro con retardo 0, el mismo para todos los grupos) y con la regla de calidad.

    Parámetros
    ----------
    Y, C : float (escenas, píxeles), el NDWI (sin NaN) y la mirada despejada (0/1) del registro.
    boundary : la marea en la bocana, cualquier objeto con ``levels(instantes)`` en m.
    t_real : pandas.DatetimeIndex (escenas,), las horas de paso (UTC).
    tau_px : float (píxeles,), el retardo de cada píxel en minutos enteros (de ``pixel_delays``).
    lo, hi : float, el intervalo de la rejilla de cotas (m).
    min_bracket : int, la regla de calidad (``QUALITY_MIN_BRACKET`` = 3).

    Devuelve (z, sigma, a, b), float64 (píxeles,) cada uno: z y sigma en m (NaN donde se rechaza), a y b el
    nivel seco y el salto de la curva de NDWI ajustada (para todos los píxeles).

    Quién la llama: la sección 14 del cuaderno 02 («Cota V0 y regla de calidad») y ``reconstruct``.
    """
    import pandas as pd   # Timedelta

    n_pixels = Y.shape[1]                          # columnas del registro
    # las cuatro salidas (píxeles,), NaN hasta que se rellena cada grupo
    z, sigma, a, b = (np.full(n_pixels, np.nan) for _ in range(4))
    level_at_overpass = np.asarray(boundary.levels(t_real), float)   # (escenas,) m, la marea sin retardo
    # Un grupo por cada retardo distinto (en minutos enteros, hay pocas decenas de valores).
    for tau in np.unique(tau_px):
        cols = np.where(tau_px == tau)[0]          # los píxeles de este retardo
        if not tau:
            levels = level_at_overpass             # retardo 0: la marea en la hora de paso
        else:
            # el nivel desplazado exacto, pedido a boundary, no la interpolación del banco entre
            # desplazamientos de 15 min
            levels = np.asarray(boundary.levels(t_real - pd.Timedelta(minutes=float(tau))), float)
        # la inversión del grupo, sobre la misma rejilla [lo, hi] para todos los grupos
        z[cols], sigma[cols], a[cols], b[cols] = invert_series(
            Y[:, cols], C[:, cols], levels, lo, hi, min_bracket=min_bracket, return_amplitudes=True)   # sus columnas
    return z, sigma, a, b                          # (píxeles,) cada uno, en el orden de keep


# Los pasos 2-6 en una llamada (el cuaderno 02 los ejecuta uno a uno en las secciones 10-15).
def reconstruct(cube, boundary, extraction, overpass_times, mouth_side="any", pixel_m=10.0,
                band_km=3.0, min_px_band=500, n_boot=30, min_scenes=80, max_delay_min=180,   # los de producción
                quality_min_bracket=QUALITY_MIN_BRACKET, verbose=True):   # salvo min_scenes (producciones: 40)
    """El mapa MAREA completo de un estuario en una llamada (pasos 2-6 de la cabecera del módulo).

    Encadena los mismos pasos que las secciones 10-15 del cuaderno 02, más la curva hipsométrica.
    tests/test_reconstruct.py comprueba, sobre un cubo sintético pequeño y sin bootstrap, que da lo mismo
    que llamar a las funciones una a una; la prueba no ejecuta el cuaderno. El cuaderno no la usa: llama a
    cada paso por separado para poder mirar los resultados intermedios.

    Parámetros
    ----------
    cube : el ZarrCube del que salió la extracción (solo se usa su huella, ``provenance.cube_fingerprint``).
    boundary : la marea en la bocana, cualquier objeto con ``levels(instantes)`` en m.
    extraction : el dict de ``extract``, con sus filas limitadas a las escenas del registro.
    overpass_times : dict {fecha: instante} con las horas de paso de las adquisiciones.
    mouth_side : los bordes de la imagen donde está el mar ("north", "west+north", "any"...).
    pixel_m : tamaño del píxel (m). band_km, min_px_band : longitud del tramo (km) y píxeles mínimos.
    n_boot : remuestreos bootstrap. min_scenes : escenas mínimas del registro.
    max_delay_min : el mayor retardo del banco (180, o 300 en estuarios muy largos).
    quality_min_bracket : la regla de calidad (3). verbose : escribe cuánto tardó el bootstrap.

    Devuelve
    --------
    dict con status: "no_intertidal" (menos de 3.000 píxeles en la máscara; solo trae además n_px),
    "few_scenes" (registro demasiado corto; solo trae además min_scenes) u "ok", y en ese caso:
        n_scenes, n_px, n_px_z : escenas del registro, píxeles de la máscara y píxeles con cota V0;
        record_dates : lista de 'YYYY-MM-DD', las escenas del registro;
        level_range : [lo, hi], el intervalo de niveles con retardo 0 (m), el de la rejilla de cotas;
        centres_km, section, tau_fit_min, tau_used_min, tau_lo_min, tau_hi_min, tau_boot_min, clipped :
            los retardos de los tramos (ver ``fit_section_delays``);
        s_km, tau_px_min : float (píxeles,), la distancia a la bocana (km) y el retardo de cada píxel (min);
        z, sigma, a, b : float (píxeles,), la lectura V0 (m), la anchura (m), el nivel seco y el salto;
        z_marea0 : float (píxeles,), la lectura MAREA-0 (m);
        hypsometry : el dict de ``hypsometry.curve_with_uncertainty`` (la curva de z);
        cube_fingerprint : el dict de ``provenance.cube_fingerprint``;
        duration_s : la duración en segundos.
    Todos los arrays por píxel van en el orden de extraction["keep"].
    """
    from . import provenance                          # la huella de los almacenes Zarr del cubo
    from .hypsometry import curve_with_uncertainty

    started = time.time()                             # para duration_s
    keep = extraction["keep"]                         # (píxeles,) índices planos de la máscara
    # Rechazo de estuarios pequeños: menos de 3.000 píxeles intermareales (este límite solo existe aquí; el
    # cuaderno 02 no lo comprueba).
    if len(keep) < 3000:
        return {"status": "no_intertidal", "n_px": int(len(keep))}   # sin mapa
    # Paso 3: distancia a la bocana por el agua (km, NaN sin camino).
    s_km = mouth_distance(extraction["sea"], extraction["inter"], keep, mouth_side, pixel_m)
    # Paso 2: el registro (escenas con hora de paso); None si tiene menos de min_scenes.
    record = record_arrays(extraction, overpass_times, min_scenes)
    if record is None:   # registro demasiado corto
        return {"status": "few_scenes", "min_scenes": int(min_scenes)}   # sin mapa
    # Paso 4: el banco de mareas desplazadas y el retardo de cada tramo.
    taus = delay_taus(max_delay_min)                  # de −45 a max_delay_min cada 15 min
    bank = delay_bank(boundary, record["t_real"], taus)
    level_at_overpass = bank.at(0.0)                  # (escenas,) m, la marea en la bocana sin retardo
    # los límites del retardo son los extremos del banco: cada incremento entre tramos, hasta max_delay_min
    delays = fit_section_delays(record["wet"], record["C"] > 0, bank, s_km, band_km, min_px_band,
                                n_boot, tau_bounds=(taus[0], taus[-1]), verbose=verbose)   # dict de tramos
    # Paso 5: el retardo de cada píxel, en minutos enteros.
    tau_px = pixel_delays(delays["centres_km"], delays["tau_used_min"], s_km, band_km)
    # Paso 6: la rejilla de cotas es el intervalo de niveles sin retardo del registro, la misma para todos
    # los píxeles; la lectura V0, con la regla de calidad.
    lo, hi = float(level_at_overpass.min()), float(level_at_overpass.max())   # (m)
    z, sigma, a, b = invert_with_delays(record["Y"], record["C"], boundary, record["t_real"],   # V0
                                        tau_px, lo, hi, quality_min_bracket)   # (píxeles,) cada uno
    # La curva hipsométrica de la lectura V0, con su banda por sigma (ValueError con menos de 100 cotas: no
    # se captura aquí).
    hypsometry = curve_with_uncertainty(z, pixel_m=pixel_m, sigma_z=sigma)
    # El resultado (las claves se explican en la docstring); **delays añade las claves de fit_section_delays.
    return {
        "status": "ok", "n_scenes": int(record["have"].sum()), "n_px": int(len(keep)),   # recuentos
        "n_px_z": int(np.isfinite(z).sum()),                                              # píxeles con V0
        "record_dates": [str(day) for day in extraction["dates"][record["have"]]],       # escenas del registro
        "level_range": [lo, hi], **delays, "s_km": s_km, "tau_px_min": tau_px,           # m; tramos; km; min
        "z": z, "sigma": sigma, "a": a, "b": b, "z_marea0": reading_at_ndwi_zero(z, sigma, a, b),   # paso 6
        "hypsometry": hypsometry, "cube_fingerprint": provenance.cube_fingerprint(cube),  # curva y huella
        "duration_s": round(time.time() - started, 1),                                     # segundos
    }


# Los resúmenes del mapa (summary.json, provenance.json en el cuaderno 02) se escriben con esta función.
def save_json(path, data):
    """Escribe ``data`` como JSON con sangría, de forma atómica (un fichero temporal y luego un cambio de nombre).

    Así un fallo a mitad de escritura no deja un JSON a medias en ``path``. ``data`` tiene que estar hecho de
    tipos que json sepa escribir (dict, listas, números, texto): los arrays de numpy se pasan antes a listas.
    """
    temporary = str(path) + ".tmp"                    # el temporal, junto al destino
    with open(temporary, "w", encoding="utf-8") as handle:
        json.dump(data, handle, indent=1, ensure_ascii=False)   # ensure_ascii=False: tildes tal cual
    os.replace(temporary, path)                       # el cambio de nombre sustituye al fichero de una vez
