"""water.py: el índice de agua NDWI y las clases SCL del cribado de escenas.

Qué hace
    El cribado de escenas (``pyintertidal.stability``) llama mojada a una mirada cuando su NDWI,
    (B03 - B08) / (B03 + B08), está por encima de un umbral (0 en la producción), y cuenta un píxel de una escena
    como despejado o como malo según la clasificación de escena de Sentinel-2 (SCL). Además, ``calibrate_threshold``
    calcula el umbral de Otsu de las escenas más despejadas como control: el método no lo usa, usa siempre 0.

Las clases SCL
    La banda SCL acompaña al producto L2A y da una clase por píxel (a 20 m, remuestreada a 10 m por openEO). En
    los almacenes Zarr, un píxel sin dato se lee como NaN, y aquí NaN cuenta como clase 0.

        0 sin datos                  6 agua
        1 saturado o defectuoso      7 sin clasificar
        2 zona oscura                8 nube de probabilidad media
        3 sombra de nube             9 nube de probabilidad alta
        4 vegetación                10 cirro fino
        5 suelo sin vegetación      11 nieve o hielo

    Hay dos conjuntos de clases despejadas, y es a propósito:

    - el del cribado, ``CLEAR_CLASSES = (4, 5, 6, 12)`` (aquí): qué píxeles votan agua o tierra en el mapa de
      referencia (``stability.reference_and_clouds``) y qué píxeles dan la muestra del umbral de Otsu. La clase 12
      es una clase propia del proyecto para marisma inundada que el SCL nunca escribe (el SCL va de 0 a 11), así
      que en la práctica votan 4, 5 y 6;
    - el del método, ``marea.CLEAR = (4, 5, 6, 7)``: qué píxeles son una mirada despejada en la frecuencia de
      agua, en el retardo y en la cota.

    La diferencia (la 7 es mirada pero no vota en el cribado) se mantiene para que todas las cifras sean las de la
    producción del 23-11-2026. Las clases malas, ``BAD_CLASSES = (3, 8, 9, 10)``, son las que cuentan como nube en
    el cribado. Las demás (0, 1, 2, 11) no son ni despejadas ni malas: no votan, no son miradas y tampoco cuentan
    como nube.

Dónde encaja
    Sección 5 «Umbral de agua» del cuaderno 02: ``calibrate_threshold`` (el control de Otsu). Sección 6 «Cribado
    de escenas» (y sección 7 del cuaderno 01, que cuenta las escenas útiles durante la descarga):
    ``stability.reference_and_clouds`` usa ``water_land_masks``, ``BAD_CLASSES`` y ``CLEAR_CLASSES``. El cubo es
    un ``zarr_cube.ZarrCube``.

Contenido
    BAD_CLASSES          clases SCL malas (nube, sombra de nube, cirro)
    CLEAR_CLASSES        clases SCL que votan en el cribado
    index_block          NDWI de un bloque de escenas
    water_land_masks     máscaras mojada, seca y despejada de un bloque (para el cribado)
    otsu_threshold       umbral de Otsu de una muestra de NDWI, recortado
    calibrate_threshold  umbral de Otsu de las escenas más despejadas del cubo (control)

Comportamientos que se mantienen a propósito
    - El NDWI del cribado es NaN donde B03 + B08 = 0 o falta una banda, y un NDWI NaN no es ni mojado ni seco: ese
      píxel no vota. El método usa el denominador recortado max(B03 + B08, 1) solo en la pasada 1 de
      ``marea.extract`` (la máscara intermareal): allí una mirada con una banda sin dato cuenta como seca, y una
      con B03 + B08 = 0 y B03 > B08 cuenta como mojada. En el registro (``marea.record_arrays``) un NDWI NaN pasa
      a 0 y cuenta como seco. Todas estas reglas son las de la producción.

Más detalle: docs/METODO.md, secciones 2.2, 2.3 y 2.4; valores fijos en docs/PARAMETROS.md, sección 1.
"""

from __future__ import annotations   # anotaciones de tipo como texto (compatibilidad entre versiones de Python)

import numpy as np                   # arrays; scikit-image se importa solo para el umbral de Otsu

#: Clases SCL que cuentan como nube o como malas: 3 sombra de nube, 8 nube de probabilidad media, 9 nube de
#: probabilidad alta, 10 cirro fino.
BAD_CLASSES = (3, 8, 9, 10)
#: Clases SCL que el cribado acepta como despejadas (votan en el mapa de referencia): 4 vegetación, 5 suelo sin
#: vegetación, 6 agua y 12 (una clase del proyecto para marisma inundada que el SCL nunca escribe). No es el
#: conjunto del método, ``marea.CLEAR = (4, 5, 6, 7)``; ver la cabecera del módulo.
CLEAR_CLASSES = (4, 5, 6, 12)


def index_block(water, blocks):
    """El NDWI de un bloque ``{banda: array (escenas, filas, columnas)}`` como float32.

    NDWI = (B03 - B08) / (B03 + B08): el agua absorbe casi todo el infrarrojo cercano (B08), así que sobre agua el
    NDWI es positivo y sobre arena, fango o vegetación es negativo. Es NaN donde B03 + B08 = 0 o una banda es NaN.

    Parámetros
    ----------
    water : str, tiene que ser "ndwi" (el único índice del método; el cubo lo da en ``cube.water``).
    blocks : dict con "B03" y "B08", arrays (escenas, filas, columnas) en las unidades del almacén
        (10000 x reflectancia, float32 con NaN donde no hay dato). Puede traer más bandas; no se usan.

    Devuelve
    --------
    float32 (escenas, filas, columnas): el NDWI, entre -1 y 1 cuando las dos bandas son positivas.

    Quién la llama: ``water_land_masks`` y ``calibrate_threshold``.
    """
    # solo se admite el NDWI
    if water != "ndwi":
        raise ValueError(f"unknown water index {water!r}; the method uses 'ndwi'")   # otro índice: error
    green = np.asarray(blocks["B03"], np.float32)                # verde (escenas, filas, columnas)
    nir = np.asarray(blocks["B08"], np.float32)                  # infrarrojo cercano, misma forma
    # sin avisos por 0/0 ni NaN: esos casos se resuelven en el np.where
    with np.errstate(invalid="ignore", divide="ignore"):
        total = green + nir                                      # denominador B03 + B08
        # cociente donde el denominador no es 0; NaN donde lo es (los NaN de las bandas pasan al resultado)
        return np.where(total != 0, (green - nir) / total, np.nan).astype(np.float32)


def water_land_masks(water, blocks, threshold, clear_classes=CLEAR_CLASSES):
    """Las máscaras booleanas ``(wet, dry, clear)`` de un bloque de escenas: mojada, seca y despejada.

    ``clear`` sale de la SCL (NaN cuenta como clase 0); ``wet`` (mojada) y ``dry`` (seca) son los píxeles
    despejados con NDWI finito por encima del umbral, o igual o por debajo de él. Un píxel despejado con NDWI NaN
    no es ni mojado ni seco.

    Parámetros
    ----------
    water : str, "ndwi".
    blocks : dict con "B03", "B08" y "SCL", arrays (escenas, filas, columnas) como los da ``ZarrCube.stream``.
    threshold : float, el umbral de NDWI (0.0 en la producción).
    clear_classes : las clases SCL que cuentan como despejadas (por defecto las del cribado, ``CLEAR_CLASSES``).

    Devuelve
    --------
    (wet, dry, clear) : tres arrays bool (escenas, filas, columnas).

    Quién la llama: ``stability.reference_and_clouds``, para los votos del mapa de referencia.
    """
    # SCL como enteros; NaN (sin dato en el almacén) pasa a la clase 0, que nunca es despejada
    scl = np.nan_to_num(np.asarray(blocks["SCL"]), nan=0.0).astype(np.int16)
    clear = np.isin(scl, list(clear_classes))                    # bool, píxel despejado
    index = index_block(water, blocks)                           # NDWI float32
    finite = np.isfinite(index)                                  # NDWI definido
    # mojada: despejada, NDWI definido y por encima del umbral; seca: lo mismo pero igual o por debajo
    wet = clear & finite & (index > threshold)
    dry = clear & finite & (index <= threshold)
    return wet, dry, clear                                       # bool (escenas, filas, columnas) cada una


def otsu_threshold(index_samples, clip=(-0.4, 0.25)):
    """El corte de Otsu de una muestra conjunta de valores de NDWI, recortado a ``clip``.

    El método de Otsu busca el valor que separa la muestra en dos grupos con la mayor varianza entre grupos (en el
    histograma de scikit-image, de 256 clases): si la muestra es bimodal (agua y tierra), cae entre los dos picos.
    Devuelve 0.0 con menos de 100 valores finitos. Un valor en cualquiera de los dos extremos de ``clip`` quiere
    decir que la muestra no era bimodal y no hay que fiarse de él.

    Parámetros
    ----------
    index_samples : array de NDWI de cualquier forma (se aplana; los NaN se quitan).
    clip : (mínimo, máximo), el intervalo al que se recorta el resultado (-0,4 a 0,25).

    Devuelve
    --------
    float, el umbral.

    Quién la llama: ``calibrate_threshold``.
    """
    from skimage.filters import threshold_otsu                  # el método de Otsu de scikit-image

    # solo los valores finitos
    values = np.asarray(index_samples)
    values = values[np.isfinite(values)]                         # array plano sin NaN ni infinitos
    # muy pocos valores: se devuelve el umbral del método
    if values.size < 100:
        return 0.0                                               # sin muestra suficiente: 0
    # corte de Otsu, recortado al intervalo clip
    return float(np.clip(float(threshold_otsu(values)), clip[0], clip[1]))


def calibrate_threshold(cube, n_scenes=12, max_pixels=400_000, chunk=None, clip=(-0.4, 0.25), verbose=True):
    """El umbral de agua de Otsu de las escenas más despejadas del cubo (un control; el método usa 0).

    1. Cada escena se ordena por su fracción de clases SCL malas, mirando una de cada 8 filas y columnas.
    2. Se juntan los NDWI de los píxeles despejados (clases del cribado) de las ``n_scenes`` escenas más
       despejadas, aclarados hasta unos ``max_pixels`` valores en total: cada escena aporta entre
       ``max_pixels // n_scenes`` valores y el doble (todos los suyos si tiene menos).
    3. El umbral es el corte de Otsu de esa muestra (``otsu_threshold``).

    La fracción de clases malas se mide sobre todo el marco y la clase 0 (sin datos) no cuenta como mala: una
    escena que cubre solo parte de la caja puede salir entre las más despejadas.

    Parámetros
    ----------
    cube : un ``zarr_cube.ZarrCube`` (se usan ``dates``, ``water`` y ``stream``).
    n_scenes : int, cuántas escenas despejadas entran (12 en el cuaderno).
    max_pixels : int, tamaño aproximado de la muestra total.
    chunk : int o None, escenas por bloque al leer el cubo (None: el tamaño automático del cubo; no cambia el
        resultado).
    clip : (mínimo, máximo) del umbral.
    verbose : bool, imprime el resultado.

    Devuelve
    --------
    ``(threshold, info)``: el umbral (float) y un diccionario con el umbral, el número de valores
    (``n_pixels``), el número y las fechas de las escenas usadas (``n_scenes``, ``scenes``) y si el valor quedó
    recortado (``clipped``). Sin ninguna muestra despejada, ``(0.0, {"note": ...})``.

    Quién la llama: la sección 5 «Umbral de agua» del cuaderno 02, que lo imprime al lado del umbral usado (0).
    """
    subsample = 8                                                # una de cada 8 filas y columnas para medir nubes
    # pasada 1: fracción de clases malas de cada escena, como pares (fracción, índice de la escena)
    cloudiness = []
    for block, bands in cube.stream(chunk):                      # block: slice de escenas del bloque
        for offset in range(block.stop - block.start):           # cada escena del bloque
            # la SCL de la escena, aclarada, con NaN como clase 0
            tile = np.nan_to_num(np.asarray(bands["SCL"][offset][::subsample, ::subsample]),
                                 nan=0.0).astype(np.int16)                # (filas / 8, columnas / 8)
            cloudiness.append((float(np.isin(tile, list(BAD_CLASSES)).mean()), block.start + offset))   # (fracción, escena)
    # de la más despejada a la más nubosa (empates: la escena más antigua primero)
    cloudiness.sort()
    # los índices de las n_scenes más despejadas, en orden temporal
    clearest = sorted(index for _, index in cloudiness[:int(n_scenes)])

    # pasada 2: la muestra de NDWI despejado de esas escenas
    samples, used = [], []                                       # trozos de la muestra y fechas usadas
    per_scene = max_pixels // max(len(clearest), 1)              # valores por escena (aproximado)
    for block, bands in cube.stream(chunk):                      # segunda lectura del cubo, bloque a bloque
        for offset in range(block.stop - block.start):           # cada escena del bloque
            scene = block.start + offset                         # índice de la escena en el cubo
            if scene not in clearest:
                continue                                         # no es de las más despejadas
            # la escena sola, como bloque de una escena: {banda: (1, filas, columnas)}
            one = {band: np.asarray(values[offset])[None] for band, values in bands.items()}
            index = index_block(cube.water, one)[0]              # NDWI (filas, columnas)
            scl = np.nan_to_num(one["SCL"][0], nan=0.0).astype(np.int16)   # SCL (filas, columnas)
            # NDWI de los píxeles despejados (clases del cribado) con valor definido: array plano
            values = index[np.isin(scl, list(CLEAR_CLASSES)) & np.isfinite(index)]
            if values.size:                                      # la escena tiene píxeles despejados
                # aclarado: uno de cada (tamaño // per_scene) valores, para que ninguna escena domine la muestra
                samples.append(values[:: max(1, values.size // per_scene)])
                used.append(cube.dates[scene])                   # su fecha 'AAAA-MM-DD'
    # ninguna escena dio valores despejados
    if not samples:
        return 0.0, {"note": "no clear-sky samples found"}    # umbral del método y una nota
    pooled = np.concatenate(samples)                             # la muestra conjunta, plana
    threshold = otsu_threshold(pooled, clip=clip)
    # "clipped" es True si el umbral quedó en un extremo de clip (muestra no bimodal)
    info = {"threshold": threshold, "n_pixels": int(pooled.size), "n_scenes": len(used),
            "scenes": used, "clipped": threshold in clip}         # threshold in clip: igual a uno de los dos extremos
    if verbose:                                                  # una línea con la muestra y el umbral
        print(f"[water] Otsu on {pooled.size:,} clear pixels from {len(used)} scenes -> {threshold:+.3f}"
              + ("  (clipped: the sample was not clearly bimodal)" if info["clipped"] else ""))
    return threshold, info                                       # float y diccionario
