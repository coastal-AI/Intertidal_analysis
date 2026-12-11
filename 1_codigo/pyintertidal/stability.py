"""stability.py: el cribado de escenas (el mapa de referencia y la nubosidad de cada escena).

Qué hace
    Decide qué escenas entran en el método. Una escena con nubes sobre la ría da miradas falsas, pero una escena
    con nubes solo tierra adentro sirve. Por eso la nubosidad de una escena no se mide siempre en todo el marco,
    sino en la zona donde están las llanuras: la zona de transición. Se hace en dos pasadas por el cubo:

    1. El mapa de referencia. Votan las escenas limpias: las que tienen como mucho un ``clean_scene_max_bad``
       (5 %) de píxeles malos (clases SCL 3, 8, 9, 10) en todo el marco. En cada escena limpia, cada píxel con
       clase de voto (SCL 4, 5, 6, 12) vota mojado (NDWI > 0) o seco. Con todos los votos, cada píxel se marca
       como 1 agua estable (mojado en al menos ``stable_threshold``, el 95 %, de sus votos), 2 tierra estable (seco
       en al menos el 95 %) o 0 transición (lo demás, también los píxeles sin ningún voto). La zona de transición
       se ensancha ``transition_buffer_px`` (10) píxeles: es donde están las llanuras intermareales y un margen
       alrededor.
    2. La nubosidad de cada escena: para una escena limpia, su fracción de píxeles malos en todo el marco; para
       cualquier otra, su fracción de píxeles malos dentro de la zona de transición. Una escena cuyas nubes no tocan
       la zona de transición sigue siendo útil (``filter_dates``: se queda si su nubosidad es del 10 % o menos).

    Dicho de otro modo: una escena entra si el marco entero está despejado al 95 %, o si, aunque haya nubes en otra
    parte, la zona de transición está despejada al 90 %.

Dónde encaja
    Sección 6 «Cribado de escenas» del cuaderno 02: ``reference_and_clouds`` y ``filter_dates``. Las fechas que
    salen (``usable_dates``) son las que luego reciben hora de paso y nivel de marea en la sección 9. La descarga
    usa la misma regla: la sección 7 del cuaderno 01 (``count_usable``) cuenta las escenas útiles de los años ya
    descargados, con los mismos valores, para saber cuándo parar. Depende de ``pyintertidal.water`` (las clases
    SCL y las máscaras mojada y seca).

Contenido
    reference_and_clouds  el mapa de referencia y la nubosidad (%) de cada escena
    filter_dates          las fechas con nubosidad igual o menor que un umbral

Comportamientos que se mantienen a propósito
    - La fracción de píxeles malos de todo el marco cuenta la clase 0 (sin datos) como no mala: una escena que solo
      cubre parte de la caja puede ser limpia; sus píxeles sin datos no votan.
    - El ensanche de la zona de transición es una dilatación con la cruz de 4 vecinos repetida 10 veces: 10 px a lo
      largo de filas y columnas y unos 7 px en diagonal (5 filas y 5 columnas: distancia en cuadras, no euclídea).
    - Votan las clases del cribado, (4, 5, 6, 12), no las miradas del método, (4, 5, 6, 7); ver ``water``.

Más detalle: docs/METODO.md, sección 2.4; valores fijos en docs/PARAMETROS.md, sección 1.
"""

from __future__ import annotations   # anotaciones de tipo como texto (compatibilidad entre versiones de Python)

import numpy as np                   # arrays; scipy se importa dentro de la función

from . import water as W             # clases SCL y máscaras mojada / seca / despejada


def reference_and_clouds(cube, threshold=0.0, bad_classes=W.BAD_CLASSES, clear_classes=W.CLEAR_CLASSES,   # NDWI 0; SCL
                         clean_scene_max_bad=0.05, stable_threshold=0.95, transition_buffer_px=10,   # 5 %, 95 %, 10 px
                         chunk=None):                 # escenas por bloque (solo memoria)
    """El mapa de referencia y la nubosidad (%) de cada escena, en dos pasadas por el cubo.

    Parámetros
    ----------
    cube : un ``zarr_cube.ZarrCube`` (se usan ``shape``, ``dates``, ``water`` y ``stream``).
    threshold : float, el NDWI por encima del cual una mirada despejada es mojada (0.0 en la producción).
    bad_classes, clear_classes : las clases SCL que cuentan como malas y como despejadas (las que votan); por
        defecto ``water.BAD_CLASSES`` = (3, 8, 9, 10) y ``water.CLEAR_CLASSES`` = (4, 5, 6, 12).
    clean_scene_max_bad : float, una escena vota en el mapa de referencia cuando su fracción de píxeles malos en
        todo el marco es como mucho esta (0.05).
    stable_threshold : float, la fracción de votos que hace a un píxel agua o tierra estable (0.95).
    transition_buffer_px : int, el ensanche de la zona de transición (iteraciones de la dilatación binaria, 10).
    chunk : int o None, escenas por bloque al leer el cubo (solo memoria; no cambia el resultado).

    Devuelve
    --------
    (reference, cloud_pct):
        reference : uint8 (filas, columnas), 0 transición, 1 agua estable, 2 tierra estable;
        cloud_pct : {fecha 'AAAA-MM-DD': nubosidad en %, redondeada a 4 decimales}, una entrada por escena del cubo.

    Quién la llama: la sección 6 «Cribado de escenas» del cuaderno 02 y la sección 7 del cuaderno 01
    (``count_usable``), las dos con los valores de la producción.
    """
    from scipy.ndimage import binary_dilation                 # el ensanche de la zona de transición

    rows, cols = cube.shape                                   # tamaño del marco en píxeles
    dates = cube.dates                                        # 'AAAA-MM-DD' de cada escena

    # pasada 1: votos mojado y seco de las escenas limpias, y la fracción de píxeles malos de cada escena
    wet_votes = np.zeros((rows, cols), np.int64)              # votos mojado de cada píxel
    dry_votes = np.zeros((rows, cols), np.int64)              # votos seco de cada píxel
    frame_bad = np.zeros(len(dates), np.float64)              # fracción mala de todo el marco, por escena
    for block, bands in cube.stream(chunk):                   # block: slice de escenas; bands: (escenas, filas, columnas)
        # SCL como enteros, NaN (sin dato) como clase 0
        scl = np.nan_to_num(bands["SCL"], nan=0.0).astype(np.int16)
        bad = np.isin(scl, list(bad_classes))                 # bool (escenas, filas, columnas)
        # fracción de píxeles malos en todo el marco de cada escena: (escenas,)
        bad_share = bad.reshape(bad.shape[0], -1).mean(axis=1)
        frame_bad[block] = bad_share                          # se guarda para la pasada 2
        clean = bad_share <= clean_scene_max_bad              # bool (escenas,): escenas limpias del bloque
        # solo las escenas limpias votan: se suman sus píxeles mojados y secos
        if clean.any():
            wet, dry, _ = W.water_land_masks(cube.water, bands, threshold, clear_classes)   # bool (escenas, filas, columnas)
            wet_votes += wet[clean].sum(0)                    # (filas, columnas)
            dry_votes += dry[clean].sum(0)

    # las clases del mapa de referencia, a partir de los votos
    votes = wet_votes + dry_votes                             # votos de cada píxel
    votes[votes == 0] = 1                       # sin votos: 0 / 1 = 0, ni agua ni tierra estable (transición)
    stable_wet = (wet_votes / votes) >= stable_threshold      # agua estable: mojado en el 95 % de sus votos o más
    stable_dry = (dry_votes / votes) >= stable_threshold      # tierra estable: seco en el 95 % de sus votos o más
    transition = ~(stable_wet | stable_dry)                   # lo demás es transición
    # ensanche de la zona de transición: dilatación con la cruz de 4 vecinos (la de scipy por defecto), 10 veces
    if transition_buffer_px > 0:
        transition = binary_dilation(transition, iterations=int(transition_buffer_px))   # bool (filas, columnas)
    # el mapa: 1 agua, 2 tierra, y la transición ensanchada se impone a las dos (0)
    reference = np.zeros((rows, cols), np.uint8)
    reference[stable_wet] = 1                                 # agua estable
    reference[stable_dry] = 2                                 # tierra estable
    reference[transition] = 0                                 # transición, también donde el ensanche pisa lo estable

    # pasada 2: la fracción de píxeles malos dentro de la zona de transición, para las escenas que no son limpias
    in_transition = reference == 0                            # bool (filas, columnas)
    n_transition = max(int(in_transition.sum()), 1)           # píxeles de la zona (al menos 1, para no dividir por 0)
    cloud_pct = {}                                            # {fecha: %}
    for block, bands in cube.stream(chunk):
        block_bad = frame_bad[block]                          # fracción mala de todo el marco, de la pasada 1
        # la SCL solo hace falta si alguna escena del bloque no es limpia
        scl = None
        if np.any(block_bad > clean_scene_max_bad):           # hay alguna escena no limpia en el bloque
            scl = np.nan_to_num(bands["SCL"], nan=0.0).astype(np.int16)   # (escenas, filas, columnas)
        for offset, share in enumerate(block_bad):            # cada escena del bloque
            day = dates[block.start + offset]
            if share <= clean_scene_max_bad:                  # limpia (5 % o menos en todo el marco)
                # escena limpia: su nubosidad es la de todo el marco
                cloud_pct[day] = round(float(share) * 100, 4)
            else:                                             # no limpia
                # escena con nubes: su nubosidad es la fracción de píxeles malos dentro de la zona de transición
                bad = np.isin(scl[offset], list(bad_classes))  # bool (filas, columnas)
                cloud_pct[day] = round(float(bad[in_transition].sum()) / n_transition * 100, 4)
    return reference, cloud_pct                               # mapa uint8 y {fecha: %}


def filter_dates(cloud_pct, cloud_threshold=0.10):
    """Las fechas cuya nubosidad es como mucho ``cloud_threshold`` (una fracción), ordenadas.

    Parámetros
    ----------
    cloud_pct : {fecha 'AAAA-MM-DD': nubosidad en %}, como lo da ``reference_and_clouds``.
    cloud_threshold : float, nubosidad máxima como fracción (0.10 = 10 %).

    Devuelve
    --------
    Lista de fechas 'AAAA-MM-DD' en orden temporal. Una escena limpia (5 % o menos en todo el marco) siempre pasa.

    Quién la llama: la sección 6 «Cribado de escenas» del cuaderno 02 y la sección 7 del cuaderno 01.
    """
    # el % se pasa a fracción para compararlo con el umbral; las fechas ISO ordenadas como texto quedan en orden temporal
    return sorted(day for day, pct in cloud_pct.items() if pct / 100.0 <= cloud_threshold)
