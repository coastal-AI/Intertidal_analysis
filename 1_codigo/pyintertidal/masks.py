"""masks.py: la limpieza automática de la máscara intermareal (la regla est10 del 23-11-2026).

Qué hace
    La máscara de MAREA, M (los píxeles mojados en el 10-90 % de más de 30 miradas despejadas, de
    ``marea.extract``), tiene ruido aislado y trozos fuera del estuario. La regla, fijada comparándola con cuatro
    máscaras limpiadas a mano, tiene dos etapas, y solo quita píxeles: nunca añade uno ni cambia ningún valor de
    MAREA (cota, anchura, retardo).

    1. La mediana: R1 = (mediana 3 x 3 de M) & M, una pasada, con el marco reflejado en sus bordes ('reflect').
       Para una imagen de 0 y 1, la mediana es la mayoría de la ventana: un píxel de M sigue si al menos 5 de los
       9 píxeles de su ventana 3 x 3 (él incluido) son de M, es decir, si tiene al menos 4 vecinos en M de sus 8.
       Se van los píxeles sueltos, las líneas de 1 píxel de ancho, los grupos de 2 x 2 y las esquinas que
       sobresalen (también las de un bloque rectangular); una tira de 2 píxeles de ancho o más se queda, salvo sus
       extremos. El «& M» garantiza que la mediana no añade los huecos que rellenaría.
    2. La ría:
       a. el mar abierto O es el mar permanente S abierto con un disco de 10 px (el agua más estrecha que unos
          20 px desaparece: canales y brazos de la ría), quedándose con sus trozos que tocan el borde del marco
          (el mar siempre llega al borde; un lago ancho de dentro, no);
       b. el agua del estuario es W = S - O: el mar permanente que no es mar abierto (canales, agua de dentro);
       c. el grafo G = M | W se ensancha 3 px (nunca hacia O), para que se unan los trozos que están a menos de unos
          6 px (por ejemplo los dos lados del tablero de un puente); los trozos se cuentan con 8 vecinos. Como O
          nunca entra en G ni en su ensanche, dos estuarios del mismo marco no se unen a través del mar;
       d. la ría es el trozo que tiene más píxeles de R1 de entre los que tocan O (su bocana);
       e. R2 = R1 dentro de la ría: se quita todo lo que no está conectado con la ría (por ejemplo charcas o
          prados encharcados tierra adentro, playas de la costa abierta u otro estuario del marco).

Dónde encaja
    Sección 16 «Limpieza de la máscara» del cuaderno 02: ``clean_production`` dos veces, con las dos etapas y con
    la mediana sola (para contar cuántos píxeles quita cada etapa). La sección 18 guarda las dos máscaras
    (``mask_clean``, ``mask_median``) y la capa ``mask``; la sección 19 dibuja los mapas solo dentro de la máscara
    limpia. Entran ``keep`` (los índices de los píxeles de la máscara) y ``sea`` (el mar permanente) de
    ``marea.extract``.

Contenido
    K, PASSES, EDGE   lado de la ventana de la mediana (3 px), pasadas (1) y tratamiento del borde ('reflect')
    RIA               la regla de la ría: apertura de radio 10 px, base M, ensanche de 3 px (une trozos a menos de
                      unos 6 px), ría con bocana
    CONN8             vecindad de 8 (lados y esquinas)
    median_majority   mediana k x k de una máscara binaria (la mayoría de la ventana)
    median_clean      etapa 1: R = mediana(R) & R, ``passes`` veces
    touching_edge     trozos de una máscara que tocan el borde del marco
    open_sea          el mar abierto O
    ria_parts         etapa 2 por piezas: (ría, O, W)
    connect_clean     etapa 2: R1 dentro de la ría
    full_clean        las dos etapas sobre arrays (la misma regla; el cuaderno usa clean_production)
    clean_production  las dos etapas (o solo la mediana) sobre la máscara de un mapa MAREA

Más detalle: docs/METODO.md, sección 11 (la limpieza de la máscara); valores fijos en docs/PARAMETROS.md,
sección 9.
"""

from __future__ import annotations   # anotaciones de tipo como texto (compatibilidad entre versiones de Python)

import numpy as np                   # arrays booleanos (filas, columnas)
from scipy import ndimage            # mediana, transformada de distancia y etiquetado de trozos

#: El lado de la ventana de la mediana (px), el número de pasadas y el tratamiento del borde del marco ('reflect':
#: fuera del marco se ve la imagen reflejada, así que el borde no se come la máscara).
K, PASSES, EDGE = 3, 1, "reflect"
#: La regla de la ría: mar abierto por una apertura de radio 10 px (``family``, ``param``), trozos unidos a través
#: de M y del agua del estuario (``base="M"``), huecos de hasta 2 x 3 px salvados (``gap``), y la ría tiene que tocar
#: el mar abierto (``mouth``).
RIA = dict(family="opening", param=10, base="M", gap=3, mouth=True)
#: Vecindad de 8: los píxeles que se tocan por un lado o por una esquina se unen.
CONN8 = np.ones((3, 3), bool)


def median_majority(M, k, edge=EDGE):
    """La mediana k x k del marco binario M (True donde más de la mitad de la ventana está en M).

    Parámetros
    ----------
    M : bool (filas, columnas), la máscara.
    k : int, el lado de la ventana (3).
    edge : str, el modo de borde de scipy ('reflect').

    Devuelve
    --------
    bool (filas, columnas). Con k = 3: True donde al menos 5 de los 9 píxeles de la ventana están en M.

    Quién la llama: ``median_clean``.
    """
    # la mediana de 0 y 1 en una ventana de k x k es 1 si hay más unos que ceros; cval solo se usaría con 'constant'
    return ndimage.median_filter(np.asarray(M, np.uint8), size=int(k), mode=edge, cval=0).astype(bool)


def median_clean(M, k=K, passes=PASSES, edge=EDGE):
    """Etapa 1: ``passes`` veces R = mediana_k(R) & R, empezando por R = M (el resultado está dentro de M).

    Parámetros
    ----------
    M : bool (filas, columnas), la máscara intermareal.
    k, passes, edge : la ventana (3), las pasadas (1) y el borde ('reflect').

    Devuelve
    --------
    bool (filas, columnas), R1: los píxeles de M con mayoría de M en su ventana.

    Quién la llama: ``clean_production`` y ``full_clean``.
    """
    # copia de la máscara como bool, para no tocar la de entrada
    cleaned = np.asarray(M, bool).copy()
    for _ in range(passes):                                  # una pasada en la producción
        # la mediana, intersecada con lo que ya había: solo puede quitar píxeles
        cleaned = median_majority(cleaned, k, edge) & cleaned
    return cleaned                                           # R1, bool (filas, columnas)


def touching_edge(A):
    """Los trozos (con 8 vecinos) del marco booleano A que tocan el borde del marco.

    Parámetros
    ----------
    A : bool (filas, columnas).

    Devuelve
    --------
    bool (filas, columnas): los píxeles de A que pertenecen a un trozo con algún píxel en la primera o la última fila
    o columna.

    Quién la llama: ``open_sea``.
    """
    # una etiqueta por trozo conectado con 8 vecinos (0 = fondo); n = número de trozos
    labels, n = ndimage.label(np.asarray(A, bool), structure=CONN8)
    if n == 0:                                               # ningún píxel en A
        return np.zeros(labels.shape, bool)                  # A vacío: ningún trozo
    # las etiquetas que aparecen en los cuatro bordes del marco
    edge_labels = np.unique(np.concatenate([labels[0, :], labels[-1, :], labels[:, 0], labels[:, -1]]))
    # los píxeles de esos trozos (sin la etiqueta 0, el fondo)
    return np.isin(labels, edge_labels[edge_labels > 0])


def open_sea(S, M, family, param):
    """El mar abierto O: la parte ancha del mar permanente S que llega al borde del marco.

    'opening' (la de la producción): S abierto con un disco euclídeo de radio ``param`` px, es decir, erosionado y
    luego dilatado de nuevo, las dos cosas con transformadas de distancia; lo que está fuera del marco no erosiona S.
    'buffer' (alternativa que la producción no usa): los píxeles de S a más de ``param`` px de tierra (ni S ni M).
    En los dos casos se queda solo con los trozos que tocan el borde del marco.

    Parámetros
    ----------
    S : bool (filas, columnas), el mar permanente (``sea`` de ``marea.extract``).
    M : bool (filas, columnas), la máscara intermareal (solo la usa 'buffer').
    family : str, 'opening' o 'buffer'.
    param : float, el radio (px): 10 en la producción.

    Devuelve
    --------
    bool (filas, columnas), O, dentro de S.

    Quién la llama: ``ria_parts``.
    """
    S = np.asarray(S, bool)                                  # mar permanente como bool
    if family == "opening":                                  # la regla de la producción
        # erosión: distance_transform_edt da, para cada píxel de S, la distancia euclídea (px) al píxel más cercano
        # que no es S (fuera del marco no cuenta como «no S»); el núcleo son los píxeles de S a más de param px de
        # la orilla. Si S está vacío o lo llena todo, la distancia no tiene sentido y el núcleo es S tal cual.
        core = ndimage.distance_transform_edt(S) > param if S.any() and not S.all() else S.copy()
        if not core.any():                                   # núcleo vacío
            return np.zeros_like(S)                          # ningún agua tan ancha: no hay mar abierto
        # dilatación: los píxeles a param px o menos del núcleo, dentro de S (la apertura); el agua de menos de
        # unos 2 x param px de ancho no tiene núcleo y desaparece
        wide = (ndimage.distance_transform_edt(~core) <= param) & S if not core.all() else S.copy()
    elif family == "buffer":                                 # alternativa no usada en la producción
        # tierra: ni mar permanente ni máscara intermareal
        land = ~S & ~np.asarray(M, bool)
        # el agua a más de param px de tierra (sin tierra en el marco: todo S)
        wide = S & (ndimage.distance_transform_edt(~land) > param) if land.any() else S.copy()
    else:                                                    # cualquier otro nombre es un error
        raise ValueError(f"family is 'opening' or 'buffer', not {family}")
    # solo los trozos de agua ancha que tocan el borde del marco: el mar, no un lago interior
    return touching_edge(wide) & S


def ria_parts(R1, M, S, family=RIA["family"], param=RIA["param"], base=RIA["base"],   # 'opening', 10 px, 'M'
              gap=RIA["gap"], mouth=RIA["mouth"]):            # 3 px, True
    """Las piezas de la etapa 2 en un marco: (ría, O, W).

    O es el mar abierto, W = S - O el agua del estuario y G = base | W (base = M o R1; M en la producción). Con
    gap > 0, G ensanchado ``gap`` px (nunca hacia O) define los trozos, y cada trozo conserva solo sus píxeles de G.
    La ría es el trozo con más píxeles de R1 (en caso de empate, la primera etiqueta en el orden de barrido por
    filas); con ``mouth``, solo entre los trozos 8-vecinos de O, salvo que ninguno de ellos tenga píxeles de R1.

    Parámetros
    ----------
    R1 : bool (filas, columnas), la máscara tras la mediana (etapa 1).
    M : bool (filas, columnas), la máscara original.
    S : bool (filas, columnas), el mar permanente.
    family, param, base, gap, mouth : la regla de la ría (por defecto, ``RIA``).

    Devuelve
    --------
    (ria, O, W): tres bool (filas, columnas). ``ria`` son los píxeles de G del trozo elegido (vacío si ningún trozo
    tiene píxeles de R1).

    Quién la llama: ``connect_clean``.
    """
    # las tres entradas como bool
    R1, M, S = (np.asarray(a, bool) for a in (R1, M, S))
    # a. el mar abierto
    O = open_sea(S, M, family, param)
    # b. el agua del estuario: mar permanente que no es mar abierto
    W = S & ~O
    # c. el grafo: la máscara (M en la producción) más el agua del estuario, que conecta trozos a lo largo de los canales
    G = (R1 if base == "R1" else M) | W
    if gap > 0 and G.any():                                  # la producción: gap = 3
        # ensanche: los píxeles a gap px o menos de G (distancia euclídea), sin entrar en el mar abierto
        grown = (ndimage.distance_transform_edt(~G) <= gap) & ~O
        # los trozos del grafo ensanchado, con 8 vecinos: dos trozos a menos de unos 2 x gap px quedan unidos
        labels, n = ndimage.label(G | grown, structure=CONN8)
    else:                                                    # gap = 0 o grafo vacío
        # sin ensanche: los trozos del grafo tal cual
        labels, n = ndimage.label(G, structure=CONN8)
    # d. cuántos píxeles de R1 tiene cada trozo
    counts = np.bincount(labels[R1], minlength=n + 1)        # píxeles de R1 en cada trozo, por etiqueta (n + 1,)
    counts[0] = 0                                            # el fondo (etiqueta 0) nunca es la ría
    # con bocana: solo compiten los trozos que tocan el mar abierto (alguno de sus píxeles es 8-vecino de O)
    if mouth and O.any():
        touches = np.zeros(n + 1, bool)                      # una marca por etiqueta
        # las etiquetas que hay en el anillo de 1 px alrededor de O (O dilatado con 8 vecinos)
        touches[np.unique(labels[ndimage.binary_dilation(O, structure=CONN8) & (labels > 0)])] = True
        # si algún trozo que toca O tiene píxeles de R1, compiten solo esos; si no, compiten todos
        if (counts * touches).max() > 0:
            counts = counts * touches                        # 0 para los trozos que no tocan O
    # ningún trozo con píxeles de R1: ría vacía
    if counts.max() == 0:
        return np.zeros_like(R1), O, W                       # ría vacía: la etapa 2 lo quitaría todo
    # el trozo ganador (argmax da la primera etiqueta en caso de empate), solo con sus píxeles de G (sin el ensanche)
    return (labels == int(np.argmax(counts))) & G, O, W


def connect_clean(R1, M, S, **ria_rule):
    """Etapa 2 sobre arrays: R1 dentro de la ría (el resultado está dentro de R1).

    Parámetros
    ----------
    R1, M, S : bool (filas, columnas): la máscara tras la mediana, la máscara original y el mar permanente.
    **ria_rule : para cambiar algún valor de ``RIA`` (la producción no cambia ninguno).

    Devuelve
    --------
    bool (filas, columnas), R2.

    Quién la llama: ``clean_production`` y ``full_clean``.
    """
    # la ría (se descartan O y W)
    ria, _, _ = ria_parts(R1, M, S, **ria_rule)
    # solo los píxeles de R1 que están en la ría
    return np.asarray(R1, bool) & ria


def full_clean(M, S):
    """Las dos etapas con la regla elegida: la mediana y después la ría.

    Parámetros
    ----------
    M : bool (filas, columnas), la máscara intermareal.
    S : bool (filas, columnas), el mar permanente.

    Devuelve
    --------
    bool (filas, columnas), R2. Es lo mismo que ``clean_production(...)[0]`` con ``stage="full"``, pero sobre
    arrays (filas, columnas) en vez de índices; el cuaderno no la usa.
    """
    # etapa 1 sobre M; etapa 2 con M como base del grafo
    return connect_clean(median_clean(M), M, S)


def clean_production(keep, shape, sea, stage="full"):
    """La máscara limpia de un mapa MAREA.

    Parámetros
    ----------
    keep : int (píxeles,), los índices planos de los píxeles de la máscara de MAREA (``keep`` de ``extract``), en
        el orden de todos los arrays por píxel del mapa.
    shape : (filas, columnas) del marco.
    sea : bool (filas, columnas), el mar permanente (``sea`` de ``extract``).
    stage : "full" (la mediana y después la ría) o "median" (la mediana sola).

    Devuelve
    --------
    (cleaned, keep_flags): la máscara limpia como bool (filas, columnas), y un bool por píxel de ``keep`` (True para
    un píxel que se queda), en el orden de ``keep``: es la forma de guardarla junto a los arrays por píxel.

    Quién la llama: la sección 16 «Limpieza de la máscara» del cuaderno 02.
    """
    if stage not in ("full", "median"):                     # solo dos modos
        raise ValueError(f"stage is 'full' or 'median', not {stage!r}")
    # la máscara M en el marco: True en los índices de keep
    M = np.zeros(int(shape[0]) * int(shape[1]), bool)        # plana (filas x columnas,)
    M[np.asarray(keep, np.int64)] = True
    M = M.reshape(shape)                                     # (filas, columnas)
    # etapa 1: la mediana
    cleaned = median_clean(M)
    # etapa 2: la ría, con la máscara original M como base del grafo
    if stage == "full":
        cleaned = connect_clean(cleaned, M, np.asarray(sea, bool))   # R2, dentro de R1
    # la máscara limpia en el marco, y lo mismo leído en los píxeles de keep
    return cleaned, cleaned.ravel()[keep]
