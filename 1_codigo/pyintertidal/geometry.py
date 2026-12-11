"""geometry.py: dónde está la bocana y a qué distancia de ella está cada píxel, por el agua.

Qué hace
    Encuentra la bocana del estuario (el mar permanente que toca el borde de la imagen que da al mar) y mide,
    para cada píxel por el que puede pasar el agua, la distancia hasta esa bocana sin salir del agua. Esa
    distancia ordena el estuario de fuera hacia dentro: con ella se cortan los tramos de 3 km del retardo.

Dónde encaja
    Solo lo usa ``marea.mouth_distance`` (sección 11 del cuaderno 02, «Bocana, distancia y tramos», y
    ``marea.reconstruct``). La distancia que sale de aquí la usan después ``tide_estimators.make_bands_fixed``
    (los tramos) y ``marea.pixel_delays`` (el retardo de cada píxel).

Contenido
    mouth_seeds      la bocana: píxeles de mar permanente en el borde o los bordes que dan al mar
    along_distance   la distancia (m) de cada píxel a la bocana por los píxeles que puede ocupar el agua

Más detalle: docs/METODO.md, sección 5.2; valores fijos en docs/PARAMETROS.md, sección 4.
"""

from __future__ import annotations   # anotaciones de tipo como texto (compatibilidad)

import numpy as np                   # arrays


def mouth_seeds(sea, side="any"):
    """La bocana: los píxeles de mar permanente que están en el borde o los bordes ``side`` de la imagen.

    Las «semillas» son los puntos de partida de la distancia: todo píxel de mar permanente que toca un borde
    que da al mar. Por eso importa elegir bien ``side``: si el estuario sale de la caja también por otro borde
    (un río que cruza el borde sur, por ejemplo) y se deja ``"any"``, el agua de ese río en el borde contaría
    como una segunda bocana y las distancias del interior saldrían cortas.

    Parámetros
    ----------
    sea : bool (filas, columnas), el mar permanente (de ``marea.extract``).
    side : str, "north", "south", "west", "east", varios unidos con "+" (por ejemplo "west+north"), o "any"
        (los cuatro bordes). Mayúsculas y espacios dan igual.

    Devuelve
    --------
    bool (filas, columnas), True en los píxeles de la bocana.

    Lanza ValueError cuando ningún píxel de mar toca el borde elegido: entonces no hay bocana desde la que
    medir. ``marea.mouth_distance`` recoge ese error y deja todas las distancias en NaN.
    """
    # el mar permanente como booleano, por si llega como 0/1
    sea = np.asarray(sea, bool)
    # una imagen del mismo tamaño, False en todas partes: aquí se marcan los bordes que dan al mar
    border = np.zeros_like(sea)
    # los bordes pedidos, en minúsculas y sin espacios: "West + north" -> {"west", "north"}
    sides = {name.strip().lower() for name in str(side).split("+")}
    if "any" in sides:                     # "any" vale por los cuatro bordes
        sides = {"north", "south", "west", "east"}
    # la fila 0 es el borde norte y la última el sur (la imagen va de norte a sur);
    # la columna 0 es el borde oeste y la última el este
    if "north" in sides:
        border[0, :] = True
    if "south" in sides:
        border[-1, :] = True
    if "west" in sides:
        border[:, 0] = True
    if "east" in sides:
        border[:, -1] = True
    # la bocana: mar permanente que está en uno de esos bordes
    seeds = sea & border
    if not seeds.any():                    # el mar no toca ningún borde elegido: no hay bocana
        raise ValueError("the permanent sea does not touch the chosen image edge: "
                         "there is no mouth to measure the distance from")
    return seeds


def along_distance(reachable, seeds, pixel_m):
    """La distancia (m) de cada píxel a la bocana, viajando solo por los píxeles que puede ocupar el agua.

    Es un camino de coste mínimo (``MCP_Geometric`` de scikit-image) que sale a la vez de todas las semillas y
    se mueve a los 8 vecinos: un paso recto cuesta 1 píxel y uno en diagonal √2. Los píxeles que no son
    ``reachable`` tienen coste infinito, así que el camino nunca cruza tierra: la distancia sigue los canales
    y las llanuras, no la línea recta.

    Parámetros
    ----------
    reachable : bool (filas, columnas), por dónde puede ir el agua. ``marea.mouth_distance`` pasa el mar
        permanente más la máscara intermareal sin limpiar.
    seeds : bool (filas, columnas), la bocana (de ``mouth_seeds``).
    pixel_m : float, el tamaño del píxel (m); convierte píxeles en metros.

    Devuelve
    --------
    float (filas, columnas), la distancia en m; NaN donde el agua no llega (un píxel sin camino de agua hasta
    la bocana, por ejemplo una charca aislada).
    """
    # importado aquí para que el paquete se pueda importar sin scikit-image si no se usa esta función
    from skimage.graph import MCP_Geometric

    # el coste de entrar en cada píxel: 1 por donde puede ir el agua, infinito por tierra
    costs = np.where(np.asarray(reachable, bool), 1.0, np.inf)
    # fully_connected=True: 8 vecinos (con 4 vecinos las distancias saldrían más largas)
    mcp = MCP_Geometric(costs, fully_connected=True)
    # el coste acumulado desde la semilla más cercana; cada semilla es una tupla (fila, columna)
    distance, _ = mcp.find_costs(starts=[tuple(ix) for ix in np.argwhere(seeds)])
    # de píxeles a metros
    distance = np.asarray(distance, float) * float(pixel_m)
    # los píxeles inalcanzables salen con coste infinito: se marcan como NaN (sin distancia)
    distance[~np.isfinite(distance)] = np.nan
    return distance
