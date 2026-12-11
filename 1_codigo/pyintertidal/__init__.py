"""pyintertidal: mapas de cota del intermareal a partir de Sentinel-2 y la marea (el método MAREA).

Qué hace
    El paquete lee las imágenes Sentinel-2 de un estuario de sus almacenes Zarr anuales (``zarr_cube``), las
    descarga con openEO (``download``), criba las escenas por nubes (``stability``, ``water``), lee la marea en la
    bocana (``boundary``, ``gauges``, ``overpass``) y convierte el registro de miradas mojadas y secas de cada
    píxel en una cota (``marea``, ``tide_estimators``, ``elevation``, ``geometry``). La limpieza de la máscara
    (``masks``), la altura sobre el NMMA (``datum``), la curva hipsométrica (``hypsometry``) y la huella de los
    datos y del código (``provenance``) completan un mapa. ``net`` arregla los certificados de las llamadas por red.

Dónde encaja
    Lo importan los dos cuadernos (``notebooks/01_download_site.ipynb``, la descarga, y
    ``notebooks/02_marea_map.ipynb``, el mapa) y las pruebas de ``tests/``. ``scripts/run_campaign.py`` no lo
    importa: ejecuta los cuadernos.

Comportamiento a propósito
    Cada módulo se importa donde se usa, para que importar el paquete sea ligero. Al importar ``pyintertidal`` solo
    se cargan ``net``, ``overpass``, ``stability`` y ``water``, que a su vez solo necesitan numpy al importarse.

Más detalle: docs/METODO.md (el método, con la tabla de la sección 11 «Dónde está cada paso en el código») y
docs/PARAMETROS.md (los valores fijos).
"""

# versión del paquete
__version__ = "1.0.0"

from . import net, overpass, stability, water  # noqa: F401,E402  (módulos ligeros: al importarse solo cargan numpy)
