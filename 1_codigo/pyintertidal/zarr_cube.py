# -*- coding: utf-8 -*-
"""zarr_cube.py: los almacenes Zarr anuales de un estuario y el cubo que el método MAREA lee de ellos.

Qué hace
    Sabe dónde están los almacenes de un estuario, cuáles están terminados, y cómo abrirlos y
    juntarlos en un solo cubo que se lee por bloques de fechas. Solo lee almacenes:
    ``pyintertidal.download.to_zarr`` es quien los escribe.

Dónde encaja
    El cuaderno 01 usa las rutas (``site_dir``, ``store_path``, ``sidecar_path``,
    ``overpass_path``), ``is_complete``, ``list_years``, ``year_window`` y ``ZarrCube`` (para
    contar las escenas útiles). El cuaderno 02 abre el cubo con ``ZarrCube`` (sección 4) y lee
    ``overpass_path``. Lo que el método lee del cubo pasa por ``ZarrCube.stream``:
    ``marea.extract``, ``stability.reference_and_clouds`` y ``water.calibrate_threshold``.
    ``provenance.cube_fingerprint`` usa ``store_paths``. ``to_zarr`` toma de aquí las
    constantes del formato.

Dónde están los almacenes
    Cada estuario guarda sus imágenes Sentinel-2 como un almacén Zarr por año natural:

        <stores_root>/<site>/<año>.zarr

    con ficheros pequeños al lado: ``<año>.job.json`` (el trabajo de openEO que hizo el año;
    ``<año>_<ventana>.job.json`` cuando una caja grande se partió en trabajos menores que un año),
    ``<año>.verify.json`` (la comparación con el netCDF que envió openEO) y ``overpass_times.json``
    (la hora UTC de cada escena). Hay además una carpeta ``netcdf/`` con las partes ``<parte>.nc``
    que envía openEO; cada parte se borra cuando su año queda verificado (salvo con
    ``keep_netcdf = True``), pero la carpeta se queda.

Formato de un almacén
    Formato ``pyintertidal-zarr-cube/1``, el mismo de todos los almacenes escritos desde octubre de
    2026, así que los viejos y los nuevos se abren igual:

    * Zarr versión 2 con metadatos consolidados (``.zmetadata``: todos los metadatos en un fichero).
    * Dimensiones ``t, y, x``. ``t`` es la fecha de la toma tal como la etiqueta openEO (00:00 UTC;
      la hora real de paso está en ``overpass_times.json``); ``y`` va de norte a sur y ``x`` de
      oeste a este; las dos son centros de píxel en metros, en la zona UTM que openEO eligió
      para la caja, a 10 m unos de otros.
    * Una variable por banda, B03, B08 y SCL, con los valores int16 exactamente como llegaron
      (10000 × reflectancia en B03 y B08, códigos de clase en SCL); −32768 significa sin dato.
    * Una variable ``crs`` con el sistema de coordenadas en WKT y la geotransformación de GDAL.
    * Trozos (chunks) de 16 fechas × 256 × 256 píxeles, comprimidos con Blosc/Zstd de nivel 5 y
      reordenación de bytes (shuffle).
    * El atributo global ``complete = 1`` se escribe el último, cuando el almacén entero ya se
      comparó con el netCDF: un almacén sin él no está terminado y nunca se lee. Lo mismo uno con
      otro ``format``.

Contenido
    site_dir, store_path, sidecar_path, overpass_path   rutas de la carpeta, los almacenes y sus ficheros
    year_window       la ventana temporal de openEO de un año
    store_attrs       los atributos globales de un almacén
    is_complete       ¿está terminado un almacén?
    list_years        los años con almacén terminado
    open_store        un almacén como Dataset perezoso
    dates             las fechas de un almacén o cubo como texto
    open_cube         los almacenes terminados de un estuario juntos a lo largo del tiempo
    time_block        cuántas fechas lee cada bloque
    ZarrCube          el cubo de un estuario, con la interfaz que esperan las funciones del método

Más detalle: docs/CAMPANA.md, sección 1; docs/METODO.md, sección 2.1.
"""
# json: leer los metadatos consolidados sin abrir el almacén
import json
# re: reconocer las carpetas <año>.zarr
import re
# Path: las rutas de carpetas y almacenes
from pathlib import Path

# numpy: comparar rejillas y fechas; pandas: fechas como texto; xarray: abrir y juntar almacenes
import numpy as np
import pandas as pd
import xarray as xr

#: identificador del formato de almacén descrito arriba (atributo global ``format``)
FORMAT_ID = "pyintertidal-zarr-cube/1"
#: las bandas que lee MAREA: verde e infrarrojo cercano para el índice de agua, y las clases de escena
BANDS = ("B03", "B08", "SCL")
#: valor de «sin dato» de las bandas int16, tal como lo entrega openEO
FILL = -32768
#: resolución nativa de cada banda en metros (openEO remuestrea SCL de 20 m a 10 m)
NATIVE_RES_M = {"B03": 10, "B08": 10, "SCL": 20}
#: forma de los trozos de todas las bandas: 16 fechas × 256 × 256 píxeles de int16 = 2 MiB
CHUNKS = {"t": 16, "y": 256, "x": 256}
#: compresión de todas las bandas: Blosc con Zstd de nivel 5 y reordenación de bytes
COMPRESSOR = {"cname": "zstd", "clevel": 5, "shuffle": "shuffle"}


# ---------------------------------------------------------------------------
#  Dónde están los almacenes
# ---------------------------------------------------------------------------

def site_dir(site, stores_root):
    """La carpeta de un estuario, ``<stores_root>/<site>`` (un Path)."""
    return Path(stores_root) / str(site)                     # p. ej. data/stores/noia


def store_path(site, year, stores_root):
    """El almacén de un año, ``<stores_root>/<site>/<año>.zarr`` (un Path)."""
    return site_dir(site, stores_root) / f"{int(year)}.zarr"   # p. ej. data/stores/noia/2024.zarr


def sidecar_path(site, year, kind, stores_root):
    """Un fichero que acompaña a un almacén anual, ``<stores_root>/<site>/<año>.<kind>``.

    ``kind`` es ``"job.json"`` (el trabajo de openEO y su coste) o ``"verify.json"`` (la
    comparación del almacén con el netCDF del que salió). Devuelve un Path.
    """
    return site_dir(site, stores_root) / f"{int(year)}.{kind}"   # p. ej. .../noia/2024.verify.json


def overpass_path(site, stores_root):
    """``<stores_root>/<site>/overpass_times.json``: la hora UTC de cada escena, por fecha (un Path).

    Es un solo fichero por estuario, para todos los años: {'AAAA-MM-DD': hora ISO}.
    """
    return site_dir(site, stores_root) / "overpass_times.json"   # uno por estuario, no por año


def year_window(year):
    """La ventana temporal de openEO de un año, ``("AAAA-01-01", "AAAA+1-01-01")``.

    openEO excluye el último día de una ventana temporal, así que la ventana termina el primer
    día del año siguiente y aun así incluye el 31 de diciembre.
    """
    return f"{int(year):04d}-01-01", f"{int(year) + 1:04d}-01-01"   # 2024 -> ('2024-01-01', '2025-01-01')


# ---------------------------------------------------------------------------
#  Qué almacenes están terminados
# ---------------------------------------------------------------------------

def store_attrs(path):
    """Los atributos globales de un almacén, leídos de sus metadatos consolidados ({} si no hay).

    Lee directamente el JSON ``.zmetadata`` en lugar de abrir el almacén con zarr: es más rápido
    y no falla con un almacén a medias.

    Parámetros: ``path``, str o Path del almacén. Devuelve un dict (p. ej. ``complete``,
    ``format``, ``site``, ``year``, ``job_id``...).
    """
    metadata_file = Path(path) / ".zmetadata"           # JSON con todos los metadatos del almacén
    # sin .zmetadata no hay almacén consolidado: todavía no se terminó de escribir
    if not metadata_file.is_file():
        return {}
    try:
        with open(metadata_file, encoding="utf-8") as handle:
            metadata = json.load(handle)    # .zmetadata es un JSON normal
    except (OSError, ValueError):           # un almacén que se cortó mientras se copiaba
        return {}
    # en Zarr v2, los atributos del grupo raíz están bajo la clave ".zattrs" de "metadata"
    return dict(metadata.get("metadata", {}).get(".zattrs", {}))   # {} si el grupo no tiene atributos


def is_complete(path):
    """True cuando el almacén de ``path`` está terminado: nuestro formato y ``complete = 1``.

    Quién la llama: ``list_years`` y la función ``get_year`` del cuaderno 01 (un año terminado
    no se vuelve a pedir).
    """
    attrs = store_attrs(path)                   # {} si el almacén no está consolidado
    # las dos condiciones: verificado (complete = 1) y escrito con el formato de este módulo
    return attrs.get("complete") == 1 and attrs.get("format") == FORMAT_ID   # a medias u otro formato: False


def list_years(site, stores_root):
    """Los años de ``site`` con almacén terminado, ordenados (una lista de int).

    Las carpetas que no se llaman exactamente ``<año>.zarr`` (``.zarr.tmp``,
    ``.zarr.superseded-...``) y los almacenes sin terminar se saltan.
    """
    folder = site_dir(site, stores_root)        # <stores_root>/<site>
    # un estuario sin carpeta todavía no tiene ningún año
    if not folder.is_dir():
        return []
    years = []
    # cada entrada de la carpeta del estuario: almacenes, ficheros .json, netcdf/...
    for entry in folder.iterdir():
        match = re.fullmatch(r"(\d{4})\.zarr", entry.name)     # <año>.zarr, nada más
        if match and entry.is_dir() and is_complete(entry):
            years.append(int(match.group(1)))
    return sorted(years)                        # p. ej. [2021, 2022, 2023, 2024, 2025]


# ---------------------------------------------------------------------------
#  Leer
# ---------------------------------------------------------------------------

def open_store(path, bands=BANDS, masked=True):
    """Un almacén anual como Dataset perezoso de xarray con ``bands`` y ``crs``.

    ``masked=True`` da float32 con NaN donde no hay dato, igual que xarray lee los netCDF;
    ``masked=False`` da los valores int16 tal como están guardados (sin dato = −32768).

    Parámetros
    ----------
    path : str o Path del almacén.
    bands : secuencia de str, las bandas que se quieren (todas por defecto).
    masked : bool, véase arriba.

    Devuelve
    --------
    ``xarray.Dataset`` con las variables de ``bands`` (t, y, x) y ``crs``; los datos no se leen
    hasta que se piden (dask, en los trozos del almacén). Lanza FileNotFoundError si no hay
    ``.zmetadata`` y KeyError si falta alguna banda.
    """
    # sin .zmetadata (los metadatos consolidados) el almacén no se terminó de escribir: no se abre
    path = Path(path)
    if not (path / ".zmetadata").is_file():
        raise FileNotFoundError(f"{path}: not a consolidated Zarr store (no .zmetadata)")
    # chunks={}: dask con los trozos del propio almacén; mask_and_scale: −32768 -> NaN (float32)
    dataset = xr.open_zarr(path, consolidated=True, chunks={}, mask_and_scale=bool(masked),
                           decode_times=True)
    missing = [band for band in bands if band not in dataset.data_vars]    # bandas pedidas que no están
    if missing:
        raise KeyError(f"{path}: bands {missing} are not in the store")
    # solo las bandas pedidas y la variable crs (que lleva el sistema de coordenadas)
    return dataset[list(bands) + ["crs"]]       # perezoso: todavía no se ha leído ningún valor


def dates(dataset):
    """Las fechas de toma de un almacén o un cubo como texto 'AAAA-MM-DD' (una lista de str)."""
    # el eje t (datetime64) formateado como texto, p. ej. ['2024-01-03', '2024-01-08', ...]
    return [str(day) for day in pd.DatetimeIndex(dataset["t"].values).strftime("%Y-%m-%d")]


def _same_grid(first, other):
    """True cuando dos almacenes tienen los mismos centros de píxel y el mismo sistema de coordenadas.

    Quién la llama: ``open_cube``, antes de juntar los años.
    """
    # x e y idénticos valor a valor (sin tolerancia), y el mismo WKT comparado como texto
    return (np.array_equal(first["x"].values, other["x"].values)
            and np.array_equal(first["y"].values, other["y"].values)
            and first["crs"].attrs.get("crs_wkt") == other["crs"].attrs.get("crs_wkt"))   # mismo WKT


def open_cube(site, stores_root, years=None, bands=BANDS, masked=True):
    """Los almacenes terminados de ``site`` juntos a lo largo del tiempo, sin leer los datos.

    Todos los almacenes deben compartir la rejilla, y las fechas deben crecer de uno a otro. No
    se leen ángulos del sol ni de observación.

    Parámetros
    ----------
    site : str, el estuario; stores_root : str o Path, la carpeta de los almacenes.
    years : iterable de int, los años que se abren (por defecto, todos los terminados). Un año
        pedido que no tiene almacén terminado lanza FileNotFoundError.
    bands, masked : como en ``open_store``.

    Devuelve
    --------
    ``(dataset, paths)``: el Dataset unido (t de todos los años, y, x) y la lista de rutas de los
    almacenes de los que se leyó, del más antiguo al más reciente.
    """
    # qué años hay terminados y cuáles se piden
    finished = list_years(site, stores_root)
    wanted = finished if years is None else sorted(int(year) for year in years)   # del más antiguo al último
    absent = [year for year in wanted if year not in finished]                     # pedidos pero sin terminar
    if absent or not wanted:
        raise FileNotFoundError(f"{site}: no finished store for {absent or 'any year'} under "
                                f"{site_dir(site, stores_root)} (finished: {finished})")
    # un Dataset perezoso por año, del más antiguo al más reciente
    paths = [store_path(site, year, stores_root) for year in wanted]
    parts = [open_store(path, bands=bands, masked=masked) for path in paths]   # un Dataset por año
    # todos los años deben estar en la rejilla del primero
    for year, part in zip(wanted[1:], parts[1:]):
        if not _same_grid(parts[0], part):          # otro marco: los años no se pueden juntar
            raise ValueError(f"{site}: the {year} store is not on the grid of the {wanted[0]} store")
    if len(parts) == 1:
        dataset = parts[0]                          # un solo año: nada que juntar
    else:
        # se juntan solo a lo largo del tiempo; la rejilla y el crs son los del primer almacén
        # (comprobados iguales arriba). data_vars="minimal": solo se concatenan las variables con
        # eje t (las bandas); join="exact": x e y deben coincidir exactamente; combine_attrs=
        # "override": los atributos globales son los del primer año
        dataset = xr.concat(parts, dim="t", data_vars="minimal", coords="minimal",
                            compat="override", join="exact", combine_attrs="override")
    # las fechas deben crecer estrictamente de un año al siguiente (ninguna repetida)
    times = dataset["t"].values                     # datetime64[ns], en el orden de los años
    if len(times) > 1 and not np.all(np.diff(times) > np.timedelta64(0, "ns")):
        raise ValueError(f"{site}: the dates do not increase across the yearly stores")
    return dataset, paths                           # el cubo unido y sus almacenes, del más antiguo al último


def time_block(pixels, chunk=None, budget_bytes=400_000_000, cap=128, bytes_per_obs=20):
    """Cuántas fechas tiene cada bloque que se lee (la regla de ``pyintertidal.cube.auto_chunk``).

    Un bloque de fechas debe caber en ``budget_bytes`` (400 MB) a unos 20 bytes por píxel y
    fecha (dos bandas float32, el índice, SCL y máscaras), con 4 fechas como mínimo y 128 como
    máximo. ``chunk`` fuerza el tamaño del bloque. (``pyintertidal.cube`` es el módulo del cubo
    de netCDF del repositorio original del proyecto; no está en esta rama, pero la regla se
    mantiene para que los bloques sean los mismos.)

    Parámetros
    ----------
    pixels : int, filas × columnas de la rejilla.
    chunk : int o None, el tamaño forzado (lo usa ``marea.extract`` con ``T_CHUNK``).
    budget_bytes, cap, bytes_per_obs : la memoria por bloque, el máximo de fechas y los bytes
        por píxel y fecha.

    Devuelve
    --------
    int, fechas por bloque.
    """
    # un tamaño forzado manda (al menos 1)
    if chunk is not None:
        return max(1, int(chunk))
    # fechas que caben en el presupuesto, entre 4 y 128; p. ej. 1000 × 1000 px -> 20 fechas
    # max(..., 1) evita dividir por cero con una rejilla vacía
    return max(4, min(cap, int(budget_bytes / max(pixels * bytes_per_obs, 1))))


class ZarrCube:
    """El cubo Sentinel-2 de un estuario, leído de sus almacenes Zarr anuales.

    Ofrece lo que las funciones de MAREA leen de un cubo (la interfaz de
    ``pyintertidal.cube.SentinelCube``, el cubo de netCDF del repositorio original):
    ``dates``, ``shape``, ``grid``, ``water``, ``bands`` y ``stream``. Los valores son float32
    con NaN donde no hay dato, como los da xarray desde los netCDF, así que todos los números
    que se calculan después son los mismos.

    Los años se juntan con ``open_cube`` (todos los terminados, o los pedidos), sin leer los
    datos: se leen al recorrer ``stream``, un bloque de fechas cada vez.

    Atributos
    ---------
    site, stores_root : el estuario y la carpeta que contiene ``<site>/<año>.zarr``.
    store_paths : las rutas de los almacenes abiertos, del año más antiguo al más reciente.
    dates : 'AAAA-MM-DD' de cada escena (list de str).
    shape : (filas, columnas) de la rejilla.
    grid : (transformación afín, CRS) como objetos de rasterio; el origen de la transformación es
        la esquina superior izquierda del primer píxel.
    crs_wkt : el sistema de coordenadas como texto WKT.
    dataset : el Dataset unido de ``open_cube`` (perezoso).
    water : "ndwi", el índice de agua del método; bands : las bandas que necesita.

    Ejemplo: ``cube = ZarrCube('noia', 'data/stores')`` abre todos los años terminados de Noia.
    """

    water = "ndwi"                    # el índice de agua del método
    bands = BANDS                     # las bandas que necesita

    def __init__(self, site, stores_root, years=None):
        """Abre los almacenes terminados de ``site`` (todos los años, o ``years``).

        Parámetros: ``site`` (str), ``stores_root`` (str o Path, la carpeta que contiene
        ``<site>/<año>.zarr``) y ``years`` (iterable de int, o None para todos los terminados).
        """
        # el estuario y la carpeta, como texto (provenance usa stores_root para las rutas relativas)
        self.site = site
        self.stores_root = str(stores_root)
        # los años juntos, sin leer los datos (masked=True: float32 con NaN)
        self.dataset, self.store_paths = open_cube(site, stores_root, years=years)
        self.dates = dates(self.dataset)                                          # una por escena
        self.shape = (int(self.dataset.sizes["y"]), int(self.dataset.sizes["x"]))  # (filas, columnas)
        self.crs_wkt = self.dataset["crs"].attrs.get("crs_wkt")                   # del primer almacén

    @property
    def grid(self):
        """``(transform, crs)``: la transformación afín de las esquinas de píxel y el CRS de rasterio.

        La transformación pasa de (columna, fila) a (x, y) en metros. Se calcula a partir de los
        centros de píxel guardados, así que necesita al menos dos píxeles en cada eje.
        """
        # rasterio solo hace falta aquí: la transformación afín y el objeto CRS
        import rasterio.crs
        import rasterio.transform

        # los centros de píxel guardados, en metros
        x_centres = np.asarray(self.dataset["x"].values, dtype="float64")
        y_centres = np.asarray(self.dataset["y"].values, dtype="float64")
        pixel_width = float(x_centres[1] - x_centres[0])     # +10 m
        pixel_step_y = float(y_centres[1] - y_centres[0])    # −10 m (norte arriba)
        # el origen es la esquina del primer píxel, a medio píxel de su centro (5 m al oeste y
        # 5 m al norte); from_origin recibe el alto del píxel en positivo
        transform = rasterio.transform.from_origin(x_centres[0] - pixel_width / 2.0,
                                                   y_centres[0] - pixel_step_y / 2.0,
                                                   pixel_width, -pixel_step_y)
        return transform, rasterio.crs.CRS.from_wkt(self.crs_wkt)    # (Affine, CRS)

    def stream(self, chunk=None):
        """Da ``(slice de tiempo, {banda: array float32 (fechas, filas, columnas)})`` bloque a bloque.

        Los bloques tienen el tamaño que usa ``pyintertidal.cube.SentinelCube.stream`` para la
        misma rejilla (``time_block``), así que una función que lee bloques ve los mismos arrays
        con cualquiera de los dos cubos. Cada bloque se lee a memoria entero (todas las bandas,
        toda la rejilla); el slice dice qué fechas del cubo son.

        Parámetros
        ----------
        chunk : int o None, fechas por bloque (None: la regla de ``time_block``).

        Quién la llama: ``marea.extract`` (dos pasadas con ``T_CHUNK``),
        ``stability.reference_and_clouds`` y ``water.calibrate_threshold``.
        """
        dates_per_block = time_block(self.shape[0] * self.shape[1], chunk)   # fechas por bloque
        for start in range(0, len(self.dates), dates_per_block):
            block = slice(start, min(start + dates_per_block, len(self.dates)))   # el último, más corto
            # aquí es donde se leen de verdad los datos: un bloque de fechas de cada banda
            arrays = {band: np.asarray(self.dataset[band].isel(t=block).values)
                      for band in self.bands}
            yield block, arrays             # el siguiente bloque no se lee hasta que se pide

    def __repr__(self):
        """Una descripción de una línea: estuario, escenas, tamaño de la rejilla y almacenes."""
        # p. ej. ZarrCube('noia': 412 scenes, 1150 x 1300 px, 6 stores)
        return (f"ZarrCube({self.site!r}: {len(self.dates)} scenes, "
                f"{self.shape[0]} x {self.shape[1]} px, {len(self.store_paths)} stores)")
