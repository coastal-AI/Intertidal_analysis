# -*- coding: utf-8 -*-
"""to_zarr.py: del netCDF (o los netCDF) que openEO envía para un año al almacén Zarr de ese año.

Qué hace
    Convierte la entrega de openEO de un año en el almacén ``<stores_root>/<site>/<año>.zarr`` sin
    cambiar ningún valor, lo compara bit a bit con el netCDF y solo entonces lo marca como
    terminado (``complete = 1``).

Dónde encaja
    Lo usa la función ``year_to_zarr`` del cuaderno 01 (sección 6), a través de ``convert_year``,
    cuando todas las partes del año están en disco. Después el cuaderno borra el netCDF (salvo
    ``keep_netcdf = True``). El formato del almacén está descrito en ``pyintertidal/zarr_cube.py``,
    que es quien lo lee; de allí salen también las constantes del formato (bandas, relleno,
    trozos, compresión).

Pasos, para un año de un estuario
    1. ``read_netcdf`` abre cada parte netCDF entregada sin cargarla en memoria y sin tocar los
       valores.
    2. ``interpret_netcdf`` encuentra las tres bandas, los ejes, el sistema de coordenadas y el
       valor de «sin dato» de cada banda, y pone las bandas en el orden del almacén (fechas
       crecientes, norte arriba). ``combine_parts`` junta las partes de un año partido.
    3. ``write_store`` escribe el almacén bloque a bloque (16 fechas de una banda cada vez), relee
       cada bloque y lo compara bit a bit con el bloque del netCDF, y luego renombra la carpeta
       ``<año>.zarr.tmp`` a ``<año>.zarr``. El almacén todavía no está marcado como terminado.
    4. ``compare_with_netcdf`` vuelve a comparar el almacén entero con las partes netCDF, banda a
       banda y fecha a fecha, y ``mark_complete`` pone ``complete = 1`` solo si son idénticos.
       La comparación se guarda junto al almacén como ``<año>.verify.json``.

    Los valores nunca se reescalan ni se convierten: entran int16 y salen int16; −32768 = sin dato.

Si algo falla
    Una diferencia en la relectura de un bloque (paso 3) lanza RuntimeError: la carpeta se queda
    como ``<año>.zarr.tmp`` (la próxima escritura la borra) y no hay ``verify.json``. Una
    diferencia en la comparación final (paso 4) deja el almacén con ``complete = 0`` y el
    ``verify.json`` dice qué difiere; un almacén así nunca se lee (``zarr_cube.list_years`` lo
    salta).

Contenido
    utc_now               hora UTC en texto
    read_netcdf           abre un netCDF entregado, valores intactos
    band_key              nombre de banda comparable ('b3', 'S2_SCL'... -> 'B03', 'SCL')
    interpret_netcdf      bandas, ejes, sistema de coordenadas y «sin dato» de un netCDF
    combine_parts         junta las partes de un año a lo largo del tiempo
    epsg_from_wkt         el código EPSG de un texto WKT
    canonical_dataset     el Dataset del almacén: una variable int16 por banda, coordenadas y crs
    encoding              trozos, compresión, «sin dato» y codificación de las fechas
    chunk_shape           los trozos (16, 256, 256) recortados al tamaño del array
    radiometry_counts     por fecha: píxeles válidos y píxeles con número digital bajo
    radiometry_summary    ¿llevan los valores el desplazamiento de +1000 de L2A?
    write_store           escribe el almacén bloque a bloque, releyendo cada bloque
    compare_with_netcdf   compara el almacén entero con el netCDF
    mark_complete         marca el almacén como terminado
    convert_year          los pasos 1 a 4 para un año

Más detalle: docs/CAMPANA.md, secciones 1, 3 y 8.
"""
# datetime: la hora UTC de la verificación y del almacén apartado
import datetime as dt
# json: el resumen radiométrico y el informe verify.json
import json
# os: renombrados atómicos
import os
# re: reconocer nombres de bandas y códigos EPSG
import re
# shutil: borrar la carpeta .tmp de una escritura cortada
import shutil
from pathlib import Path

# numpy: los bloques en memoria y las comparaciones bit a bit
import numpy as np

# las constantes del formato del almacén (bandas, relleno, trozos, compresión) viven en zarr_cube
from .. import zarr_cube

#: resolución de la rejilla en metros
RESOLUTION_M = 10
#: una reflectancia por debajo de este número digital cuenta como baja: 500 es una reflectancia
#: de 0,05 si los valores no llevan el desplazamiento de +1000 (DN / 10000), y de −0,05 si lo llevan
LOW_DN = 500
#: la banda cuyos valores bajos dicen si el desplazamiento de +1000 de L2A está en los datos
#: (el infrarrojo cercano: sobre agua es muy oscuro)
RADIOMETRY_BAND = "B08"
#: los atributos que pueden guardar el valor de «sin dato» de una banda, en el orden en que se buscan
FILL_ATTRS = ("_FillValue", "missing_value", "nodata", "no_data", "nodata_value", "NoData",
              "no_data_value")
#: atributos de escala que puede traer una banda: se guardan como delivered_* para que ningún
#: lector los aplique (xarray aplicaría scale_factor y add_offset al leer si se llamaran así)
SCALE_ATTRS = ("scale_factor", "add_offset", "scale", "offset")
#: nombres de dimensión que significan tiempo, filas y columnas
AXIS_NAMES = {"t": {"t", "time", "times", "date", "dates", "datetime"},
              "y": {"y", "lat", "latitude", "northing", "row", "rows"},
              "x": {"x", "lon", "long", "longitude", "easting", "col", "cols", "column", "columns"}}
#: nombres de una variable que puede guardar el sistema de coordenadas
CRS_NAMES = {"crs", "spatial_ref", "grid_mapping", "transverse_mercator", "projection"}
#: qué guarda cada banda (el atributo ``description`` de las variables del almacén)
BAND_NOTES = {"SCL": "Sen2Cor scene classification (class codes), 20 m, nearest neighbour to 10 m"}
#: la descripción de B03 y B08 (los textos de los atributos se quedan en inglés: son metadatos)
SPECTRAL_NOTE = ("L2A surface reflectance x 10000 (digital number as delivered by the backend; "
                 "not rescaled)")
#: el atributo ``verification`` de un almacén escrito pero aún no comparado con su netCDF
PENDING = ("pending: written whole, marked complete once its verification against the "
           "reference accepts it (verification_decision)")
#: el atributo ``verification`` de un almacén terminado
VERIFIED = "identical to the netCDF file openEO sent"   # lo escribe mark_complete con complete = 1


class FormatError(ValueError):
    """El netCDF entregado no tiene la estructura que este módulo conoce.

    Se lanza siempre que la estructura deja una duda (un eje sin nombre conocido, dos variables
    que parecen la misma banda, una rejilla irregular...), en lugar de adivinar.
    """


# la hora de cada comprobación (checked_utc en verify.json)
def utc_now():
    """La hora UTC actual como texto ISO, al segundo (p. ej. '2026-12-09T16:00:00+00:00')."""
    return dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat()


# ---------------------------------------------------------------------------
#  Leer e interpretar un netCDF entregado
# ---------------------------------------------------------------------------

def read_netcdf(path):
    """Abre un netCDF entregado sin cargarlo en memoria, con los valores intactos (sin máscara ni escala).

    ``mask_and_scale=False`` deja los int16 tal cual (−32768 sigue siendo −32768, no NaN, y no se
    aplica ningún factor de escala); ``decode_times=True`` convierte el eje del tiempo en fechas;
    ``chunks={}`` lo abre con dask, de modo que los datos se leen solo cuando hacen falta.

    Parámetros: ``path``, str, la ruta del netCDF. Devuelve un ``xarray.Dataset``.
    """
    # xarray se importa dentro de cada función, como en todo el módulo: importar to_zarr es rápido
    import xarray as xr

    return xr.open_dataset(path, mask_and_scale=False, decode_times=True, chunks={})   # sin leer datos


def band_key(name):
    """Un nombre de banda comparable: 'B3', 'b03', 'SENTINEL2_L2A:B03' -> 'B03'; 'S2_SCL' -> 'SCL'.

    Sirve para reconocer cada banda en el netCDF aunque el backend cambie la forma de llamarla.

    Parámetros: ``name``, el nombre de una variable. Devuelve str, el nombre normalizado.
    """
    # lo que va tras el último ':' o '/' (quita prefijos como 'SENTINEL2_L2A:'), en mayúsculas
    text = re.split(r"[:/]", str(name).strip())[-1].upper()
    tail = re.split(r"[_.\-\s]+", text)[-1]                  # lo que va tras un prefijo
    # B, un 0 opcional, una o dos cifras y una A opcional: B3, B03, B8A, B11...
    for candidate in (text, tail):
        match = re.fullmatch(r"B0?(\d{1,2})(A?)", candidate)
        if match:
            number = int(match.group(1))     # '03' -> 3
            # con A (B8A) sin ceros; sin A, siempre con dos cifras (B03)
            return f"B{number}A" if match.group(2) else f"B{number:02d}"
    # no es una banda espectral: SCL si termina en SCL; si no, el texto entero
    return tail if tail == "SCL" else text                   # p. ej. 'S2_SCL' -> 'SCL'


def _python_value(value):
    """Un escalar de numpy como valor normal de Python (para atributos e informes).

    Los bytes se pasan a texto; lo que no se puede convertir a escalar se devuelve como texto.
    """
    # bytes -> texto; un escalar de numpy -> int o float de Python; lo demás -> texto
    if isinstance(value, (bytes, bytearray)):
        return value.decode("utf-8", "replace")
    try:
        return np.asarray(value).item()          # p. ej. np.int16(-32768) -> -32768
    except (ValueError, TypeError):
        return str(value)                       # p. ej. un array de varios valores


def _wkt_from(attrs):
    """El sistema de coordenadas de ``attrs`` como texto WKT, o None.

    Se busca en las claves habituales y se acepta un texto solo si parece WKT (contiene
    PROJCS, PROJCRS, GEOGCS o GEOGCRS).
    """
    # las claves donde suelen dejar el WKT los distintos programas que escriben netCDF
    for key in ("crs_wkt", "spatial_ref", "proj:wkt2", "wkt", "crs", "_CRS"):
        value = attrs.get(key)
        if isinstance(value, str) and any(word in value for word in    # ¿un texto con aspecto de WKT?
                                          ("PROJCS", "PROJCRS", "GEOGCS", "GEOGCRS")):
            return value                                      # el primero que lo parece
    return None                                               # ninguno: quien llama mira en otro sitio


def interpret_netcdf(dataset, bands, source=""):
    """Encuentra ``bands``, los ejes, el sistema de coordenadas y el «sin dato» de un netCDF entregado.

    Lanza ``FormatError`` siempre que la estructura deja una duda, en lugar de adivinar.

    Parámetros
    ----------
    dataset : el ``xarray.Dataset`` de ``read_netcdf``.
    bands : secuencia de str, las bandas que se buscan (``zarr_cube.BANDS``).
    source : str, la ruta del fichero (para los mensajes de error y el informe).

    Devuelve
    --------
    dict con
        ``bands`` {banda: DataArray (t, y, x), sin coordenadas, perezoso},
        ``t`` datetime64[ns] (fechas crecientes),
        ``y`` (decreciente: de norte a sur) y ``x`` (creciente: de oeste a este), los centros de
        píxel en metros (float64),
        ``crs_wkt`` el sistema de coordenadas como WKT,
        ``fills`` {banda: valor de «sin dato»},
        ``delivered`` {banda: nombre de la variable en el fichero} y
        ``source`` la ruta.
    """
    # 1. los ejes: renombrar las dimensiones de tiempo, filas y columnas a t, y, x
    rename = {}
    for dim in dataset.dims:
        for axis, names in AXIS_NAMES.items():
            # cada eje se asigna una sola vez: si dos dimensiones lo parecen, gana la primera
            if str(dim).lower() in names and axis not in rename.values():
                rename[dim] = axis                   # p. ej. 'time' -> 't'
    # sin alguno de los tres ejes no se puede seguir
    for axis in ("t", "y", "x"):
        if axis not in rename.values():
            raise FormatError(f"{source}: no {axis!r} dimension among {list(dataset.dims)}")
    dataset = dataset.rename({dim: axis for dim, axis in rename.items() if dim != axis})  # solo si cambia
    # los tres ejes deben traer sus valores (fechas y centros de píxel)
    if not all(axis in dataset.coords for axis in ("t", "y", "x")):
        raise FormatError(f"{source}: the t, y and x dimensions need coordinate values")
    times = np.asarray(dataset["t"].values)                 # las fechas que decodificó xarray
    if not np.issubdtype(times.dtype, np.datetime64):
        raise FormatError(f"{source}: the time coordinate was not decoded to dates")
    times = times.astype("datetime64[ns]")                  # una sola precisión para comparar

    # 2. las bandas: una variable por banda, encontrada por su nombre
    wanted = {band_key(band): band for band in bands}        # nombre normalizado -> banda
    found, delivered = {}, {}
    for name in dataset.data_vars:
        dims = set(dataset[name].dims)
        # solo cuentan las variables con los tres ejes (no la variable crs, por ejemplo)
        if {"t", "y", "x"} <= dims and band_key(name) in wanted:
            band = wanted[band_key(name)]
            if band in found:                                # dos candidatas: no se adivina
                raise FormatError(f"{source}: several variables look like band {band}")
            found[band], delivered[band] = dataset[name], str(name)   # la variable y su nombre original
    missing = [band for band in bands if band not in found]  # bandas pedidas que no aparecieron
    if missing:
        raise FormatError(f"{source}: bands {missing} not found among {list(dataset.data_vars)}")

    # 3. la rejilla: ejes regulares de 10 m, y decreciente y x creciente, fechas ordenadas
    x_centres = np.asarray(dataset["x"].values, dtype="float64")
    y_centres = np.asarray(dataset["y"].values, dtype="float64")
    flips = {}                                               # eje -> slice que lo invierte
    if len(y_centres) > 1 and y_centres[1] > y_centres[0]:
        flips["y"] = slice(None, None, -1)                  # sur arriba: se da la vuelta a norte arriba
        y_centres = y_centres[::-1]
    if len(x_centres) > 1 and x_centres[1] < x_centres[0]:
        flips["x"] = slice(None, None, -1)                  # este primero: se da la vuelta a oeste primero
        x_centres = x_centres[::-1]
    # paso constante: +10 m en x y −10 m en y, con una tolerancia de 1e-5 m (redondeos de float)
    for name, centres, sign in (("x", x_centres, 1.0), ("y", y_centres, -1.0)):
        steps = np.diff(centres)                             # distancia entre centros vecinos (m)
        if len(centres) > 1 and not np.allclose(steps, sign * RESOLUTION_M, rtol=0,
                                                atol=1e-6 * RESOLUTION_M):
            # el mensaje enseña hasta 5 pasos distintos encontrados
            raise FormatError(f"{source}: {name} spacing {np.unique(np.round(steps, 6))[:5]} is "
                              f"not the {RESOLUTION_M} m grid")
    # una fecha repetida no tendría un sitio único en el almacén
    if len(times) != len(np.unique(times)):
        raise FormatError(f"{source}: some dates appear twice")
    order = np.argsort(times, kind="stable")                # fechas crecientes
    # cada banda en el orden (t, y, x), con los ejes invertidos y las fechas ordenadas si hace falta
    for band in found:
        array = found[band].transpose("t", "y", "x")         # el orden de ejes del almacén
        if flips:
            array = array.isel(flips)                        # la misma inversión que a los ejes
        if not np.all(order == np.arange(len(times))):      # solo si no venían ya ordenadas
            array = array.isel(t=order)
        found[band] = array.drop_vars(list(array.coords))   # solo posiciones; los ejes se guardan aparte
    times = times[order]

    # 4. el sistema de coordenadas: la variable grid_mapping de las bandas, una variable crs o los
    # atributos globales del fichero, por ese orden
    crs_wkt = None
    # primero, las variables que nombran las propias bandas en su atributo grid_mapping
    holders = [str(found[band].attrs.get("grid_mapping")) for band in found
               if found[band].attrs.get("grid_mapping")]
    holders += [name for name in dataset.variables if str(name).lower() in CRS_NAMES]   # luego, por nombre
    for name in holders:                                     # gana la primera con un WKT válido
        if name in dataset.variables and _wkt_from(dataset[name].attrs):
            crs_wkt = _wkt_from(dataset[name].attrs)
            break
    if crs_wkt is None:                                     # ninguna variable lo tenía
        crs_wkt = _wkt_from(dataset.attrs)                  # último recurso: los atributos globales
    if crs_wkt is None:
        raise FormatError(f"{source}: no coordinate system in the file")

    # 5. el valor de «sin dato» de cada banda: el declarado; si no hay, −32768 para los enteros
    # (y NaN para los reales)
    fills = {}
    for band, array in found.items():
        # el primero de FILL_ATTRS que la banda declare
        declared = next((_python_value(array.attrs[key]) for key in FILL_ATTRS
                         if array.attrs.get(key) is not None), None)
        # sin valor declarado: −32768 si la banda es entera (kind "i" o "u"), NaN si es real
        fill = declared if declared is not None else (
            zarr_cube.FILL if array.dtype.kind in "iu" else float("nan"))
        # una banda entera necesita un «sin dato» entero
        if array.dtype.kind in "iu" and not isinstance(fill, (int, np.integer)):
            if isinstance(fill, float) and float(fill).is_integer():
                fill = int(fill)                            # p. ej. -32768.0 en una banda int16
            else:
                raise FormatError(f"{source}: band {band} is integer with no-data {fill!r}")
        fills[band] = fill
    # todo lo que hace falta para escribir el almacén (los datos siguen sin leerse)
    return {"bands": found, "t": times, "y": y_centres, "x": x_centres, "crs_wkt": crs_wkt,
            "fills": fills, "delivered": delivered, "source": str(source)}


def combine_parts(parts):
    """Junta a lo largo del tiempo las interpretaciones de varias partes de un año.

    Las partes deben compartir la rejilla, el sistema de coordenadas, los tipos y los valores de
    «sin dato», y ninguna fecha puede estar en dos partes.

    Parámetros
    ----------
    parts : list de dict, cada uno de ``interpret_netcdf`` (una parte: el año entero, o un
        semestre, trimestre o mes).

    Devuelve
    --------
    Una interpretación como la de ``interpret_netcdf``, con las fechas de todas las partes
    ordenadas y ``source`` igual a las rutas unidas con « + ».
    """
    import xarray as xr                                     # para concatenar las bandas

    # un año sin partir: nada que juntar
    if len(parts) == 1:
        return parts[0]
    # todas las partes deben ser compatibles con la primera
    first = parts[0]
    for part in parts[1:]:
        # misma rejilla (x, y), mismo crs, mismos «sin dato» y mismos tipos en todas las bandas
        same = (np.array_equal(part["x"], first["x"]) and np.array_equal(part["y"], first["y"])
                and part["crs_wkt"] == first["crs_wkt"] and part["fills"] == first["fills"]
                and all(part["bands"][b].dtype == first["bands"][b].dtype for b in first["bands"]))
        if not same:                                        # p. ej. un semestre con otro marco
            raise FormatError(f"{part['source']} is not on the grid of {first['source']}")
    # las fechas de todas las partes, sin repeticiones
    times = np.concatenate([part["t"] for part in parts])
    if len(times) != len(np.unique(times)):
        raise FormatError("two parts of the year hold the same date")
    order = np.argsort(times, kind="stable")                # las partes pueden llegar desordenadas
    # cada banda: las partes una detrás de otra en el tiempo, y luego ordenadas por fecha
    joined = {band: xr.concat([part["bands"][band] for part in parts], dim="t").isel(t=order)
              for band in first["bands"]}
    # la rejilla, el crs y los rellenos son los de la primera parte (iguales en todas)
    return dict(first, bands=joined, t=times[order],
                source=" + ".join(part["source"] for part in parts))


# ---------------------------------------------------------------------------
#  El Dataset del almacén y sus atributos
# ---------------------------------------------------------------------------

def epsg_from_wkt(wkt):
    """El código EPSG de un texto WKT (un int), o None si no lo tiene.

    Primero con pyproj; si pyproj no puede leerlo, se toma el último ``AUTHORITY["EPSG", "..."]``
    del texto (en WKT1 el último es el del sistema entero, no el de sus piezas).
    """
    # pyproj entiende WKT1 y WKT2; to_epsg busca el código EPSG que corresponde al sistema
    try:
        from pyproj import CRS

        return CRS.from_user_input(wkt).to_epsg()          # None si no encuentra el código
    except Exception:                                       # pyproj no pudo leerlo
        codes = re.findall(r'AUTHORITY\["EPSG",\s*"(\d+)"\]', str(wkt))
        return int(codes[-1]) if codes else None            # el último: el del sistema entero


def canonical_dataset(found, bands):
    """El Dataset perezoso del almacén: una variable int16 por banda, coordenadas y ``crs``.

    Cada banda lleva atributos que dicen qué es y cómo llegó (nombre y tipo en la entrega,
    resolución nativa, remuestreo, atributos de escala que no se aplican). La variable ``crs``
    guarda el sistema de coordenadas en WKT, su código EPSG y la geotransformación de GDAL, para
    que GDAL, rasterio o QGIS sitúen la rejilla.

    Parámetros
    ----------
    found : dict de ``interpret_netcdf`` o ``combine_parts``.
    bands : secuencia de str, las bandas del almacén, en orden.

    Devuelve
    --------
    ``xarray.Dataset`` con las variables de ``bands`` (t, y, x), las coordenadas t, y, x y la
    variable escalar ``crs``. Los datos siguen sin leerse (dask).
    """
    import xarray as xr                                     # para construir el Dataset

    data_vars = {}                                          # banda -> (ejes, datos, atributos)
    for band in bands:
        array = found["bands"][band]
        # atributos de la variable (los textos van en inglés: son metadatos del almacén)
        attrs = {"long_name": band, "units": "", "grid_mapping": "crs",
                 # resolución nativa: 10 m para B03 y B08, 20 m para SCL
                 "native_resolution_m": zarr_cube.NATIVE_RES_M.get(band, RESOLUTION_M),
                 # cómo llegó a 10 m: sin remuestreo (B03, B08) o por vecino más próximo (SCL)
                 "resampling": ("none (native 10 m grid)" if zarr_cube.NATIVE_RES_M.get(band) == 10
                                else "nearest neighbour 20 m -> 10 m (resample_spatial method 'near')"),
                 "description": BAND_NOTES.get(band, SPECTRAL_NOTE),     # qué guarda la banda
                 "delivered_as": found["delivered"].get(band, ""),       # su nombre en el netCDF
                 "delivered_dtype": str(array.dtype)}                    # su tipo en el netCDF
        for key in SCALE_ATTRS:                             # nunca se aplican: solo se apuntan
            if key in array.attrs:
                attrs[f"delivered_{key}"] = _python_value(array.attrs[key])
        data = array.data                                   # el array de dask, sin leer
        # el netCDF puede venir en orden de bytes big-endian; se pasa al de la máquina, que es
        # lo que Zarr y numpy esperan (los valores no cambian)
        native = np.dtype(array.dtype).newbyteorder("=")    # el orden de bytes de la máquina
        if np.dtype(array.dtype) != native:
            data = data.astype(native)
        data_vars[band] = (("t", "y", "x"), data, attrs)
    # las coordenadas con tipos fijos: fechas en ns y centros de píxel en float64
    dataset = xr.Dataset(data_vars=data_vars,
                         coords={"t": ("t", np.asarray(found["t"], dtype="datetime64[ns]")),
                                 "y": ("y", np.asarray(found["y"], dtype="float64")),
                                 "x": ("x", np.asarray(found["x"], dtype="float64"))})   # m
    # atributos CF de los ejes, para que cualquier lector sepa qué son
    dataset["t"].attrs = {"standard_name": "time", "axis": "T",
                          "long_name": "acquisition date as labelled by openEO"}
    # y y x: coordenadas proyectadas (UTM) del centro de cada píxel, en metros
    dataset["y"].attrs = {"standard_name": "projection_y_coordinate", "units": "m", "axis": "Y",
                          "long_name": "y coordinate of projection (pixel centre)"}
    dataset["x"].attrs = {"standard_name": "projection_x_coordinate", "units": "m", "axis": "X",
                          "long_name": "x coordinate of projection (pixel centre)"}
    # el paso de la rejilla: +10 m en x y −10 m en y (con un solo píxel, el valor nominal)
    x_centres, y_centres = found["x"], found["y"]
    step_x = float(x_centres[1] - x_centres[0]) if len(x_centres) > 1 else float(RESOLUTION_M)
    step_y = float(y_centres[1] - y_centres[0]) if len(y_centres) > 1 else -float(RESOLUTION_M)
    # geotransformación de GDAL: x de la esquina del primer píxel, ancho del píxel, 0, y de la
    # esquina, 0, alto del píxel (negativo: norte arriba). La esquina está medio píxel más allá
    # del centro: x0 − 5 m (oeste) e y0 + 5 m (norte)
    geotransform = (f"{x_centres[0] - step_x / 2:.6f} {step_x:.6f} 0 "
                    f"{y_centres[0] - step_y / 2:.6f} 0 {step_y:.6f}")
    epsg = epsg_from_wkt(found["crs_wkt"])                  # p. ej. 32629 (UTM 29N)
    # la variable crs: un escalar sin datos útiles que solo lleva atributos (convención CF)
    dataset["crs"] = xr.DataArray(np.int32(0), attrs={
        "crs_wkt": found["crs_wkt"], "spatial_ref": found["crs_wkt"], "GeoTransform": geotransform,
        "epsg_code": f"EPSG:{epsg}" if epsg else "", "long_name": "coordinate reference system"})
    return dataset                                          # perezoso: listo para write_store


def encoding(dataset, bands, fills):
    """La codificación de ``to_zarr`` del almacén: trozos, compresor, «sin dato» y tipo por banda.

    Las fechas se guardan como días enteros desde 1990-01-01 cuando todas son a las 00:00 (como
    las etiqueta openEO), y si no como segundos enteros desde 1970-01-01.

    Parámetros
    ----------
    dataset : el Dataset de ``canonical_dataset`` (o la plantilla de ``write_store``).
    bands : las bandas; fills : {banda: valor de «sin dato»}.

    Devuelve
    --------
    dict {variable: opciones}, lo que espera el argumento ``encoding`` de ``to_zarr``.
    """
    # pandas para mirar las horas de las fechas; numcodecs da el compresor Blosc de Zarr
    import pandas as pd
    from numcodecs import Blosc

    # el compresor de zarr_cube.COMPRESSOR: Blosc con Zstd de nivel 5 y reordenación de bytes
    shuffle = {"shuffle": Blosc.SHUFFLE, "bitshuffle": Blosc.BITSHUFFLE,
               "noshuffle": Blosc.NOSHUFFLE}[zarr_cube.COMPRESSOR["shuffle"]]
    compressor = Blosc(cname=zarr_cube.COMPRESSOR["cname"], clevel=zarr_cube.COMPRESSOR["clevel"],
                       shuffle=shuffle)                     # sin pérdida: los valores no cambian
    result = {}                                             # variable -> opciones de codificación
    for band in bands:
        array = dataset[band]
        chunks = chunk_shape(array.shape)                   # (16, 256, 256) o menos
        # el tipo se fija al de la entrega (int16): Zarr no convierte nada
        entry = {"chunks": chunks, "compressor": compressor, "dtype": array.dtype}
        if fills.get(band) is not None:
            # el «sin dato» con el mismo tipo que la banda (p. ej. np.int16(-32768))
            entry["_FillValue"] = np.asarray(fills[band], dtype=array.dtype)[()]
        result[band] = entry
    # las fechas: días enteros si todas caen a medianoche (lo normal), si no segundos enteros
    times = pd.DatetimeIndex(dataset["t"].values)
    if len(times) and bool((times == times.normalize()).all()):
        result["t"] = {"units": "days since 1990-01-01", "calendar": "proleptic_gregorian",
                       "dtype": "int32"}                    # días enteros
    else:
        # alguna fecha con hora: segundos enteros, para no perder la hora
        result["t"] = {"units": "seconds since 1970-01-01", "calendar": "proleptic_gregorian",
                       "dtype": "int64"}
    return result                                           # {banda o "t": opciones}


def chunk_shape(shape):
    """Los trozos del almacén (16, 256, 256) recortados a un array ``shape`` (fechas, filas, columnas).

    Un trozo nunca es mayor que el array ni menor que 1 en ningún eje. Devuelve una tupla de 3 int.
    """
    # para cada eje: el trozo nominal (16, 256 o 256), sin pasar del tamaño del array ni bajar de 1
    return tuple(int(max(1, min(zarr_cube.CHUNKS[dim], size)))
                 for dim, size in zip(("t", "y", "x"), shape))


def radiometry_counts(block, fill, low=LOW_DN):
    """Por fecha de un bloque (fechas, filas, columnas): píxeles válidos, y válidos con 1 <= DN < low.

    El 0 se deja fuera porque es el «sin dato» propio de los productos L2A.

    Parámetros
    ----------
    block : ndarray int16 (fechas, filas, columnas), números digitales de una banda.
    fill : el «sin dato» de la banda (−32768); low : int, el umbral de DN bajo (500).

    Devuelve
    --------
    (valid, low_values) : dos ndarray (fechas,) con los recuentos por fecha.
    """
    valid = (block != 0) & (block != fill)                  # ni 0 ni «sin dato»
    low_values = valid & (block >= 1) & (block < low)       # válidos y con DN entre 1 y 499
    return valid.sum(axis=(1, 2)), low_values.sum(axis=(1, 2))


def radiometry_summary(per_date, pixels, band, low=LOW_DN):
    """Si el desplazamiento de +1000 de L2A está en los valores de un año, según los recuentos por fecha.

    Algunos productos L2A (los de la línea de procesado 04.00 en adelante) suman 1000 a los
    números digitales. Con el desplazamiento, un número digital por debajo de ``low`` sería una
    reflectancia por debajo de −0,05, que no ocurre; sin él, el agua da números así. Decide el
    percentil 90 de la fracción de píxeles bajos por fecha, sobre las fechas con datos (al menos
    el 1 % de la rejilla válido): por debajo de 0,2 % «+1000 in the values», por encima de 1 %
    «no offset», y entre los dos «unclear».

    El resultado solo se apunta en el atributo ``radiometry`` del almacén; ningún módulo del
    método lo lee: los valores se guardan tal cual llegaron en cualquier caso.

    Parámetros
    ----------
    per_date : {fecha 'AAAA-MM-DD': (válidos, bajos)}, de ``radiometry_counts``.
    pixels : int, píxeles de la rejilla (filas × columnas).
    band : str, la banda contada (B08); low : int, el umbral (500).

    Devuelve
    --------
    dict con ``band``, ``low_dn``, ``dates_used``, ``p90_share_below_low``, ``offset_state`` y
    ``per_date_valid_low`` (los recuentos de cada fecha).
    """
    # la fracción de píxeles bajos de cada fecha con suficientes píxeles válidos
    shares = [low_count / valid for valid, low_count in per_date.values()
              if valid >= max(1, 0.01 * pixels)]
    p90 = float(np.percentile(shares, 90)) if shares else None    # None: ninguna fecha con datos
    # el veredicto (el texto se queda en inglés: es un atributo del almacén)
    state = ("unknown (no date with data)" if p90 is None else "+1000 in the values" if p90 < 0.002
             else "no offset" if p90 > 0.01 else "unclear")
    # el resumen, con los recuentos de cada fecha para poder revisarlo después
    return {"band": band, "low_dn": low, "dates_used": len(shares),
            "p90_share_below_low": None if p90 is None else round(p90, 5),   # 5 decimales
            "offset_state": state,
            "per_date_valid_low": {day: [int(v), int(lo)] for day, (v, lo) in per_date.items()}}


# ---------------------------------------------------------------------------
#  Escribir, comprobar y terminar un almacén
# ---------------------------------------------------------------------------

def write_store(dataset, fills, out, attrs, log=print):
    """Escribe ``dataset`` en el almacén ``out`` bloque a bloque, releyendo cada bloque.

    El almacén se escribe primero como ``<out>.tmp``: una plantilla con los metadatos, y luego una
    escritura por banda y bloque de 16 fechas, cada una releída y comparada bit a bit con el
    bloque entregado. Después se añaden el atributo de radiometría y ``verification = PENDING``,
    se consolidan los metadatos y la carpeta se renombra a ``out``. Un almacén que ya estuviera en
    ``out`` se aparta como ``<out>.superseded-<UTC>``, nunca se borra.

    Parámetros
    ----------
    dataset : el Dataset de ``canonical_dataset``.
    fills : {banda: valor de «sin dato»}.
    out : str o Path, ``<stores_root>/<site>/<año>.zarr``.
    attrs : dict, los atributos globales de procedencia (estuario, año, caja, trabajos...).
    log : función que recibe cada línea de texto.

    Devuelve
    --------
    Path del almacén, con ``complete = 0`` (aún sin la comparación final).

    Lanza RuntimeError si un bloque releído difiere o si el almacén no se reabre como se escribió.
    """
    # dask para la plantilla vacía, xarray para escribir y zarr para releer los bloques
    import dask.array as da
    import xarray as xr
    import zarr

    out = Path(out)                                          # <stores_root>/<site>/<año>.zarr
    tmp = out.with_name(out.name + ".tmp")                  # <año>.zarr.tmp
    if tmp.exists():                                         # una escritura que se cortó antes
        shutil.rmtree(tmp)
    # las bandas del almacén, en el orden de zarr_cube.BANDS
    bands = [band for band in zarr_cube.BANDS if band in dataset.data_vars]
    n_dates, n_rows, n_cols = dataset.sizes["t"], dataset.sizes["y"], dataset.sizes["x"]  # forma del almacén
    chunks = chunk_shape((n_dates, n_rows, n_cols))          # (16, 256, 256), o menos en un array pequeño
    # 1. la plantilla: variables vacías (dask, sin datos) con su forma, tipo y atributos; con
    # compute=False to_zarr escribe solo los metadatos y las coordenadas, no los datos
    template = xr.Dataset(
        {band: (("t", "y", "x"), da.empty((n_dates, n_rows, n_cols), dtype=dataset[band].dtype,
                                          chunks=chunks), dataset[band].attrs) for band in bands},
        coords={axis: dataset[axis] for axis in ("t", "y", "x")})   # las coordenadas sí se escriben
    template["crs"] = dataset["crs"]                         # la variable crs, con sus atributos
    # complete = 0 desde el principio: un almacén a medias nunca parece terminado
    template.attrs = dict(attrs, complete=0, format=zarr_cube.FORMAT_ID)
    # Zarr versión 2 (el formato de todos los almacenes, véase zarr_cube); sin consolidar
    # todavía: los metadatos consolidados se escriben al final, con todos los atributos
    template.to_zarr(tmp, mode="w", compute=False, encoding=encoding(template, bands, fills),
                     zarr_format=2, consolidated=False)
    # 2. los datos, bloque a bloque: 16 fechas (un trozo de hondo) por toda la rejilla
    day_labels = zarr_cube.dates(dataset)                    # 'AAAA-MM-DD' de cada fecha
    per_date = {}                                            # recuentos radiométricos de RADIOMETRY_BAND
    block_size = chunks[0]                                   # 16 fechas: un trozo de hondo
    # los bloques empiezan en múltiplos de 16, así que cada escritura llena trozos enteros y dos
    # escrituras nunca tocan el mismo trozo
    for start in range(0, n_dates, block_size):
        stop = min(n_dates, start + block_size)              # el último bloque puede tener menos de 16
        for band in bands:
            # el bloque del netCDF, leído a memoria (16 fechas × toda la rejilla, int16)
            block = np.asarray(dataset[band].isel(t=slice(start, stop)).values)
            # el bloque como Dataset de una sola variable, cortado en los trozos del almacén
            part = xr.Dataset({band: (("t", "y", "x"), da.from_array(block, chunks=chunks))})
            # region: dónde va el bloque dentro del almacén; mode="r+" escribe sobre la plantilla
            part.to_zarr(tmp, region={"t": slice(start, stop), "y": slice(0, n_rows),
                                      "x": slice(0, n_cols)}, mode="r+", consolidated=False)
            # relectura directa con zarr (sin xarray ni máscaras): los int16 tal como quedaron
            back = zarr.open_array(store=str(tmp / band), mode="r")[start:stop]
            if not np.array_equal(back, block):              # bit a bit
                raise RuntimeError(f"{band}, dates {day_labels[start]}..{day_labels[stop - 1]}: "
                                   f"the block read back from {tmp} differs from the delivered one")
            # de paso, los recuentos de B08 para decidir si los valores llevan el +1000
            if band == RADIOMETRY_BAND:
                valid, low = radiometry_counts(block, fills.get(band))
                for offset in range(len(valid)):            # una entrada por fecha del bloque
                    per_date[day_labels[start + offset]] = (int(valid[offset]), int(low[offset]))
        # una línea por bloque de 16 fechas, con las tres bandas comprobadas (B03, B08 y SCL)
        log(f"dates {day_labels[start]}..{day_labels[stop - 1]} written and read back identical")
    # 3. los atributos finales del grupo: radiometría y verificación pendiente
    group = zarr.open_group(str(tmp), mode="r+")
    if RADIOMETRY_BAND in bands:
        # el resumen como texto JSON dentro de un atributo
        group.attrs["radiometry"] = json.dumps(
            radiometry_summary(per_date, n_rows * n_cols, RADIOMETRY_BAND))
    group.attrs["verification"] = PENDING                    # escrito entero, aún sin comparar
    # metadatos consolidados: todos en un único fichero .zmetadata, que es lo que leen los lectores
    zarr.consolidate_metadata(str(tmp))
    # 4. ¿se reabre como se escribió? (mismo número de fechas y mismas fechas)
    check = zarr_cube.open_store(tmp, bands=bands, masked=False)   # ¿se reabre como se escribió?
    if check.sizes["t"] != n_dates or zarr_cube.dates(check) != day_labels:
        raise RuntimeError(f"{tmp}: the written store does not reopen as written")
    check.close()
    # 5. un almacén anterior en el mismo sitio se aparta con la fecha y hora UTC; nunca se borra
    if out.exists():
        stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%S")   # p. ej. 20261209T160000
        aside = out.with_name(f"{out.name}.superseded-{stamp}")
        os.replace(out, aside)
        log(f"a store was already at {out}: moved aside to {aside.name} (kept)")
    # 6. el renombrado: desde aquí el almacén está en su sitio, aún con complete = 0
    os.replace(tmp, out)
    return out


def compare_with_netcdf(store, found, bands=zarr_cube.BANDS, block_size=16):
    """Compara un almacén escrito con las partes netCDF interpretadas de las que salió.

    Comprueba las fechas, los centros de píxel, el sistema de coordenadas, los valores de «sin
    dato» y todos los valores de todas las bandas, bloque a bloque. Es la segunda comparación:
    ``write_store`` ya comparó cada bloque al escribirlo; esta relee el almacén ya renombrado y
    vuelve a leer el netCDF.

    Parámetros
    ----------
    store : str o Path del almacén.
    found : dict de ``interpret_netcdf`` o ``combine_parts`` (las mismas partes que se escribieron).
    bands : las bandas que se comparan; block_size : int, fechas por bloque (16).

    Devuelve
    --------
    dict con ``verdict`` (``"identical"`` o ``"differs"``), ``problems`` (lista de lo que difiere),
    ``differing_pixel_dates`` ({banda: número de parejas píxel-fecha distintas}), ``store``,
    ``netcdf``, ``bands``, ``dates``, ``shape`` y ``checked_utc``. Es lo que se guarda en
    ``<año>.verify.json``.
    """
    # el almacén sin máscara: los int16 tal como están guardados
    stored = zarr_cube.open_store(store, bands=bands, masked=False)
    problems = []                                            # lo que difiere, en texto
    # los ejes y el sistema de coordenadas
    if not np.array_equal(stored["t"].values.astype("datetime64[ns]"), found["t"]):
        problems.append("dates")
    # los centros de píxel, valor a valor
    if not (np.array_equal(stored["x"].values, found["x"])
            and np.array_equal(stored["y"].values, found["y"])):
        problems.append("pixel centres")
    # el sistema de coordenadas, como texto WKT
    if stored["crs"].attrs.get("crs_wkt") != found["crs_wkt"]:
        problems.append("coordinate system")
    differing = {}                                           # banda -> parejas píxel-fecha distintas
    for band in bands:
        # el «sin dato» guardado (en encoding o en attrs, según cómo lo abra xarray)
        stored_fill = stored[band].encoding.get("_FillValue", stored[band].attrs.get("_FillValue"))
        if _python_value(stored_fill) != found["fills"][band]:
            problems.append(f"{band} no-data value")
        # con otras fechas u otra rejilla no tiene sentido comparar píxel a píxel
        if "dates" in problems or "pixel centres" in problems:
            continue                                         # los valores no se pueden emparejar
        # los valores, 16 fechas cada vez para no cargar el año entero en memoria
        count = 0
        for start in range(0, len(found["t"]), block_size):
            window = slice(start, start + block_size)
            mine = np.asarray(stored[band].isel(t=window).values)              # del almacén
            theirs = np.asarray(found["bands"][band].isel(t=window).values)    # del netCDF
            count += int(np.count_nonzero(mine != theirs))
        if count:                                            # cualquier diferencia, por pequeña que sea
            differing[band] = count
            problems.append(f"{band} values")
    stored.close()                                           # suelta los ficheros del almacén
    return {"verdict": "differs" if problems else "identical", "problems": problems,
            "differing_pixel_dates": differing, "store": str(store), "netcdf": found["source"],
            "bands": list(bands), "dates": len(found["t"]),
            "shape": [len(found["y"]), len(found["x"])], "checked_utc": utc_now()}   # -> verify.json


def mark_complete(store):
    """Marca un almacén verificado como terminado (``complete = 1``) y reconsolida sus metadatos.

    Es el último paso: desde aquí ``zarr_cube.is_complete`` lo da por bueno y el cubo lo lee.

    Parámetros: ``store``, str o Path del almacén. Devuelve su Path.
    """
    import zarr

    # se abre el grupo raíz para escribir solo los atributos (los datos no se tocan)
    group = zarr.open_group(str(store), mode="r+")
    group.attrs["verification"] = VERIFIED
    group.attrs["complete"] = 1                 # la marca que buscan zarr_cube.is_complete y list_years
    # sin volver a consolidar, .zmetadata seguiría diciendo complete = 0
    zarr.consolidate_metadata(str(store))
    return Path(store)


def convert_year(netcdf_paths, store, about, verify_path, log=print):
    """Convierte las partes netCDF de un año en el almacén terminado ``store``.

    Parámetros
    ----------
    netcdf_paths : list de str, las partes entregadas del año (una, o varias ventanas menores
        que un año).
    store : str o Path, ``<stores_root>/<site>/<año>.zarr``.
    about : dict, atributos de procedencia del almacén (estuario, año, caja, identificadores de
        los trabajos...); los arma la función ``year_to_zarr`` del cuaderno 01.
    verify_path : str o Path, dónde se escribe el informe de la comparación (JSON),
        ``<año>.verify.json``.
    log : función que recibe cada línea de texto.

    Devuelve
    --------
    str, el veredicto (``"identical"`` o ``"differs"``); el almacén se marca como terminado solo
    cuando es ``"identical"``. El cuaderno 01 borra el netCDF solo en ese caso.
    """
    # pasos 1 y 2: leer e interpretar cada parte, y juntarlas
    parts = [interpret_netcdf(read_netcdf(path), zarr_cube.BANDS, source=path)
             for path in netcdf_paths]
    found = combine_parts(parts)                            # un año entero pasa tal cual
    dataset = canonical_dataset(found, zarr_cube.BANDS)     # aún sin leer los datos
    # paso 3: escribir con relectura de cada bloque (lanza RuntimeError si algo no cuadra)
    write_store(dataset, found["fills"], store, about, log=log)
    # paso 4: la comparación completa, que queda en disco junto al almacén
    report = compare_with_netcdf(store, found)
    with open(verify_path, "w", encoding="utf-8") as handle:    # se escribe sea cual sea el veredicto
        json.dump(report, handle, indent=1)
    # solo un almacén idéntico se marca como terminado
    if report["verdict"] == "identical":
        mark_complete(store)
        log(f"{Path(store).name}: identical to {len(netcdf_paths)} netCDF part(s); complete")
    else:
        # se queda con complete = 0: list_years lo salta y el cuaderno para el estuario
        log(f"{Path(store).name}: DIFFERS from its netCDF ({report['problems']}); not complete")
    return report["verdict"]
