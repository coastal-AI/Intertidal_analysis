"""provenance.py: las huellas de los datos de entrada, del código y de las salidas de un mapa MAREA.

Qué hace
    Deja escrito de qué se hizo un mapa, para poder comprobar más tarde que otro mapa se hizo con lo mismo.
    ``cube_fingerprint`` identifica los datos que leyó un ZarrCube sin calcular el hash de gigas de datos: para cada
    almacén Zarr, el sha256 de su fichero de metadatos consolidados y la lista ordenada de todos sus ficheros
    (trozos y metadatos) con sus tamaños, todo resumido en un sha256. Las rutas se escriben relativas a la
    carpeta de los almacenes, así que la huella no depende de dónde estén los datos. Además: el sha256 de cada módulo y de cada fichero de
    configs/ (``code_fingerprint``), las versiones de las bibliotecas (``library_versions``) y el sha256 de
    ficheros sueltos (``file_sha256``).

Dónde encaja
    Sección 20 «Procedencia» del cuaderno 02: escribe ``provenance.json`` junto a los productos, con la huella del
    cubo, la del fichero de horas de paso, las de los trozos del mareógrafo, la del código, las versiones, la
    duración, la memoria y el sha256 de cada salida. ``marea.reconstruct`` también calcula ``cube_fingerprint`` y
    lo devuelve en su resultado, pero no lo guarda en disco.

Contenido
    LIBRARIES          las bibliotecas cuyas versiones se apuntan
    file_sha256        sha256 de un fichero
    store_fingerprint  huella de un almacén Zarr
    cube_fingerprint   huella de los almacenes de un cubo
    code_fingerprint   sha256 de cada módulo del paquete y de cada fichero de configs/
    library_versions   versión de Python, sistema y versiones de las bibliotecas
    relative_path      una ruta relativa a otra, con barras normales

Comportamientos que conviene conocer
    - La huella del cubo no lee el contenido de los trozos: dos almacenes con los mismos ficheros y los mismos
      tamaños pero bytes distintos dentro de un trozo darían la misma ``listing_sha256``. Para eso está la
      comparación con el netCDF que hace la descarga al escribir el almacén.
    - ``code_fingerprint`` hace el hash del texto de los ficheros: cambiar solo un comentario o una docstring cambia
      la huella del código, aunque la lógica sea la misma.

Más detalle: docs/METODO.md, sección 11 (fila «Huellas de los almacenes Zarr, del código y de las salidas»).
"""

from __future__ import annotations   # anotaciones de tipo como texto (compatibilidad entre versiones de Python)

import hashlib                       # sha256
import json                          # para resumir un diccionario en un solo hash
import os                            # recorrer carpetas y rutas
import platform                      # el sistema operativo
import sys                           # la versión de Python

#: Las bibliotecas de terceros cuyas versiones se apuntan (nombres de distribución, como en pip).
LIBRARIES = ("numpy", "scipy", "pandas", "xarray", "zarr", "scikit-image", "pyproj", "rasterio",
             "matplotlib", "pyTMD", "eo-tides", "joblib", "PyYAML")   # las que cambian números o ficheros


def file_sha256(path):
    """El sha256 (hexadecimal) de un fichero, leído en bloques de 1 MiB.

    Parámetros
    ----------
    path : ruta del fichero.

    Devuelve
    --------
    str de 64 caracteres hexadecimales.

    Quién la llama: ``store_fingerprint``, ``code_fingerprint`` y la sección 20 del cuaderno 02 (horas de paso,
    trozos del mareógrafo y salidas).
    """
    digest = hashlib.sha256()                                # el hash, que se va alimentando
    with open(path, "rb") as handle:                         # lectura binaria
        # bloques de 1 MiB (1 << 20 bytes) hasta que read devuelve b"" (fin del fichero): memoria constante
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()                                # 64 caracteres hexadecimales


def store_fingerprint(store_path):
    """La huella de un almacén Zarr (una carpeta).

    Parámetros
    ----------
    store_path : ruta de la carpeta ``<año>.zarr``.

    Devuelve
    --------
    Un diccionario con ``metadata_sha256`` (el sha256 del ``.zmetadata`` consolidado, o None si no existe),
    ``n_files`` (número de ficheros), ``bytes`` (tamaño total) y ``listing_sha256``, el sha256 de las líneas
    ordenadas «ruta/relativa tamaño» de todos los ficheros del almacén.

    Quién la llama: ``cube_fingerprint``.
    """
    lines, total = [], 0                                     # líneas «ruta tamaño» y bytes totales
    # todos los ficheros de la carpeta, a cualquier profundidad
    for folder, _, files in os.walk(store_path):
        for name in files:                                   # cada fichero de esa carpeta
            full = os.path.join(folder, name)                # ruta completa
            size = os.path.getsize(full)                     # bytes
            # ruta relativa al almacén con barras normales: la misma huella en cualquier sistema y carpeta
            relative = os.path.relpath(full, store_path).replace(os.sep, "/")
            lines.append(f"{relative} {size}")               # «ruta/relativa tamaño»
            total += size                                    # bytes acumulados
    # orden fijo, porque os.walk no garantiza ninguno
    lines.sort()
    metadata = os.path.join(store_path, ".zmetadata")       # metadatos consolidados de Zarr v2
    return {"metadata_sha256": file_sha256(metadata) if os.path.exists(metadata) else None,
            "n_files": len(lines), "bytes": total,             # número de ficheros y bytes totales
            "listing_sha256": hashlib.sha256("\n".join(lines).encode("utf-8")).hexdigest()}   # hash de la lista


def cube_fingerprint(cube):
    """La huella de los almacenes que abrió un ZarrCube.

    Parámetros
    ----------
    cube : un ``zarr_cube.ZarrCube`` (se usan ``store_paths`` y, si existe, ``stores_root``).

    Devuelve
    --------
    Un diccionario con ``stores`` ({ruta relativa a stores_root: store_fingerprint}) y ``sha256``, un solo hash
    sobre las entradas de todos los almacenes, ordenadas.

    Quién la llama: la sección 20 «Procedencia» del cuaderno 02 y ``marea.reconstruct``.
    """
    root = getattr(cube, "stores_root", None)                # carpeta de los almacenes, si el cubo la tiene
    stores = {}
    for path in cube.store_paths:                            # un almacén por año, del más antiguo al más nuevo
        # nombre relativo a la carpeta de los almacenes (<site>/<año>.zarr), o solo el nombre de la carpeta
        name = os.path.relpath(str(path), root).replace(os.sep, "/") if root else os.path.basename(str(path))
        stores[name] = store_fingerprint(str(path))          # la huella de ese almacén
    # el diccionario como JSON con las claves ordenadas, para que el hash no dependa del orden
    combined = json.dumps(stores, sort_keys=True).encode("utf-8")
    return {"stores": stores, "sha256": hashlib.sha256(combined).hexdigest()}   # detalle por almacén y hash global


def code_fingerprint():
    """El sha256 de cada módulo del paquete y de cada fichero de la carpeta configs, por ruta relativa.

    Entran los ficheros .py, .yaml y .json de ``pyintertidal/`` (con sus subcarpetas, como ``download/``) y de
    ``configs/``. Las rutas son relativas a la carpeta del código (``1_codigo``), por ejemplo
    ``pyintertidal/masks.py`` o ``configs/m2.yaml``.

    Devuelve
    --------
    {ruta relativa: sha256}, ordenado por ruta.

    Quién la llama: la sección 20 «Procedencia» del cuaderno 02.
    """
    package = os.path.dirname(os.path.abspath(__file__))     # la carpeta pyintertidal/
    code_root = os.path.dirname(package)                     # la carpeta 1_codigo/
    hashes = {}
    for folder in (package, os.path.join(code_root, "configs")):   # el paquete y la configuración
        for current, _, files in os.walk(folder):            # con todas sus subcarpetas
            for name in sorted(files):                       # en orden de nombre
                # solo código y configuración; los .pyc de __pycache__ no terminan en .py y no entran
                if name.endswith((".py", ".yaml", ".json")):
                    full = os.path.join(current, name)       # ruta completa
                    hashes[os.path.relpath(full, code_root).replace(os.sep, "/")] = file_sha256(full)   # clave relativa
    return dict(sorted(hashes.items()))                      # orden fijo por ruta


def library_versions():
    """Python y las versiones de las bibliotecas de ``LIBRARIES`` (None cuando no está instalada).

    Devuelve
    --------
    {"python": "3.x.y", "platform": "Linux" / "Windows" / "Darwin", <biblioteca>: versión o None}.

    Quién la llama: la sección 20 «Procedencia» del cuaderno 02.
    """
    from importlib import metadata                           # versiones de los paquetes instalados

    # la versión de Python (sin el resto de la cadena) y el nombre del sistema operativo
    versions = {"python": sys.version.split()[0], "platform": platform.system()}
    for name in LIBRARIES:                                   # cada biblioteca de la lista
        try:
            versions[name] = metadata.version(name)          # la versión instalada, como texto
        except metadata.PackageNotFoundError:               # no instalada
            versions[name] = None
    return versions                                          # {nombre: versión o None}


def relative_path(path, root):
    """``path`` relativa a ``root``, con barras normales (en los registros no se escriben rutas absolutas).

    Parámetros
    ----------
    path, root : rutas (str o Path).

    Devuelve
    --------
    str, la ruta relativa con «/».

    Quién la llama: la sección 20 «Procedencia» del cuaderno 02 (la ruta del fichero de horas de paso).
    """
    # relativa y con barras normales, para que el registro sea el mismo en cualquier sistema
    return os.path.relpath(str(path), str(root)).replace(os.sep, "/")
