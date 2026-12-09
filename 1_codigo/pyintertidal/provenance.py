"""provenance.py: fingerprints of the inputs and the code of a MAREA map.

``cube_fingerprint`` identifies the data a ZarrCube read without hashing gigabytes: for
each store, the sha256 of its consolidated metadata file and the sorted list of its
chunk files with their sizes, combined into one sha256. Paths are written relative to
the stores folder, so a fingerprint does not depend on where the data live.
"""

from __future__ import annotations

import hashlib
import json
import os
import platform
import sys

#: The third-party libraries whose versions are recorded.
LIBRARIES = ("numpy", "scipy", "pandas", "xarray", "zarr", "scikit-image", "pyproj", "rasterio",
             "matplotlib", "pyTMD", "eo-tides", "joblib", "PyYAML")


def file_sha256(path):
    """The sha256 (hex) of a file, read in 1 MiB blocks."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def store_fingerprint(store_path):
    """The fingerprint of one Zarr store (a folder).

    Returns a dict: metadata_sha256 (of the consolidated ``.zmetadata``), n_files, bytes,
    and listing_sha256, the sha256 of the sorted lines "relative/path size" of every file
    in the store.
    """
    lines, total = [], 0
    for folder, _, files in os.walk(store_path):
        for name in files:
            full = os.path.join(folder, name)
            size = os.path.getsize(full)
            relative = os.path.relpath(full, store_path).replace(os.sep, "/")
            lines.append(f"{relative} {size}")
            total += size
    lines.sort()
    metadata = os.path.join(store_path, ".zmetadata")
    return {"metadata_sha256": file_sha256(metadata) if os.path.exists(metadata) else None,
            "n_files": len(lines), "bytes": total,
            "listing_sha256": hashlib.sha256("\n".join(lines).encode("utf-8")).hexdigest()}


def cube_fingerprint(cube):
    """The fingerprint of the stores a ZarrCube opened.

    Returns a dict: stores ({path relative to stores_root: store_fingerprint}) and sha256,
    one hash over the sorted per-store entries.
    """
    root = getattr(cube, "stores_root", None)
    stores = {}
    for path in cube.store_paths:
        name = os.path.relpath(str(path), root).replace(os.sep, "/") if root else os.path.basename(str(path))
        stores[name] = store_fingerprint(str(path))
    combined = json.dumps(stores, sort_keys=True).encode("utf-8")
    return {"stores": stores, "sha256": hashlib.sha256(combined).hexdigest()}


def code_fingerprint():
    """The sha256 of every module of the package and of the configs folder, by relative path."""
    package = os.path.dirname(os.path.abspath(__file__))
    code_root = os.path.dirname(package)
    hashes = {}
    for folder in (package, os.path.join(code_root, "configs")):
        for current, _, files in os.walk(folder):
            for name in sorted(files):
                if name.endswith((".py", ".yaml", ".json")):
                    full = os.path.join(current, name)
                    hashes[os.path.relpath(full, code_root).replace(os.sep, "/")] = file_sha256(full)
    return dict(sorted(hashes.items()))


def library_versions():
    """Python and the versions of the libraries in ``LIBRARIES`` (None when not installed)."""
    from importlib import metadata

    versions = {"python": sys.version.split()[0], "platform": platform.system()}
    for name in LIBRARIES:
        try:
            versions[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            versions[name] = None
    return versions


def relative_path(path, root):
    """``path`` relative to ``root``, with forward slashes (no absolute paths in records)."""
    return os.path.relpath(str(path), str(root)).replace(os.sep, "/")
