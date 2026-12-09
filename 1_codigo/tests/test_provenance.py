"""Fingerprints of pyintertidal.provenance: no absolute paths, sensitive to the chunk files."""
import json

from pyintertidal import provenance


class FakeCube:
    def __init__(self, root, paths):
        self.stores_root = str(root)
        self.store_paths = paths


def test_cube_fingerprint_is_relative_and_changes_with_the_chunks(tmp_path):
    store = tmp_path / "site" / "2024.zarr"
    (store / "B03").mkdir(parents=True)
    (store / ".zmetadata").write_text("{}")
    (store / "B03" / "0.0.0").write_bytes(b"abc")
    first = provenance.cube_fingerprint(FakeCube(tmp_path, [store]))
    assert list(first["stores"]) == ["site/2024.zarr"]
    assert str(tmp_path) not in json.dumps(first)
    (store / "B03" / "0.0.0").write_bytes(b"abcd")
    assert provenance.cube_fingerprint(FakeCube(tmp_path, [store]))["sha256"] != first["sha256"]


def test_code_fingerprint_lists_the_package():
    code = provenance.code_fingerprint()
    assert "pyintertidal/marea.py" in code and "configs/m2.yaml" in code
    assert all(not name.startswith("/") and ":" not in name for name in code)
