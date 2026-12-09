"""The Zarr stores and ZarrCube: format, inventory, and blocks equal to the netCDF cube's."""
import json

import numpy as np
import pytest
import xarray as xr

from pyintertidal import stability, water, zarr_cube


class NetcdfCube:
    """The netCDF reading of pyintertidal.cube.SentinelCube.stream, over several yearly files:
    xarray's default decoding (float32 with NaN for no data) and the same block size."""

    bands = ("B03", "B08", "SCL")
    water = "ndwi"

    def __init__(self, paths):
        self.dataset = xr.concat([xr.open_dataset(path) for path in paths], dim="t")
        self.dates = [str(day)[:10] for day in self.dataset["t"].values]
        self.shape = (self.dataset.sizes["y"], self.dataset.sizes["x"])

    def stream(self, chunk=None):
        step = zarr_cube.time_block(self.shape[0] * self.shape[1], chunk)
        for start in range(0, len(self.dates), step):
            block = slice(start, min(start + step, len(self.dates)))
            yield block, {band: np.asarray(self.dataset[band].isel(t=block).values)
                          for band in self.bands}


def test_store_format(stores):
    """A finished store has the format id, complete = 1, the chunks and the compressor."""
    path = zarr_cube.store_path("demo", 2023, stores)
    attrs = zarr_cube.store_attrs(path)
    assert attrs["format"] == zarr_cube.FORMAT_ID and attrs["complete"] == 1
    metadata = json.loads((path / ".zmetadata").read_text())["metadata"]
    band = metadata["B03/.zarray"]
    assert band["chunks"] == [16, 40, 30] and band["dtype"] == "<i2" and band["fill_value"] == -32768
    assert band["compressor"]["cname"] == "zstd" and band["compressor"]["clevel"] == 5
    assert metadata[".zgroup"]["zarr_format"] == 2


def test_inventory(stores):
    """list_years sees only finished stores; an unfinished one is skipped."""
    assert zarr_cube.list_years("demo", stores) == [2023, 2024]
    unfinished = zarr_cube.store_path("demo", 2022, stores)
    unfinished.mkdir()
    (unfinished / ".zmetadata").write_text(json.dumps(
        {"metadata": {".zattrs": {"format": zarr_cube.FORMAT_ID, "complete": 0}}}))
    assert not zarr_cube.is_complete(unfinished)
    assert zarr_cube.list_years("demo", stores) == [2023, 2024]
    with pytest.raises(FileNotFoundError):
        zarr_cube.open_cube("demo", stores, years=[2022])


def test_cube_attributes(stores):
    """dates, shape, grid, crs_wkt and store_paths of a ZarrCube."""
    cube = zarr_cube.ZarrCube("demo", stores)
    assert len(cube.dates) == 38 and cube.dates[0] == "2023-01-03" and cube.shape == (40, 30)
    transform, crs = cube.grid
    assert (transform.c, transform.f, transform.a, transform.e) == (500000.0, 4740010.0, 10.0, -10.0)
    assert crs.to_epsg() == 32629 and "UTM" in cube.crs_wkt
    assert [path.name for path in cube.store_paths] == ["2023.zarr", "2024.zarr"]


@pytest.mark.parametrize("chunk", [None, 7, 16])
def test_blocks_equal_netcdf(stores, two_years, chunk):
    """Every block of ZarrCube.stream equals the netCDF cube's block (values, NaN and dtype)."""
    zarr_blocks = list(zarr_cube.ZarrCube("demo", stores).stream(chunk))
    netcdf_blocks = list(NetcdfCube([two_years[2023], two_years[2024]]).stream(chunk))
    assert len(zarr_blocks) == len(netcdf_blocks)
    for (zarr_slice, zarr_arrays), (netcdf_slice, netcdf_arrays) in zip(zarr_blocks, netcdf_blocks):
        assert zarr_slice == netcdf_slice
        for band in ("B03", "B08", "SCL"):
            assert zarr_arrays[band].dtype == netcdf_arrays[band].dtype == np.float32
            np.testing.assert_array_equal(zarr_arrays[band], netcdf_arrays[band])
        assert np.isnan(zarr_arrays["B03"]).any() or zarr_slice.start > 0


def test_usable_count_equals_netcdf(stores, two_years):
    """The production's usable-scene rule gives the same scenes from the stores and the netCDF."""
    def usable(cube):
        _, cloud_pct = stability.reference_and_clouds(
            cube, threshold=0.0, bad_classes=water.BAD_CLASSES, clean_scene_max_bad=0.05,
            stable_threshold=0.95, transition_buffer_px=10)
        return stability.filter_dates(cloud_pct, cloud_threshold=0.10), cloud_pct

    from_zarr = usable(zarr_cube.ZarrCube("demo", stores))
    from_netcdf = usable(NetcdfCube([two_years[2023], two_years[2024]]))
    assert from_zarr == from_netcdf
