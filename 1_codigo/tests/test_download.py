"""Download pieces, offline: process graph, plan arithmetic, account digest, ledger, netCDF -> Zarr."""
import json
import multiprocessing

import numpy as np
import pytest
import xarray as xr

from pyintertidal import zarr_cube
from pyintertidal.download import credits, jobs, plan, to_zarr
from conftest import write_part, year_dates

NOIA = {"west": -8.990, "south": 42.735, "east": -8.850, "north": 42.850}


# --- the process graph --------------------------------------------------------------------

def test_process_graph():
    """load_collection B03 B08 SCL, every scene, resample to 10 m near, save as netCDF."""
    pytest.importorskip("openeo")
    graph = jobs.process_graph(NOIA, ["2024-01-01", "2025-01-01"])
    nodes = {node["process_id"]: node["arguments"] for node in graph.values()}
    assert set(nodes) == {"load_collection", "resample_spatial", "save_result"}
    load = nodes["load_collection"]
    assert load["id"] == "SENTINEL2_L2A" and load["bands"] == ["B03", "B08", "SCL"]
    assert load["temporal_extent"] == ["2024-01-01", "2025-01-01"]
    assert load["spatial_extent"] == NOIA
    cloud_filter = load["properties"]["eo:cloud_cover"]["process_graph"]
    assert list(cloud_filter.values())[0]["arguments"]["y"] == 100
    assert nodes["resample_spatial"]["resolution"] == 10 and nodes["resample_spatial"]["method"] == "near"
    assert nodes["save_result"]["format"] == "netCDF"


def test_job_title_follows_the_request():
    """The title holds the site and part, and changes when the box or window changes."""
    pytest.importorskip("openeo")
    window = ["2024-01-01", "2025-01-01"]
    title = jobs.job_title("noia", "2024", NOIA, window)
    assert title.startswith("marea_noia_2024_") and title == jobs.job_title("noia", "2024", NOIA, window)
    assert title != jobs.job_title("noia", "2024", dict(NOIA, west=-8.99001), window)


# --- the plan -------------------------------------------------------------------------------

def test_cost_model():
    """3.3 + 9.2 x Mpx x images / 100."""
    assert plan.estimate_credits(1.0, 100) == pytest.approx(12.5)
    assert plan.estimate_credits(0.0, 0) == pytest.approx(3.3)


def test_predict_grid_noia():
    """The frame is in UTM 29N, on the 10 m lattice, about 1.2 x 1.3 km per 0.01 degree."""
    frame = plan.predict_grid(NOIA)
    assert frame["epsg"] == 32629
    assert all(edge % 10 == 0 for edge in frame["x_edges"] + frame["y_edges"])
    rows, cols = frame["shape"]
    assert 1250 < rows < 1320 and 1120 < cols < 1200
    assert plan.megapixels(NOIA) == pytest.approx(rows * cols / 1e6)


def test_split_year():
    """A small frame makes one yearly job; a big one halves, quarters or months, end-exclusive."""
    dates = year_dates(2024, 73)                                 # every 5 days
    one = plan.split_year(2024, dates, frame_mpx=1.0)
    assert [job["part"] for job in one] == ["2024"] and one[0]["window"] == ["2024-01-01", "2025-01-01"]
    halves = plan.split_year(2024, dates, frame_mpx=600 / 50)    # 12 Mpx: 73 dates too many, 37 fine
    assert [job["part"] for job in halves] == ["2024_H1", "2024_H2"]
    assert halves[0]["window"] == ["2024-01-01", "2024-07-01"]
    assert sum(job["images"] for job in halves) == 73
    quarters = plan.split_year(2024, dates, frame_mpx=600 / 20)
    assert [job["part"] for job in quarters] == ["2024_Q1", "2024_Q2", "2024_Q3", "2024_Q4"]
    months = plan.split_year(2024, dates, frame_mpx=600 / 7)
    assert len(months) == 12 and months[-1]["window"] == ["2024-12-01", "2025-01-01"]


# --- the account ----------------------------------------------------------------------------

class FakeConnection:
    """Answers describe_account like openEO's /me."""

    def describe_account(self):
        return {"info": {"oidc_userinfo": {"email": "Someone@Example.org"}}, "user_id": "abc"}


def test_account_digest_and_check():
    """Only a 12-digit hash of the account is returned and printed, never the address."""
    printed = []
    digest = jobs.check_account(FakeConnection(), "someone@example.org", printed.append)
    assert digest == jobs.account_digest("someone@example.org") and len(digest) == 12
    assert not any("@" in line for line in printed)
    with pytest.raises(jobs.AccountMismatch):
        jobs.check_account(FakeConnection(), "other@example.org", printed.append)


# --- the ledger -----------------------------------------------------------------------------

def test_reserve_settle_and_cap(tmp_path):
    """Reserve, refuse over the cap, settle with the sum of every job of the part, then the factor."""
    ledger = str(tmp_path / "credits.tsv")
    ok, projected, _ = credits.reserve(ledger, "noia", "2024", 40.0, cap=100)
    assert ok and projected == pytest.approx(50.0)               # 40 x 1.25
    ok, _, message = credits.reserve(ledger, "ferrol", "2024", 50.0, cap=100)
    assert not ok and "OVER THE CAP" in message                  # 50 + 62.5 > 100
    ok, again, _ = credits.reserve(ledger, "noia", "2024", 40.0, cap=100)
    assert ok and again == pytest.approx(50.0)                   # the open reservation is reused
    two_jobs = [{"job_id": "j-1", "costs": 30.0}, {"job_id": "j-2", "costs": 25.0},
                {"job_id": "j-2", "costs": 25.0}]                # j-2 reattached: counted once
    assert credits.settle(ledger, "noia", "2024", "done", two_jobs) == pytest.approx(55.0)
    spent, reserved, factor = credits.state(ledger)
    assert (spent, reserved) == (pytest.approx(55.0), 0.0)
    assert factor == pytest.approx(1.1 * 55.0 / 40.0)           # dearer than the formula
    row = credits.read(ledger)[0]
    assert row["jobs"] == ["j-1", "j-2"] and row["measured"] == 1


def test_settle_without_cost_keeps_projection(tmp_path):
    """A failed part with no reported cost keeps its projection as spent."""
    ledger = str(tmp_path / "credits.tsv")
    credits.reserve(ledger, "noia", "2023", 10.0, cap=100)
    assert credits.settle(ledger, "noia", "2023", "failed", [{"job_id": "j", "costs": None}]) == 12.5
    assert credits.state(ledger)[0] == pytest.approx(12.5)


def test_a_job_is_counted_once_across_runs(tmp_path):
    """A failed job seen again by a second run is not charged a second time."""
    ledger = str(tmp_path / "credits.tsv")
    failed_job = [{"job_id": "j-1", "costs": 20.0}]
    credits.reserve(ledger, "noia", "2024", 10.0, cap=100)
    credits.settle(ledger, "noia", "2024", "failed", failed_job)
    credits.reserve(ledger, "noia", "2024", 10.0, cap=100)
    assert credits.settle(ledger, "noia", "2024", "failed", failed_job) == 0.0
    credits.reserve(ledger, "noia", "2024", 10.0, cap=100)
    retried = failed_job + [{"job_id": "j-2", "costs": 15.0}]
    assert credits.settle(ledger, "noia", "2024", "done", retried) == pytest.approx(15.0)
    assert credits.state(ledger)[0] == pytest.approx(35.0)


def _reserve_one(args):
    """One worker of the parallel test: reserve one part."""
    ledger, site = args
    return credits.reserve(ledger, site, "2024", 8.0, cap=50)[0]


def test_parallel_reservations_share_the_cap(tmp_path):
    """Eight processes reserving 10 credits each under a cap of 50: exactly five get through."""
    ledger = str(tmp_path / "credits.tsv")
    with multiprocessing.get_context("spawn").Pool(8) as pool:
        granted = pool.map(_reserve_one, [(ledger, f"site{k}") for k in range(8)])
    assert sum(granted) == 5
    assert len(credits.read(ledger)) == 5 and credits.state(ledger)[1] == pytest.approx(50.0)


# --- netCDF -> Zarr -------------------------------------------------------------------------

def test_roundtrip_bit_for_bit(tmp_path):
    """The store holds exactly the netCDF values (int16, -32768), and the verdict says so."""
    netcdf = write_part(tmp_path / "2024.nc", year_dates(2024, 21), seed=5)
    store = zarr_cube.store_path("demo", 2024, tmp_path)
    store.parent.mkdir(parents=True)
    verify = zarr_cube.sidecar_path("demo", 2024, "verify.json", tmp_path)
    assert to_zarr.convert_year([str(netcdf)], store, {"site": "demo"}, verify, log=lambda m: None) \
        == "identical"
    raw = xr.open_dataset(netcdf, mask_and_scale=False)
    stored = zarr_cube.open_store(store, masked=False)
    for band in ("B03", "B08", "SCL"):
        assert stored[band].dtype == np.int16
        np.testing.assert_array_equal(stored[band].values, raw[band].values)
    assert json.loads(verify.read_text())["verdict"] == "identical"
    assert zarr_cube.store_attrs(store)["verification"] == to_zarr.VERIFIED


def test_south_up_delivery_is_flipped(tmp_path):
    """A delivery with y ascending is stored north up, with the same values."""
    north_up = write_part(tmp_path / "a.nc", year_dates(2024, 5), seed=7)
    south_up = write_part(tmp_path / "b.nc", year_dates(2024, 5), seed=7, y_ascending=True)
    first = to_zarr.interpret_netcdf(to_zarr.read_netcdf(north_up), zarr_cube.BANDS)
    second = to_zarr.interpret_netcdf(to_zarr.read_netcdf(south_up), zarr_cube.BANDS)
    np.testing.assert_array_equal(first["y"], second["y"])
    np.testing.assert_array_equal(first["bands"]["SCL"].values, second["bands"]["SCL"].values)


def test_sub_year_parts_make_one_year(tmp_path):
    """Two half-year parts become the same store as one yearly part."""
    dates = year_dates(2024, 30, step=12)
    whole = write_part(tmp_path / "whole.nc", dates, seed=3)
    dataset = xr.open_dataset(whole, mask_and_scale=False)
    first, second = tmp_path / "h1.nc", tmp_path / "h2.nc"
    for path, window in ((first, slice(None, "2024-06-30")), (second, slice("2024-07-01", None))):
        dataset.sel(t=window).to_netcdf(path)                    # attributes carry _FillValue
    found = to_zarr.combine_parts([to_zarr.interpret_netcdf(to_zarr.read_netcdf(p), zarr_cube.BANDS)
                                   for p in (second, first)])
    reference = to_zarr.interpret_netcdf(to_zarr.read_netcdf(whole), zarr_cube.BANDS)
    np.testing.assert_array_equal(found["t"], reference["t"])
    np.testing.assert_array_equal(found["bands"]["B08"].values, reference["bands"]["B08"].values)


def test_a_changed_value_is_caught(tmp_path):
    """compare_with_netcdf reports 'differs' when one stored value is changed."""
    import zarr

    netcdf = write_part(tmp_path / "2024.nc", year_dates(2024, 6), seed=9)
    store = tmp_path / "2024.zarr"
    found = to_zarr.interpret_netcdf(to_zarr.read_netcdf(netcdf), zarr_cube.BANDS)
    to_zarr.write_store(to_zarr.canonical_dataset(found, zarr_cube.BANDS), found["fills"], store,
                        {"site": "demo"}, log=lambda m: None)
    assert not zarr_cube.is_complete(store)                     # written, not yet verified
    band = zarr.open_array(store=str(store / "B08"), mode="r+")
    band[2, 5, 5] = band[2, 5, 5] + 1
    report = to_zarr.compare_with_netcdf(store, found)
    assert report["verdict"] == "differs" and report["differing_pixel_dates"] == {"B08": 1}


def test_cached_part_needs_no_connection(tmp_path):
    """A netCDF part already on disk is used without asking openEO."""
    netcdf = write_part(tmp_path / "2024.nc", year_dates(2024, 4))
    result, recorded = jobs.fetch_part(None, "demo", "2024", NOIA, ["2024-01-01", "2025-01-01"],
                                       str(netcdf), str(tmp_path / "2024.job.json"), "", 1.0,
                                       log=lambda m: None)
    assert result == "cached" and recorded == []


# --- a job's life with a fake backend -------------------------------------------------------

class FakeAsset:
    """The single netCDF asset of a finished fake job: copies a prepared file."""

    name = "openEO.nc"

    def __init__(self, source):
        self.source = source

    def download(self, target):
        import shutil
        shutil.copyfile(self.source, target)


class FakeJob:
    """A job that finishes at once and reports its cost."""

    def __init__(self, job_id, source, final="finished", costs=7.5):
        self.job_id, self.source, self.final, self.costs, self.started = job_id, source, final, costs, 0

    def status(self):
        return "created" if not self.started else self.final

    def start(self):
        self.started += 1

    def describe(self):
        return {"status": self.final, "costs": self.costs}

    def get_results(self):
        source = self.source

        class Results:
            def get_assets(self):
                return [FakeAsset(source)]
        return Results()

    def logs(self, level="error"):
        return [{"message": "fake failure"}]


class FakeBackend:
    """Creates FakeJobs through the openEO call chain, and finds them again by id or title."""

    def __init__(self, source, final="finished"):
        self.source, self.final, self.jobs, self.created = source, final, {}, 0

    def load_collection(self, *args, **kwargs):
        backend = self

        class Chain:
            def resample_spatial(self, **kwargs):
                return self

            def save_result(self, **kwargs):
                return self

            def create_job(self, title, job_options):
                backend.created += 1
                job = FakeJob(f"j-{backend.created}", backend.source, backend.final)
                backend.jobs[job.job_id] = (job, title)
                return job
        return Chain()

    def job(self, job_id):
        return self.jobs[job_id][0]

    def list_jobs(self):
        return [{"id": job_id, "title": title, "status": job.status(), "created": job_id}
                for job_id, (job, title) in self.jobs.items()]


def test_new_job_then_reuse(tmp_path):
    """A new job is recorded before it starts, downloaded, and its cost kept; a second call
    finds the file on disk and creates nothing."""
    pytest.importorskip("openeo")
    source = write_part(tmp_path / "delivered.nc", year_dates(2024, 4))
    backend = FakeBackend(source)
    netcdf, record = tmp_path / "2024.nc", tmp_path / "2024.job.json"
    window = ["2024-01-01", "2025-01-01"]
    result, recorded = jobs.fetch_part(backend, "demo", "2024", NOIA, window, str(netcdf),
                                       str(record), "abc123", 0.01, log=lambda m: None)
    assert result == "downloaded" and backend.created == 1
    assert recorded[0]["costs"] == 7.5 and recorded[0]["account_sha256_12"] == "abc123"
    assert "@" not in record.read_text()
    result, _ = jobs.fetch_part(backend, "demo", "2024", NOIA, window, str(netcdf), str(record),
                                "abc123", 0.01, log=lambda m: None)
    assert result == "cached" and backend.created == 1


def test_failed_job_is_not_paid_again(tmp_path):
    """A job that ended in error is reported as failed, and not created again on the next run."""
    pytest.importorskip("openeo")
    source = write_part(tmp_path / "delivered.nc", year_dates(2024, 4))
    backend = FakeBackend(source, final="error")
    netcdf, record = tmp_path / "2024.nc", tmp_path / "2024.job.json"
    window = ["2024-01-01", "2025-01-01"]
    for _ in range(2):
        result, recorded = jobs.fetch_part(backend, "demo", "2024", NOIA, window, str(netcdf),
                                           str(record), "", 0.01, log=lambda m: None)
        assert result == "failed"
    assert backend.created == 1 and recorded[-1]["costs"] == 7.5 and not netcdf.exists()


def test_job_found_by_title_when_unrecorded(tmp_path):
    """A job created by a run that stopped before recording it is reattached by its title."""
    pytest.importorskip("openeo")
    source = write_part(tmp_path / "delivered.nc", year_dates(2024, 4))
    backend = FakeBackend(source)
    window = ["2024-01-01", "2025-01-01"]
    jobs.create_job(backend, NOIA, window, jobs.job_title("demo", "2024", NOIA, window))
    result, recorded = jobs.fetch_part(backend, "demo", "2024", NOIA, window,
                                       str(tmp_path / "2024.nc"), str(tmp_path / "2024.job.json"),
                                       "", 0.01, log=lambda m: None)
    assert result == "downloaded" and backend.created == 1 and recorded[0]["job_id"] == "j-1"
