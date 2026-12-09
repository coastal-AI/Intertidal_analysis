# -*- coding: utf-8 -*-
"""The openEO jobs that deliver the images of one estuary, one part (a year or a window) each.

Each job asks the Copernicus Data Space openEO backend for

    load_collection SENTINEL2_L2A, bands B03 B08 SCL, max_cloud_cover = 100 (every scene)
    -> resample_spatial to 10 m with method "near" (SCL is a 20 m band)
    -> save_result as netCDF

over the box and the part's time window (end-exclusive). Clouds are not filtered by the
backend: the method screens the scenes itself with SCL.

What a part goes through (``fetch_part``): if its netCDF file is already on disk, nothing is
asked of openEO. Otherwise the job recorded for it in ``<year>.job.json`` is reattached (or a
job with the same title, if a run stopped before recording it), else a new job is created and
recorded before it starts. The job is polled until it ends, and its single netCDF asset is
downloaded to a temporary file, checked and renamed. The job record holds no e-mail: only the
first 12 hex digits of the sha256 of the account name, enough to tell two accounts apart.
"""
import datetime as dt
import hashlib
import json
import os
import re
import time

import numpy as np

#: the openEO collection, bands and grid of every job
COLLECTION = "SENTINEL2_L2A"
BANDS = ("B03", "B08", "SCL")
RESOLUTION_M = 10
RESAMPLE_METHOD = "near"
#: a property filter that keeps every scene (clouds are screened later, with SCL)
MAX_CLOUD_COVER = 100
#: memory of the backend's executors; never above 8 GB in total
JOB_OPTIONS = {"executor-memory": "4G", "executor-memoryOverhead": "4G"}
#: seconds between two status requests of a running job
POLL_S = 120
#: seconds to wait before starting a job again after a capacity refusal (HTTP 429, 5xx)
CAPACITY_WAIT_S = 600


class CreditsExhausted(RuntimeError):
    """openEO refused a job for lack of credits (HTTP 402 or a credit message)."""


class AccountMismatch(RuntimeError):
    """The logged-in openEO account is not the expected one."""


def utc_now():
    """The current UTC time as ISO text, to the second."""
    return dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat()


def write_json(obj, path):
    """Write ``obj`` as JSON to ``path`` through a temporary file (never half a file)."""
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = str(path) + ".tmp"
    with open(tmp, "w", encoding="utf-8") as handle:
        json.dump(obj, handle, indent=1, default=str)
    os.replace(tmp, path)


# ---------------------------------------------------------------------------
#  The process graph
# ---------------------------------------------------------------------------

def build_cube(box, window, connection=None):
    """The openEO request of one part, ready for ``create_job``.

    ``box``: west, south, east, north in degrees; ``window``: [start, end) dates. Without a
    ``connection`` the request is built offline (to look at it or to hash it).
    """
    from openeo.rest.datacube import DataCube

    extent = {key: float(box[key]) for key in ("west", "south", "east", "north")}
    if connection is None:
        cube = DataCube.load_collection(COLLECTION, connection=None, spatial_extent=extent,
                                        temporal_extent=list(window), bands=list(BANDS),
                                        max_cloud_cover=MAX_CLOUD_COVER)
    else:
        cube = connection.load_collection(COLLECTION, spatial_extent=extent,
                                          temporal_extent=list(window), bands=list(BANDS),
                                          max_cloud_cover=MAX_CLOUD_COVER)
    cube = cube.resample_spatial(resolution=RESOLUTION_M, method=RESAMPLE_METHOD)
    return cube.save_result(format="netCDF")


def process_graph(box, window):
    """The process graph of one part as a plain dict (built offline)."""
    return build_cube(box, window).flat_graph()


def job_title(site, part, box, window):
    """The job's title: ``marea_<site>_<part>_<8 hex digits of the graph's sha256>``.

    The digits change with the box or the window, so an old job of another request is never
    reattached by mistake.
    """
    text = json.dumps(process_graph(box, window), sort_keys=True)
    return f"marea_{site}_{part}_{hashlib.sha256(text.encode()).hexdigest()[:8]}"


# ---------------------------------------------------------------------------
#  The account
# ---------------------------------------------------------------------------

def account_name(description):
    """The account's e-mail or user name in openEO's ``describe_account()``, or None."""
    found = []

    def walk(item, key=""):
        """Collect the strings with an '@', ranked by the key that holds them."""
        if isinstance(item, dict):
            for sub_key, value in item.items():
                walk(value, str(sub_key).lower())
        elif isinstance(item, (list, tuple)):
            for value in item:
                walk(value, key)
        elif isinstance(item, str) and "@" in item:
            rank = 0 if key == "email" else 1 if key in ("preferred_username", "user_id", "name",
                                                         "username") else 2
            found.append((rank, item.strip()))

    walk(description)
    found = [entry for entry in found if entry[0] < 2]
    return min(found, key=lambda entry: entry[0])[1] if found else None


def account_digest(name):
    """The first 12 hex digits of the sha256 of a lower-cased account name ('' for none)."""
    if not name:
        return ""
    return hashlib.sha256(name.strip().lower().encode()).hexdigest()[:12]


def check_account(connection, expected, log=print):
    """Stop unless the logged-in account is ``expected``; return the account's digest.

    Only digests are printed, so no e-mail reaches a notebook or a log.
    """
    name = account_name(connection.describe_account())
    logged, wanted = account_digest(name), account_digest(expected)
    log(f"openEO account {logged or '(none)'}; expected {wanted}")
    if not logged or logged != wanted:
        raise AccountMismatch("the logged-in openEO account is not the expected one; nothing "
                              "was started (OPENEO_CONFIG_HOME selects another saved login)")
    return logged


# ---------------------------------------------------------------------------
#  The job record and the delivered file
# ---------------------------------------------------------------------------

def load_record(path, site, part, box, window):
    """The job record of a part (``<year>.job.json`` or ``<year>_<window>.job.json``)."""
    if os.path.isfile(path):
        with open(path, encoding="utf-8") as handle:
            return json.load(handle)
    return {"site": site, "part": str(part), "bbox": dict(box), "temporal_extent": list(window),
            "collection": COLLECTION, "bands": list(BANDS), "resolution_m": RESOLUTION_M,
            "jobs": []}


def part_info(path):
    """``{"dates", "shape", "res"}`` of a readable netCDF part holding the three bands, or None."""
    if not os.path.isfile(path):
        return None
    import xarray as xr

    try:
        with xr.open_dataset(path) as dataset:
            if any(band not in dataset for band in BANDS):
                return None
            time_dim = [dim for dim in dataset["B03"].dims if dim not in ("x", "y")][0]
            dates = [str(np.datetime64(value, "D")) for value in dataset[time_dim].values]
            res = float(abs(dataset["x"].values[1] - dataset["x"].values[0]))
            return {"dates": dates, "shape": [int(dataset.sizes["y"]), int(dataset.sizes["x"])],
                    "res": res}
    except Exception:                                # unreadable: a download cut short
        return None


# ---------------------------------------------------------------------------
#  Talking to the backend
# ---------------------------------------------------------------------------

def _status_code(error):
    """The HTTP status of an openEO error, or None."""
    return getattr(error, "http_status_code", None)


def credit_refusal(error):
    """True when openEO refused for lack of credits (HTTP 402, or a credit/payment message)."""
    message = f"{getattr(error, 'code', '')} {error}"
    return _status_code(error) == 402 or bool(
        re.search(r"credit|payment|insufficient funds", message, re.I))


def capacity_refusal(error):
    """True when openEO refused for lack of capacity (HTTP 429/502/503/504, or such a message)."""
    message = f"{getattr(error, 'code', '')} {error}"
    return _status_code(error) in (429, 502, 503, 504) or bool(
        re.search(r"concurren|too many|rate.?limit|capacity|try again", message, re.I))


def find_by_title(connection, title):
    """The newest job of the account with ``title`` that did not fail, or None."""
    candidates = [job for job in connection.list_jobs()
                  if job.get("title") == title and job.get("status") not in ("error", "canceled")]
    if not candidates:
        return None
    newest = max(candidates, key=lambda job: str(job.get("created", "")))
    return connection.job(newest["id"])


def create_job(connection, box, window, title):
    """Create (not start) the job of one part; CreditsExhausted if openEO refuses for credits."""
    from openeo.rest import OpenEoApiPlainError

    try:
        return build_cube(box, window, connection).create_job(title=title,
                                                              job_options=dict(JOB_OPTIONS))
    except OpenEoApiPlainError as error:
        if credit_refusal(error):
            raise CreditsExhausted(f"job creation refused: {error}") from error
        raise


def start_job(job, log, max_wait_s):
    """Start a created job, retrying every 10 minutes while openEO refuses for capacity."""
    from openeo.rest import OpenEoApiPlainError

    began = time.time()
    while True:
        try:
            job.start()
            return
        except OpenEoApiPlainError as error:
            if credit_refusal(error):
                raise CreditsExhausted(f"job {job.job_id} refused at start: {error}") from error
            if not capacity_refusal(error) or time.time() - began > max_wait_s:
                raise
            log(f"job {job.job_id} not started ({str(error)[:200]}); retrying in "
                f"{CAPACITY_WAIT_S // 60} min")
            time.sleep(CAPACITY_WAIT_S)


def wait_job(job, log, max_wait_s):
    """Poll a job every 2 minutes until it is finished, in error or canceled; its description."""
    began, last = time.time(), None
    while True:
        try:
            info = job.describe()
        except Exception as error:                   # a network blip: ask again next time
            log(f"job {job.job_id}: status unknown ({type(error).__name__}: {str(error)[:150]})")
            info = {"status": last or "running"}
        status = info.get("status")
        if status in ("finished", "error", "canceled"):
            return info
        if status != last:
            log(f"job {job.job_id}: {status} after {dt.timedelta(seconds=int(time.time() - began))}")
        last = status
        if time.time() - began > max_wait_s:
            raise TimeoutError(f"job {job.job_id} still {status} after {max_wait_s / 3600:.1f} h; "
                               f"it keeps running on the backend: run again to reattach it")
        time.sleep(POLL_S)


def download(job, netcdf_path, log):
    """Download the job's single netCDF asset to ``netcdf_path`` through a temporary file."""
    assets = [asset for asset in job.get_results().get_assets() if str(asset.name).endswith(".nc")]
    if len(assets) != 1:
        raise RuntimeError(f"job {job.job_id}: expected one netCDF asset, got "
                           f"{[asset.name for asset in job.get_results().get_assets()]}")
    tmp = str(netcdf_path) + ".download"
    assets[0].download(tmp)
    info = part_info(tmp)
    if info is None or not info["dates"]:
        raise RuntimeError(f"job {job.job_id}: {tmp} has no {'/'.join(BANDS)} or no date "
                           f"(kept for inspection)")
    if abs(info["res"] - RESOLUTION_M) > 1e-6:
        raise RuntimeError(f"job {job.job_id}: grid of {info['res']} m, not {RESOLUTION_M} m "
                           f"(kept as {tmp})")
    os.replace(tmp, netcdf_path)
    log(f"-> {netcdf_path}: {len(info['dates'])} dates, {info['shape'][0]} x {info['shape'][1]} px, "
        f"{os.path.getsize(netcdf_path) / 1e6:.0f} MB")
    return info


def fetch_part(connection, site, part, box, window, netcdf_path, record_path, account,
               max_wait_h, log=print, retry_failed=False):
    """Get the netCDF file of one part, the cheapest way. Returns ``(result, jobs)``.

    ``result`` is ``"cached"`` (the file was on disk: no job), ``"downloaded"`` or ``"failed"``;
    ``jobs`` lists every job recorded for the part (``job_id``, ``costs``...), so the ledger can
    settle all of them. ``account``: the digest from ``check_account``. A job that ended in
    error is not paid again unless ``retry_failed``.
    """
    if part_info(netcdf_path) is not None:
        log(f"{part}: netCDF already on disk, no job")
        return "cached", load_record(record_path, site, part, box, window)["jobs"]
    from openeo.rest import OpenEoApiPlainError       # only needed when openEO is asked

    record = load_record(record_path, site, part, box, window)
    title = job_title(site, part, box, window)
    job, status = None, None
    if record["jobs"]:                               # a job recorded by an earlier run
        last = record["jobs"][-1]
        try:
            job = connection.job(last["job_id"])
            status = job.status()
        except OpenEoApiPlainError as error:
            if _status_code(error) != 404:
                raise
            status = "gone"                          # the backend forgot it
        last["status"] = status
        write_json(record, record_path)
        if status in ("error", "canceled", "gone"):
            if status == "error" and not retry_failed:
                log(f"job {last['job_id']} ended in error; not paid again without retry_failed")
                return "failed", record["jobs"]
            job = None
        else:
            log(f"reattached job {last['job_id']} ({status})")
    if job is None:
        job = find_by_title(connection, title)       # created, but the record was not written
        if job is not None:
            status = job.status()
            log(f"reattached job {job.job_id} by its title ({status})")
        else:
            job = create_job(connection, box, window, title)
            status = "created"
            log(f"job {job.job_id} created")
        record["jobs"].append({"job_id": job.job_id, "title": title, "created_utc": utc_now(),
                               "status": status, "account_sha256_12": account,
                               "job_options": dict(JOB_OPTIONS)})
        write_json(record, record_path)              # recorded before it starts
    if status == "created":
        start_job(job, log, max_wait_h * 3600)
    info = wait_job(job, log, max_wait_h * 3600)
    record["jobs"][-1].update(status=info.get("status"), costs=info.get("costs"),
                              usage=info.get("usage"), updated_utc=utc_now())
    write_json(record, record_path)
    log(f"job {job.job_id}: {info.get('status')}, {info.get('costs')} credits")
    if info.get("status") != "finished":
        try:
            for entry in job.logs(level="error")[:20]:
                log(f"  backend error: {str(entry.get('message', entry))[:300]}")
        except Exception:                            # the logs are a courtesy
            pass
        return "failed", record["jobs"]
    got = download(job, netcdf_path, log)
    record.update(netcdf=os.path.basename(netcdf_path), dates=len(got["dates"]),
                  shape=got["shape"], bytes=os.path.getsize(netcdf_path), first=got["dates"][0],
                  last=got["dates"][-1], downloaded_utc=utc_now())
    write_json(record, record_path)
    return "downloaded", record["jobs"]


def update_overpass(path, box, year, dates, log=print):
    """Add the UTC time of each of ``dates`` to the overpass file at ``path`` (from the catalogue).

    Returns the dates still without a time (a catalogue outage), which the caller treats as a
    failure so that the next run tries again.
    """
    import pandas as pd

    from .. import overpass

    have = {}
    if os.path.isfile(path):
        with open(path, encoding="utf-8") as handle:
            have = json.load(handle)
    missing = [day for day in dates if day not in have]
    if missing:
        fresh = overpass.get_overpass_times(box, (f"{year}-01-01", f"{year}-12-31"), verbose=False)
        for day in missing:
            if day in fresh:
                have[day] = pd.Timestamp(fresh[day]).to_pydatetime().isoformat()
        write_json(dict(sorted(have.items())), path)
    still = [day for day in dates if day not in have]
    log(f"overpass times: {len(dates) - len(still)} of {len(dates)} dates in {os.path.basename(path)}"
        + (f"; STILL MISSING {still}" if still else ""))
    return still


#: the openEO backend of the Copernicus Data Space Ecosystem
BACKEND = "openeo.dataspace.copernicus.eu"


def connect(backend=BACKEND):
    """A connection to openEO with the login saved on this machine (its refresh token).

    It never falls back to the browser login, which would wait forever in an unattended run:
    without a saved login it raises, and the login must first be made once by hand with
    ``openeo.connect(BACKEND).authenticate_oidc()``.
    """
    import openeo

    from .. import net

    net.use_system_certificates()                # the machine's certificates, for https
    connection = openeo.connect(backend)
    try:
        connection.authenticate_oidc_refresh_token()
    except Exception as error:
        raise RuntimeError("no saved openEO login on this machine; log in once with "
                           "openeo.connect(BACKEND).authenticate_oidc()") from error
    return connection
