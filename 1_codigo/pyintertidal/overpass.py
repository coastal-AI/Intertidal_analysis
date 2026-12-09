"""overpass.py: the acquisition time of every Sentinel-2 scene.

The method needs the tide at the moment each image was taken, so a date is not enough.
``get_overpass_times`` asks the Copernicus STAC catalogue (metadata only, free) and reads
the time from the product name (``S2A_MSIL2A_20240104T110421_...``), because the
catalogue's ``datetime`` field is sometimes set to midnight. The time in the name is the
datatake start, which is also what the stored overpass_times.json files hold.
``load_overpass`` reads such a file and corrects the known errors listed in
configs/overpass_corrections.json.
"""

from __future__ import annotations

import json
import os
import re
from datetime import datetime

#: Copernicus Data Space STAC search endpoint.
STAC_SEARCH = "https://stac.dataspace.copernicus.eu/v1/search"
#: Known errors of overpass-time files, corrected when the files are read.
CORRECTIONS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                           "configs", "overpass_corrections.json")
#: Products per catalogue page, and the most pages read in one search.
PAGE_SIZE, MAX_PAGES = 100, 50


def utm_zone(lon):
    """The UTM zone (1-60) of a longitude in degrees."""
    return int((float(lon) + 180.0) // 6.0) % 60 + 1


def _tile_zone(name):
    """The UTM zone of a Sentinel-2 product from the MGRS tile in its name (``_T30TWP_``), or None."""
    match = re.search(r"_T(\d{2})[A-Z]{3}_", name)
    return int(match.group(1)) if match else None


def load_overpass(path, corrections=CORRECTIONS):
    """The overpass times of a file as ``{date: pandas.Timestamp}``, known errors corrected.

    ``corrections`` lists, per file (matched by the end of its path), the dates whose
    stored instant is wrong, with the wrong and the right instant. The file is never
    rewritten. A listed wrong instant that is not the one in the file raises ValueError,
    so a correction cannot land on a file that changed.

    Returns ``(times, changed)``, ``changed`` being ``{date: (wrong, right)}``.
    """
    import pandas as pd

    with open(path, encoding="utf-8") as handle:
        times = {day: pd.Timestamp(value) for day, value in json.load(handle).items()}
    fixes = {}
    if corrections and os.path.exists(corrections):
        with open(corrections, encoding="utf-8") as handle:
            table = json.load(handle)
        key = os.path.normpath(path).replace(os.sep, "/")
        fixes = next((entry for name, entry in table.items()
                      if not name.startswith("_") and key.endswith(name)), {})
    changed = {}
    for day, fix in fixes.items():
        if day not in times:
            continue
        if times[day] != pd.Timestamp(fix["was"]):
            raise ValueError(f"{path} {day}: the correction expects {fix['was']}, the file holds {times[day]}")
        changed[day] = (times[day], pd.Timestamp(fix["time"]))
        times[day] = pd.Timestamp(fix["time"])
    return times, changed


def _session_with_retries():
    """A requests session that retries throttled or failed catalogue calls.

    Five attempts with exponential backoff (2, 4, 8, 16, 32 s) on HTTP 429, 500, 502,
    503 and 504. Certificates are checked against the operating system's store
    (``net.use_system_certificates``).
    """
    import requests
    from requests.adapters import HTTPAdapter
    from urllib3.util.retry import Retry

    from .net import use_system_certificates

    use_system_certificates()
    session = requests.Session()
    retry = Retry(total=5, backoff_factor=2, status_forcelist=[429, 500, 502, 503, 504],
                  allowed_methods=["POST"])
    adapter = HTTPAdapter(max_retries=retry)
    session.mount("https://", adapter)
    session.mount("http://", adapter)
    return session


def get_overpass_times(bbox, time_extent, verbose=True, retries=4):
    """The UTC acquisition time of every Sentinel-2 L2A scene over a box.

    Parameters
    ----------
    bbox : dict with west, south, east, north (degrees, WGS84).
    time_extent : (start, end) as 'YYYY-MM-DD', both days included.
    verbose : print when the catalogue returns nothing or a retry happens.
    retries : whole-search attempts; any failed page makes the whole search start
        again, and after the last failure the function raises instead of returning a
        partial answer.

    Returns
    -------
    ``{'YYYY-MM-DD': datetime}`` sorted by date. When a day has several products the
    first one returned is kept. Only L2A products (``MSIL2A`` in the title) are kept,
    and a product whose MGRS tile is more than one UTM zone away from the box is
    ignored (the catalogue once returned a tile by the antimeridian for a Spanish box).

    Raises RuntimeError when the search reaches ``MAX_PAGES`` pages with more to come
    (``PAGE_SIZE`` x ``MAX_PAGES`` products): query a shorter period, e.g. one year.
    """
    import time

    import requests

    try:
        bbox_list = [float(bbox["west"]), float(bbox["south"]), float(bbox["east"]), float(bbox["north"])]
    except (KeyError, ValueError, TypeError) as exc:
        raise ValueError(f"invalid bbox: {exc}") from exc
    zones = {utm_zone(bbox_list[0]), utm_zone(bbox_list[2])}
    near_zones = {(zone + step - 1) % 60 + 1 for zone in zones for step in (-1, 0, 1)}
    first_body = {"collections": ["sentinel-2-l2a"], "bbox": bbox_list,
                  "datetime": f"{time_extent[0]}T00:00:00Z/{time_extent[1]}T23:59:59Z",
                  "limit": PAGE_SIZE}

    overpass = {}
    for attempt in range(max(1, int(retries))):
        overpass.clear()
        session = _session_with_retries()
        url, body = STAC_SEARCH, dict(first_body)          # every attempt starts from page 1
        failed = False
        try:
            page = 0
            while url and page < MAX_PAGES:
                try:
                    response = session.post(url, json=body, timeout=120)
                    response.raise_for_status()
                    data = response.json()
                except requests.exceptions.RequestException as exc:
                    if verbose:
                        print(f"[overpass] STAC request failed (page {page + 1}): {exc}")
                    failed = True                           # a lost page means lost scenes
                    break
                page += 1
                features = data.get("features", [])
                if not features and page == 1:
                    if verbose:
                        print(f"[overpass] no scenes found for {bbox_list} in {time_extent}")
                    url = None
                    break
                for feature in features:
                    title = feature["properties"].get("title", "") or feature.get("id", "")
                    if "MSIL2A" not in title:
                        continue
                    zone = _tile_zone(title)
                    if zone is not None and zone not in near_zones:
                        continue
                    match = re.search(r"_(\d{8}T\d{6})_", title)
                    if not match:
                        continue
                    instant = datetime.strptime(match.group(1), "%Y%m%dT%H%M%S")
                    overpass.setdefault(instant.strftime("%Y-%m-%d"), instant)
                following = next((link for link in data.get("links", []) if link.get("rel") == "next"), None)
                url = following.get("href", STAC_SEARCH) if following else None
                body = following.get("body", body) if following else body
        finally:
            session.close()
        if failed:
            if attempt + 1 < retries:
                pause = 30 * (attempt + 1)
                if verbose:
                    print(f"[overpass] retrying in {pause} s ({attempt + 2}/{retries})")
                time.sleep(pause)
            continue
        if url:
            raise RuntimeError(f"[overpass] more than {PAGE_SIZE * MAX_PAGES} products for {bbox_list} in "
                               f"{time_extent}: the list would be cut; query a shorter period")
        return dict(sorted(overpass.items()))
    raise RuntimeError(f"[overpass] the Sentinel-2 catalogue did not answer after {retries} attempts")
