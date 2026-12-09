# -*- coding: utf-8 -*-
"""Plan a download before paying for it: images per year, the frame of the box, the credits.

Nothing here creates an openEO job or spends credits. The catalogue query (STAC) is free.

The cost model
--------------
One yearly job of the three bands B03, B08 and SCL, delivered as netCDF, costs about

    credits = 3.3 + 9.2 x Mpx x images / 100

where Mpx is the frame of the box in millions of 10 m pixels and images is the number of
dates with a Sentinel-2 image over the box in the job's window. The formula was fitted on 53
yearly jobs of November 2026 (ten estuaries of Galicia and Cantabria): it gave 890 credits for
796 real ones, but single jobs cost between 0.4 and 1.5 times the formula (``COST_SPREAD``).

Big boxes
---------
A job above ``MAX_MPX_DATES`` megapixel-dates (Mpx x images) is split into sub-year windows
(halves, quarters, or months), each its own job, so that no job is too large for the backend.
"""
import math

import numpy as np

#: the fitted cost model: credits = INTERCEPT + SLOPE x Mpx x images
COST_INTERCEPT = 3.3
COST_SLOPE = 9.2 / 100.0
#: real cost of single jobs as a multiple of the formula (lowest, highest seen on 53 jobs)
COST_SPREAD = (0.4, 1.5)
#: the largest job, in megapixel-dates; larger years are split into sub-year windows
MAX_MPX_DATES = 600.0
#: resolution of the grid in metres
RESOLUTION_M = 10
#: the sub-year windows tried, coarsest first: label -> (first month, last month)
SPLITS = (
    {"": (1, 12)},
    {"H1": (1, 6), "H2": (7, 12)},
    {"Q1": (1, 3), "Q2": (4, 6), "Q3": (7, 9), "Q4": (10, 12)},
    {f"M{month:02d}": (month, month) for month in range(1, 13)},
)


def estimate_credits(megapixels, images):
    """Credits of one job by the fitted model: ``megapixels`` of the frame, ``images`` dates."""
    return COST_INTERCEPT + COST_SLOPE * float(megapixels) * float(images)


def predict_grid(box, resolution=RESOLUTION_M):
    """The UTM frame openEO builds from a lon/lat box, before any job is run.

    openEO takes the UTM zone of the box centre, projects the box and snaps its envelope
    outward to the 10 m lattice. Input: ``box`` with west, south, east, north in degrees.
    Output: ``{"epsg", "shape": [rows, cols], "x_edges": [x0, x1], "y_edges": [y0, y1]}``
    (edges in metres). This matched the frames of every cube downloaded so far.
    """
    from pyproj import Transformer

    lon_centre = (box["west"] + box["east"]) / 2.0
    lat_centre = (box["south"] + box["north"]) / 2.0
    zone = int((lon_centre + 180.0) // 6.0) + 1                     # UTM zone of the centre
    epsg = (32600 if lat_centre >= 0 else 32700) + zone             # north or south hemisphere
    to_utm = Transformer.from_crs("EPSG:4326", f"EPSG:{epsg}", always_xy=True)
    points = 100                                                    # points along each side
    lon = np.r_[np.linspace(box["west"], box["east"], points), np.full(points, box["east"]),
                np.linspace(box["east"], box["west"], points), np.full(points, box["west"])]
    lat = np.r_[np.full(points, box["south"]), np.linspace(box["south"], box["north"], points),
                np.full(points, box["north"]), np.linspace(box["north"], box["south"], points)]
    easting, northing = to_utm.transform(lon, lat)
    x0 = math.floor(easting.min() / resolution) * resolution        # snapped outward
    x1 = math.ceil(easting.max() / resolution) * resolution
    y0 = math.floor(northing.min() / resolution) * resolution
    y1 = math.ceil(northing.max() / resolution) * resolution
    return {"epsg": epsg,
            "shape": [int(round((y1 - y0) / resolution)), int(round((x1 - x0) / resolution))],
            "x_edges": [x0, x1], "y_edges": [y0, y1]}


def megapixels(box):
    """Millions of 10 m pixels in the frame openEO builds from ``box``."""
    rows, cols = predict_grid(box)["shape"]
    return rows * cols / 1e6


def image_dates(box, year):
    """The dates ('YYYY-MM-DD') with a Sentinel-2 L2A image over ``box`` in ``year``.

    One free catalogue query per year: the catalogue search stops after 50 pages of 100
    products, and one year over one estuary stays far below that.
    """
    from .. import overpass

    times = overpass.get_overpass_times(box, (f"{year}-01-01", f"{year}-12-31"), verbose=False)
    return sorted(times)


def window_of(year, first_month, last_month):
    """The openEO time window of months ``first_month``..``last_month`` of ``year``.

    The end is the first day after the window, because openEO excludes the last day.
    """
    start = f"{year:04d}-{first_month:02d}-01"
    end = f"{year + 1:04d}-01-01" if last_month == 12 else f"{year:04d}-{last_month + 1:02d}-01"
    return start, end


def split_year(year, dates, frame_mpx, max_mpx_dates=MAX_MPX_DATES):
    """The jobs of one year: the coarsest split whose windows stay under ``max_mpx_dates``.

    ``dates``: the image dates of the year; ``frame_mpx``: megapixels of the frame. Returns a
    list of ``{"part", "window", "images", "credits"}``, one per job. ``part`` is the year
    ("2024") or the year and the window label ("2024_H1"); ``window`` is end-exclusive.
    """
    for split in SPLITS:
        jobs = []
        for label, (first_month, last_month) in split.items():
            start, end = window_of(year, first_month, last_month)
            images = sum(1 for day in dates if start <= day < end)   # dates inside the window
            jobs.append({"part": f"{year}_{label}" if label else str(year),
                         "window": [start, end], "images": images,
                         "credits": round(estimate_credits(frame_mpx, images), 1)})
        if all(frame_mpx * job["images"] <= max_mpx_dates for job in jobs):
            return [job for job in jobs if job["images"] > 0]    # an empty window costs nothing
    return [job for job in jobs if job["images"] > 0]           # months: the finest split


def plan_years(box, years, log=print):
    """The plan of every year in ``years`` (newest first, as the download goes).

    Returns a list of ``{"year", "images", "jobs", "credits", "low", "high"}``: the image
    count from the catalogue, the jobs (see ``split_year``), the credit estimate and its spread.
    """
    frame_mpx = megapixels(box)
    plan = []
    for year in sorted(years, reverse=True):
        dates = image_dates(box, year)
        jobs = split_year(year, dates, frame_mpx)
        credits = round(sum(job["credits"] for job in jobs), 1)
        plan.append({"year": year, "images": len(dates), "jobs": jobs, "credits": credits,
                     "low": round(COST_SPREAD[0] * credits, 1),
                     "high": round(COST_SPREAD[1] * credits, 1)})
        log(f"{year}: {len(dates)} images, {len(jobs)} job(s), about {credits:.0f} credits "
            f"({plan[-1]['low']:.0f}-{plan[-1]['high']:.0f})")
    return plan
