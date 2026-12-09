# -*- coding: utf-8 -*-
"""One credit ledger shared by every estuary of a campaign, so parallel downloads stay under one cap.

The ledger is a tab-separated text file (``<stores_root>/credits.tsv``) with one row per job
part (a year, or a sub-year window of a big box):

    site  part  credits  state  formula  measured  jobs

``state`` is ``reserved`` (the job may be running), ``done`` or ``failed``; ``formula`` is the
cost model's estimate; ``measured`` is 1 when ``credits`` is what openEO reported; ``jobs`` lists
the openEO job ids of the part, separated by commas.

How it is used, for each part:

1. ``reserve`` before the job: the projected cost (formula x factor) is written down. If
   spent + reserved + projection would pass the cap, nothing is written and the job is not run.
2. ``settle`` after the job: the reservation becomes ``done`` or ``failed`` at the summed cost
   of EVERY job of the part (a part that needed a second job pays both). Failed jobs may also be
   charged, so their cost counts too. Each job is counted in one row only, so a failed job met
   again by a later run is not charged twice. Without any reported cost the projection stays.

The factor is 1.25, or 1.1 x (real / formula) of the parts already measured if that is larger
(the rules of the est10 downloads of 23-11-2026). A file lock (fcntl on Linux, msvcrt on
Windows) makes every read-modify-write exclusive, so several notebooks can share the ledger.
"""
import contextlib
import os
import time

#: the ledger's columns, in order
COLUMNS = ("site", "part", "credits", "state", "formula", "measured", "jobs")
#: the projection is never below 1.25 x the formula
MIN_FACTOR = 1.25
#: and never below 1.1 x the real/formula ratio measured so far
RATIO_MARGIN = 1.1


@contextlib.contextmanager
def locked(path):
    """Hold an exclusive lock on ``<path>.lock`` while the block runs."""
    lock_path = str(path) + ".lock"
    os.makedirs(os.path.dirname(os.path.abspath(lock_path)), exist_ok=True)
    with open(lock_path, "a+") as handle:
        try:
            import fcntl                                # Linux and macOS
        except ImportError:
            fcntl = None                                # Windows
        if fcntl is not None:
            fcntl.flock(handle, fcntl.LOCK_EX)          # waits until the lock is free
        else:
            import msvcrt
            while True:                                 # msvcrt does not wait: try again
                try:
                    handle.seek(0)
                    msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
                    break
                except OSError:
                    time.sleep(0.05)
        try:
            yield
        finally:
            if fcntl is not None:
                fcntl.flock(handle, fcntl.LOCK_UN)
            else:
                handle.seek(0)
                msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)


def read(path):
    """The ledger's rows as dicts (credits and formula float, measured int, jobs a list)."""
    if not os.path.isfile(path):
        return []
    rows = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if not line.strip() or fields[0] == "site":     # blank line or header
                continue
            row = dict(zip(COLUMNS, fields + [""] * (len(COLUMNS) - len(fields))))
            row["credits"], row["formula"] = float(row["credits"]), float(row["formula"])
            row["measured"] = int(row["measured"])
            row["jobs"] = [job for job in row["jobs"].split(",") if job]
            rows.append(row)
    return rows


def _write(path, rows):
    """Write all the rows, through a temporary file renamed at the end (never half a ledger)."""
    tmp = str(path) + ".tmp"
    with open(tmp, "w", encoding="utf-8") as handle:
        handle.write("\t".join(COLUMNS) + "\n")
        for row in rows:
            handle.write(f"{row['site']}\t{row['part']}\t{row['credits']:.1f}\t{row['state']}\t"
                         f"{row['formula']:.1f}\t{row['measured']}\t{','.join(row['jobs'])}\n")
    os.replace(tmp, path)


def totals(rows):
    """``(spent, reserved, factor)``: credits of settled parts, of open reservations, and the
    factor that turns the next formula estimate into a projection."""
    spent = sum(row["credits"] for row in rows if row["state"] in ("done", "failed"))
    reserved = sum(row["credits"] for row in rows if row["state"] == "reserved")
    measured = [(row["credits"], row["formula"]) for row in rows
                if row["measured"] == 1 and row["formula"] > 0]
    factor = MIN_FACTOR
    if measured:
        ratio = sum(real for real, _ in measured) / sum(formula for _, formula in measured)
        factor = max(MIN_FACTOR, RATIO_MARGIN * ratio)
    return spent, reserved, factor


def state(path):
    """``(spent, reserved, factor)`` of the ledger at ``path``, read under its lock."""
    with locked(path):
        return totals(read(path))


def reserve(path, site, part, formula, cap):
    """Reserve the projected cost of one part. Returns ``(ok, projected credits, message)``.

    A reservation left open by a run that was stopped is reused, not added again.
    """
    with locked(path):
        rows = read(path)
        spent, reserved, factor = totals(rows)
        open_rows = [row for row in rows if row["site"] == site and row["part"] == str(part)
                     and row["state"] == "reserved"]
        if open_rows:
            projected = open_rows[-1]["credits"]
            return True, projected, (f"credits: {site} {part} keeps its reservation of "
                                     f"{projected:.1f} (spent {spent:.1f}, reserved {reserved:.1f}, "
                                     f"cap {cap:g})")
        projected = float(formula) * factor
        ok = spent + reserved + projected <= float(cap)
        message = (f"credits: {site} {part} projected {projected:.1f} (formula {float(formula):.1f} "
                   f"x {factor:.2f}); spent {spent:.1f}, reserved {reserved:.1f}, cap {cap:g}: "
                   f"{'reserved' if ok else 'OVER THE CAP, not run'}")
        if ok:
            rows.append({"site": site, "part": str(part), "credits": projected, "state": "reserved",
                         "formula": float(formula), "measured": 0, "jobs": []})
            _write(path, rows)
        return ok, projected, message


def settle(path, site, part, outcome, jobs):
    """Close the open reservation of ``(site, part)`` as ``outcome`` (``done`` or ``failed``).

    ``jobs``: every openEO job of the part, as dicts with ``job_id`` and ``costs`` (None when
    openEO reported none). Jobs already counted in an earlier row of the part (a failed job
    seen again by a later run) are left out. The row's credits become the sum of the reported
    costs of the other jobs; 0 when there is no other job; the projection when none of them
    reported a cost. Returns the row's credits, or None without a reservation.
    """
    if outcome not in ("done", "failed"):
        raise ValueError(f"outcome must be done or failed, not {outcome!r}")
    with locked(path):
        rows = read(path)
        open_rows = [row for row in rows if row["site"] == site and row["part"] == str(part)
                     and row["state"] == "reserved"]
        if not open_rows:
            return None
        row = open_rows[-1]
        row["state"] = outcome
        counted = {job_id for other in rows if other is not row and other["site"] == site
                   and other["part"] == str(part) for job_id in other["jobs"]}
        unique = {str(job["job_id"]): job for job in jobs}     # a reattached job counts once
        new_jobs = {job_id: job for job_id, job in unique.items() if job_id not in counted}
        row["jobs"] = list(new_jobs)                           # each job in one row only
        costs = [float(job["costs"]) for job in new_jobs.values() if job.get("costs") is not None]
        if costs:                                         # what openEO says the part cost
            row["credits"], row["measured"] = sum(costs), 1
        elif not new_jobs:                                # no new job: nothing more was spent
            row["credits"] = 0.0
        _write(path, rows)
        return row["credits"]
