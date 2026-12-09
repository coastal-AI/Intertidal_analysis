# -*- coding: utf-8 -*-
"""Run the two notebooks of MAREA for one estuary or a list of them, several at a time.

Stages:
  download  notebooks/01_download_site.ipynb: the Sentinel-2 images into yearly Zarr stores
  map       notebooks/02_marea_map.ipynb: the MAREA map from those stores
  both      download, then the map of the same estuary as soon as its download ends

Each estuary runs in its own process and Jupyter kernel. The notebook is copied with the
estuary's values in a cell tagged "injected-parameters", right after the cell tagged
"parameters", and executed: with papermill when it is installed, otherwise with nbclient,
which gets the same injected cell. Executed copies and logs go to <out>/<site>/notebooks/,
and one line per event goes to the screen and to <out>/STATUS.

Examples (from the 1_codigo folder):

  # one estuary, only the catalogue and the credit estimate (nothing is downloaded)
  python scripts/run_campaign.py --site noia --box -8.99 42.735 -8.85 42.85

  # a list, 4 estuaries at a time, downloading under one cap, then each map
  python scripts/run_campaign.py --sites estuaries/example.json --parallel 4 --stage both \
      --download --cap 500

The list is JSON, {"estuaries": [{"site", "west", "south", "east", "north", "info": {...}}]},
or CSV with the columns site, west, south, east, north. "info" is for people and is never
passed on. Any other key must be a parameter of one of the notebooks, and it is passed only to
the notebook(s) that have it; a key that is a parameter of neither is refused.
"""
import argparse
import ast
import copy
import csv
import datetime as dt
import json
import os
import re
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

#: the code folder (this file is in 1_codigo/scripts/)
CODE_DIR = Path(__file__).resolve().parents[1]
#: the notebook of each stage
NOTEBOOKS = {"download": CODE_DIR / "notebooks" / "01_download_site.ipynb",
             "map": CODE_DIR / "notebooks" / "02_marea_map.ipynb"}
#: the keys every estuary must have
BOX_KEYS = ("site", "west", "south", "east", "north")
#: free notes about an estuary, never passed to a notebook
INFO_KEY = "info"


def notebook_parameters(path):
    """The parameters of a notebook: ``{name: default value}`` from its cell tagged "parameters".

    Only plain assignments of literal values are read (one per line, as the notebooks have them).
    """
    with open(path, encoding="utf-8") as handle:
        notebook = json.load(handle)
    for cell in notebook["cells"]:
        if cell["cell_type"] == "code" and "parameters" in cell.get("metadata", {}).get("tags", []):
            source = "".join(cell["source"])
            parameters = {}
            for node in ast.parse(source).body:
                if isinstance(node, ast.Assign) and len(node.targets) == 1 \
                        and isinstance(node.targets[0], ast.Name):
                    parameters[node.targets[0].id] = ast.literal_eval(node.value)
            return parameters
    raise ValueError(f"{path}: no cell tagged 'parameters'")


def literal(text):
    """A command-line or CSV value as Python: a number, True/False, or else the text itself."""
    try:
        return ast.literal_eval(text)
    except (ValueError, SyntaxError):
        return text


def read_estuaries(args):
    """The estuaries to run, as a list of dicts (site, box and any per-estuary parameter)."""
    if args.site:
        west, south, east, north = args.box
        return [{"site": args.site, "west": west, "south": south, "east": east, "north": north}]
    path = Path(args.sites)
    if path.suffix.lower() == ".json":
        with open(path, encoding="utf-8") as handle:
            estuaries = json.load(handle)["estuaries"]
    else:
        with open(path, encoding="utf-8", newline="") as handle:
            estuaries = [{key: literal(value) for key, value in row.items()}
                         for row in csv.DictReader(handle)]
    for estuary in estuaries:
        missing = [key for key in BOX_KEYS if key not in estuary]
        if missing:
            raise ValueError(f"{path}: an estuary lacks {missing}: {estuary}")
    names = [estuary["site"] for estuary in estuaries]
    if len(names) != len(set(names)):
        raise ValueError(f"{path}: a site appears twice in {names}")
    return estuaries


def stage_values(estuary, stage, parameters, args, settings):
    """The values one notebook gets for one estuary (only names that are its parameters)."""
    values = {key: value for key, value in estuary.items()
              if key != INFO_KEY and key in parameters}
    values["stores_root"] = args.stores_root                 # both notebooks read the stores
    if stage == "download":
        # the account travels in $MAREA_OPENEO_ACCOUNT, never in a notebook copy or a log
        values.update(plan_only=not args.download, credit_cap=args.cap, account="")
    if stage == "map" and "maps_root" in parameters:
        values["maps_root"] = args.maps_root
    for name, value in settings.items():                    # --set name=value
        if name in parameters:
            values[name] = value
    return values


def plan_runs(args):
    """``[(site, [(stage, values), ...]), ...]`` for every estuary, after every check."""
    stages = ["download", "map"] if args.stage == "both" else [args.stage]
    if "map" in stages and not NOTEBOOKS["map"].is_file():
        raise SystemExit(f"the map stage needs {NOTEBOOKS['map'].relative_to(CODE_DIR).as_posix()}, which does "
                         f"not exist yet; run --stage download")
    parameters = {stage: notebook_parameters(path) for stage, path in NOTEBOOKS.items()
                  if path.is_file()}
    known = set().union(*parameters.values())                # parameters of either notebook
    settings = {}
    for item in args.set:
        name, sep, text = item.partition("=")
        if not sep or name not in known:
            raise SystemExit(f"--set {item!r}: not NAME=VALUE with NAME a notebook parameter")
        settings[name] = literal(text)
    estuaries = read_estuaries(args)
    if "account" in settings or any("account" in estuary for estuary in estuaries):
        raise SystemExit("give the openEO account with --account or $MAREA_OPENEO_ACCOUNT, "
                         "not in a list or --set (it would be written into the notebook copies)")
    runs = []
    for estuary in estuaries:
        unknown = [key for key in estuary if key != INFO_KEY and key not in known]
        if unknown:
            raise SystemExit(f"{estuary['site']}: {unknown} are parameters of neither notebook")
        runs.append((estuary["site"], [(stage, stage_values(estuary, stage, parameters[stage],
                                                            args, settings))
                                       for stage in stages]))
    return runs


def inject_parameters(notebook, values):
    """A copy of ``notebook`` with ``values`` in a cell tagged "injected-parameters".

    The cell goes right after the cell tagged "parameters" (an older injected cell is removed),
    as papermill does, so that the later values replace the defaults.
    """
    notebook = copy.deepcopy(notebook)
    cells = [cell for cell in notebook["cells"]
             if "injected-parameters" not in cell.get("metadata", {}).get("tags", [])]
    position = next(index for index, cell in enumerate(cells)
                    if "parameters" in cell.get("metadata", {}).get("tags", [])) + 1
    source = "# Parameters\n" + "".join(f"{name} = {value!r}\n" for name, value in values.items())
    injected = {"cell_type": "code", "execution_count": None, "id": "injected-parameters",
                "metadata": {"tags": ["injected-parameters"]}, "outputs": [], "source": source}
    cells.insert(position, injected)
    notebook["cells"] = cells
    return notebook


def executor_name():
    """'papermill' when papermill can be imported, else 'nbclient'."""
    try:
        import papermill  # noqa: F401
    except ImportError:
        return "nbclient"
    return "papermill"


def execute(notebook_path, output_path, values, kernel):
    """Run one notebook with ``values``; the executed copy goes to ``output_path``.

    papermill when it can be imported, else nbclient with the same injected cell. The working
    folder is the code folder. Raises on the first failing cell (the copy is still written).
    """
    if executor_name() == "papermill":
        import papermill

        papermill.execute_notebook(str(notebook_path), str(output_path), parameters=values,
                                   kernel_name=kernel, cwd=str(CODE_DIR), progress_bar=False)
        return "papermill"
    import nbformat
    from nbclient import NotebookClient

    with open(notebook_path, encoding="utf-8") as handle:
        notebook = nbformat.reads(json.dumps(inject_parameters(json.load(handle), values)),
                                  as_version=4)
    client = NotebookClient(notebook, timeout=None, kernel_name=kernel,
                            resources={"metadata": {"path": str(CODE_DIR)}})
    try:
        client.execute()
    finally:
        nbformat.write(notebook, str(output_path))          # the copy, also when a cell failed
    return "nbclient"


def note(status_path, text):
    """One STATUS line, on screen and appended to ``status_path``."""
    line = f"{utc_now()} {text}"
    print(line, flush=True)
    with open(status_path, "a", encoding="utf-8") as handle:
        handle.write(line + "\n")


def run_estuary(site, stage_runs, out_dir, kernel, status_path):
    """Run the stages of one estuary in order (in a worker process); stop at the first failure.

    Each start and end goes to STATUS as it happens. Returns a list of
    ``(stage, outcome)``; outcome is "ok" or the error.
    """
    folder = Path(out_dir) / site / "notebooks"
    folder.mkdir(parents=True, exist_ok=True)
    done = []
    for stage, values in stage_runs:
        notebook_path = NOTEBOOKS[stage]
        output_path = folder / f"{site}_{notebook_path.name}"
        log_path = folder / f"{site}_{notebook_path.stem}.log"
        began = time.time()
        executor = executor_name()
        note(status_path, f"{site} {stage}: started with {executor}")
        try:
            execute(notebook_path, output_path, values, kernel)
            outcome = "ok"
        except Exception as error:                           # the failing cell's error
            last_line = re.sub(r"\x1b\[[0-9;]*m", "", str(error)).strip().splitlines()[-1]
            outcome = f"failed: {type(error).__name__}: {last_line[:200]}"
            with open(log_path, "a", encoding="utf-8") as handle:
                handle.write(traceback.format_exc())
        with open(log_path, "a", encoding="utf-8") as handle:
            handle.write(f"{utc_now()} {stage} {outcome} ({(time.time() - began) / 60:.1f} min) "
                         f"values {json.dumps(values)}\n")
        note(status_path, f"{site} {stage}: {outcome} ({(time.time() - began) / 60:.1f} min, "
                          f"{executor})")
        done.append((stage, outcome))
        if outcome != "ok":
            break                                            # no map without its download
    return done


def utc_now():
    """The current UTC time, e.g. '2026-12-09T16:00:00Z'."""
    return f"{dt.datetime.now(dt.timezone.utc):%Y-%m-%dT%H:%M:%SZ}"


def main(argv=None):
    """Parse the command line, check every estuary, then run them N at a time."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    which = parser.add_mutually_exclusive_group(required=True)
    which.add_argument("--site", help="name of one estuary (give its box with --box)")
    which.add_argument("--sites", help="JSON or CSV file with the estuaries")
    parser.add_argument("--box", nargs=4, type=float, metavar=("WEST", "SOUTH", "EAST", "NORTH"),
                        help="box of the estuary in degrees (lon/lat)")
    parser.add_argument("--stage", choices=("download", "map", "both"), default="download",
                        help="which notebook(s) to run (default: %(default)s)")
    parser.add_argument("--stores-root", default="data/stores",
                        help="folder of the Zarr stores, relative to 1_codigo (default: %(default)s)")
    parser.add_argument("--maps-root", default="data/maps",
                        help="folder of the maps, relative to 1_codigo (default: %(default)s)")
    parser.add_argument("--out", default="data/campaign",
                        help="folder of the executed notebooks, logs and STATUS (default: %(default)s)")
    parser.add_argument("--download", action="store_true",
                        help="download; without it the download notebook only plans")
    parser.add_argument("--cap", type=float, default=0.0, help="credit limit of the whole campaign")
    parser.add_argument("--account", default=os.environ.get("MAREA_OPENEO_ACCOUNT", ""),
                        help="the openEO account that must be logged in "
                             "(default: $MAREA_OPENEO_ACCOUNT)")
    parser.add_argument("--parallel", type=int, default=2,
                        help="estuaries at the same time (default: %(default)s)")
    parser.add_argument("--set", action="append", default=[], metavar="NAME=VALUE",
                        help="a notebook parameter for every estuary, e.g. oldest_year=2019")
    parser.add_argument("--kernel", default="python3", help="Jupyter kernel (default: %(default)s)")
    parser.add_argument("--dry-run", action="store_true",
                        help="print the values each notebook would get, run nothing")
    args = parser.parse_args(argv)
    if args.site and not args.box:
        parser.error("--site needs --box WEST SOUTH EAST NORTH")
    if args.download and (args.cap <= 0 or not args.account):
        parser.error("--download needs --cap and --account (or $MAREA_OPENEO_ACCOUNT)")

    runs = plan_runs(args)
    if args.dry_run:
        for site, stage_runs in runs:
            for stage, values in stage_runs:
                print(f"{site} {stage}: {json.dumps(values)}")
        return 0

    if args.account:
        os.environ["MAREA_OPENEO_ACCOUNT"] = args.account   # inherited by every notebook kernel
    out_dir = CODE_DIR / args.out                             # an absolute --out stays as it is
    out_dir.mkdir(parents=True, exist_ok=True)
    status_path = out_dir / "STATUS"
    mode = f"downloading, cap {args.cap:g} credits" if args.download else "download plans only"
    note(status_path, f"start: {len(runs)} estuaries, stage {args.stage}, {args.parallel} at a time, {mode}")
    failed = []
    with ProcessPoolExecutor(max_workers=max(1, args.parallel)) as pool:
        futures = {pool.submit(run_estuary, site, stage_runs, str(out_dir), args.kernel,
                               str(status_path)): site for site, stage_runs in runs}
        for future in as_completed(futures):
            site = futures[future]
            if any(outcome != "ok" for _, outcome in future.result()):
                failed.append(site)
    note(status_path, f"end: {len(runs) - len(failed)} ok, {len(failed)} failed {' '.join(sorted(failed))}"
         .rstrip())
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
