"""run_campaign.py: list parsing, refusals, dry runs and the injected-parameters cell."""
import json
import subprocess
import sys

import pytest

from conftest import CODE_DIR

sys.path.insert(0, str(CODE_DIR / "scripts"))
import run_campaign  # noqa: E402

SCRIPT = CODE_DIR / "scripts" / "run_campaign.py"


def run(*arguments):
    """Run the script; (exit code, stdout + stderr)."""
    done = subprocess.run([sys.executable, "-X", "utf8", str(SCRIPT), *arguments],
                          capture_output=True, text=True, cwd=str(CODE_DIR))
    return done.returncode, done.stdout + done.stderr


def test_dry_run_one_site():
    """One estuary, plan only: the download notebook gets the box, stores_root and plan_only."""
    code, output = run("--site", "noia", "--box", "-8.99", "42.735", "-8.85", "42.85", "--dry-run")
    assert code == 0
    values = json.loads(output.split("noia download: ", 1)[1].splitlines()[0])
    assert values == {"site": "noia", "west": -8.99, "south": 42.735, "east": -8.85, "north": 42.85,
                      "stores_root": "data/stores", "plan_only": True, "credit_cap": 0.0,
                      "account": ""}


def test_dry_run_list_with_set():
    """The example list: three estuaries, info never passed, --set applied to every one."""
    code, output = run("--sites", "estuaries/example.json", "--set", "oldest_year=2019",
                       "--dry-run")
    assert code == 0
    lines = [line for line in output.splitlines() if " download: " in line]
    assert [line.split()[0] for line in lines] == ["noia", "ortigueira", "ferrol"]
    for line in lines:
        values = json.loads(line.split(" download: ", 1)[1])
        assert values["oldest_year"] == 2019 and "info" not in values


def test_csv_list(tmp_path):
    """A CSV list with a per-estuary parameter column."""
    path = tmp_path / "list.csv"
    path.write_text("site,west,south,east,north,target_scenes\nnoia,-8.99,42.735,-8.85,42.85,90\n")
    code, output = run("--sites", str(path), "--dry-run")
    assert code == 0 and '"target_scenes": 90' in output


def test_refusals(tmp_path):
    """Unknown keys, unknown --set names, a download without cap, the map without its notebook."""
    path = tmp_path / "list.json"
    path.write_text(json.dumps({"estuaries": [{"site": "x", "west": 0, "south": 0, "east": 1,
                                               "north": 1, "colour": "blue"}]}))
    code, output = run("--sites", str(path), "--dry-run")
    assert code != 0 and "colour" in output
    code, output = run("--site", "x", "--box", "0", "0", "1", "1", "--set", "nonsense=1", "--dry-run")
    assert code != 0 and "nonsense" in output
    code, output = run("--site", "x", "--box", "0", "0", "1", "1", "--set", "account=a", "--dry-run")
    assert code != 0 and "MAREA_OPENEO_ACCOUNT" in output
    code, output = run("--site", "x", "--box", "0", "0", "1", "1", "--download")
    assert code != 0 and "--cap" in output
    if not run_campaign.NOTEBOOKS["map"].is_file():
        code, output = run("--site", "x", "--box", "0", "0", "1", "1", "--stage", "map", "--dry-run")
        assert code != 0 and "02_marea_map.ipynb" in output


def test_injected_cell_like_papermill():
    """The injected cell sits right after the parameters cell, tagged injected-parameters, and
    running both cells gives the new values (a second injection replaces the first)."""
    notebook = json.loads(run_campaign.NOTEBOOKS["download"].read_text(encoding="utf-8"))
    values = {"site": "ferrol", "west": -8.33, "plan_only": False, "stores_root": "/x/y"}
    injected = run_campaign.inject_parameters(run_campaign.inject_parameters(notebook, {"site": "a"}),
                                              values)
    tags = [cell.get("metadata", {}).get("tags", []) for cell in injected["cells"]]
    assert tags.count(["injected-parameters"]) == 1
    position = tags.index(["parameters"])
    assert tags[position + 1] == ["injected-parameters"]
    namespace = {}
    exec("".join(injected["cells"][position]["source"]), namespace)
    exec(injected["cells"][position + 1]["source"], namespace)
    assert {name: namespace[name] for name in values} == values
    assert namespace["target_scenes"] == 130                   # defaults stay


def test_papermill_injects_the_same_values():
    """With papermill installed, its injected cell sets the same values as ours."""
    papermill_parameterize = pytest.importorskip("papermill.parameterize")
    import nbformat

    notebook = nbformat.read(str(run_campaign.NOTEBOOKS["download"]), as_version=4)
    values = {"site": "ferrol", "west": -8.33, "plan_only": False}
    theirs = papermill_parameterize.parameterize_notebook(notebook, values)
    cell = next(c for c in theirs.cells if "injected-parameters" in c.metadata.get("tags", []))
    namespace = {}
    exec(cell.source, namespace)
    assert {name: namespace[name] for name in values} == values
