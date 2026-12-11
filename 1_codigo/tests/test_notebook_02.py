"""Notebook 02: one parameters cell, lower-case parameters never reassigned, and the 20 sections in order."""
import ast
import json
from pathlib import Path

NOTEBOOK = Path(__file__).resolve().parents[1] / "notebooks" / "02_marea_map.ipynb"
SECTIONS = ["1 Parámetros", "2 Preparación", "3 Zona de estudio", "4 El cubo de datos", "5 Umbral de agua",
            "6 Cribado de escenas", "7 Frecuencia de agua y píxeles intermareales", "8 Marea en la bocana",
            "9 Hora de paso y marea de cada escena", "10 Registro de miradas mojadas y secas",
            "11 Bocana, distancia y tramos", "12 Retardo de cada tramo", "13 Retardo de cada píxel",
            "14 Cota V0 y regla de calidad", "15 Lectura en NDWI = 0 (MAREA-0)", "16 Limpieza de la máscara",
            "17 Alturas sobre el NMMA", "18 Productos", "19 Vistas rápidas", "20 Procedencia"]
REQUIRED = {"site", "west", "south", "east", "north", "stores_root", "maps_root", "tide_model_dir",
            "gauges_dir", "gauge", "min_scenes", "max_delay_min", "threads"}


def cells():
    with open(NOTEBOOK, encoding="utf-8") as handle:
        return json.load(handle)["cells"]


def parameters():
    first = cells()[0]
    assert first["cell_type"] == "code" and "parameters" in first["metadata"].get("tags", [])
    tree = ast.parse("".join(first["source"]))
    names = {}
    for node in tree.body:
        assert isinstance(node, ast.Assign) and len(node.targets) == 1, "one plain assignment per line"
        names[node.targets[0].id] = ast.literal_eval(node.value)
    return names


def test_first_cell_holds_every_parameter_in_lower_case_with_a_comment():
    names = parameters()
    assert REQUIRED <= set(names) and all(name == name.lower() for name in names)
    assert names["stores_root"] == "data/stores" and names["maps_root"] == "data/maps"
    assert (names["min_scenes"], names["max_delay_min"], names["threads"]) == (40, 180, 3)
    for line in "".join(cells()[0]["source"]).splitlines():
        if "=" in line and not line.startswith("#"):
            assert "#" in line, f"no comment: {line}"


def test_no_later_cell_assigns_a_parameter():
    names = set(parameters())
    for cell in cells()[1:]:
        if cell["cell_type"] != "code":
            continue
        for node in ast.walk(ast.parse("".join(cell["source"]))):
            targets = []
            if isinstance(node, (ast.Assign, ast.AugAssign, ast.AnnAssign)):
                targets = node.targets if isinstance(node, ast.Assign) else [node.target]
            elif isinstance(node, (ast.For, ast.comprehension)):
                targets = [node.target]
            for target in targets:
                for leaf in ast.walk(target):
                    assert not (isinstance(leaf, ast.Name) and leaf.id in names), f"{leaf.id} reassigned"


def test_the_twenty_sections_in_order():
    titles = []
    for cell in cells():
        if cell["cell_type"] == "markdown":
            titles += [line.lstrip("#").strip() for line in "".join(cell["source"]).splitlines()
                       if line.startswith("## ")]
    assert titles == SECTIONS


def test_threads_are_set_before_numpy():
    sources = ["".join(cell["source"]) for cell in cells() if cell["cell_type"] == "code"]
    first_numpy = next(i for i, source in enumerate(sources) if "import numpy" in source)
    first_threads = next(i for i, source in enumerate(sources) if "OMP_NUM_THREADS" in source)
    assert first_threads < first_numpy


def test_run_campaign_reads_the_parameters():
    import importlib.util

    script = NOTEBOOK.parents[1] / "scripts" / "run_campaign.py"
    spec = importlib.util.spec_from_file_location("run_campaign", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    assert module.notebook_parameters(NOTEBOOK) == parameters()
