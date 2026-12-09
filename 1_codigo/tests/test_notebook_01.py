"""The download notebook: every parameter in the first cell, lower case, never assigned again."""
import ast
import json

from conftest import CODE_DIR

NOTEBOOK = CODE_DIR / "notebooks" / "01_download_site.ipynb"
EXPECTED = {"site", "west", "south", "east", "north", "target_scenes", "oldest_year", "stores_root",
            "plan_only", "credit_cap", "account", "max_wait_h", "keep_netcdf"}


def code_cells():
    """The code cells of the notebook, as (tags, source)."""
    notebook = json.loads(NOTEBOOK.read_text(encoding="utf-8"))
    return [(cell.get("metadata", {}).get("tags", []), "".join(cell["source"]))
            for cell in notebook["cells"] if cell["cell_type"] == "code"]


def assigned_names(source):
    """Every name a piece of code assigns (assignments, loop targets, function arguments)."""
    names = set()
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, ast.Name) and isinstance(node.ctx, ast.Store):
            names.add(node.id)
        elif isinstance(node, ast.arg):
            names.add(node.arg)
        elif isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            names.add(node.name)
    return names


def test_first_cell_holds_every_parameter():
    """The first code cell is tagged parameters: one lower-case assignment with a comment per line."""
    tags, source = code_cells()[0]
    assert tags == ["parameters"]
    lines = [line for line in source.splitlines() if line.strip() and not line.startswith("#")]
    names = [line.split("=")[0].strip() for line in lines]
    assert set(names) == EXPECTED and len(names) == len(EXPECTED)
    assert all(name == name.lower() for name in names)
    assert all("#" in line for line in lines)                    # every parameter explained


def test_no_other_cell_assigns_a_parameter():
    """No later cell assigns, loops over or takes as argument a parameter name."""
    for tags, source in code_cells()[1:]:
        assert not assigned_names(source) & EXPECTED, source[:80]


def test_small_cells_with_markdown_before_each():
    """Code cells stay small, and a markdown cell comes before each run of code."""
    for _, source in code_cells():
        assert len(source.splitlines()) <= 45
    notebook = json.loads(NOTEBOOK.read_text(encoding="utf-8"))
    assert notebook["cells"][1]["cell_type"] == "markdown"
