"""Registry metadata and initialize(), read and run without the host."""

import ast
import re
from pathlib import Path
from types import SimpleNamespace

import pytest

INIT = Path(__file__).resolve().parents[1] / "md_trajectory_viewer" / "__init__.py"


def _constants():
    tree = ast.parse(INIT.read_text(encoding="utf-8"))
    out = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1:
            target = node.targets[0]
            if isinstance(target, ast.Name) and target.id.startswith("PLUGIN_"):
                out[target.id] = ast.literal_eval(node.value)
    return out


def test_required_metadata():
    c = _constants()
    assert c["PLUGIN_NAME"] == "MD Trajectory Viewer"
    assert re.fullmatch(r"\d+\.\d+\.\d+", c["PLUGIN_VERSION"])
    assert c["PLUGIN_AUTHOR"] == "HiroYokoyama"
    assert c["PLUGIN_CATEGORY"] == "Visualization"
    assert c["PLUGIN_SUPPORTED_MOLEDITPY_VERSION"] == ">=5.0.0, <6.0.0"
    assert c["PLUGIN_LICENSE"] == "LGPL-3.0-or-later"
    assert c["PLUGIN_DEPENDENCIES"] == []
    assert c["PLUGIN_OPTIONAL_DEPENDENCIES"] == []
    assert "MD" in c["PLUGIN_TAGS"]
    assert "Large System Viewer" in c["PLUGIN_DESCRIPTION"]


def test_package_name_matches_plugin_name():
    c = _constants()
    assert c["PLUGIN_NAME"].lower().replace(" ", "_") == INIT.parent.name


def test_no_run_function():
    """A module-level run() would add a Plugins-menu entry; the MD menu is used."""
    tree = ast.parse(INIT.read_text(encoding="utf-8"))
    names = {n.name for n in tree.body if isinstance(n, ast.FunctionDef)}
    assert "run" not in names and "initialize" in names


def test_package_imports_without_qt_or_numpy():
    """The host imports the package before calling initialize(); keep it light."""
    tree = ast.parse(INIT.read_text(encoding="utf-8"))
    top_imports = [n for n in tree.body if isinstance(n, (ast.Import, ast.ImportFrom))]
    assert top_imports == []


def test_initialize_registers_everything():
    pytest.importorskip("numpy")
    import md_trajectory_viewer as plugin

    calls = {"openers": [], "drops": [], "menus": []}
    mw = SimpleNamespace()
    context = SimpleNamespace(
        get_main_window=lambda: mw,
        register_file_opener=lambda ext, cb, priority=0: calls["openers"].append(
            (ext, priority)
        ),
        register_drop_handler=lambda cb, priority=0: calls["drops"].append(priority),
        add_menu_action=lambda path, cb, text=None: calls["menus"].append((path, text)),
    )
    plugin.initialize(context)
    assert calls["openers"] == [(".xtc", 10), (".trr", 10), (".dcd", 10)]
    assert calls["drops"] == [10]
    assert calls["menus"] == [("MD/Open Trajectory...", "Open Trajectory...")]
    assert set(mw.moleditpy_trajectory_readers) == {".xtc", ".trr", ".dcd"}
    plugin.initialize(context)  # plugin reload: registering again is harmless
    assert set(mw.moleditpy_trajectory_readers) == {".xtc", ".trr", ".dcd"}
