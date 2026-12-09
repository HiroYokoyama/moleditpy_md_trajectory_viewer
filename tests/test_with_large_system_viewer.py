"""End to end with the real Large System Viewer (a sibling checkout, 0.6.0 or later).

Both plugins are initialised on one fake main window, exactly as MoleditPy would, and
the trajectory goes through the documented API only.  The host's own functions are
replaced, as in the Large System Viewer's tests.  Skipped when the viewer is not
checked out beside this repository (CI clones it).
"""

import shutil
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("PySide6")
pytest.importorskip("rdkit")

from _helpers import data, reference

_ROOT = Path(__file__).resolve().parents[1]
_LSV = next(
    (
        p
        for p in (
            _ROOT.parent / "moleditpy_large_system_viewer",
            _ROOT / "moleditpy_large_system_viewer",
        )
        if (p / "large_system_viewer" / "api.py").exists()
    ),
    None,
)
if _LSV is None:
    pytest.skip(
        "Large System Viewer 0.6.0+ is not checked out beside this repository",
        allow_module_level=True,
    )
sys.path.insert(0, str(_LSV))

import large_system_viewer as lsv
from large_system_viewer import formats, host, settings

import md_trajectory_viewer as mtv
from md_trajectory_viewer import opener


class FakeUI:
    def __init__(self):
        self.warnings, self.statuses = [], []

    def warn(self, text):
        self.warnings.append(text)

    def status(self, text):
        self.statuses.append(text)

    def pick_structure(self, trajectory, n_atoms):
        return None

    def choose_files(self, current=None):
        return None


@pytest.fixture
def app(qapp, monkeypatch, tmp_path):
    """Both plugins initialised on one main window; host calls replaced."""
    loaded = []
    for name, fn in {
        "current_style": lambda _mw: "ball_and_stick",
        "set_style": lambda _mw, s: None,
        "check_unsaved": lambda _mw: True,
        "is_headless": lambda: True,
        "clear_document": lambda _mw: None,
        "load_molecule": lambda _mw, m: loaded.append(m),
        "finish_file": lambda _mw, p: None,
        "enter_viewer_mode": lambda _mw, features=False: None,
        "set_picking_positions": lambda _mw, p: None,
        "set_interaction_enabled": lambda _mw, e: None,
        "redraw": lambda _mw: None,
        "store_positions": lambda _mw, mol, p: None,
        "install_molecule_hook": lambda _mw, cb: None,
        "install_export_guard": lambda _mw, cb: None,
        "reset_view": lambda _mw: None,
    }.items():
        monkeypatch.setattr(host, name, fn)
    monkeypatch.setattr(settings, "load", lambda path=None: dict(settings.DEFAULTS))
    monkeypatch.setattr(settings, "save", lambda values, path=None: None)

    mw = SimpleNamespace()
    registered = {"openers": {}, "drops": []}
    context = SimpleNamespace(
        get_main_window=lambda: mw,
        show_status_message=lambda *a: None,
        register_3d_style=lambda *a: None,
        register_file_opener=lambda ext, cb, priority=0: (
            registered["openers"].setdefault(ext, []).append(cb)
        ),
        register_drop_handler=lambda cb, priority=0: registered["drops"].append(cb),
        add_menu_action=lambda *a, **k: None,
        register_save_handler=lambda cb: registered.__setitem__("save", cb),
        register_load_handler=lambda cb: registered.__setitem__("load", cb),
        register_document_reset_handler=lambda cb: None,
    )
    # The reader plugin may load before the viewer: the shared table survives.
    mtv.initialize(context)
    lsv.initialize(context)
    controller = mw._large_system_viewer_controller
    monkeypatch.setattr(controller, "show_panel", lambda auto=False: None)
    monkeypatch.setattr(controller, "_render", lambda *a, **k: None)
    monkeypatch.setattr(controller, "_reset_view_later", lambda: None)
    monkeypatch.setattr(controller, "_sync_panel", lambda: None)
    monkeypatch.setattr(controller, "_later", lambda fn, delay_ms=0: None)
    errors = []
    monkeypatch.setattr(controller, "_error", errors.append)
    ui = FakeUI()
    handler = opener.Opener(context, ui)
    yield SimpleNamespace(
        mw=mw,
        controller=controller,
        handler=handler,
        ui=ui,
        errors=errors,
        loaded=loaded,
        registered=registered,
        dir=tmp_path,
    )
    controller.shutdown()


def _run_dir(tmp_path, ext):
    shutil.copy(data("water300.gro"), tmp_path / "md.gro")
    shutil.copy(data("water300" + ext), tmp_path / ("md" + ext))
    return tmp_path / "md.gro", tmp_path / ("md" + ext)


def test_readers_are_visible_to_the_viewer(app):
    assert app.mw.moleditpy_trajectory.trajectory_extensions() == [
        ".dcd",
        ".trr",
        ".xtc",
    ]
    assert set(app.registered["openers"]) == {".xtc", ".trr", ".dcd"} | set(
        lsv.EXTENSIONS
    )


@pytest.mark.parametrize(
    "ext, key", [(".xtc", "xtc"), (".trr", "trr"), (".dcd", "dcd")]
)
def test_viewer_reads_frames_through_the_registered_reader(app, ext, key):
    ref = reference()
    gro, traj = _run_dir(app.dir, ext)
    reader = app.mw.moleditpy_trajectory_readers[ext]
    system, frames = formats.open_with_trajectory(str(gro), str(traj), reader)
    try:
        assert system.n_atoms == frames.n_atoms == 300 and frames.n_frames == 6
        assert system.resnames[-1].strip() == "SOL"
        for i in (0, 5):
            positions, box = frames.read_frame(i)
            np.testing.assert_allclose(positions, ref[f"{key}_x"][i], atol=1e-4)
            np.testing.assert_allclose(box, ref[f"{key}_box"][i], atol=1e-4)
    finally:
        frames.close()


def test_open_file_shows_the_trajectory_and_publishes(app):
    gro, xtc = _run_dir(app.dir, ".xtc")
    seen = []
    app.mw.moleditpy_trajectory.subscribe(seen.append)

    assert app.handler.open_file(str(xtc)) is True
    assert not app.errors and not app.ui.warnings
    s = app.controller.session
    assert s.path == str(gro) and s.trajectory_path == str(xtc) and s.n_frames == 6
    assert app.ui.statuses == ["md.xtc with md.gro"]

    info = app.mw.moleditpy_trajectory.current()
    assert info["topology"] == str(gro) and info["trajectory"] == str(xtc)
    assert (info["n_atoms"], info["n_frames"], info["frame"]) == (300, 6, 0)
    assert info["time_ps"] == 0.0 and info["mode"] == "hybrid"
    assert seen[-1] == info

    app.controller.step(2)
    assert seen[-1]["frame"] == 2 and seen[-1]["time_ps"] == pytest.approx(400.0)
    # Keeping molecules whole moves split waters by whole box vectors only.
    shown = app.controller.session.positions()
    raw, box = reference()["xtc_x"][2], reference()["xtc_box"][2]
    shift = (shown - raw) @ np.linalg.inv(box)
    np.testing.assert_allclose(shift, np.round(shift), atol=1e-4)
    assert np.abs(np.round(shift)).sum() > 0

    app.controller.set_value("whole_molecules", False)
    np.testing.assert_allclose(app.controller.session.positions(), raw, atol=1e-4)
    mol = app.loaded[0]
    assert '"frame": 2' in mol.GetProp("moleditpy_trajectory")


def test_open_with_a_start_frame(app):
    gro, trr = _run_dir(app.dir, ".trr")
    assert app.handler.open_pair(str(gro), str(trr), frame=4)
    assert app.mw.moleditpy_trajectory.current()["frame"] == 4


def test_project_round_trip_reopens_the_trajectory(app):
    gro, dcd = _run_dir(app.dir, ".dcd")
    app.handler.open_pair(str(gro), str(dcd), frame=3)
    state = app.registered["save"]()
    assert state["trajectory"] == str(dcd) and state["frame"] == 3

    mol = app.loaded[0]
    app.controller.document_reset()
    assert app.mw.moleditpy_trajectory.current() is None
    app.registered["load"](state)
    app.controller.on_new_molecule(mol)
    s = app.controller.session
    assert s is not None and s.trajectory_path == str(dcd) and s.index == 3


def test_wrong_structure_is_refused_before_the_viewer(app):
    _gro, xtc = _run_dir(app.dir, ".xtc")
    tiny = shutil.copy(data("tiny3.gro"), app.dir / "tiny.gro")
    assert app.handler.open_pair(str(tiny), str(xtc)) is False
    assert "300 atoms per frame" in app.ui.warnings[0]
    assert app.controller.session is None


def test_viewer_reports_a_broken_trajectory(app):
    gro, xtc = _run_dir(app.dir, ".xtc")
    raw = bytearray(xtc.read_bytes())
    raw[200:400] = b"\xff" * 200  # corrupt the first frame's coordinates
    xtc.write_bytes(bytes(raw))
    assert app.handler.open_pair(str(gro), str(xtc)) is False
    assert app.errors and "corrupt" in app.errors[0]
