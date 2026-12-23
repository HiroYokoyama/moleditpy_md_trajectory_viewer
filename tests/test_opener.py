"""The open flow against a fake Large System Viewer hub and a fake user interface."""

import shutil
from types import SimpleNamespace

import pytest

pytest.importorskip("numpy")

from _helpers import data, write_gro

from md_trajectory_viewer import opener, topology


class FakeHub:
    api_version = 1

    def __init__(self, result=True, current=None):
        self.result = result
        self.info = current
        self.opened = []

    def current(self):
        return self.info

    def open(self, structure, trajectory=None, frame=0):
        self.opened.append((structure, trajectory, frame))
        if isinstance(self.result, Exception):
            raise self.result
        return self.result


class FakeUI:
    def __init__(self, pick=None, choose=None):
        self.warnings = []
        self.statuses = []
        self.pick = pick
        self.choose = choose
        self.picked_for = []

    def warn(self, text):
        self.warnings.append(text)

    def status(self, text):
        self.statuses.append(text)

    def pick_structure(self, trajectory, n_atoms):
        self.picked_for.append((trajectory, n_atoms))
        return self.pick

    def choose_files(self, current=None):
        self.chosen_with = current
        return self.choose


@pytest.fixture
def run_dir(tmp_path):
    shutil.copy(data("water300.xtc"), tmp_path / "md.xtc")
    shutil.copy(data("water300.gro"), tmp_path / "md.gro")
    return tmp_path


def make(hub=None, ui=None):
    mw = SimpleNamespace()
    if hub is not None:
        mw.moleditpy_trajectory = hub
    context = SimpleNamespace(get_main_window=lambda: mw)
    ui = ui or FakeUI()
    return opener.Opener(context, ui), mw, ui


# ------------------------------------------------------------- registration


def test_register_readers_creates_and_keeps_other_entries():
    mw = SimpleNamespace()
    table = opener.register_readers(mw)
    assert table is mw.moleditpy_trajectory_readers
    assert set(table) == {".xtc", ".trr", ".dcd"}
    other = object()
    mw.moleditpy_trajectory_readers = {".nc": other, ".xtc": "replaced"}
    opener.register_readers(mw)
    assert mw.moleditpy_trajectory_readers[".nc"] is other
    assert mw.moleditpy_trajectory_readers[".xtc"] is topology.READERS[".xtc"]


def test_registered_readers_follow_the_api_contract():
    """reader(path, n_atoms) -> n_frames, n_atoms, read_frame, title, time, close."""
    table = opener.register_readers(SimpleNamespace())
    for ext in (".xtc", ".trr", ".dcd"):
        source = table[ext](data("water300" + ext), 300)
        positions, box = source.read_frame(source.n_frames - 1)
        assert positions.shape == (source.n_atoms, 3) == (300, 3)
        assert box is None or box.shape == (3, 3)
        assert isinstance(source.title(0), str)
        assert source.time(0) is None or isinstance(source.time(0), float)
        source.close()


def test_viewer_hub_requires_api_version():
    mw = SimpleNamespace(moleditpy_trajectory=SimpleNamespace(api_version=0))
    assert opener.viewer_hub(mw) is None
    mw.moleditpy_trajectory = SimpleNamespace()
    assert opener.viewer_hub(mw) is None
    mw.moleditpy_trajectory = FakeHub()
    assert opener.viewer_hub(mw) is mw.moleditpy_trajectory


# ------------------------------------------------------------- open_file


def test_without_viewer_warns_and_handles(run_dir):
    op, _mw, ui = make()
    assert op.open_file(str(run_dir / "md.xtc")) is True
    assert "Large System Viewer" in ui.warnings[0]


def test_finds_structure_and_opens(run_dir):
    hub = FakeHub()
    op, _mw, ui = make(hub)
    assert op.open_file(str(run_dir / "md.xtc")) is True
    assert hub.opened == [(str(run_dir / "md.gro"), str(run_dir / "md.xtc"), 0)]
    assert ui.statuses == ["md.xtc with md.gro"] and not ui.warnings


def test_prefers_the_open_structure(run_dir, tmp_path_factory):
    other = tmp_path_factory.mktemp("o") / "open.gro"
    shutil.copy(data("water300.gro"), other)
    hub = FakeHub(current={"topology": str(other)})
    op, _mw, _ui = make(hub)
    traj = shutil.copy(run_dir / "md.xtc", run_dir / "traj.xtc")
    op.open_file(str(traj))
    assert hub.opened[0][0] == str(other)


def test_asks_when_nothing_matches(tmp_path):
    shutil.copy(data("water300.xtc"), tmp_path / "md.xtc")
    picked = shutil.copy(data("water300.gro"), tmp_path / "x.dat")  # not a .gro name
    write_gro(tmp_path / "small.gro", 3)
    hub = FakeHub()
    op, _mw, ui = make(hub, FakeUI(pick=str(picked)))
    # The picked file is checked again; a .dat file is not a structure file.
    assert op.open_file(str(tmp_path / "md.xtc")) is True
    assert ui.picked_for == [(str(tmp_path / "md.xtc"), 300)]
    assert hub.opened == [] and "not a supported structure" in ui.warnings[0]


def test_cancelled_pick_does_nothing(tmp_path):
    shutil.copy(data("water300.xtc"), tmp_path / "md.xtc")
    hub = FakeHub()
    op, _mw, ui = make(hub, FakeUI(pick=None))
    assert op.open_file(str(tmp_path / "md.xtc")) is True
    assert hub.opened == [] and ui.warnings == []


def test_unreadable_trajectory_warns(tmp_path):
    bad = tmp_path / "bad.xtc"
    bad.write_bytes(b"garbage!" * 10)
    op, _mw, ui = make(FakeHub())
    assert op.open_file(str(bad)) is True
    assert "Cannot read bad.xtc" in ui.warnings[0]


def test_other_extensions_are_declined(run_dir):
    hub = FakeHub()
    op, _mw, ui = make(hub)
    assert op.open_file(str(run_dir / "md.gro")) is False
    assert op.drop(str(run_dir / "md.gro")) is False
    assert hub.opened == [] and ui.warnings == []


def test_drop_opens_trajectories(run_dir):
    hub = FakeHub()
    op, _mw, _ui = make(hub)
    assert op.drop(str(run_dir / "md.xtc")) is True
    assert len(hub.opened) == 1


# ------------------------------------------------------------- open_pair


def test_open_pair_checks_atom_counts(run_dir):
    small = write_gro(run_dir / "small.gro", 9)
    hub = FakeHub()
    op, _mw, ui = make(hub)
    assert op.open_pair(small, str(run_dir / "md.xtc")) is False
    assert "300 atoms per frame" in ui.warnings[0] and "has 9" in ui.warnings[0]
    assert hub.opened == []


def test_open_pair_passes_frame_and_reports(run_dir):
    hub = FakeHub()
    op, mw, _ui = make(hub)
    assert op.open_pair(str(run_dir / "md.gro"), str(run_dir / "md.xtc"), frame=3)
    assert hub.opened[0][2] == 3
    assert ".xtc" in mw.moleditpy_trajectory_readers  # registered before opening


def test_open_pair_viewer_declines(run_dir):
    hub = FakeHub(result=False)
    op, _mw, ui = make(hub)
    assert op.open_pair(str(run_dir / "md.gro"), str(run_dir / "md.xtc")) is False
    assert ui.statuses == []


def test_open_pair_viewer_raises(run_dir):
    hub = FakeHub(result=RuntimeError("boom"))
    op, _mw, ui = make(hub)
    assert op.open_pair(str(run_dir / "md.gro"), str(run_dir / "md.xtc")) is False
    assert "boom" in ui.warnings[0]


def test_open_pair_missing_file(run_dir):
    op, _mw, ui = make(FakeHub())
    assert op.open_pair(str(run_dir / "gone.gro"), str(run_dir / "md.xtc")) is False
    assert ui.warnings


def test_current_structure_tolerates_bad_hubs():
    class Broken(FakeHub):
        def current(self):
            raise RuntimeError("x")

    op, _mw, _ui = make(Broken())
    assert op.current_structure() is None
    op, _mw, _ui = make(FakeHub(current="not a dict"))
    assert op.current_structure() is None
    op, _mw, _ui = make()
    assert op.current_structure() is None


# ------------------------------------------------------------- dialog entry


def test_show_dialog(run_dir):
    hub = FakeHub(current={"topology": str(run_dir / "md.gro")})
    ui = FakeUI(choose=(str(run_dir / "md.gro"), str(run_dir / "md.xtc")))
    op, _mw, ui = make(hub, ui)
    assert op.show_dialog() is True
    assert ui.chosen_with == str(run_dir / "md.gro")
    assert hub.opened[0][:2] == (str(run_dir / "md.gro"), str(run_dir / "md.xtc"))


def test_show_dialog_cancel_and_no_viewer():
    op, _mw, ui = make(FakeHub(), FakeUI(choose=None))
    assert op.show_dialog() is False
    op, _mw, ui = make()
    assert op.show_dialog() is False and ui.warnings


def test_default_ui_is_qt(monkeypatch):
    pytest.importorskip("PySide6")
    op = opener.Opener(SimpleNamespace(get_main_window=lambda: None))
    from md_trajectory_viewer.dialog import QtUI

    assert isinstance(op.ui, QtUI) and op.ui is op.ui
