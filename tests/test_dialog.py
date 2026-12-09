"""The Open Trajectory dialog and the Qt user interface (offscreen)."""

import os
import shutil
from types import SimpleNamespace

import pytest

pytest.importorskip("numpy")
pytest.importorskip("PySide6")

from _helpers import data, write_gro

from md_trajectory_viewer import dialog


@pytest.fixture
def run_dir(tmp_path):
    shutil.copy(data("water300.xtc"), tmp_path / "md.xtc")
    shutil.copy(data("water300.gro"), tmp_path / "md.gro")
    return tmp_path


def _open_enabled(d):
    return d.buttons.button(dialog.QDialogButtonBox.StandardButton.Open).isEnabled()


def test_describe_pair(run_dir):
    text, ok = dialog.describe_pair(str(run_dir / "md.gro"), str(run_dir / "md.xtc"))
    assert ok and "Structure: 300 atoms" in text
    assert "GROMACS XTC, 300 atoms per frame" in text
    small = write_gro(run_dir / "s.gro", 4)
    text, ok = dialog.describe_pair(small, str(run_dir / "md.xtc"))
    assert not ok and "differ" in text
    text, ok = dialog.describe_pair("", "")
    assert (text, ok) == ("", False)
    bad = run_dir / "bad.xtc"
    bad.write_bytes(b"x" * 64)
    text, ok = dialog.describe_pair(str(run_dir / "md.gro"), str(bad))
    assert not ok and "Trajectory:" in text


def test_open_button_follows_the_files(qapp, run_dir):
    d = dialog.OpenDialog()
    assert not _open_enabled(d)
    d.trajectory_edit.setText(str(run_dir / "md.xtc"))
    assert not _open_enabled(d)
    d.structure_edit.setText(str(run_dir / "md.gro"))
    assert _open_enabled(d)
    assert "300 atoms" in d.info.text()
    d.structure_edit.setText(str(run_dir / "missing.gro"))
    assert not _open_enabled(d)
    d.deleteLater()


def test_fill_structure_finds_the_match(qapp, run_dir):
    d = dialog.OpenDialog(trajectory=str(run_dir / "md.xtc"))
    d.fill_structure()
    assert d.paths() == (str(run_dir / "md.gro"), str(run_dir / "md.xtc"))
    assert _open_enabled(d)
    # A structure typed by the user is never replaced.
    d.structure_edit.setText("mine.gro")
    d.fill_structure()
    assert d.paths()[0] == "mine.gro"
    d.deleteLater()


def test_fill_structure_ignores_bad_trajectories(qapp, tmp_path):
    bad = tmp_path / "bad.xtc"
    bad.write_bytes(b"x" * 64)
    d = dialog.OpenDialog(trajectory=str(bad))
    d.fill_structure()
    assert d.paths()[0] == ""
    d.deleteLater()


def test_browse_buttons(qapp, run_dir, monkeypatch):
    d = dialog.OpenDialog()
    answers = iter(
        [(str(run_dir / "md.xtc"), ""), ("", ""), (str(run_dir / "md.gro"), "")]
    )
    monkeypatch.setattr(
        dialog.QFileDialog, "getOpenFileName", lambda *a, **k: next(answers)
    )
    d._browse_trajectory()  # fills the structure as well
    assert d.paths() == (str(run_dir / "md.gro"), str(run_dir / "md.xtc"))
    d._browse_structure()  # cancelled: unchanged
    assert d.paths()[0] == str(run_dir / "md.gro")
    d.structure_edit.setText("")
    d._browse_structure()
    assert d.paths()[0] == str(run_dir / "md.gro")
    assert d._start_dir() == str(run_dir)
    d.deleteLater()


def test_note_is_shown(qapp):
    d = dialog.OpenDialog(note="Choose the GRO file")
    labels = [w.text() for w in d.findChildren(dialog.QLabel)]
    assert "Choose the GRO file" in labels
    d.deleteLater()


def test_initial_paths_use_native_separators(qapp, run_dir):
    gro, xtc = run_dir / "md.gro", run_dir / "md.xtc"
    mixed = str(xtc).replace(os.sep, "/")
    d = dialog.OpenDialog(structure=str(gro), trajectory=mixed)
    assert d.trajectory_edit.text() == os.path.normpath(mixed)
    assert d.paths() == (str(gro), os.path.normpath(mixed))
    assert dialog.OpenDialog().structure_edit.text() == ""
    d.deleteLater()


@pytest.fixture
def ui(qapp, monkeypatch):
    shown = []
    context = SimpleNamespace(
        get_main_window=lambda: None,
        show_status_message=lambda text, timeout: shown.append((text, timeout)),
    )
    monkeypatch.setattr(
        dialog.QMessageBox, "warning", lambda parent, title, text: shown.append(text)
    )
    return dialog.QtUI(context), shown


def test_qtui_warn_and_status(ui):
    qt, shown = ui
    qt.warn("careful")
    qt.status("done")
    assert shown == ["careful", ("done", 5000)]


def test_qtui_status_without_host_support(qapp):
    qt = dialog.QtUI(SimpleNamespace(get_main_window=lambda: None))
    qt.status("no status bar")  # does not raise


def test_qtui_dialog_results(ui, run_dir, monkeypatch):
    qt, _shown = ui
    seen = []

    def accept(self):
        seen.append(self)
        self.structure_edit.setText(str(run_dir / "md.gro"))
        return dialog.QDialog.DialogCode.Accepted

    monkeypatch.setattr(dialog.OpenDialog, "exec", accept)
    assert qt.pick_structure(str(run_dir / "md.xtc"), 300) == str(run_dir / "md.gro")
    assert seen[0].paths()[1] == str(run_dir / "md.xtc")
    assert qt.choose_files(str(run_dir / "md.gro")) == (
        str(run_dir / "md.gro"),
        "",
    )

    monkeypatch.setattr(
        dialog.OpenDialog, "exec", lambda self: dialog.QDialog.DialogCode.Rejected
    )
    assert qt.pick_structure(str(run_dir / "md.xtc"), 300) is None
    assert qt.choose_files() is None
