"""The Open Trajectory dialog and the Qt user interface of the opener."""

import logging
import os

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from . import topology
from .frames import FormatError

logger = logging.getLogger(__name__)

TITLE = "MD Trajectory Viewer"
STRUCTURE_FILTER = "Structure files (*.gro *.pdb *.ent);;All files (*)"
TRAJECTORY_FILTER = (
    "Trajectories (*.xtc *.trr *.dcd);;GROMACS XTC (*.xtc);;GROMACS TRR (*.trr);;"
    "DCD (*.dcd);;All files (*)"
)


def _shown_path(path):
    """A path as the user should read it: native separators, nothing for empty."""
    return os.path.normpath(path) if path else ""


def describe_pair(structure, trajectory):
    """(text for the dialog, True when the pair can be opened)."""
    lines = []
    n_struct = n_traj = None
    if structure:
        try:
            n_struct = topology.structure_atom_count(structure)
            lines.append(f"Structure: {n_struct} atoms")
        except (OSError, FormatError) as exc:
            lines.append(f"Structure: {exc}")
    if trajectory:
        try:
            n_traj = topology.trajectory_atom_count(trajectory)
            kind = topology.FORMAT_NAMES.get(topology.extension(trajectory), "")
            lines.append(f"Trajectory: {kind}, {n_traj} atoms per frame")
        except (OSError, FormatError) as exc:
            lines.append(f"Trajectory: {exc}")
    ok = n_struct is not None and n_struct == n_traj
    if n_struct is not None and n_traj is not None and not ok:
        lines.append("The atom counts differ: choose the matching structure file.")
    return "\n".join(lines), ok


class OpenDialog(QDialog):
    """Choose a structure file (GRO/PDB) and a trajectory (XTC/TRR/DCD)."""

    def __init__(self, parent=None, structure="", trajectory="", note=""):
        super().__init__(parent)
        self.setWindowTitle("Open MD Trajectory")
        self.setMinimumWidth(560)
        layout = QVBoxLayout(self)
        if note:
            hint = QLabel(note)
            hint.setWordWrap(True)
            layout.addWidget(hint)
        form = QFormLayout()
        self.structure_edit = QLineEdit(_shown_path(structure))
        self.trajectory_edit = QLineEdit(_shown_path(trajectory))
        self.structure_edit.setPlaceholderText("conf.gro, md.gro or a PDB file")
        self.trajectory_edit.setPlaceholderText("traj.xtc, traj.trr or traj.dcd")
        form.addRow(
            "Structure:", self._row(self.structure_edit, self._browse_structure)
        )
        form.addRow(
            "Trajectory:", self._row(self.trajectory_edit, self._browse_trajectory)
        )
        layout.addLayout(form)
        self.info = QLabel("")
        self.info.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        layout.addWidget(self.info)
        self.buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Open
            | QDialogButtonBox.StandardButton.Cancel
        )
        self.buttons.accepted.connect(self.accept)
        self.buttons.rejected.connect(self.reject)
        layout.addWidget(self.buttons)
        self.structure_edit.textChanged.connect(self._update)
        self.trajectory_edit.textChanged.connect(self._update)
        self._update()

    def _row(self, edit, browse):
        box = QWidget()
        row = QHBoxLayout(box)
        row.setContentsMargins(0, 0, 0, 0)
        row.addWidget(edit, 1)
        button = QPushButton("Browse...")
        button.clicked.connect(browse)
        row.addWidget(button)
        return box

    def paths(self):
        return (
            self.structure_edit.text().strip(),
            self.trajectory_edit.text().strip(),
        )

    def _start_dir(self):
        for p in reversed(self.paths()):
            if p:
                return os.path.dirname(p)
        return ""

    def _browse_structure(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Structure file", self._start_dir(), STRUCTURE_FILTER
        )
        if path:
            self.structure_edit.setText(os.path.normpath(path))

    def _browse_trajectory(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Trajectory", self._start_dir(), TRAJECTORY_FILTER
        )
        if path:
            self.trajectory_edit.setText(os.path.normpath(path))
            self.fill_structure()

    def fill_structure(self):
        """Fill in the structure file found beside the trajectory, if it is empty."""
        structure, trajectory = self.paths()
        if structure or not os.path.isfile(trajectory):
            return
        try:
            n_atoms = topology.trajectory_atom_count(trajectory)
        except (OSError, FormatError):
            return
        found = topology.find_structure(trajectory, n_atoms)
        if found:
            self.structure_edit.setText(os.path.normpath(found))

    def _update(self):
        structure, trajectory = self.paths()
        structure = structure if os.path.isfile(structure) else ""
        trajectory = trajectory if os.path.isfile(trajectory) else ""
        text, ok = describe_pair(structure, trajectory)
        self.info.setText(text)
        self.buttons.button(QDialogButtonBox.StandardButton.Open).setEnabled(ok)


class QtUI:
    """The user interface the opener talks to."""

    def __init__(self, context):
        self.context = context

    @property
    def parent(self):
        return self.context.get_main_window()

    def warn(self, text):
        QMessageBox.warning(self.parent, TITLE, text)

    def status(self, text):
        try:
            self.context.show_status_message(text, 5000)
        except Exception:
            logger.debug("status message failed", exc_info=True)

    def pick_structure(self, trajectory, n_atoms):
        note = (
            f"No structure file with {n_atoms} atoms was found beside "
            f"{os.path.basename(trajectory)}. Choose the GRO or PDB file it was "
            "written for."
        )
        result = self._run(OpenDialog(self.parent, trajectory=trajectory, note=note))
        return result[0] if result else None

    def choose_files(self, current_structure=None):
        dialog = OpenDialog(self.parent, structure=current_structure or "")
        return self._run(dialog)

    @staticmethod
    def _run(dialog):
        if dialog.exec() != QDialog.DialogCode.Accepted:
            return None
        return dialog.paths()
