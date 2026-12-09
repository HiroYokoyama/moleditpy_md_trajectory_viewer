"""Opening trajectories through the Large System Viewer trajectory API.

Uses only the documented, import-free API on the main window
(``moleditpy_trajectory_readers`` and ``moleditpy_trajectory``), so it works with any
Large System Viewer 0.6.0 or later and is itself an example of a third-party reader.

The user interface is injected (``ui``) so this module needs no Qt and is tested
headlessly; ``dialog.QtUI`` is the real one.
"""

import logging
import os

from . import topology
from .frames import FormatError

logger = logging.getLogger(__name__)

READERS_ATTR = "moleditpy_trajectory_readers"
HUB_ATTR = "moleditpy_trajectory"
MIN_API_VERSION = 1
NEEDS_VIEWER = (
    "MD Trajectory Viewer shows trajectories with the Large System Viewer plugin "
    "(version 0.6.0 or later), which is not installed or not enabled.\n\n"
    "Install it from the Plugin Installer and restart MoleditPy."
)


def register_readers(mw):
    """Add the XTC, TRR and DCD readers to the shared reader table."""
    table = getattr(mw, READERS_ATTR, None)
    if not isinstance(table, dict):
        table = {}
        setattr(mw, READERS_ATTR, table)
    table.update(topology.READERS)
    return table


def viewer_hub(mw):
    """The Large System Viewer hub, or None when it is missing or too old."""
    hub = getattr(mw, HUB_ATTR, None)
    if hub is None or getattr(hub, "api_version", 0) < MIN_API_VERSION:
        return None
    return hub


class Opener:
    def __init__(self, context, ui=None):
        self.context = context
        self._ui = ui

    @property
    def ui(self):
        """The injected user interface, or the Qt one, created on first use."""
        if self._ui is None:
            from .dialog import QtUI

            self._ui = QtUI(self.context)
        return self._ui

    @property
    def mw(self):
        return self.context.get_main_window()

    def hub(self):
        hub = viewer_hub(self.mw)
        if hub is None:
            self.ui.warn(NEEDS_VIEWER)
        return hub

    def current_structure(self):
        """The structure file the viewer has open, or None."""
        hub = viewer_hub(self.mw)
        if hub is None:
            return None
        try:
            info = hub.current()
        except Exception:
            logger.debug("reading the open trajectory failed", exc_info=True)
            return None
        return info.get("topology") if isinstance(info, dict) else None

    # ------------------------------------------------------------ entry points

    def open_file(self, path):
        """File opener for .xtc/.trr/.dcd: find the structure, then show both.

        Always returns True for a trajectory (handled, even when cancelled), so the
        host does not try to load it as a molecule.
        """
        if not topology.is_trajectory(path):
            return False
        if self.hub() is None:
            return True
        try:
            n_atoms = topology.trajectory_atom_count(path)
        except (OSError, FormatError) as exc:
            self.ui.warn(f"Cannot read {os.path.basename(path)}:\n{exc}")
            return True
        structure = topology.find_structure(path, n_atoms, self.current_structure())
        if structure is None:
            structure = self.ui.pick_structure(path, n_atoms)
            if not structure:
                return True
        self.open_pair(structure, path)
        return True

    def drop(self, path):
        """Drop handler: trajectories only; everything else goes to other handlers."""
        if not topology.is_trajectory(path):
            return False
        return self.open_file(path)

    def open_pair(self, structure, trajectory, frame=0):
        """Show a structure file with a trajectory; True when shown."""
        hub = self.hub()
        if hub is None:
            return False
        register_readers(self.mw)  # in case another plugin replaced an entry
        try:
            n_traj = topology.trajectory_atom_count(trajectory)
            n_struct = topology.structure_atom_count(structure)
        except (OSError, FormatError) as exc:
            self.ui.warn(str(exc))
            return False
        if n_traj != n_struct:
            self.ui.warn(
                f"{os.path.basename(trajectory)} has {n_traj} atoms per frame but "
                f"{os.path.basename(structure)} has {n_struct}. Choose the structure "
                "file the trajectory was written for."
            )
            return False
        try:
            shown = bool(hub.open(structure, trajectory, frame=frame))
        except Exception as exc:  # the API promises not to raise; be safe anyway
            logger.exception("MD Trajectory Viewer: opening failed")
            self.ui.warn(f"Cannot open the trajectory:\n{exc}")
            return False
        if shown:
            self.ui.status(
                f"{os.path.basename(trajectory)} with {os.path.basename(structure)}"
            )
        return shown

    def show_dialog(self):
        """MD > Open Trajectory...: choose both files."""
        if self.hub() is None:
            return False
        choice = self.ui.choose_files(self.current_structure())
        if not choice:
            return False
        structure, trajectory = choice
        return self.open_pair(structure, trajectory)
