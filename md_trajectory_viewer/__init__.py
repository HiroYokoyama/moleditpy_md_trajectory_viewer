"""MD Trajectory Viewer: GROMACS XTC/TRR and DCD trajectories in MoleditPy.

Reads the trajectories in pure Python (numpy) and shows them, with a GRO or PDB
structure file, through the Large System Viewer's trajectory API: playback, frame
slider, GIF export, periodic box and project saving come from the Large System Viewer.

The readers are registered in ``mw.moleditpy_trajectory_readers``, so other plugins can
read XTC, TRR and DCD files with them too.  See README.md for the API.
"""

PLUGIN_NAME = "MD Trajectory Viewer"
PLUGIN_VERSION = "0.1.0"
PLUGIN_AUTHOR = "HiroYokoyama"
PLUGIN_DESCRIPTION = (
    "Plays GROMACS XTC/TRR and CHARMM/NAMD/OpenMM DCD trajectories with their GRO or "
    "PDB structure in the Large System Viewer (0.6.0 or later required). Pure Python "
    "readers, no GROMACS or MDAnalysis needed; the readers are shared with other "
    "plugins through the moleditpy_trajectory API."
)
PLUGIN_CATEGORY = "Visualization"
PLUGIN_TAGS = ["MD", "Visualization", "File"]
PLUGIN_DEPENDENCIES = []
PLUGIN_OPTIONAL_DEPENDENCIES = []
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"
PLUGIN_LICENSE = "LGPL-3.0-or-later"

OPENER_PRIORITY = 10
MENU_PATH = "MD/Open Trajectory..."


def initialize(context):
    import logging

    try:
        from . import opener, topology
    except ImportError as exc:  # numpy missing
        logging.getLogger(__name__).error(
            "MD Trajectory Viewer is not available: %s", exc
        )
        return

    handler = opener.Opener(context)
    opener.register_readers(context.get_main_window())
    for ext in topology.TRAJECTORY_EXTENSIONS:
        context.register_file_opener(ext, handler.open_file, priority=OPENER_PRIORITY)
    context.register_drop_handler(handler.drop, priority=OPENER_PRIORITY)
    context.add_menu_action(
        MENU_PATH, lambda *_args: handler.show_dialog(), text="Open Trajectory..."
    )
