# MoleditPy MD Trajectory Viewer

[![CI](https://github.com/HiroYokoyama/moleditpy_md_trajectory_viewer/actions/workflows/test.yml/badge.svg)](https://github.com/HiroYokoyama/moleditpy_md_trajectory_viewer/actions/workflows/test.yml)
[![MoleditPy](https://img.shields.io/badge/MoleditPy->=5.0.0-3577F7)](https://github.com/HiroYokoyama/python_molecular_editor)
[![GitHub tag](https://img.shields.io/github/v/tag/HiroYokoyama/moleditpy_md_trajectory_viewer?label=version)](https://github.com/HiroYokoyama/moleditpy_md_trajectory_viewer/tags)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25158972.svg)](https://doi.org/10.5281/zenodo.25158972)

A **MoleditPy** plugin that plays molecular dynamics trajectories: **GROMACS XTC and TRR**
and **CHARMM / NAMD / OpenMM DCD**, shown with their **GRO or PDB** structure file in the
[Large System Viewer](https://github.com/HiroYokoyama/moleditpy_large_system_viewer).
The readers are pure Python and numpy; neither GROMACS nor MDAnalysis is needed.

Repo: [https://github.com/HiroYokoyama/moleditpy_md_trajectory_viewer](https://github.com/HiroYokoyama/moleditpy_md_trajectory_viewer)

![The 1 ns acetate-in-water run of the MD System Builder tutorial (3,302 atoms, md.gro + md.xtc) at 500 ps](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_md_trajectory_viewer/main/docs/images/tutorial_xtc.png)

---

## Contents

- [Key Features](#key-features)
- [Requirements](#requirements)
- [Usage](#usage)
- [Supported Files](#supported-files)
- [API for Other Plugins](#api-for-other-plugins)
- [Performance](#performance)
- [Limitations](#limitations)
- [Installation](#installation)
- [Testing](#testing)
- [License](#license)

## Key Features

- **Open an XTC, TRR or DCD file directly**: File > Import, drag and drop or the command
  line. The structure file is found beside it automatically.
- **MD > Open Trajectory...**: choose the structure and the trajectory yourself; the
  dialog checks that their atom counts match before you open them.
- **Everything the Large System Viewer offers**: the Fast style for hundreds of thousands
  of atoms, play / step / slider, frame rate and loop, Save GIF, ribbons, the periodic
  box, molecules kept whole across the box, and the frame's time and step in the toolbar.
- **Linked to MoleditPy**: the paused frame is the current molecule (up to the Large
  System Viewer's view-only limit), so measurement, export and other plugins work on it.
- **Projects remember the trajectory**: a saved `.pmeprj` reopens the structure, the
  trajectory and the frame, also when the project folder was moved with its files
  (Large System Viewer 0.6.1 or later).
- **Runs that are still writing**: an incomplete last frame is left out, so a trajectory
  can be opened while the simulation is running.
- **Shared readers**: the XTC, TRR and DCD readers are registered in MoleditPy's
  trajectory API, so other plugins can read these files too and see which files are open
  (see [API for Other Plugins](#api-for-other-plugins)).

## Requirements

- MoleditPy 5 (pip installation).
- **[Large System Viewer](https://github.com/HiroYokoyama/moleditpy_large_system_viewer)
  0.6.0 or later**, which draws and plays the frames. Without it the plugin says so
  instead of opening the file.
- Nothing else: numpy and PySide6 come with MoleditPy.

## Usage

### Opening a trajectory

1. Open `md.xtc` (or a `.trr` / `.dcd`) from File > Import ("Import .dcd/.trr/.xtc (MD
   Trajectory Viewer)..."), by dragging it onto the window, or as `moleditpy md.xtc`.
2. The plugin reads the atom count from the first frame and looks for the structure file
   with the same number of atoms (see below). If it finds none, the Open Trajectory
   dialog asks for it.
3. The Large System Viewer opens both. For a large system it asks whether to use the
   Fast style, as for any large structure. Play the frames from its toolbar.

**Which structure file is used.** The first one with the right atom count, in this order:

1. the structure already open in the Large System Viewer, so opening `conf.gro` and then
   `traj.xtc` uses that `conf.gro`. If it is from another folder and the trajectory has
   a file of its own name (2.), that file is used;
2. a `.gro`, `.pdb` or `.ent` file with the trajectory's name (`run.xtc` -> `run.gro`);
3. usual GROMACS names: `md`, `confout`, `prod`, `production`, `npt`, `nvt`, `em`, `minim`,
   `conf`, `system`, `solv_ions`, `start`;
4. any other structure file in the folder, alphabetically.

Elements, atom and residue names and bonds come from the structure file; only the
coordinates come from the trajectory. Bonds are found on the structure's own
coordinates, so use a file with whole molecules (GROMACS writes them that way).

### MD > Open Trajectory...

![The Open Trajectory dialog](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_md_trajectory_viewer/main/docs/images/open_dialog.png)

Choose both files with **Browse...** or type their paths. Choosing a trajectory fills in
the structure file when one matches. The dialog shows each file's atom count and enables
**Open** only when they agree.

### Playing, the box and projects

Playback, the frame slider, Save GIF, representations and the periodic box are the
Large System Viewer's; see its README. Its toolbar shows each frame's time and step
(`t= 500.000 ps step 250000`). GROMACS writes atoms wrapped into the box; the Large
System Viewer keeps molecules whole across the box (Settings > Box), so no bond is
drawn across it. Saving a project stores both paths and the frame; on loading, the
trajectory is reopened through this plugin.

## Supported Files

| Format | Written by | Coordinates | Box | Time and step |
|---|---|---|---|---|
| `.xtc` | GROMACS (`mdrun -x`, `trjconv`), MDAnalysis, mdtraj | compressed, any precision (usually 0.001 nm); frames of up to 9 atoms uncompressed | per frame, triclinic | from each frame |
| `.trr` | GROMACS (`mdrun -o`, `trjconv`) | single or double precision | per frame, triclinic | from each frame |
| `.dcd` | CHARMM, NAMD, OpenMM, X-PLOR, MDAnalysis | single precision, Angstrom | per frame when written (lengths with angles or angle cosines) | ISTART, NSAVC and DELTA of the header |

| Structure file | Notes |
|---|---|
| `.gro` | GROMACS; residues, atom names and the box. |
| `.pdb`, `.ent` | first model; `CONECT` bonds and `CRYST1` box. |

Details handled:

- XTC: both bit-packing layouts of the compression, including the one for coordinates
  spanning more than about 16,700 nm.
- TRR: frames holding only velocities or forces (when `nstvout`/`nstfout` differ from
  `nstxout`) are skipped; they have no coordinates to show.
- DCD: either byte order, 4- or 8-byte record markers, CHARMM and X-PLOR headers, 4D
  files, fixed atoms (later frames store only the free atoms) and headers whose frame
  count is 0 (counted from the file size instead).
- All formats: the file is memory-mapped and indexed by its frame headers when opened;
  each frame is read only when shown, so files larger than memory work.

## API for Other Plugins

The plugin is built on the Large System Viewer's **trajectory API (version 1)**, which
any plugin can use without importing either plugin. The full specification is
[TRAJECTORY_API.md](https://github.com/HiroYokoyama/moleditpy_large_system_viewer/blob/main/docs/TRAJECTORY_API.md)
in the Large System Viewer repository. This plugin is a complete, tested example of a
reader plugin; see [`md_trajectory_viewer/opener.py`](md_trajectory_viewer/opener.py).

Both parts of the API are attributes on MoleditPy's main window:

| Attribute | What it is for |
|---|---|
| `mw.moleditpy_trajectory_readers` | `dict` of extension -> `reader(path, n_atoms)`; this plugin adds `.xtc`, `.trr` and `.dcd` |
| `mw.moleditpy_trajectory` | the Large System Viewer's hub: `current()`, `open()`, `subscribe()` |

### Read XTC, TRR or DCD files in your plugin

An analysis plugin can read frames with these readers instead of shipping its own:

```python
mw = context.get_main_window()
readers = getattr(mw, "moleditpy_trajectory_readers", None) or {}
reader = readers.get(".xtc")
if reader is not None:
    frames = reader("/data/md.xtc", 3302)  # atom count of your structure, or None
    try:
        for i in range(frames.n_frames):
            # positions: float32 [n, 3] in Angstrom; box: 3x3 or None
            positions, box = frames.read_frame(i)
            t = frames.time(i)  # ps, or None
            ...
    finally:
        frames.close()
```

A frame source has `n_frames`, `n_atoms`, `read_frame(i)`, `title(i)`, `time(i)`,
`default_box` and `close()`. The box's rows are the cell vectors in Angstrom. Passing
`n_atoms` makes the reader refuse a file with a different atom count (a `ValueError`
whose message can be shown to the user).

### Find out which files are open

```python
hub = getattr(mw, "moleditpy_trajectory", None)
if hub is not None and getattr(hub, "api_version", 0) >= 1:
    info = hub.current()  # None when nothing is open
    # {"topology": ".../md.gro", "trajectory": ".../md.xtc", "n_atoms": 3302,
    #  "n_frames": 101, "frame": 50, "time_ps": 500.0, "mode": "hybrid",
    #  "detached": False, ...}
    # detached: True once the user edited the coordinates (LSV 0.6.1 or later;
    # read it with info.get("detached", False)).
    hub.subscribe(on_change)  # open, close, each committed frame, and detaching
```

So a plugin such as an analysis tool can offer "analyse the open trajectory" and reuse
the same paths, or follow the frame the user has paused on.

### Open files from your plugin

```python
hub.open("/data/md.gro", "/data/md.xtc", frame=0)  # True when shown
```

### Add another format

Register `reader(path, n_atoms)` for its extension in
`mw.moleditpy_trajectory_readers`; the Large System Viewer then plays it, saves it in
projects and lists it in `hub.trajectory_extensions()`. A minimal reader is a dozen
lines; see section 3 of
[TRAJECTORY_API.md](https://github.com/HiroYokoyama/moleditpy_large_system_viewer/blob/main/docs/TRAJECTORY_API.md#3-adding-a-trajectory-reader).

## Performance

Measured on one core of a laptop, single process:

| File | Atoms | Index on opening | Read one frame |
|---|---|---|---|
| XTC, tutorial run (101 frames) | 3,302 | 0.01 s | 4 ms |
| XTC, water box | 99,060 | 0.01 s | 0.13 s |
| TRR, water box | 99,060 | 0.01 s | 1 ms |

XTC decompression is plain Python (about 1.3 µs per atom; water compresses into short
runs and decodes fastest). TRR and DCD frames are read with numpy at disk speed. The
Large System Viewer keeps the last 8 frames read, so stepping back and forth is instant.

## Limitations

- Needs the Large System Viewer 0.6.0 or later to show anything.
- The structure file must have exactly the trajectory's atoms. A trajectory written for
  a subset (`compressed-x-grps`) needs a structure of that subset, for example from
  `gmx trjconv -s topol.tpr -f conf.gro -n index.ndx -o subset.gro`.
- XTC files in the large-system layout of GROMACS 2023 and later (magic number 2023,
  only for systems too large for 32-bit byte counts) are reported as unsupported.
- Velocities and forces in TRR files are not shown.
- DCD times assume the header's DELTA is in AKMA units, as CHARMM, NAMD and OpenMM write it.
- AMBER NetCDF, LAMMPS dump and TNG files are not read; another plugin can add them
  through the API.

## Installation

1. Install the **Large System Viewer** (0.6.0 or later).
2. Install **MD Trajectory Viewer** from the
   [MoleditPy Plugin Explorer](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=MD+Trajectory+Viewer),
   or copy the `md_trajectory_viewer/` folder into your plugins directory:
   - **Windows**: `C:\Users\<YourName>\.moleditpy\plugins\`
   - **Linux / macOS**: `~/.moleditpy/plugins/`
3. Restart MoleditPy.

## Testing

```bash
cd moleditpy_md_trajectory_viewer
python -m pytest tests/ -v
```

The tests run headless. The readers are checked against MDAnalysis, an independent
implementation (the xdrfile C library that GROMACS also uses, and its own DCD code):
`tests/data/` holds trajectories cut from the MD System Builder tutorial's GROMACS 2025.3
run and the coordinates MDAnalysis reads from them. `tests/data/make_fixtures.py`
regenerates them (MDAnalysis is needed only for that). With the
[MD System Builder](https://github.com/HiroYokoyama/moleditpy_md_system_builder) checked
out beside this repository, the full tutorial `md.xtc` is also compared with the frames
`gmx trjconv` wrote from it. With the Large System Viewer checked out beside it, the
end-to-end tests open trajectories through its real API (CI clones both).
`tests/test_api.py` checks the plugin's MoleditPy API use when the main app is beside it.

See [docs/DESIGN.md](docs/DESIGN.md) for how the readers work.

## License

Licensed under the GNU Lesser General Public License v3.0 or later; see [LICENSE](LICENSE),
[COPYING](COPYING) and [LICENSING.md](LICENSING.md). Provided *as is* without warranty.
Please [open an issue](https://github.com/HiroYokoyama/moleditpy_md_trajectory_viewer/issues)
if you find a bug.
