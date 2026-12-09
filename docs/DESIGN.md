# MD Trajectory Viewer: design notes

This document explains how the plugin is put together, how each reader decodes its
format, and how the readers were checked. For how to use the plugin and the API, see the
[README](../README.md); for the API specification itself, see the Large System Viewer's
[docs/TRAJECTORY_API.md](https://github.com/HiroYokoyama/moleditpy_large_system_viewer/blob/main/docs/TRAJECTORY_API.md).

## 1. Division of work

The plugin only reads trajectories. Everything else — the session, the frame cache, the
playback toolbar, styles, periodic boxes, keeping molecules whole and saving projects —
belongs to the Large System Viewer (LSV), version 0.6.0 or later.

```
md_trajectory_viewer/
  __init__.py   metadata, initialize(): registers readers, file openers, drop handler, menu
  frames.py     IndexedFrames base class, FormatError, cell_from_parameters, open_mmap
  xdr.py        XTC (compressed) and TRR readers
  dcd.py        DCD reader (CHARMM / NAMD / X-PLOR)
  topology.py   extension tables, atom counts, structure-file search
  opener.py     Opener: file-opener and drop callbacks, open_pair(), viewer_hub()
  dialog.py     OpenDialog and QtUI (the only Qt code)
```

Only `dialog.py` imports Qt, and only when the dialog or a message box is first needed,
so the readers and the opener logic are testable without a display.

The connection to LSV goes through the import-free Trajectory API (version 1). The
plugin never imports LSV:

1. `initialize()` calls `opener.register_readers(mw)`, which puts `open_xtc`, `open_trr`
   and `open_dcd` into `mw.moleditpy_trajectory_readers` under `.xtc`, `.trr` and
   `.dcd`. LSV looks readers up there whenever it opens a topology with a trajectory, so
   the plugin loading order does not matter.
2. When the user opens a trajectory, `Opener.open_pair()` calls
   `mw.moleditpy_trajectory.open(structure, trajectory)`. That hub belongs to LSV; if it
   is missing (LSV not installed or older than 0.6.0) the plugin says so instead of
   failing.

Because the readers are registered in a shared table, any other plugin can open an XTC,
TRR or DCD file through the same hub, and LSV itself restores trajectories from saved
projects through it.

## 2. The frame source contract

A reader is `reader(path, n_atoms) -> FrameSource`. The object it returns has

| Member | Meaning |
|---|---|
| `n_frames` | number of complete frames, at least 1 |
| `read_frame(i)` | `(positions, box)`: float32 `[n_atoms, 3]` in Å, and a 3×3 box in Å (rows are box vectors) or `None` |
| `time(i)` | time of frame `i` in ps, or `None` |
| `title(i)` | short label, here `"t= 120 ps step 60000"` |
| `close()` | releases the file |

`IndexedFrames` (frames.py) implements this once. Each format only supplies an index
(byte offset, step, time and box of every frame) and `_decode(i)`. Opening a file scans
it once to build that index; frames are decoded only when LSV asks for them, so opening
a long trajectory costs one pass over the frame headers and no coordinate decoding.

Files are memory-mapped (`open_mmap`). A frame cut off at the end of the file, which is
what a running simulation leaves behind, is dropped and recorded in `truncated`; the
frames before it stay usable.

`check_atoms(n_atoms)` raises `FormatError` when the trajectory's atom count differs
from the structure's. LSV turns that into a message for the user.

## 3. XTC

XTC is XDR (big-endian) with GROMACS' lossy coordinate compression. Each frame is

```
int magic (1995)   int natoms   int step   float time
float box[3][3]                       (nm)
int natoms
-- natoms <= 9: float x[natoms*3] uncompressed --
float precision
int minint[3]  int maxint[3]  int smallidx
int byte_count  bytes[byte_count] (padded to 4)
```

The decoder in `xdr.py` (`decode_xtc_coords`) is a port of `xdr3dfcoord` from the
xdrfile library:

- `MAGICINTS` is the 73-entry size table; `FIRSTIDX = 9` is the first usable index.
- Positions are integers scaled by `precision` and offset by `minint`. Their range
  `maxint - minint + 1` decides how many bits one atom takes. When every range fits in
  24 bits, the three numbers are packed together (`receiveints`, which unpacks 8-bit
  groups least significant first). Otherwise each coordinate is read on its own with
  its own bit width (the "large integer" path).
- Water and other small groups are stored as runs: after an atom, a flag says whether
  the following atoms are small differences from the previous one, using the smaller
  `smallidx` size. `run` carries over from one atom to the next, and the encoder writes
  the first two atoms of a run in swapped order, so the decoder swaps them back.
- The bit stream is read most significant bit first by `_Bits`.

Frames with nine atoms or fewer are stored uncompressed, which is also handled. Magic
2023 (the newer layout GROMACS 2023 writes for very large systems) is rejected with a
clear error.

The index stores the byte count of each frame, so `_decode` jumps straight to any frame.

## 4. TRR

TRR is uncompressed XDR. Each frame starts with a header:

```
int magic (1993)  int len  string "GMX_trn_file"
int ir_size e_size box_size vir_size pres_size top_size sym_size
    x_size v_size f_size natoms step nre
real t  real lambda
```

`real` is float or double. The precision is not stored explicitly; it follows from
`box_size / 9` or `x_size / (3 * natoms)` (4 → single, 8 → double). After the header
come the blocks whose size is non-zero, in the order box, virial, pressure, x, v, f.

A TRR may contain frames that hold only velocities or forces. They have no positions,
so the index skips them and records how many in `skipped`. A file with no position
frames at all is rejected.

## 5. DCD

DCD is a sequence of Fortran unformatted records: each record is wrapped in a length
marker before and after. `_Records` reads records in either byte order and with 4- or
8-byte markers; `_detect` decides both from the first marker, which must be 84.

Header record 1 holds `"CORD"` and twenty integers (ICNTRL):

| ICNTRL | Meaning |
|---|---|
| 0 | NSET, number of frames (0 means "count from file size") |
| 1 | ISTART, first step |
| 2 | NSAVC, steps between frames |
| 8 | NAMNF, number of fixed atoms |
| 9 | DELTA, time step in AKMA units (float for CHARMM, the two words as a double for X-PLOR) |
| 10 | 1 when each frame has a unit-cell record |
| 11 | 1 when frames have a fourth dimension |
| 19 | CHARMM version; 0 means an X-PLOR file |

Then a title record and a record with the atom count. Each frame is: an optional
unit-cell record (six doubles), X, Y and Z records (float32), and an optional fourth
record that is skipped.

- **Unit cell.** CHARMM and NAMD store `[A, γ, B, β, α, C]`. Newer files store the
  angles as cosines: when all three values lie in `[-1, 1]` they are taken as cosines
  and converted with `90 - asin(...)`, which keeps 90° exact. `cell_from_parameters` then turns
  lengths and angles into box vectors (a along x, b in the xy plane).
- **Fixed atoms.** When NAMNF > 0, a record of free-atom indices follows the header.
  The first frame stores all atoms; later frames store only the free ones, and the
  fixed atoms keep their first-frame positions.
- **Time.** `(ISTART + i * NSAVC) * DELTA * 0.04888821` ps, the AKMA time unit.
- **Frame count.** When NSET is 0 or disagrees with the file, the frame count is taken
  from the file size; an incomplete last frame is dropped.

## 6. Finding the structure file

A trajectory has no atom names, elements or bonds, so it always needs a structure file.
`topology.find_structure(trajectory, n_atoms, current)` looks for one with the same atom
count:

1. The structure currently open in LSV, if its atom count matches.
2. A `.gro`, `.pdb` or `.ent` with the same stem as the trajectory (`md.gro` for
   `md.xtc`).
3. Common GROMACS names, in order: md, confout, prod, production, npt, nvt, em, minim,
   conf, system, solv_ions, start.
4. Any other structure file in the folder.

The atom count of a candidate is read cheaply: line 2 of a GRO, or the ATOM/HETATM
records of the first model of a PDB. Only a candidate whose count matches is accepted;
when none is found the Open Trajectory dialog opens with the trajectory filled in.

## 7. Verification

The readers were checked against MDAnalysis, which was installed in a separate
environment so that it is not a dependency of the plugin or its tests.

| Check (against MDAnalysis) | Result |
|---|---|
| XTC, 300 waters | max difference 4e-6 Å, within the compression precision |
| XTC: large-integer path (span > 2^24), precision 100, 9 atoms or fewer | match |
| TRR, including frames that hold only velocities | exact |
| DCD written by MDAnalysis | exact |

Cases MDAnalysis cannot write are covered by small writers in `tests/_helpers.py`:
X-PLOR headers, both byte orders, 8-byte record markers, fixed atoms, 4D frames, unit
cells as cosines or degrees, double-precision TRR and truncated files.

A real GROMACS 2025.3 run (3,302 atoms, 101 frames) is compared with the GRO frames that
`gmx trjconv` wrote from the same XTC: all 21 shared frames match apart from the box.

The MDAnalysis results were saved to `tests/data/reference.npz`, so the test suite
compares against them without needing MDAnalysis. The fixture files are made by
`tests/data/make_fixtures.py`.

`tests/test_with_large_system_viewer.py` runs the plugin against the real LSV source
(the sibling checkout, or the copy CI clones) through the public API only: register,
open, play to a frame, save state and restore it.

## 8. Performance

Measured on a desktop PC (Windows 11, Python 3.13):

| File | Per frame |
|---|---|
| XTC, 3,302 atoms | 4 ms |
| XTC, 99,000 atoms | 0.13 s |
| TRR, 99,000 atoms | 1 ms |

XTC decoding is pure Python and numpy, so it is the slow case for very large systems;
LSV caches decoded frames, so a second pass over the same frames is fast. TRR and DCD
are read straight from the memory map.
