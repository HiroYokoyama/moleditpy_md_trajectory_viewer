"""Shared test data paths and small writers for synthetic trajectories.

The fixtures in data/ come from MDAnalysis (see data/make_fixtures.py) and are the
independent reference.  The writers below build edge cases MDAnalysis cannot write
(big-endian or X-PLOR DCD, fixed atoms, double-precision TRR, broken files); they are
checked against the fixtures where both exist (see test_writers_match_fixtures).
"""

import struct
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"
WORKSPACE = Path(__file__).resolve().parents[2]
TUTORIAL = (
    WORKSPACE
    / "moleditpy_md_system_builder"
    / "examples"
    / "tutorial_acetate_in_water"
    / "results"
)


def data(name):
    return str(DATA / name)


def reference():
    return np.load(DATA / "reference.npz")


# --------------------------------------------------------------------- DCD


def _record(payload, endian="<", marker=4):
    fmt = endian + ("q" if marker == 8 else "i")
    head = struct.pack(fmt, len(payload))
    return head + payload + head


def write_dcd(
    path,
    frames,
    *,
    endian="<",
    marker=4,
    cells=None,
    charmm=True,
    four_d=False,
    fixed=None,
    nset=None,
    istart=0,
    nsavc=1,
    delta=1.0 / 0.04888821,
    titles=("synthetic DCD",),
):
    """frames: float [n_frames, n_atoms, 3] in Angstrom.

    cells: per-frame [A, gamma, B, beta, alpha, C] (CHARMM order) or None.
    fixed: 0-based indices of fixed atoms (stored only in the first frame).
    """
    frames = np.asarray(frames, dtype=np.float32)
    n_frames, n_atoms = frames.shape[:2]
    icntrl = [0] * 20
    icntrl[0] = n_frames if nset is None else nset
    icntrl[1] = istart
    icntrl[2] = nsavc
    icntrl[8] = 0 if fixed is None else len(fixed)
    head = bytearray(b"CORD")
    if charmm:
        icntrl[10] = 1 if cells is not None else 0
        icntrl[11] = 1 if four_d else 0
        icntrl[19] = 24
        ints = struct.pack(endian + "20i", *icntrl)
        ints = ints[:36] + struct.pack(endian + "f", delta) + ints[40:]
    else:
        ints = struct.pack(endian + "20i", *icntrl)
        ints = ints[:36] + struct.pack(endian + "d", delta) + ints[44:]
    head += ints
    out = bytearray(_record(bytes(head), endian, marker))
    text = b"".join(t.encode().ljust(80)[:80] for t in titles)
    out += _record(struct.pack(endian + "i", len(titles)) + text, endian, marker)
    out += _record(struct.pack(endian + "i", n_atoms), endian, marker)
    free = None
    if fixed is not None:
        free = np.array([i for i in range(n_atoms) if i not in set(fixed)])
        out += _record(
            np.asarray(free + 1, dtype=endian + "i4").tobytes(), endian, marker
        )
    for k in range(n_frames):
        if cells is not None:
            out += _record(
                np.asarray(cells[k], dtype=endian + "f8").tobytes(), endian, marker
            )
        xyz = frames[k] if (free is None or k == 0) else frames[k][free]
        for axis in range(3):
            out += _record(
                np.ascontiguousarray(xyz[:, axis], dtype=endian + "f4").tobytes(),
                endian,
                marker,
            )
        if four_d:
            out += _record(
                np.zeros(len(xyz), dtype=endian + "f4").tobytes(), endian, marker
            )
    Path(path).write_bytes(bytes(out))
    return path


# --------------------------------------------------------------------- TRR


def write_trr(path, frames, *, double=False, boxes=None, velocity_only=()):
    """frames: [n_frames, n_atoms, 3] in nm; velocity_only: frame indices without x."""
    frames = np.asarray(frames, dtype=np.float64)
    real = 8 if double else 4
    rfmt = ">2d" if double else ">2f"
    dtype = ">f8" if double else ">f4"
    out = bytearray()
    for k, x in enumerate(frames):
        n = len(x)
        has_x = k not in velocity_only
        box = np.eye(3) * 3 if boxes is None else np.asarray(boxes[k])
        sizes = [0, 0, 9 * real, 0, 0, 0, 0, 3 * n * real if has_x else 0, 3 * n * real]
        sizes += [0, n, 10 * k, 0]
        out += struct.pack(">iii", 1993, 13, 12) + b"GMX_trn_file"
        out += struct.pack(">13i", *sizes)
        out += struct.pack(rfmt, 0.5 * k, 0.0)
        out += np.asarray(box, dtype=dtype).tobytes()
        if has_x:
            out += np.asarray(x, dtype=dtype).tobytes()
        out += np.zeros((n, 3), dtype=dtype).tobytes()  # velocities
    Path(path).write_bytes(bytes(out))
    return path


# --------------------------------------------------------------------- GRO / PDB


def write_gro(path, n_atoms, box_nm=3.0):
    lines = ["synthetic", f"{n_atoms:5d}"]
    for i in range(n_atoms):
        name = ("OW", "HW1", "HW2")[i % 3]
        x = 0.1 * (i % 10)
        lines.append(
            f"{i // 3 + 1:5d}SOL  {name:>5}{i + 1:5d}{x:8.3f}{0.2:8.3f}{0.3:8.3f}"
        )
    lines.append(f"{box_nm:10.5f}{box_nm:10.5f}{box_nm:10.5f}")
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")
    return str(path)


def write_pdb(path, n_atoms, models=1):
    lines = []
    for m in range(models):
        if models > 1:
            lines.append(f"MODEL     {m + 1:4d}")
        for i in range(n_atoms):
            lines.append(
                f"ATOM  {i + 1:5d}  O   HOH A{i + 1:4d}    "
                f"{float(i):8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.00           O"
            )
        if models > 1:
            lines.append("ENDMDL")
    lines.append("END")
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")
    return str(path)
