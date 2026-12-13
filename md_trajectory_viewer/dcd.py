"""CHARMM / NAMD / OpenMM DCD trajectories (Fortran unformatted records).

Handles either byte order, 4- or 8-byte record markers, CHARMM and X-PLOR headers,
unit cells (lengths with angles or angle cosines), 4D files (the fourth dimension is
ignored) and fixed atoms (later frames store only the free atoms).  The frame count is
taken from the file size, since writers often leave NSET at 0.  Coordinates are in
Angstrom; times are derived from ISTART, NSAVC and DELTA (AKMA units) in ps.
"""

import math
import struct

try:
    import numpy as np
except ImportError:  # pragma: no cover - numpy is a host dependency
    np = None

from .frames import FormatError, IndexedFrames, cell_from_parameters, open_mmap

AKMA_PS = 0.04888821  # one AKMA time unit in ps


class _Records:
    """Fortran record reader: marker, payload, marker."""

    def __init__(self, mm, endian, marker):
        self.mm = mm
        self.endian = endian
        self.marker = marker  # 4 or 8
        self._mfmt = endian + ("q" if marker == 8 else "i")

    def length(self, pos):
        if pos + self.marker > len(self.mm):
            raise FormatError("truncated record")
        return struct.unpack_from(self._mfmt, self.mm, pos)[0]

    def read(self, pos, expected=None):
        """(payload start, payload length, position after the record)."""
        n = self.length(pos)
        start = pos + self.marker
        end = start + n
        if n < 0 or end + self.marker > len(self.mm):
            raise FormatError("truncated record")
        if struct.unpack_from(self._mfmt, self.mm, end)[0] != n:
            raise FormatError(f"record markers do not match at byte {pos}")
        if expected is not None and n != expected:
            raise FormatError(f"record of {n} bytes where {expected} were expected")
        return start, n, end + self.marker


def _detect(mm):
    """(endian, marker size) from the first record, which is 84 bytes long."""
    for marker, fmt in ((4, "i"), (8, "q")):
        for endian in ("<", ">"):
            if (
                len(mm) >= marker + 4
                and struct.unpack_from(endian + fmt, mm, 0)[0] == 84
                and bytes(mm[marker : marker + 4]) == b"CORD"
            ):
                return endian, marker
    raise FormatError("not a DCD file (no CORD header)")


def unit_cell(values):
    """Rows-are-vectors cell from a DCD unit-cell record [A, gamma, B, beta, alpha, C]."""
    a, gamma, b, beta, alpha, c = (float(v) for v in values)
    angles = [gamma, beta, alpha]
    if all(-1.0 <= v <= 1.0 for v in angles):
        # CHARMM and NAMD >= 2.5 store cosines; 90 - asin keeps 90 exact.
        angles = [90.0 - math.degrees(math.asin(v)) for v in angles]
    gamma, beta, alpha = angles
    if a <= 0 or b <= 0 or c <= 0:
        return None
    return cell_from_parameters(a, b, c, alpha, beta, gamma)


class DCDFrames(IndexedFrames):
    def __init__(self, *args, layout, **kwargs):
        super().__init__(*args, **kwargs)
        self._layout = layout

    def _decode(self, index):
        lay = self._layout
        recs = lay["records"]
        pos = self.offsets[index]
        if lay["has_cell"]:
            _s, _n, pos = recs.read(pos, 48)
        fixed = lay["free"] is not None and index > 0
        count = len(lay["free"]) if fixed else self.n_atoms
        dtype = np.dtype(recs.endian + "f4")
        axes = []
        for _axis in range(3):
            start, _n, pos = recs.read(pos, 4 * count)
            axes.append(np.frombuffer(self._mm, dtype=dtype, count=count, offset=start))
        moving = np.stack(axes, axis=1).astype(np.float32)
        if not fixed:
            return moving
        if lay["first"] is None:
            lay["first"] = self._decode(0)
        frame = lay["first"].copy()
        frame[lay["free"]] = moving
        return frame


def open_dcd(path, n_atoms=None):
    """DCDFrames for a DCD file; n_atoms (from the structure) is checked when given."""
    mm, handle = open_mmap(path)
    try:
        frames = _index(path, mm, handle)
    except Exception:
        IndexedFrames.release(mm, handle)
        raise
    frames.check_atoms(n_atoms)
    return frames


def _index(path, mm, handle):
    endian, marker = _detect(mm)
    recs = _Records(mm, endian, marker)
    start, _n, pos = recs.read(0, 84)
    icntrl = struct.unpack_from(endian + "20i", mm, start + 4)
    istart, nsavc = icntrl[1], icntrl[2]
    namnf = icntrl[8]
    charmm = icntrl[19] != 0
    if charmm:
        delta = struct.unpack_from(endian + "f", mm, start + 4 + 9 * 4)[0]
        has_cell = icntrl[10] != 0
        four_d = icntrl[11] != 0
    else:  # X-PLOR: DELTA is a double in ICNTRL(10..11), no unit cell, no 4D
        delta = struct.unpack_from(endian + "d", mm, start + 4 + 9 * 4)[0]
        has_cell = False
        four_d = False

    tstart, tlen, pos = recs.read(pos)  # titles
    if tlen < 4:
        raise FormatError("invalid DCD title record")
    _s, _n, pos = recs.read(pos, 4)
    natoms = struct.unpack_from(endian + "i", mm, _s)[0]
    if natoms <= 0:
        raise FormatError(f"invalid atom count {natoms}")
    free = None
    if namnf:
        if not 0 < namnf < natoms:
            raise FormatError(f"invalid fixed-atom count {namnf}")
        nfree = natoms - namnf
        s, _n, pos = recs.read(pos, 4 * nfree)
        free = np.frombuffer(mm, dtype=endian + "i4", count=nfree, offset=s) - 1
        if free.min() < 0 or free.max() >= natoms:
            raise FormatError("invalid free-atom index")
        free = free.astype(np.intp)

    def frame_size(count):
        size = 3 * (2 * marker + 4 * count)
        if four_d:
            size += 2 * marker + 4 * count
        if has_cell:
            size += 2 * marker + 48
        return size

    first_size = frame_size(natoms)
    later_size = frame_size(natoms - namnf) if namnf else first_size
    remaining = len(mm) - pos
    if remaining < first_size:
        raise FormatError("the file holds no DCD frames")
    n_frames = 1 + (remaining - first_size) // later_size
    truncated = (remaining - first_size) % later_size != 0

    offsets, boxes = [], []
    for i in range(n_frames):
        off = pos if i == 0 else pos + first_size + (i - 1) * later_size
        offsets.append(off)
        if has_cell:
            s, _n, _e = recs.read(off, 48)
            boxes.append(unit_cell(struct.unpack_from(endian + "6d", mm, s)))
        else:
            boxes.append(None)
    # A frame whose first record is not where it should be means a corrupt file.
    recs.read(offsets[-1] + (2 * marker + 48 if has_cell else 0))

    if nsavc:
        steps = [istart + i * nsavc for i in range(n_frames)]
    else:
        steps = [None] * n_frames
    if delta and math.isfinite(delta) and nsavc:
        times = [(istart + i * nsavc) * delta * AKMA_PS for i in range(n_frames)]
    else:
        times = [None] * n_frames
    frames = DCDFrames(
        path,
        mm,
        handle,
        offsets,
        natoms,
        steps=steps,
        times=times,
        boxes=boxes,
        layout={"records": recs, "has_cell": has_cell, "free": free, "first": None},
    )
    frames.truncated = truncated
    frames.title_text = _titles(mm, tstart, tlen, endian)
    return frames


def _titles(mm, start, length, endian):
    count = max(0, struct.unpack_from(endian + "i", mm, start)[0])
    raw = bytes(mm[start + 4 : start + 4 + min(count * 80, length - 4)])
    lines = [raw[i : i + 80].decode("latin-1").strip() for i in range(0, len(raw), 80)]
    return "\n".join(line for line in lines if line)


def dcd_atom_count(path):
    mm, handle = open_mmap(path)
    try:
        endian, marker = _detect(mm)
        recs = _Records(mm, endian, marker)
        _s, _n, pos = recs.read(0, 84)
        _s, _n, pos = recs.read(pos)
        s, _n, _pos = recs.read(pos, 4)
        natoms = struct.unpack_from(endian + "i", mm, s)[0]
        if natoms <= 0:
            raise FormatError(f"invalid atom count {natoms}")
        return natoms
    finally:
        IndexedFrames.release(mm, handle)
