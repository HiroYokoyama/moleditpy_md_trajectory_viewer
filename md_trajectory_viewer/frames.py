"""Frame sources for the Large System Viewer trajectory API (version 1).

A frame source has ``n_frames``, ``n_atoms``, ``read_frame(i) -> (positions, box)``
with positions float32 ``[n_atoms, 3]`` in Angstrom and box a 3x3 matrix whose rows
are the cell vectors in Angstrom (or None), plus ``title(i)``, ``time(i)`` (ps),
``default_box`` and ``close()``.
"""

import math
import mmap
import os

try:
    import numpy as np
except ImportError:  # pragma: no cover - numpy is a host dependency
    np = None


class FormatError(ValueError):
    """The file is not a trajectory this reader understands."""


def open_mmap(path):
    """(read-only memory map, file handle) of a non-empty file."""
    handle = open(path, "rb")  # noqa: SIM115 - kept open for the map's lifetime
    try:
        if os.fstat(handle.fileno()).st_size == 0:
            raise FormatError("the file is empty")
        mm = mmap.mmap(handle.fileno(), 0, access=mmap.ACCESS_READ)
    except Exception:
        handle.close()
        raise
    return mm, handle


def _cos(degrees):
    """cos of an angle in degrees; exactly 0 at 90 so right angles stay exact."""
    return 0.0 if degrees == 90.0 else math.cos(math.radians(degrees))


def cell_from_parameters(a, b, c, alpha, beta, gamma):
    """Rows-are-vectors cell from lengths (Angstrom) and angles (degrees)."""
    if not all(math.isfinite(v) for v in (a, b, c, alpha, beta, gamma)):
        return None
    ca, cb, cg = _cos(alpha), _cos(beta), _cos(gamma)
    sg = 1.0 if gamma == 90.0 else math.sin(math.radians(gamma))
    if a <= 0 or b <= 0 or c <= 0 or abs(sg) < 1e-8:
        return None
    cx = c * cb
    cy = c * (ca - cb * cg) / sg
    cz2 = c * c - cx * cx - cy * cy
    if cz2 <= 1e-12 * c * c:
        return None
    return np.array(
        [[a, 0.0, 0.0], [b * cg, b * sg, 0.0], [cx, cy, math.sqrt(cz2)]],
        dtype=np.float64,
    )


class IndexedFrames:
    """Frames at known offsets of a memory-mapped file, decoded on demand.

    Subclasses implement ``_decode(index) -> float32 [n_atoms, 3]`` in Angstrom.
    Steps, times and boxes are collected while the file is indexed.
    """

    truncated = False  # the last frame was incomplete and is left out
    skipped = 0  # frames without coordinates (TRR velocities/forces only)
    time_unit = "ps"

    def __init__(self, path, mm, handle, offsets, n_atoms, steps, times, boxes):
        self.path = path
        self._mm = mm
        self._handle = handle
        self.offsets = list(offsets)
        self.n_atoms = int(n_atoms)
        self.n_frames = len(self.offsets)
        self.steps = list(steps)
        self.times = list(times)
        self.boxes = list(boxes)
        self.default_box = next((b for b in self.boxes if b is not None), None)

    # ---- frame source

    def read_frame(self, index):
        index = self._check_index(index)
        if self._mm is None:
            raise FormatError("the trajectory is closed")
        return self._decode(index), self.boxes[index]

    def time(self, index):
        value = self.times[self._check_index(index)]
        return None if value is None else float(value)

    def step(self, index):
        value = self.steps[self._check_index(index)]
        return None if value is None else int(value)

    def title(self, index):
        index = self._check_index(index)
        parts = []
        if self.times[index] is not None:
            parts.append(f"t= {self.times[index]:.3f} {self.time_unit}")
        if self.steps[index] is not None:
            parts.append(f"step {self.steps[index]}")
        return " ".join(parts)

    def close(self):
        self.release(self._mm, self._handle)
        self._mm = None
        self._handle = None

    # ---- helpers

    def check_atoms(self, n_atoms):
        if n_atoms is not None and int(n_atoms) != self.n_atoms:
            name = os.path.basename(self.path)
            count = self.n_atoms
            self.close()
            raise FormatError(
                f"{name} has {count} atoms per frame, the structure has {n_atoms}"
            )

    def _check_index(self, index):
        index = int(index)
        if not 0 <= index < self.n_frames:
            raise IndexError(f"frame {index} out of range (0-{self.n_frames - 1})")
        return index

    def _decode(self, index):  # pragma: no cover - interface
        raise NotImplementedError

    @staticmethod
    def release(mm, handle):
        for obj in (mm, handle):
            if obj is not None:
                try:
                    obj.close()
                except (BufferError, OSError, ValueError):
                    pass

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
