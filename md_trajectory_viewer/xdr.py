"""GROMACS XTC and TRR trajectories (XDR, big-endian), read without GROMACS.

XTC coordinates are decompressed with the algorithm of the xdrfile library
(``xdr3dfcoord``); TRR frames are plain arrays.  Files are indexed by scanning the frame
headers once, so frames are read on demand.  Coordinates are returned in Angstrom,
times in ps.
"""

import math
import struct

try:
    import numpy as np
except ImportError:  # pragma: no cover - numpy is a host dependency
    np = None

from .frames import FormatError, IndexedFrames, open_mmap

XTC_MAGIC = 1995
XTC_MAGIC_LARGE = 2023  # GROMACS 2023+, systems too large for a 32-bit byte count
TRR_MAGIC = 1993
NM = 10.0  # nm -> Angstrom

# xdrfile.c: magicints[] and FIRSTIDX
MAGICINTS = (
    0, 0, 0, 0, 0, 0, 0, 0, 0,
    8, 10, 12, 16, 20, 25, 32, 40, 50, 64,
    80, 101, 128, 161, 203, 256, 322, 406, 512, 645,
    812, 1024, 1290, 1625, 2048, 2580, 3250, 4096, 5060, 6501,
    8192, 10321, 13003, 16384, 20642, 26007, 32768, 41285, 52015, 65536,
    82570, 104031, 131072, 165140, 208063, 262144, 330280, 416127, 524287, 660561,
    832255, 1048576, 1321122, 1664510, 2097152, 2642245, 3329021, 4194304, 5284491, 6658042,
    8388607, 10568983, 13316085, 16777216,
)  # fmt: skip
FIRSTIDX = 9

_XTC_HEAD = struct.Struct(">iiif9fi")  # magic, natoms, step, time, box, natoms
_XTC_COMP = struct.Struct(">f3i3iii")  # precision, minint, maxint, smallidx, bytes


def _pad4(n):
    return (n + 3) & ~3


def _box(values, scale):
    """3x3 rows-are-vectors cell in Angstrom, or None for an all-zero or non-finite box."""
    box = np.asarray(values, dtype=np.float64).reshape(3, 3) * scale
    return None if not np.all(np.isfinite(box)) or not np.any(box) else box


# ------------------------------------------------------------------------ XTC


def _xtc_frame_size(mm, pos):
    """(size in bytes, natoms, step, time, box values) of the frame at pos."""
    if pos + _XTC_HEAD.size > len(mm):
        raise FormatError("truncated frame header")
    head = _XTC_HEAD.unpack_from(mm, pos)
    magic, natoms, step, time = head[:4]
    if magic == XTC_MAGIC_LARGE:
        raise FormatError(
            "this XTC file uses the large-system layout of GROMACS 2023 "
            "(magic 2023), which is not supported"
        )
    if magic != XTC_MAGIC:
        raise FormatError(f"bad XTC magic number {magic} at byte {pos}")
    if natoms <= 0 or head[-1] != natoms:
        raise FormatError(f"inconsistent atom count at byte {pos}")
    start = pos + _XTC_HEAD.size
    if natoms <= 9:
        size = _XTC_HEAD.size + 12 * natoms
    else:
        if start + _XTC_COMP.size > len(mm):
            raise FormatError("truncated frame header")
        nbytes = _XTC_COMP.unpack_from(mm, start)[-1]
        if nbytes < 0:
            raise FormatError(f"negative compressed size at byte {pos}")
        size = _XTC_HEAD.size + _XTC_COMP.size + _pad4(nbytes)
    return size, natoms, step, time, head[4:13]


class _Bits:
    """MSB-first bit reader over the compressed coordinate bytes."""

    __slots__ = ("data", "pos")

    def __init__(self, data):
        self.data = data
        self.pos = 0

    def read(self, n):
        pos = self.pos
        start = pos >> 3
        end = (pos + n + 7) >> 3
        chunk = int.from_bytes(self.data[start:end], "big")
        self.pos = pos + n
        return (chunk >> ((end - start) * 8 - (pos & 7) - n)) & ((1 << n) - 1)

    def read_ints(self, nbits, s1, s2):
        """receiveints() for three integers: 8-bit groups, least significant first."""
        full, rem = divmod(nbits, 8)
        raw = self.read(nbits)
        value = (
            int.from_bytes((raw >> rem).to_bytes(full, "big"), "little") if full else 0
        )
        if rem:
            value |= (raw & ((1 << rem) - 1)) << (8 * full)
        value, z = divmod(value, s2)
        x, y = divmod(value, s1)
        return x, y, z


def decode_xtc_coords(mm, pos, natoms):
    """Coordinates of one XTC frame (pos = start of the coordinate block), in nm."""
    if natoms <= 9:
        values = struct.unpack_from(f">{3 * natoms}f", mm, pos)
        return np.asarray(values, dtype=np.float32).reshape(natoms, 3)

    comp = _XTC_COMP.unpack_from(mm, pos)
    precision = comp[0]
    minint = comp[1:4]
    maxint = comp[4:7]
    smallidx = comp[7]
    nbytes = comp[8]
    if not (math.isfinite(precision) and precision > 0):
        raise FormatError(f"invalid XTC precision {precision}")
    if not FIRSTIDX <= smallidx < len(MAGICINTS):
        raise FormatError(f"invalid XTC small index {smallidx}")
    start = pos + _XTC_COMP.size
    if nbytes < 0 or start + nbytes > len(mm):
        raise FormatError(f"invalid XTC compressed size {nbytes}")
    bits = _Bits(bytes(mm[start : start + nbytes]))
    read = bits.read
    read_ints = bits.read_ints

    sizeint = [maxint[k] - minint[k] + 1 for k in range(3)]
    if any(s <= 0 for s in sizeint):
        raise FormatError("invalid XTC coordinate bounds")
    if any(s > 0xFFFFFF for s in sizeint):
        large = [max(int(s).bit_length(), 0) for s in sizeint]
        bitsize = 0
    else:
        large = None
        bitsize = (sizeint[0] * sizeint[1] * sizeint[2]).bit_length()
    mx, my, mz = minint
    s1, s2 = sizeint[1], sizeint[2]
    smaller = MAGICINTS[max(FIRSTIDX, smallidx - 1)] // 2
    smallnum = MAGICINTS[smallidx] // 2
    sizesmall = MAGICINTS[smallidx]

    out = [0] * (3 * natoms)
    n = 0  # atoms written
    i = 0  # atoms decoded
    run = 0  # persists between atoms, as in xdrfile
    try:
        while i < natoms:
            if large is None:
                x, y, z = read_ints(bitsize, s1, s2)
            else:
                x, y, z = read(large[0]), read(large[1]), read(large[2])
            i += 1
            px, py, pz = x + mx, y + my, z + mz
            is_smaller = 0
            if read(1):
                run = read(5)
                is_smaller = run % 3
                run -= is_smaller
                is_smaller -= 1
            if run > 0:
                for k in range(0, run, 3):
                    tx, ty, tz = read_ints(smallidx, sizesmall, sizesmall)
                    i += 1
                    tx += px - smallnum
                    ty += py - smallnum
                    tz += pz - smallnum
                    if k == 0:
                        # The writer swapped the first two atoms (better for water).
                        tx, px = px, tx
                        ty, py = py, ty
                        tz, pz = pz, tz
                        out[n * 3 : n * 3 + 3] = (px, py, pz)
                        n += 1
                    else:
                        px, py, pz = tx, ty, tz
                    out[n * 3 : n * 3 + 3] = (tx, ty, tz)
                    n += 1
            else:
                out[n * 3 : n * 3 + 3] = (px, py, pz)
                n += 1
            smallidx += is_smaller
            if is_smaller < 0:
                smallnum = smaller
                smaller = MAGICINTS[smallidx - 1] // 2 if smallidx > FIRSTIDX else 0
            elif is_smaller > 0:
                smaller = smallnum
                smallnum = MAGICINTS[smallidx] // 2
            if not FIRSTIDX <= smallidx < len(MAGICINTS):
                raise FormatError("corrupt XTC coordinate data")
            sizesmall = MAGICINTS[smallidx]
    except (ValueError, OverflowError, IndexError) as exc:
        raise FormatError(f"corrupt XTC coordinate data: {exc}") from None
    if n != natoms or bits.pos > 8 * nbytes:
        raise FormatError("corrupt XTC coordinate data")
    coords = np.asarray(out, dtype=np.float64).reshape(natoms, 3)
    return (coords / precision).astype(np.float32)


class XTCFrames(IndexedFrames):
    def _decode(self, index):
        start = self.offsets[index] + _XTC_HEAD.size
        return decode_xtc_coords(self._mm, start, self.n_atoms) * NM


def open_xtc(path, n_atoms=None):
    """XTCFrames for an XTC file; n_atoms (from the structure) is checked when given."""
    mm, handle = open_mmap(path)
    offsets, steps, times, boxes = [], [], [], []
    natoms = None
    pos = 0
    truncated = False
    try:
        while pos < len(mm):
            try:
                size, count, step, time, box = _xtc_frame_size(mm, pos)
            except FormatError:
                if not offsets:
                    raise
                truncated = True  # a frame still being written
                break
            if pos + size > len(mm):
                truncated = True
                break
            if natoms is None:
                natoms = count
            elif count != natoms:
                raise FormatError(f"frame {len(offsets) + 1} has {count} atoms")
            offsets.append(pos)
            steps.append(step)
            times.append(time)
            boxes.append(_box(box, NM))
            pos += size
    except Exception:
        IndexedFrames.release(mm, handle)
        raise
    if not offsets:
        IndexedFrames.release(mm, handle)
        raise FormatError("the file holds no XTC frames")
    frames = XTCFrames(
        path, mm, handle, offsets, natoms, steps=steps, times=times, boxes=boxes
    )
    frames.truncated = truncated
    frames.check_atoms(n_atoms)
    return frames


def xtc_atom_count(path):
    with open(path, "rb") as f:
        head = f.read(_XTC_HEAD.size)
    if len(head) < _XTC_HEAD.size:
        raise FormatError("not an XTC file")
    fields = _XTC_HEAD.unpack(head)
    magic, natoms = fields[0], fields[1]
    if magic == XTC_MAGIC_LARGE:
        raise FormatError(
            "this XTC file uses the large-system layout of GROMACS 2023 "
            "(magic 2023), which is not supported"
        )
    if magic != XTC_MAGIC:
        raise FormatError("not an XTC file")
    if natoms <= 0 or fields[-1] != natoms:
        raise FormatError("inconsistent XTC atom count")
    return natoms


# ------------------------------------------------------------------------ TRR

_TRR_SIZES = struct.Struct(">13i")
_TRR_FIELDS = (
    "ir_size",
    "e_size",
    "box_size",
    "vir_size",
    "pres_size",
    "top_size",
    "sym_size",
    "x_size",
    "v_size",
    "f_size",
    "natoms",
    "step",
    "nre",
)


def _trr_header(mm, pos):
    """(header dict, offset of the first data block) of the TRR frame at pos."""
    if pos + 12 > len(mm):
        raise FormatError("truncated frame header")
    magic, _slen, nchar = struct.unpack_from(">iii", mm, pos)
    if magic != TRR_MAGIC:
        raise FormatError(f"bad TRR magic number {magic} at byte {pos}")
    if nchar < 0:
        raise FormatError(f"negative TRR version length {nchar} at byte {pos}")
    p = pos + 12 + _pad4(nchar)
    if p + _TRR_SIZES.size > len(mm):
        raise FormatError("truncated frame header")
    head = dict(zip(_TRR_FIELDS, _TRR_SIZES.unpack_from(mm, p)))
    p += _TRR_SIZES.size
    for key in _TRR_FIELDS[:10]:
        if head[key] < 0:
            raise FormatError(f"negative TRR {key} ({head[key]}) at byte {pos}")
    natoms = head["natoms"]
    if natoms <= 0:
        raise FormatError(f"invalid atom count {natoms} at byte {pos}")
    if head["box_size"]:
        if head["box_size"] % 9 != 0:
            raise FormatError(f"invalid TRR box_size {head['box_size']} at byte {pos}")
        real = head["box_size"] // 9
    elif head["x_size"]:
        if head["x_size"] % (3 * natoms) != 0:
            raise FormatError(f"invalid TRR x_size {head['x_size']} at byte {pos}")
        real = head["x_size"] // (3 * natoms)
    elif head["v_size"]:
        if head["v_size"] % (3 * natoms) != 0:
            raise FormatError(f"invalid TRR v_size {head['v_size']} at byte {pos}")
        real = head["v_size"] // (3 * natoms)
    elif head["f_size"]:
        if head["f_size"] % (3 * natoms) != 0:
            raise FormatError(f"invalid TRR f_size {head['f_size']} at byte {pos}")
        real = head["f_size"] // (3 * natoms)
    else:
        raise FormatError(f"cannot tell the precision of the frame at byte {pos}")
    if real not in (4, 8):
        raise FormatError(f"invalid real size {real} at byte {pos}")
    fmt = ">2d" if real == 8 else ">2f"
    if p + 2 * real > len(mm):
        raise FormatError("truncated frame header")
    head["time"], head["lambda"] = struct.unpack_from(fmt, mm, p)
    head["real"] = real
    p += 2 * real
    return head, p


class TRRFrames(IndexedFrames):
    def __init__(self, *args, data_offsets, reals, **kwargs):
        super().__init__(*args, **kwargs)
        self._data = data_offsets  # offset of the x block of each frame
        self._reals = reals

    def _decode(self, index):
        dtype = ">f8" if self._reals[index] == 8 else ">f4"
        x = np.frombuffer(
            self._mm, dtype=dtype, count=3 * self.n_atoms, offset=self._data[index]
        )
        return (x.reshape(self.n_atoms, 3) * NM).astype(np.float32)


def open_trr(path, n_atoms=None):
    """TRRFrames for the frames of a TRR file that hold coordinates."""
    mm, handle = open_mmap(path)
    offsets, data, reals, steps, times, boxes = [], [], [], [], [], []
    natoms = None
    pos = 0
    truncated = False
    skipped = 0
    try:
        while pos < len(mm):
            try:
                head, p = _trr_header(mm, pos)
            except FormatError:
                if not offsets and not skipped:
                    raise
                truncated = True
                break
            sizes = (
                head["ir_size"]
                + head["e_size"]
                + head["box_size"]
                + head["vir_size"]
                + head["pres_size"]
                + head["top_size"]
                + head["sym_size"]
                + head["x_size"]
                + head["v_size"]
                + head["f_size"]
            )
            end = p + sizes
            if end > len(mm):
                truncated = True
                break
            if natoms is None:
                natoms = head["natoms"]
            elif head["natoms"] != natoms:
                raise FormatError(f"a frame has {head['natoms']} atoms, not {natoms}")
            if head["x_size"]:
                real = head["real"]
                if head["x_size"] != 3 * natoms * real:
                    raise FormatError(f"unexpected coordinate block at byte {pos}")
                box = None
                q = p + head["ir_size"] + head["e_size"]
                if head["box_size"]:
                    box = _box(
                        struct.unpack_from(">9d" if real == 8 else ">9f", mm, q), NM
                    )
                q += (
                    head["box_size"]
                    + head["vir_size"]
                    + head["pres_size"]
                    + head["top_size"]
                    + head["sym_size"]
                )
                offsets.append(pos)
                data.append(q)
                reals.append(real)
                steps.append(head["step"])
                times.append(head["time"])
                boxes.append(box)
            else:
                skipped += 1  # velocities or forces only
            pos = end
    except Exception:
        IndexedFrames.release(mm, handle)
        raise
    if not offsets:
        IndexedFrames.release(mm, handle)
        if skipped:
            raise FormatError(
                "the TRR file holds no coordinates (only velocities or forces)"
            )
        raise FormatError("the file holds no TRR frames")
    frames = TRRFrames(
        path,
        mm,
        handle,
        offsets,
        natoms,
        steps=steps,
        times=times,
        boxes=boxes,
        data_offsets=data,
        reals=reals,
    )
    frames.truncated = truncated
    frames.skipped = skipped
    frames.check_atoms(n_atoms)
    return frames


def trr_atom_count(path):
    with open(path, "rb") as f:
        prefix = f.read(12)
        if len(prefix) < 12:
            raise FormatError("not a TRR file")
        magic, _slen, nchar = struct.unpack(">iii", prefix)
        if magic != TRR_MAGIC or nchar < 0 or nchar > 1_000_000:
            raise FormatError("not a TRR file")
        rest = f.read(_pad4(nchar) + _TRR_SIZES.size + 16)
    try:
        info, _p = _trr_header(prefix + rest, 0)
    except (FormatError, struct.error):
        raise FormatError("not a TRR file") from None
    return info["natoms"]
