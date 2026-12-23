"""Trajectory formats, atom counts and finding the structure file for a trajectory.

A trajectory holds only coordinates; elements, names, residues and bonds come from a
structure file (GRO or PDB) with the same atoms.  For a trajectory the plugin looks
in its folder for a structure with the same atom count: one with the same name stem
first, then the usual GROMACS output and input names, then any other.
"""

import os

from . import dcd, xdr
from .frames import FormatError

READERS = {".xtc": xdr.open_xtc, ".trr": xdr.open_trr, ".dcd": dcd.open_dcd}
TRAJECTORY_EXTENSIONS = tuple(READERS)
STRUCTURE_EXTENSIONS = (".gro", ".pdb", ".ent")
FORMAT_NAMES = {
    ".xtc": "GROMACS XTC",
    ".trr": "GROMACS TRR",
    ".dcd": "CHARMM/NAMD/OpenMM DCD",
}
# Common GROMACS names, most likely to match a production run first.
PREFERRED_STEMS = (
    "md",
    "confout",
    "prod",
    "production",
    "npt",
    "nvt",
    "em",
    "minim",
    "conf",
    "system",
    "solv_ions",
    "start",
)

_COUNTS = {
    ".xtc": xdr.xtc_atom_count,
    ".trr": xdr.trr_atom_count,
    ".dcd": dcd.dcd_atom_count,
}


def extension(path):
    return os.path.splitext(path)[1].lower()


def is_trajectory(path):
    return extension(path) in READERS


def is_structure(path):
    return extension(path) in STRUCTURE_EXTENSIONS


def trajectory_atom_count(path):
    """Atoms per frame, from the first frame header."""
    counter = _COUNTS.get(extension(path))
    if counter is None:
        raise FormatError(f"not a supported trajectory: {os.path.basename(path)}")
    return int(counter(path))


def structure_atom_count(path):
    """Atoms in a GRO file (second line) or the first model of a PDB file."""
    ext = extension(path)
    if ext == ".gro":
        with open(path, "rb") as f:
            f.readline()
            line = f.readline()
        try:
            count = int(line.split()[0])
        except (IndexError, ValueError):
            raise FormatError(
                f"{os.path.basename(path)} is not a GRO file (no atom count)"
            ) from None
        if count <= 0:
            raise FormatError(
                f"{os.path.basename(path)} has an invalid atom count ({count})"
            )
        return count
    if ext in (".pdb", ".ent"):
        count = 0
        with open(path, "rb") as f:
            for line in f:
                if line.startswith((b"ATOM  ", b"HETATM")):
                    count += 1
                elif line[:6].rstrip() in (b"ENDMDL", b"END") and count:
                    break
        if not count:
            raise FormatError(f"{os.path.basename(path)} has no ATOM records")
        return count
    raise FormatError(f"not a supported structure file: {os.path.basename(path)}")


def _stem(path):
    return os.path.splitext(os.path.basename(path))[0].lower()


def _same_folder(a, b):
    a, b = (os.path.dirname(os.path.realpath(p)) for p in (a, b))
    return os.path.normcase(a) == os.path.normcase(b)


def _rank(path, stem):
    name = _stem(path)
    ext_rank = STRUCTURE_EXTENSIONS.index(extension(path))
    if name == stem:
        return (0, 0, ext_rank, name)
    if name in PREFERRED_STEMS:
        return (1, PREFERRED_STEMS.index(name), ext_rank, name)
    return (2, 0, ext_rank, name)


def candidates(trajectory):
    """Structure files beside a trajectory, most likely first."""
    folder = os.path.dirname(os.path.abspath(trajectory))
    stem = _stem(trajectory)
    try:
        names = os.listdir(folder)
    except OSError:
        return []
    found = [
        os.path.join(folder, n)
        for n in names
        if is_structure(n) and os.path.isfile(os.path.join(folder, n))
    ]
    return sorted(found, key=lambda p: _rank(p, stem))


def matching_structures(trajectory, n_atoms):
    """Candidates whose atom count equals n_atoms, most likely first."""
    out = []
    for path in candidates(trajectory):
        try:
            if structure_atom_count(path) == n_atoms:
                out.append(path)
        except (OSError, FormatError):
            continue
    return out


def find_structure(trajectory, n_atoms, current=None):
    """The structure to show a trajectory with, or None.

    ``current`` is the structure already open (from the Large System Viewer). It wins
    when its atom count matches, so opening a GRO and then its XTC just works, but a
    structure of another folder gives way to the file with the trajectory's name.
    """
    matches = matching_structures(trajectory, n_atoms)
    if matches and current and not _same_folder(current, trajectory):
        if _stem(matches[0]) == _stem(trajectory):
            return matches[0]
    if current and os.path.isfile(current) and is_structure(current):
        try:
            if structure_atom_count(current) == n_atoms:
                return current
        except (OSError, FormatError):
            pass
    return matches[0] if matches else None


def open_trajectory(path, n_atoms=None):
    """The frame source for a trajectory (the reader registered with the viewer)."""
    reader = READERS.get(extension(path))
    if reader is None:
        raise FormatError(f"not a supported trajectory: {os.path.basename(path)}")
    return reader(path, n_atoms)
