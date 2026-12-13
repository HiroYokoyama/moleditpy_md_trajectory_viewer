"""Regression tests for the v0.1.2 audit fixes."""

import math
import struct

import numpy as np
import pytest

from md_trajectory_viewer import dcd, frames, topology, xdr


def _trr_frame(
    *,
    version=b"GMX_trn_file",
    box_size=36,
    x_size=12,
    natoms=1,
    ir_size=0,
    e_size=0,
    vir_size=0,
    pres_size=0,
    top_size=0,
    sym_size=0,
    v_size=0,
    f_size=0,
    real=4,
):
    nchar = len(version)
    pad = (4 - (nchar % 4)) % 4
    header = struct.pack(">iii", xdr.TRR_MAGIC, nchar + 1, nchar) + version + b"\x00" * pad
    sizes = struct.pack(
        ">13i",
        ir_size,
        e_size,
        box_size,
        vir_size,
        pres_size,
        top_size,
        sym_size,
        x_size,
        v_size,
        f_size,
        natoms,
        0,
        0,
    )
    time_lam = struct.pack(">2d" if real == 8 else ">2f", 0.0, 0.0)
    payload_len = max(
        0,
        ir_size + e_size + box_size + vir_size + pres_size + top_size + sym_size + x_size + v_size + f_size,
    )
    return header + sizes + time_lam + b"\x00" * payload_len


def test_trr_rejects_negative_nchar_and_block_sizes(tmp_path):
    bad_nchar = tmp_path / "neg_nchar.trr"
    bad_nchar.write_bytes(struct.pack(">iii", xdr.TRR_MAGIC, 1, -4) + b"\x00" * 100)
    with pytest.raises(frames.FormatError):
        xdr.open_trr(str(bad_nchar))

    bad_block = tmp_path / "neg_block.trr"
    bad_block.write_bytes(_trr_frame(ir_size=-64))
    with pytest.raises(frames.FormatError):
        xdr.open_trr(str(bad_block))


def test_trr_rejects_misaligned_box_size(tmp_path):
    path = tmp_path / "bad_box.trr"
    path.write_bytes(_trr_frame(box_size=37, x_size=12, natoms=1))
    with pytest.raises(frames.FormatError, match="box_size"):
        xdr.open_trr(str(path))


def test_trr_atom_count_handles_long_version_string(tmp_path):
    path = tmp_path / "long_ver.trr"
    path.write_bytes(_trr_frame(version=b"V" * 240, box_size=36, x_size=24, natoms=2))
    assert xdr.trr_atom_count(str(path)) == 2


def test_xtc_rejects_non_finite_precision_and_inverted_bounds():
    natoms = 10
    bad_prec = struct.pack(">f3i3iii", math.inf, 0, 0, 0, 10, 10, 10, 9, 4) + b"\x00" * 4
    with pytest.raises(frames.FormatError, match="precision"):
        xdr.decode_xtc_coords(bad_prec, 0, natoms)

    bad_bounds = struct.pack(">f3i3iii", 1000.0, 10, 0, 0, 5, 10, 10, 9, 4) + b"\x00" * 4
    with pytest.raises(frames.FormatError, match="bounds"):
        xdr.decode_xtc_coords(bad_bounds, 0, natoms)

    bad_nbytes = struct.pack(">f3i3iii", 1000.0, 0, 0, 0, 10, 10, 10, 9, 999) + b"\x00" * 4
    with pytest.raises(frames.FormatError, match="compressed size"):
        xdr.decode_xtc_coords(bad_nbytes, 0, natoms)


def test_xtc_atom_count_validates_magic_and_consistency(tmp_path):
    large = tmp_path / "large.xtc"
    large.write_bytes(xdr._XTC_HEAD.pack(xdr.XTC_MAGIC_LARGE, 10, 0, 0.0, *([0.0] * 9), 10))
    with pytest.raises(frames.FormatError, match="magic 2023"):
        xdr.xtc_atom_count(str(large))

    mismatch = tmp_path / "mismatch.xtc"
    mismatch.write_bytes(xdr._XTC_HEAD.pack(xdr.XTC_MAGIC, 10, 0, 0.0, *([0.0] * 9), 9))
    with pytest.raises(frames.FormatError, match="inconsistent"):
        xdr.xtc_atom_count(str(mismatch))


def test_dcd_keeps_steps_when_delta_is_zero_and_validates_atom_count(tmp_path):
    def rec(payload):
        m = struct.pack("<i", len(payload))
        return m + payload + m

    icntrl = [0] * 20
    icntrl[0] = 2
    icntrl[1] = 100  # istart
    icntrl[2] = 50  # nsavc
    icntrl[19] = 24  # CHARMM
    hdr = b"CORD" + struct.pack("<20i", *icntrl)
    title = struct.pack("<i", 1) + b"test".ljust(80)
    coords = struct.pack("<2f", 1.0, 2.0)
    frame = rec(coords) * 3
    path = tmp_path / "zero_delta.dcd"
    path.write_bytes(rec(hdr) + rec(title) + rec(struct.pack("<i", 2)) + frame + frame)

    with dcd.open_dcd(str(path)) as trj:
        assert trj.steps == [100, 150]
        assert trj.times == [None, None]

    bad_atoms = tmp_path / "zero_atoms.dcd"
    bad_atoms.write_bytes(rec(hdr) + rec(title) + rec(struct.pack("<i", 0)))
    with pytest.raises(frames.FormatError, match="invalid atom count"):
        dcd.dcd_atom_count(str(bad_atoms))


def test_cell_from_parameters_and_box_reject_nan_and_degenerate():
    assert frames.cell_from_parameters(10.0, 10.0, 10.0, 120.0, 120.0, 120.0) is None
    assert frames.cell_from_parameters(math.nan, 10.0, 10.0, 90.0, 90.0, 90.0) is None
    assert xdr._box([math.nan] + [0.0] * 8, 10.0) is None
    valid = frames.cell_from_parameters(10.0, 10.0, 10.0, 90.0, 90.0, 90.0)
    assert valid is not None and np.allclose(np.diag(valid), [10.0, 10.0, 10.0])


def test_structure_atom_count_gro_zero_and_pdb_end_record(tmp_path):
    zero_gro = tmp_path / "zero.gro"
    zero_gro.write_text("title\n0\n0 0 0\n", encoding="utf-8")
    with pytest.raises(frames.FormatError, match="invalid atom count"):
        topology.structure_atom_count(str(zero_gro))

    pdb = tmp_path / "custom.pdb"
    pdb.write_text(
        "ATOM      1  C   MOL A   1       0.000   0.000   0.000  1.00  0.00           C\n"
        "ENDRES    comment line starting with END\n"
        "ATOM      2  O   MOL A   1       1.200   0.000   0.000  1.00  0.00           O\n"
        "END\n"
        "ATOM      3  H   MOL A   1       2.000   0.000   0.000  1.00  0.00           H\n",
        encoding="utf-8",
    )
    assert topology.structure_atom_count(str(pdb)) == 2
