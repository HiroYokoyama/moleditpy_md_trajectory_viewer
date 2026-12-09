"""XTC reader against MDAnalysis references and a real GROMACS 2025.3 run."""

import struct
from itertools import pairwise
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")

from _helpers import TUTORIAL, data, reference

from md_trajectory_viewer import xdr
from md_trajectory_viewer.frames import FormatError


@pytest.fixture(scope="module")
def ref():
    return reference()


def _all(frames):
    return np.array([frames.read_frame(i)[0] for i in range(frames.n_frames)])


def test_matches_mdanalysis(ref):
    with xdr.open_xtc(data("water300.xtc"), 300) as f:
        assert (f.n_frames, f.n_atoms, f.truncated) == (6, 300, False)
        np.testing.assert_allclose(_all(f), ref["xtc_x"], atol=1e-4)
        boxes = np.array([f.read_frame(i)[1] for i in range(f.n_frames)])
        np.testing.assert_allclose(boxes, ref["xtc_box"], atol=1e-5)
        np.testing.assert_allclose(
            [f.time(i) for i in range(6)], ref["xtc_time"], atol=1e-6
        )
        assert [f.step(i) for i in range(6)] == list(ref["xtc_step"])


def test_positions_are_float32_angstrom():
    with xdr.open_xtc(data("water300.xtc")) as f:
        positions, box = f.read_frame(0)
        assert positions.dtype == np.float32 and positions.shape == (300, 3)
        # The tutorial box is about 3.2 nm: Angstrom values, rows are vectors.
        assert 30 < box[0, 0] < 35 and box[0, 1] == 0
        np.testing.assert_allclose(f.default_box, box)


def test_titles_name_time_and_step():
    with xdr.open_xtc(data("water300.xtc")) as f:
        assert f.title(0) == "t= 0.000 ps step 0"
        assert f.title(5) == "t= 1000.000 ps step 500000"


def test_uncompressed_small_frames(ref):
    """Nine atoms or fewer are stored as plain floats."""
    with xdr.open_xtc(data("tiny3.xtc"), 3) as f:
        assert f.n_frames == 3
        np.testing.assert_allclose(_all(f), ref["tiny_x"], atol=1e-5)


def test_large_integer_path(ref):
    """A coordinate span above 16,777 nm switches to per-axis bit widths."""
    with xdr.open_xtc(data("wide.xtc")) as f:
        np.testing.assert_allclose(_all(f), ref["wide_x"], atol=1e-3)
        assert f.read_frame(2)[0][0, 0] == pytest.approx(200020.0, abs=0.02)


def test_other_precision_and_no_box(ref):
    with xdr.open_xtc(data("coarse.xtc")) as f:
        np.testing.assert_allclose(_all(f), ref["coarse_x"], atol=1e-4)
        assert f.default_box is None and f.read_frame(1)[1] is None
        assert f.time(2) == pytest.approx(1.0)


def test_atom_count_mismatch_is_an_error():
    with pytest.raises(FormatError, match="300 atoms per frame, the structure has 299"):
        xdr.open_xtc(data("water300.xtc"), 299)


def test_atom_count_helper():
    assert xdr.xtc_atom_count(data("water300.xtc")) == 300
    with pytest.raises(FormatError):
        xdr.xtc_atom_count(data("water300.trr"))


def test_truncated_last_frame_is_left_out(tmp_path):
    """A run still writing its trajectory: the incomplete frame is skipped."""
    raw = Path(data("water300.xtc")).read_bytes()
    cut = tmp_path / "running.xtc"
    cut.write_bytes(raw[:-100])
    with xdr.open_xtc(str(cut)) as f:
        assert f.n_frames == 5 and f.truncated
        f.read_frame(4)
    head_only = tmp_path / "head.xtc"
    first = xdr._xtc_frame_size(raw, 0)[0]
    head_only.write_bytes(raw[: first + 20])
    with xdr.open_xtc(str(head_only)) as f:
        assert f.n_frames == 1 and f.truncated


@pytest.mark.parametrize(
    "content, message",
    [
        (b"", "empty"),
        (b"\x00" * 200, "magic"),
        (struct.pack(">i", 2023) + b"\x00" * 100, "2023"),
        (
            struct.pack(">iiif", 1995, 5, 0, 0.0) + b"\x00" * 36 + struct.pack(">i", 6),
            "inconsistent",
        ),
        (b"\x00\x00\x07\xcb", "truncated"),
    ],
)
def test_bad_files(tmp_path, content, message):
    path = tmp_path / "bad.xtc"
    path.write_bytes(content)
    with pytest.raises(FormatError, match=message):
        xdr.open_xtc(str(path))


def test_frames_with_different_atom_counts(tmp_path):
    a = Path(data("water300.xtc")).read_bytes()
    b = Path(data("tiny3.xtc")).read_bytes()
    path = tmp_path / "mixed.xtc"
    path.write_bytes(a + b)
    with pytest.raises(FormatError, match="frame 7 has 3 atoms"):
        xdr.open_xtc(str(path))


def test_corrupt_compressed_data_raises_format_error(tmp_path):
    raw = bytearray(Path(data("water300.xtc")).read_bytes())
    size = xdr._xtc_frame_size(raw, 0)[0]
    raw[120 : size - 8] = b"\xff" * (size - 128)
    path = tmp_path / "corrupt.xtc"
    path.write_bytes(bytes(raw))
    with xdr.open_xtc(str(path)) as f:
        with pytest.raises(FormatError, match="corrupt"):
            f.read_frame(0)
        f.read_frame(1)  # the other frames are unaffected


def test_invalid_small_index(tmp_path):
    raw = bytearray(Path(data("water300.xtc")).read_bytes())
    struct.pack_into(">i", raw, 56 + 28, 200)  # smallidx beyond the table
    path = tmp_path / "idx.xtc"
    path.write_bytes(bytes(raw))
    with xdr.open_xtc(str(path)) as f, pytest.raises(FormatError, match="small index"):
        f.read_frame(0)


def test_index_range_and_close():
    f = xdr.open_xtc(data("water300.xtc"))
    with pytest.raises(IndexError):
        f.read_frame(6)
    with pytest.raises(IndexError):
        f.read_frame(-1)
    f.close()
    f.close()  # twice is harmless
    with pytest.raises(FormatError, match="closed"):
        f.read_frame(0)


def test_magic_ints_table():
    """xdrfile's table: 73 entries, zero below FIRSTIDX, increasing after it."""
    m = xdr.MAGICINTS
    assert len(m) == 73 and xdr.FIRSTIDX == 9
    assert set(m[:9]) == {0} and m[9] == 8 and m[-1] == 2**24
    assert all(a < b for a, b in pairwise(m[9:]))


@pytest.mark.skipif(
    not (TUTORIAL / "md.xtc").exists(), reason="MD System Builder repo not beside"
)
def test_real_gromacs_run_matches_trjconv_output():
    """md.xtc (GROMACS 2025.3) against md_traj_50ps.gro made from it by gmx trjconv.

    trjconv wrapped atoms into the box, so positions agree modulo the box vectors.
    """
    with xdr.open_xtc(str(TUTORIAL / "md.xtc")) as f:
        assert (f.n_frames, f.n_atoms) == (101, 3302)
        lines = (TUTORIAL / "md_traj_50ps.gro").read_text().splitlines()
        n = int(lines[1])
        per = n + 3
        checked = 0
        for k in range(len(lines) // per):
            block = lines[k * per : (k + 1) * per]
            t = float(block[0].split("t=")[1].split()[0])
            index = next(i for i in range(f.n_frames) if abs(f.time(i) - t) < 1e-3)
            gro = np.array(
                [
                    [float(s[20:28]), float(s[28:36]), float(s[36:44])]
                    for s in block[2:-1]
                ]
            )
            positions, box = f.read_frame(index)
            frac = np.linalg.solve(box.T, (positions - gro * 10.0).T).T
            assert np.abs(frac - np.round(frac)).max() < 1e-3
            checked += 1
        assert checked == 21
