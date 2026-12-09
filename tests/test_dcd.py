"""DCD reader against an MDAnalysis reference and synthetic CHARMM/NAMD/X-PLOR files."""

import math

import pytest

np = pytest.importorskip("numpy")

from _helpers import data, reference, write_dcd

from md_trajectory_viewer import dcd
from md_trajectory_viewer.frames import FormatError


@pytest.fixture(scope="module")
def ref():
    return reference()


@pytest.fixture
def coords():
    return np.random.default_rng(3).uniform(0, 20, size=(4, 6, 3)).astype(np.float32)


def _all(frames):
    return np.array([frames.read_frame(i)[0] for i in range(frames.n_frames)])


def test_matches_mdanalysis(ref):
    with dcd.open_dcd(data("water300.dcd"), 300) as f:
        assert (f.n_frames, f.n_atoms, f.truncated) == (6, 300, False)
        np.testing.assert_allclose(_all(f), ref["dcd_x"], atol=1e-5)
        boxes = np.array([f.read_frame(i)[1] for i in range(6)])
        np.testing.assert_allclose(boxes, ref["dcd_box"], atol=1e-4)


def test_writer_reproduces_fixture(tmp_path, ref):
    with dcd.open_dcd(data("water300.dcd")) as f:
        x = _all(f)
        box = f.read_frame(0)[1]
    a = box[0, 0]
    cells = [[a, 90.0, a, 90.0, 90.0, a]] * len(x)
    path = write_dcd(tmp_path / "w.dcd", x, cells=cells)
    with dcd.open_dcd(str(path)) as g:
        np.testing.assert_allclose(_all(g), ref["dcd_x"], atol=1e-5)
        np.testing.assert_allclose(g.read_frame(0)[1], ref["dcd_box"][0], atol=1e-4)


@pytest.mark.parametrize("endian", ["<", ">"])
@pytest.mark.parametrize("marker", [4, 8])
def test_byte_orders_and_marker_sizes(tmp_path, coords, endian, marker):
    path = write_dcd(tmp_path / "e.dcd", coords, endian=endian, marker=marker)
    with dcd.open_dcd(str(path), 6) as f:
        assert f.n_frames == 4
        np.testing.assert_allclose(_all(f), coords)
    assert dcd.dcd_atom_count(str(path)) == 6


def test_xplor_header(tmp_path, coords):
    path = write_dcd(tmp_path / "x.dcd", coords, charmm=False, delta=2.0, nsavc=5)
    with dcd.open_dcd(str(path)) as f:
        np.testing.assert_allclose(_all(f), coords)
        assert f.default_box is None
        assert f.time(1) == pytest.approx(5 * 2.0 * dcd.AKMA_PS)


def test_times_from_istart_nsavc_delta(tmp_path, coords):
    delta_ps = 0.002
    path = write_dcd(
        tmp_path / "t.dcd",
        coords,
        istart=1000,
        nsavc=1000,
        delta=delta_ps / dcd.AKMA_PS,
    )
    with dcd.open_dcd(str(path)) as f:
        assert [f.step(i) for i in range(4)] == [1000, 2000, 3000, 4000]
        assert f.time(0) == pytest.approx(2.0, rel=1e-6)
        assert f.time(3) == pytest.approx(8.0, rel=1e-6)
        assert f.title(0) == "t= 2.000 ps step 1000"


def test_no_time_information(tmp_path, coords):
    path = write_dcd(tmp_path / "n.dcd", coords, nsavc=0)
    with dcd.open_dcd(str(path)) as f:
        assert f.time(0) is None and f.step(0) is None and f.title(0) == ""


def test_nset_zero_counts_frames_from_size(tmp_path, coords):
    path = write_dcd(tmp_path / "z.dcd", coords, nset=0)
    with dcd.open_dcd(str(path)) as f:
        assert f.n_frames == 4


def test_cosine_and_degree_cells(tmp_path, coords):
    cos = [[20.0, 0.0, 21.0, 0.0, 0.0, 22.0]] * 4  # CHARMM: cosines of 90 degrees
    deg = [[20.0, 90.0, 21.0, 90.0, 90.0, 22.0]] * 4
    tri = [[20.0, 0.5, 21.0, 0.0, 0.0, 22.0]] * 4  # gamma = 60 degrees
    for cells, expect_gamma in ((cos, 90.0), (deg, 90.0), (tri, 60.0)):
        path = write_dcd(tmp_path / "c.dcd", coords, cells=cells)
        with dcd.open_dcd(str(path)) as f:
            box = f.read_frame(0)[1]
            assert np.linalg.norm(box, axis=1) == pytest.approx([20, 21, 22])
            gamma = math.degrees(
                math.acos(box[0] @ box[1] / (np.linalg.norm(box[0]) * 21.0))
            )
            assert gamma == pytest.approx(expect_gamma)
            if expect_gamma == 90.0:
                assert box[1, 0] == 0.0  # exact: 90 - asin keeps it exact


def test_unit_cell_rejects_nonsense():
    assert dcd.unit_cell([0, 90, 10, 90, 90, 10]) is None
    assert dcd.unit_cell([10, 0, 10, 0, 0, -1]) is None


def test_four_dimensional_file(tmp_path, coords):
    path = write_dcd(tmp_path / "4d.dcd", coords, four_d=True)
    with dcd.open_dcd(str(path)) as f:
        assert f.n_frames == 4
        np.testing.assert_allclose(_all(f), coords)


def test_fixed_atoms(tmp_path, coords):
    """Fixed atoms are stored once; later frames hold only the free atoms."""
    fixed_idx = [1, 4]
    moving = coords.copy()
    moving[:, fixed_idx] = coords[0, fixed_idx]
    path = write_dcd(tmp_path / "f.dcd", moving, fixed=fixed_idx)
    with dcd.open_dcd(str(path), 6) as f:
        assert f.n_frames == 4
        np.testing.assert_allclose(_all(f), moving)
        np.testing.assert_allclose(f.read_frame(3)[0], moving[3])  # before frame 0


def test_truncated_file(tmp_path, coords):
    path = write_dcd(tmp_path / "t.dcd", coords)
    raw = path.read_bytes()
    path.write_bytes(raw[:-10])
    with dcd.open_dcd(str(path)) as f:
        assert f.n_frames == 3 and f.truncated


@pytest.mark.parametrize(
    "content, message",
    [
        (b"", "empty"),
        (b"\x54\x00\x00\x00XXXX" + b"\x00" * 90, "CORD"),
        (b"\x00" * 50, "CORD"),
    ],
)
def test_not_dcd(tmp_path, content, message):
    path = tmp_path / "bad.dcd"
    path.write_bytes(content)
    with pytest.raises(FormatError, match=message):
        dcd.open_dcd(str(path))


def test_header_without_frames(tmp_path, coords):
    path = write_dcd(tmp_path / "h.dcd", coords[:1])
    raw = path.read_bytes()
    path.write_bytes(raw[: len(raw) - 40])
    with pytest.raises(FormatError, match="no DCD frames"):
        dcd.open_dcd(str(path))


def test_mismatched_record_marker(tmp_path, coords):
    path = write_dcd(tmp_path / "m.dcd", coords)
    raw = bytearray(path.read_bytes())
    raw[88:92] = b"\x01\x00\x00\x00"  # end marker of the header record
    path.write_bytes(bytes(raw))
    with pytest.raises(FormatError, match="markers"):
        dcd.open_dcd(str(path))


def test_atom_count_mismatch(coords, tmp_path):
    path = write_dcd(tmp_path / "a.dcd", coords)
    with pytest.raises(FormatError, match="6 atoms per frame, the structure has 7"):
        dcd.open_dcd(str(path), 7)


def test_titles_are_kept(tmp_path, coords):
    path = write_dcd(tmp_path / "t.dcd", coords, titles=("REMARKS first", "second"))
    with dcd.open_dcd(str(path)) as f:
        assert f.title_text == "REMARKS first\nsecond"
