"""TRR reader against MDAnalysis references and synthetic edge cases."""

from pathlib import Path

import pytest

np = pytest.importorskip("numpy")

from _helpers import data, reference, write_trr

from md_trajectory_viewer import xdr
from md_trajectory_viewer.frames import FormatError


@pytest.fixture(scope="module")
def ref():
    return reference()


def _all(frames):
    return np.array([frames.read_frame(i)[0] for i in range(frames.n_frames)])


def test_matches_mdanalysis(ref):
    with xdr.open_trr(data("water300.trr"), 300) as f:
        assert (f.n_frames, f.skipped, f.truncated) == (6, 0, False)
        np.testing.assert_allclose(_all(f), ref["trr_x"], atol=1e-5)
        boxes = np.array([f.read_frame(i)[1] for i in range(6)])
        np.testing.assert_allclose(boxes, ref["trr_box"], atol=1e-5)
        np.testing.assert_allclose([f.time(i) for i in range(6)], ref["trr_time"])
        assert [f.step(i) for i in range(6)] == list(ref["trr_step"])


def test_trr_and_xtc_of_the_same_frames_agree(ref):
    """Same frames: TRR is exact, XTC within its 0.001 nm precision."""
    with (
        xdr.open_trr(data("water300.trr")) as trr,
        xdr.open_xtc(data("water300.xtc")) as xtc,
    ):
        np.testing.assert_allclose(_all(trr), _all(xtc), atol=0.006)


def test_velocity_only_frames_are_skipped(ref):
    with xdr.open_trr(data("mixed.trr"), 10) as f:
        assert (f.n_frames, f.skipped) == (4, 4)
        assert [f.step(i) for i in range(4)] == [0, 2, 4, 6]
        np.testing.assert_allclose(_all(f), ref["mixed_x"], atol=1e-6)


def test_only_velocities_is_an_error(tmp_path):
    path = write_trr(tmp_path / "v.trr", np.zeros((2, 4, 3)), velocity_only=(0, 1))
    with pytest.raises(FormatError, match="no coordinates"):
        xdr.open_trr(str(path))


@pytest.mark.parametrize("double", [False, True])
def test_single_and_double_precision(tmp_path, double):
    x = np.random.default_rng(0).uniform(0, 3, size=(3, 7, 3))
    boxes = [np.diag([3.0, 3.1, 3.2])] * 3
    path = write_trr(tmp_path / "p.trr", x, double=double, boxes=boxes)
    with xdr.open_trr(str(path), 7) as f:
        assert f.n_frames == 3
        np.testing.assert_allclose(_all(f), x * 10, atol=1e-4)
        np.testing.assert_allclose(f.read_frame(2)[1], np.diag([30.0, 31.0, 32.0]))
        assert f.time(1) == pytest.approx(0.5) and f.step(2) == 20
        assert f.title(1) == "t= 0.500 ps step 10"


def test_zero_box_is_none(tmp_path):
    path = write_trr(tmp_path / "z.trr", np.ones((1, 4, 3)), boxes=[np.zeros((3, 3))])
    with xdr.open_trr(str(path)) as f:
        assert f.read_frame(0)[1] is None and f.default_box is None


def test_truncated_last_frame(tmp_path):
    raw = Path(data("water300.trr")).read_bytes()
    path = tmp_path / "cut.trr"
    path.write_bytes(raw[:-50])
    with xdr.open_trr(str(path)) as f:
        assert f.n_frames == 5 and f.truncated


def test_bad_files(tmp_path):
    for content, message in (
        (b"", "empty"),
        (b"\x00" * 120, "magic"),
        (b"\x00\x00\x07\xc9", "truncated"),
    ):
        path = tmp_path / "bad.trr"
        path.write_bytes(content)
        with pytest.raises(FormatError, match=message):
            xdr.open_trr(str(path))


def test_atom_count_checks():
    assert xdr.trr_atom_count(data("water300.trr")) == 300
    with pytest.raises(FormatError):
        xdr.trr_atom_count(data("water300.xtc"))
    with pytest.raises(FormatError, match="the structure has 10"):
        xdr.open_trr(data("water300.trr"), 10)


def test_changing_atom_count_is_an_error(tmp_path):
    a = write_trr(tmp_path / "a.trr", np.zeros((1, 4, 3)))
    b = write_trr(tmp_path / "b.trr", np.zeros((1, 5, 3)))
    joined = tmp_path / "ab.trr"
    joined.write_bytes(a.read_bytes() + b.read_bytes())
    with pytest.raises(FormatError, match="5 atoms"):
        xdr.open_trr(str(joined))


def test_writer_matches_fixture_layout(tmp_path, ref):
    """The synthetic writer produces files the reference frames agree with."""
    with xdr.open_trr(data("water300.trr")) as f:
        x = _all(f) / 10.0
    path = write_trr(tmp_path / "w.trr", x)
    with xdr.open_trr(str(path)) as g:
        np.testing.assert_allclose(_all(g), ref["trr_x"], atol=1e-5)
