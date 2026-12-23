"""Atom counts and finding the structure file for a trajectory."""

import os
import shutil

import pytest

pytest.importorskip("numpy")

from _helpers import data, write_gro, write_pdb

from md_trajectory_viewer import topology
from md_trajectory_viewer.frames import FormatError


@pytest.fixture
def run_dir(tmp_path):
    """A GROMACS-like run folder: conf/npt/md structures and an md.xtc."""
    shutil.copy(data("water300.xtc"), tmp_path / "md.xtc")
    for name in ("conf.gro", "npt.gro", "md.gro"):
        shutil.copy(data("water300.gro"), tmp_path / name)
    write_gro(tmp_path / "other.gro", 12)
    (tmp_path / "notes.txt").write_text("not a structure")
    return tmp_path


def test_extensions():
    assert topology.TRAJECTORY_EXTENSIONS == (".xtc", ".trr", ".dcd")
    assert topology.is_trajectory("A/B.XTC") and not topology.is_trajectory("a.gro")
    assert topology.is_structure("a.Gro") and topology.is_structure("x.ent")
    assert set(topology.FORMAT_NAMES) == set(topology.READERS)


def test_trajectory_atom_counts():
    assert topology.trajectory_atom_count(data("water300.xtc")) == 300
    assert topology.trajectory_atom_count(data("water300.trr")) == 300
    assert topology.trajectory_atom_count(data("water300.dcd")) == 300
    with pytest.raises(FormatError, match="not a supported trajectory"):
        topology.trajectory_atom_count(data("water300.gro"))


def test_structure_atom_counts(tmp_path):
    assert topology.structure_atom_count(data("water300.gro")) == 300
    assert topology.structure_atom_count(write_pdb(tmp_path / "a.pdb", 7)) == 7
    # Multi-model PDB: atoms of the first model only.
    assert topology.structure_atom_count(write_pdb(tmp_path / "m.pdb", 5, 3)) == 5
    bad = tmp_path / "bad.gro"
    bad.write_text("title only\n")
    with pytest.raises(FormatError, match="no atom count"):
        topology.structure_atom_count(str(bad))
    empty = tmp_path / "e.pdb"
    empty.write_text("REMARK nothing\nEND\n")
    with pytest.raises(FormatError, match="no ATOM"):
        topology.structure_atom_count(str(empty))
    with pytest.raises(FormatError, match="not a supported structure"):
        topology.structure_atom_count(data("water300.xtc"))


def test_candidates_ranking(run_dir):
    write_pdb(run_dir / "md.pdb", 300)
    names = [os.path.basename(p) for p in topology.candidates(str(run_dir / "md.xtc"))]
    # Same stem first (GRO before PDB), then GROMACS names in order, then the rest.
    assert names == ["md.gro", "md.pdb", "npt.gro", "conf.gro", "other.gro"]


def test_same_stem_wins(run_dir):
    shutil.copy(data("water300.gro"), run_dir / "traj.gro")
    shutil.copy(data("water300.xtc"), run_dir / "traj.xtc")
    found = topology.find_structure(str(run_dir / "traj.xtc"), 300)
    assert os.path.basename(found) == "traj.gro"


def test_matching_skips_wrong_counts_and_bad_files(run_dir):
    (run_dir / "broken.gro").write_text("x\n")
    matches = topology.matching_structures(str(run_dir / "md.xtc"), 300)
    assert [os.path.basename(p) for p in matches] == ["md.gro", "npt.gro", "conf.gro"]
    assert topology.matching_structures(str(run_dir / "md.xtc"), 12) == [
        str(run_dir / "other.gro")
    ]
    assert topology.find_structure(str(run_dir / "md.xtc"), 999) is None


def test_current_structure_wins_when_it_matches(run_dir, tmp_path_factory):
    elsewhere = tmp_path_factory.mktemp("elsewhere")
    current = shutil.copy(data("water300.gro"), elsewhere / "mine.gro")
    xtc = str(shutil.copy(run_dir / "md.xtc", run_dir / "traj.xtc"))
    assert topology.find_structure(xtc, 300, current=str(current)) == str(current)
    beside = str(run_dir / "npt.gro")
    xtc = str(run_dir / "md.xtc")
    assert topology.find_structure(xtc, 300, current=beside) == beside
    wrong = write_gro(elsewhere / "small.gro", 4)
    assert (
        os.path.basename(topology.find_structure(xtc, 300, current=wrong)) == "md.gro"
    )
    missing = str(elsewhere / "gone.gro")
    assert os.path.basename(topology.find_structure(xtc, 300, current=missing)) == (
        "md.gro"
    )
    xyz = elsewhere / "a.xyz"
    xyz.write_text("1\n\nH 0 0 0\n")
    assert os.path.basename(topology.find_structure(xtc, 300, current=str(xyz))) == (
        "md.gro"
    )


def test_structure_of_another_folder_gives_way_to_the_same_name(
    run_dir, tmp_path_factory
):
    # Another system can have the same number of atoms.
    folder = tmp_path_factory.mktemp("other")
    other = str(shutil.copy(data("water300.gro"), folder / "other_system.gro"))
    xtc = str(run_dir / "md.xtc")
    assert topology.find_structure(xtc, 300, current=other) == str(run_dir / "md.gro")


def test_missing_folder():
    assert topology.candidates(os.path.join("no", "such", "dir", "a.xtc")) == []


def test_open_trajectory_dispatch():
    for name in ("water300.xtc", "water300.trr", "water300.dcd"):
        with topology.open_trajectory(data(name), 300) as f:
            assert f.n_frames == 6
    with pytest.raises(FormatError):
        topology.open_trajectory(data("water300.gro"))
