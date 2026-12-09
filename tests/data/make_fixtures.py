"""Regenerate the test trajectories and their reference coordinates.

Source: the 1 ns acetate-in-water run (GROMACS 2025.3) of the MD System Builder
tutorial, ``examples/tutorial_acetate_in_water/results/md.gro`` and ``md.xtc`` in
https://github.com/HiroYokoyama/moleditpy_md_system_builder.

Needs MDAnalysis, which is NOT a dependency of the plugin: its readers and writers
(the xdrfile C library also used by GROMACS, and its own DCD code) are an independent
reference for this plugin's pure-Python readers.

    python make_fixtures.py <path to md.gro> <path to md.xtc>

Writes, beside this script:
    water300.gro        first 300 atoms (acetate, ions, water) of md.gro
    water300.xtc        6 frames, every 20th frame of md.xtc, written by MDAnalysis
    water300.trr        the same frames with coordinates and velocities
    water300.dcd        the same frames with unit cells (CHARMM layout)
    tiny3.gro / .xtc    3 atoms, the uncompressed XTC path
    mixed.trr           10 atoms; coordinate frames alternating with velocity-only ones
    wide.xtc            40 atoms spanning 20,000 nm: the large-integer XTC path
    coarse.xtc          50 atoms at precision 100, no box
    reference.npz       coordinates (Angstrom), boxes, times and steps as MDAnalysis
                        reads them back from each file
"""

import sys
from pathlib import Path

import MDAnalysis as mda
import numpy as np
from MDAnalysis.lib.formats.libmdaxdr import TRRFile, XTCFile

HERE = Path(__file__).resolve().parent
N_ATOMS = 300
STRIDE = 20


def main(gro, xtc):
    u = mda.Universe(gro, xtc)
    sel = u.atoms[:N_ATOMS]
    sel.write(str(HERE / "water300.gro"))
    frames = list(range(0, len(u.trajectory), STRIDE))[:6]

    with mda.Writer(str(HERE / "water300.xtc"), N_ATOMS) as w:
        for f in frames:
            u.trajectory[f]
            w.write(sel)
    with mda.Writer(str(HERE / "water300.dcd"), N_ATOMS, dt=10.0) as w:
        for f in frames:
            u.trajectory[f]
            w.write(sel)
    # TRR through the low-level writer so velocities, step and time are explicit.
    with TRRFile(str(HERE / "water300.trr"), "w") as trr:
        rng = np.random.default_rng(1)
        for f in frames:
            ts = u.trajectory[f]
            x = sel.positions / 10.0
            v = rng.normal(size=x.shape).astype(np.float32)
            trr.write(
                x,
                v,
                None,
                ts.triclinic_dimensions / 10.0,
                ts.data["step"],
                ts.time,
                0.0,
                N_ATOMS,
            )

    tiny = u.atoms[:3]
    tiny.write(str(HERE / "tiny3.gro"))
    with mda.Writer(str(HERE / "tiny3.xtc"), 3) as w:
        for f in frames[:3]:
            u.trajectory[f]
            w.write(tiny)

    # Velocity-only frames between coordinate frames (nstvout < nstxout).
    with TRRFile(str(HERE / "mixed.trr"), "w") as trr:
        box = np.eye(3, dtype=np.float32) * 2.0
        for k in range(4):
            x = (np.arange(30, dtype=np.float32).reshape(10, 3) + k) / 10.0
            v = np.full((10, 3), k, np.float32)
            trr.write(x, v, None, box, 2 * k, 2.0 * k, 0.0, 10)
            trr.write(None, v, None, box, 2 * k + 1, 2.0 * k + 1, 0.0, 10)

    # XTC paths the tutorial files do not reach.
    rng = np.random.default_rng(2)
    with XTCFile(str(HERE / "wide.xtc"), "w") as out:
        for k in range(3):
            # A span above 16,777 nm at precision 1000 needs the large-integer path.
            x = rng.uniform(0, 3, size=(40, 3)).astype(np.float32)
            x[0] = (20000.0 + k, 1.0, 1.0)
            out.write(x, np.eye(3, dtype=np.float32) * 3, k, float(k))
    with XTCFile(str(HERE / "coarse.xtc"), "w") as out:
        for k in range(3):
            x = rng.uniform(0, 3, size=(50, 3)).astype(np.float32)
            out.write(x, np.zeros((3, 3), np.float32), k, 0.5 * k, precision=100.0)

    ref = {}
    for name in ("wide", "coarse"):
        with XTCFile(str(HERE / f"{name}.xtc")) as fh:
            ref[f"{name}_x"] = np.array([r.x * 10 for r in fh], np.float32)
    with TRRFile(str(HERE / "mixed.trr")) as fh:
        ref["mixed_x"] = np.array([r.x * 10 for r in fh if r.hasx], np.float32)
    with XTCFile(str(HERE / "water300.xtc")) as fh:
        fr = list(fh)
        ref["xtc_x"] = np.array([r.x * 10 for r in fr], np.float32)
        ref["xtc_box"] = np.array([r.box * 10 for r in fr])
        ref["xtc_time"] = np.array([r.time for r in fr])
        ref["xtc_step"] = np.array([r.step for r in fr])
    with TRRFile(str(HERE / "water300.trr")) as fh:
        fr = list(fh)
        ref["trr_x"] = np.array([r.x * 10 for r in fr], np.float32)
        ref["trr_box"] = np.array([r.box * 10 for r in fr])
        ref["trr_time"] = np.array([r.time for r in fr])
        ref["trr_step"] = np.array([r.step for r in fr])
    d = mda.Universe(str(HERE / "water300.gro"), str(HERE / "water300.dcd"))
    ref["dcd_x"] = np.array([ts.positions.copy() for ts in d.trajectory], np.float32)
    ref["dcd_box"] = np.array([ts.triclinic_dimensions.copy() for ts in d.trajectory])
    with XTCFile(str(HERE / "tiny3.xtc")) as fh:
        ref["tiny_x"] = np.array([r.x * 10 for r in fh], np.float32)
    np.savez_compressed(HERE / "reference.npz", **ref)
    print("wrote fixtures for", len(frames), "frames")


if __name__ == "__main__":
    main(*sys.argv[1:3])
