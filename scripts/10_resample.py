#!/usr/bin/env python
"""Step 10 - draw frames of the 310 K trajectory with probability equal to
their reweighting factor (replaces resample-2.py).

Same weights as step 4 (exp(V/kBT), normalised). Sampling is without
replacement and uses a fixed random seed (resample.seed), so the output is
reproducible.

Output: resample.output (protein-only multi-model PDB)

Usage: python scripts/10_resample.py --config analysis.yaml
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402

from saa_ptmetad.config import load_config, require_files  # noqa: E402
from saa_ptmetad.io import read_table  # noqa: E402
from saa_ptmetad.reweight import metad_weights  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    args = ap.parse_args(argv)
    import mdtraj as md

    cfg = load_config(args.config)
    r, c = cfg.section("resample"), cfg["colvar"]
    bias_file = cfg.path(c["matched_colvar"])
    xtc, top = cfg.path(r["trajectory"]), cfg.path(cfg["system"]["reference_pdb"])
    require_files(bias_file, xtc, top)

    w = metad_weights(read_table(bias_file)[:, int(c["bias_column"])], float(cfg["system"]["kbt"]))
    topology = md.load_topology(str(top))
    with md.formats.XTCTrajectoryFile(str(xtc)) as fh:
        n_atoms = fh.read(1)[0].shape[1]
    if n_atoms != topology.n_atoms:
        sys.exit(f"{xtc.name} has {n_atoms} atoms but {top.name} has {topology.n_atoms}. "
                 "Use the protein-only trajectory (hpc/07_collect_for_analysis.sh writes it).")
    traj = md.load(str(xtc), top=str(top)).atom_slice(topology.select("protein"))
    if traj.n_frames != len(w):
        sys.exit(f"{traj.n_frames} frames but {len(w)} weights: run step 3 first.")

    rng = np.random.default_rng(int(r["seed"]))
    picked = np.sort(rng.choice(traj.n_frames, size=int(r["n_frames"]), replace=False, p=w))
    out = cfg.path(r["output"])
    out.parent.mkdir(parents=True, exist_ok=True)
    traj[picked].save_pdb(str(out))
    np.savetxt(out.with_suffix(".frames.dat"), picked, fmt="%d", header="selected frame indices (0-based)")
    print(f"Wrote {out} ({len(picked)} frames, seed {r['seed']})")


if __name__ == "__main__":
    main()
