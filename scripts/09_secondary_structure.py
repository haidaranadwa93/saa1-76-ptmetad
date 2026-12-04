#!/usr/bin/env python
"""Step 9 - secondary-structure populations (replaces ss_analysis.py).

DSSP (MDTraj, simplified codes H/E/C); the population of a type is the
fraction of (frame, residue) pairs with that code, as published.

  A. vs temperature (Figure 5): raw (unweighted) trajectories listed in
     secondary_structure.trajectories
  B. along each pathway (Figures 2b, 2f, 4b, 4f), if secondary_structure.minima
     is true: ref.pdb + all frames of each minimum (selected_frames.pdb)

Outputs (results/secondary_structure/):
  <label>_average_ss_populations.txt, combined_average_ss_populations.dat,
  ss_population_plot_over_temperature.png,
  <pathway>_minima_ss_populations.dat, <pathway>_ss_population_plot_over_minima.png

Usage: python scripts/09_secondary_structure.py --config analysis.yaml
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402

from saa_ptmetad.config import load_config, require_files  # noqa: E402
from saa_ptmetad.minima import structure_entries  # noqa: E402
from saa_ptmetad.plotting import label, plt, save  # noqa: E402

MARKERS = ["o", "s", "d", "^", "v"]


def ss_populations(traj, codes):
    import mdtraj as md
    dssp = md.compute_dssp(traj, simplified=True)
    return np.array([(dssp == c).mean() for c in codes])


def load(path: Path, top: Path):
    import mdtraj as md
    return md.load(str(path)) if path.suffix == ".pdb" else md.load(str(path), top=str(top))


def write_and_plot(out, stem, labels, rows, names, xlabel, title, dpi):
    with open(out / f"{stem}.dat", "w") as fh:
        fh.write("#Average secondary structure populations over the entire ensemble:\n")
        fh.write("#label " + " ".join(n.replace(" ", "_") for n in names) + "\n")
        for lab, pops in zip(labels, rows):
            fh.write(f"{lab} " + " ".join(f"{p:.4f}" for p in pops) + "\n")
    rows = np.array(rows)
    x = np.arange(len(labels))
    fig, ax = plt.subplots(figsize=(12, 8))
    for k, name in enumerate(names):
        ax.plot(x, rows[:, k], label=name, marker=MARKERS[k % len(MARKERS)])
    ax.set_xticks(x, labels, fontsize=22); ax.tick_params(axis="y", labelsize=22)
    label(ax, xlabel, "Fraction of residues", title)
    ax.legend(fontsize=18, loc="upper right", bbox_to_anchor=(1, 0.35)); ax.grid(True)
    return fig


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    args = ap.parse_args(argv)

    cfg = load_config(args.config)
    ss = cfg.section("secondary_structure")
    codes, names = list(ss["types"]), list(ss["types"].values())
    top = cfg.path(ss["topology"])
    out, dpi = cfg.out("secondary_structure"), int(cfg["plots"]["dpi"])

    files = {str(k): cfg.path(v) for k, v in (ss.get("trajectories") or {}).items()}
    if files:
        require_files(*files.values())
        rows = []
        for lab, f in files.items():
            traj = load(f, top)
            pops = ss_populations(traj, codes)
            rows.append(pops)
            (out / f"{lab}_average_ss_populations.txt").write_text(
                "Average secondary structure populations over the entire ensemble:\n"
                "ss " + " ".join(names) + "\n1 " + " ".join(f"{p:.4f}" for p in pops) + "\n")
            print(f"{lab}: {traj.n_frames} frames, " + ", ".join(f"{c}={p:.3f}" for c, p in zip(codes, pops)))
        fig = write_and_plot(out, "combined_average_ss_populations", list(files), rows, names,
                             "Temperature", "Secondary Structure Populations Over Temperature", dpi)
        save(fig, out / "ss_population_plot_over_temperature.png", dpi)

    if ss.get("minima"):
        for pw in cfg["pathways"]:
            entries = structure_entries(cfg, pw, "pdb")
            rows = [ss_populations(load(s, top), codes) for _, _, s, _ in entries]
            labels = [lab for _, lab, _, _ in entries]
            fig = write_and_plot(out, f"{pw}_minima_ss_populations", labels, rows, names,
                                 "Minimum Index with the Reference Structure",
                                 "Secondary Structure Populations Over Minima", dpi)
            save(fig, out / f"{pw}_ss_population_plot_over_minima.png", dpi)


if __name__ == "__main__":
    main()
