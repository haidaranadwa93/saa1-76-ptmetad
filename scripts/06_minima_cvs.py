#!/usr/bin/env python
"""Step 6 - CVs of the reference and of every minimum, averages and plots
(replaces plumed-1..13.dat, plumed-ref.dat, calculate_averages.py,
final_COLVARs.dat by hand, plotting-02.py and av_std.py).

For the reference (ref.pdb) and each minimum (selected_frames.pdb), PLUMED
driver computes the CVs of inputs/plumed/minimum_cvs.dat.in. Then:
  av_min.dat / std_min.dat    column means / standard deviations per minimum
  final_COLVARs.dat           row 0 = reference, row i = minimum i
                              (column 0 = index, then the averaged CVs)
  plot_alpha_rmsd.png, plot_contact_map.png, plot_distances.png, plot_rg.png

Averages are plain means over the selected frames, as published.

Usage: python scripts/06_minima_cvs.py --config analysis.yaml [--pathway hlda] [--force]
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402

from saa_ptmetad.config import load_config, require_files  # noqa: E402
from saa_ptmetad.gmx import link_plumed_inputs, require_executable, run  # noqa: E402
from saa_ptmetad.io import read_table  # noqa: E402
from saa_ptmetad.plotting import label, plt, save, style_axes  # noqa: E402

OUT_NAME = "COLVAR_cvs.dat"
PLOTS = [  # file, title, y label, [(column, legend, marker)], ylim key
    ("plot_alpha_rmsd.png", "Alpha RMSD Over Minima", "Alpha RMSD",
     [("alpha_1", "aRMSD-1", "o"), ("alpha_2", "aRMSD-2", "s"),
      ("alpha_3", "aRMSD-3", "d"), ("alpha", "aRMSD", "^")], "alpha"),
    ("plot_contact_map.png", "Contact Map Over Minima", "Contact Map",
     [("CM.1", "CM-1", "o"), ("CM.2", "CM-2", "s"), ("CM.3", "CM-3", "d")], "contacts"),
    ("plot_distances.png", "Distance Over Minima", "Distance",
     [("d1", "d1", "o"), ("d2", "d2", "s"), ("d3", "d3", "d")], "distances"),
    ("plot_rg.png", "Rg Over Minima", "Rg", [("rg", "Rg", "o")], "rg"),
]


def plumed_cvs(cfg, plumed, structure: Path, d: Path, force: bool) -> np.ndarray:
    out = d / OUT_NAME
    if out.exists() and not force:
        return read_table(out)
    for old in d.glob(f"*{OUT_NAME}"):   # also PLUMED backups bck.*
        old.unlink()
    template = cfg.path(cfg["minima_cvs"]["plumed_template"]).read_text()
    (d / "plumed_cvs.dat").write_text(template.replace("@OUT@", OUT_NAME))
    link_plumed_inputs(cfg, d)
    run([plumed, "driver", "--plumed", "plumed_cvs.dat", "--mf_pdb", structure.resolve()],
        cwd=d, log=d / "plumed.log")
    return read_table(out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--pathway")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args(argv)

    cfg = load_config(args.config)
    plumed = require_executable(cfg["software"]["plumed"])
    m = cfg["minima_cvs"]
    cols, ylim, dpi = m["columns"], m["ylim"], int(cfg["plots"]["dpi"])
    ref = cfg.path(cfg["system"]["reference_pdb"])
    require_files(ref, cfg.path(m["plumed_template"]))

    for pw in ([args.pathway] if args.pathway else list(cfg["pathways"])):
        entries = [(0, "Ref", ref, cfg.out("minima", pw, "reference"))]
        for idx in cfg["pathways"][pw]["minima"]:
            d = cfg.path(cfg["output_root"]) / "minima" / pw / f"minimum_{int(idx):02d}"
            if (d / "selected_frames.pdb").exists():
                entries.append((int(idx), str(idx), d / "selected_frames.pdb", d))
            else:
                print(f"[{pw}] minimum {idx}: no selected_frames.pdb (run step 5), skipped")

        rows, labels = [], []
        for idx, lab, structure, d in entries:
            data = plumed_cvs(cfg, plumed, structure, d, args.force)
            mean = data.mean(axis=0)
            std = data.std(axis=0, ddof=1) if len(data) > 1 else np.zeros_like(mean)
            np.savetxt(d / "av_min.dat", mean[None], fmt="%.6f")
            np.savetxt(d / "std_min.dat", std[None], fmt="%.6f")
            rows.append(np.concatenate([[idx], mean[1:]]))
            labels.append(lab)
            print(f"[{pw}] {lab:>3}: {len(data)} frames")

        table = np.array(rows)
        base = cfg.out("minima", pw)
        names = sorted(cols, key=cols.get)
        np.savetxt(base / "final_COLVARs.dat", table, fmt="%.6f",
                   header="index " + " ".join(names) + "   (index 0 = reference)")

        x = table[:, 0]
        for fname, title, ylab, series, key in PLOTS:
            fig, ax = plt.subplots(figsize=(12, 8))
            for col, leg, marker in series:
                ax.plot(x, table[:, int(cols[col])], label=leg, marker=marker)
            label(ax, "Minimum Index with the Reference Structure", ylab, title)
            ax.set_xticks(x, labels)
            ax.set_ylim(*ylim[key]); style_axes(ax)
            ax.legend(fontsize=22); ax.grid(True)
            save(fig, base / fname, dpi)


if __name__ == "__main__":
    main()
