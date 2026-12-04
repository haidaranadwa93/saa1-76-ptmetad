#!/usr/bin/env python
"""Step 5 - extract the frames of each minimum (replaces select-conformers.py).

For every pathway in the config and every minimum window, the frames of
COLVARs.dat inside the window (inclusive bounds) are written to an index file
and cut out of the 310 K trajectory with gmx trjconv (make whole + centre,
fit, PDB), exactly as before.

Outputs (results/minima/<pathway>/minimum_XX/):
  filtered_frames.ndx, colvar_selected.dat (was COLVARs-XX.dat),
  selected_frames.xtc, fit_pbc_selected_frames.xtc, fit_selected_frames.xtc,
  selected_frames.pdb
  results/minima/<pathway>/frame_counts.dat

Finished minima are skipped on a re-run (restartable); use --force to redo.

Usage: python scripts/05_select_minima.py --config analysis.yaml [--pathway hlda] [--force]
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402

from saa_ptmetad.config import load_config, require_files  # noqa: E402
from saa_ptmetad.gmx import require_executable, run  # noqa: E402
from saa_ptmetad.io import read_table, write_ndx  # noqa: E402


def frames_in_window(cvs: dict, window: dict) -> np.ndarray:
    """Row indices whose CVs all lie inside [lo, hi] (inclusive)."""
    mask = np.ones(len(next(iter(cvs.values()))), dtype=bool)
    for name, (lo, hi) in window.items():
        if name not in cvs:
            sys.exit(f"Window uses CV '{name}', which is not in colvar.cv_columns.")
        mask &= (cvs[name] >= lo) & (cvs[name] <= hi)
    return np.flatnonzero(mask)


def extract(gmx, tpr, xtc, ndx, d, g, log):
    """The four trjconv steps of the original script."""
    run([gmx, "trjconv", "-s", tpr, "-f", xtc, "-o", d / "selected_frames.xtc", "-fr", ndx],
        stdin=f"{g['output_group']}\n", cwd=d, log=log)
    run([gmx, "trjconv", "-f", d / "selected_frames.xtc", "-s", tpr,
         "-o", d / "fit_pbc_selected_frames.xtc", "-pbc", "whole", "-center"],
        stdin=f"{g['center_group']}\n{g['output_group']}\n", cwd=d, log=log)
    run([gmx, "trjconv", "-f", d / "fit_pbc_selected_frames.xtc", "-s", tpr,
         "-o", d / "fit_selected_frames.xtc", "-fit", "rot+trans"],
        stdin=f"{g['fit_group']}\n{g['output_group']}\n", cwd=d, log=log)
    run([gmx, "trjconv", "-f", d / "fit_selected_frames.xtc", "-s", tpr,
         "-o", d / "selected_frames.pdb"],
        stdin=f"{g['output_group']}\n", cwd=d, log=log)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--pathway", help="only this pathway (default: all)")
    ap.add_argument("--force", action="store_true", help="redo finished minima")
    ap.add_argument("--no-gmx", action="store_true", help="only write .ndx/.dat files")
    args = ap.parse_args(argv)

    cfg = load_config(args.config)
    c, g = cfg["colvar"], cfg["trajectory"]
    cv_file = cfg.path(c["trajectory_cvs"])
    tpr, xtc = cfg.path(g["tpr"]), cfg.path(g["xtc"])
    require_files(cv_file, *(() if args.no_gmx else (tpr, xtc)))
    gmx = None if args.no_gmx else require_executable(cfg["software"]["gmx"])

    data = read_table(cv_file)
    if not np.allclose(data[:, 0], np.arange(len(data))):
        print("Note: the time column of COLVARs.dat is not 0,1,2,...; frames are "
              "taken by row number (row i = trajectory frame i).")
    cvs = {name: data[:, int(col)] for name, col in c["cv_columns"].items()}

    pathways = cfg["pathways"]
    names = [args.pathway] if args.pathway else list(pathways)
    for pw in names:
        base = cfg.out("minima", pw)
        counts = []
        for idx, window in pathways[pw]["minima"].items():
            rows = frames_in_window(cvs, window)
            counts.append((int(idx), len(rows)))
            if len(rows) == 0:
                print(f"[{pw}] minimum {idx}: no frames in window, skipped.")
                continue
            d = cfg.out("minima", pw, f"minimum_{int(idx):02d}")
            ndx = d / "filtered_frames.ndx"
            write_ndx(ndx, rows + 1)          # trjconv -fr expects 1-based frames
            np.savetxt(d / "colvar_selected.dat", data[rows], fmt="%.6f")
            if gmx is None:
                continue
            if (d / "selected_frames.pdb").exists() and not args.force:
                print(f"[{pw}] minimum {idx}: {len(rows)} frames (already extracted)")
                continue
            print(f"[{pw}] minimum {idx}: {len(rows)} frames -> trjconv")
            extract(gmx, tpr, xtc, ndx, d, g, d / "gmx.log")
        np.savetxt(base / "frame_counts.dat", np.array(counts), fmt="%d",
                   header="minimum  n_frames")


if __name__ == "__main__":
    main()
