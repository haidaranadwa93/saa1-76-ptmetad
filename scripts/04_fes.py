#!/usr/bin/env python
"""Step 4 - reweighted free-energy profiles and surfaces at 310 K
(replaces 1d_FES-final.py and 2d_FES.py, and their copies for other CVs).

Weights: w = exp(V/kBT) of the metad.bias column of the matched COLVAR,
normalised (published method). FES in units of RT.

Inputs : colvar.matched_colvar (step 3), colvar.trajectory_cvs
Outputs (results/fes/):
  <cv>_FES.png, fes_1d_<cv>.dat             for every cv in fes.profiles_1d
  <cv>_FES_over_time.png                    cumulative profiles (Figures S5-S7)
  2D_FES_<x>_<y>.png, 2D_FES_<x>_<y>.dat    for every pair in fes.surfaces_2d

Usage: python scripts/04_fes.py --config analysis.yaml
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402

from saa_ptmetad.config import load_config, require_files  # noqa: E402
from saa_ptmetad.fes import (analysis_slice, bin_positions, fes_1d, fes_2d,  # noqa: E402
                             write_fes_2d)
from saa_ptmetad.io import read_table  # noqa: E402
from saa_ptmetad.plotting import apply_font, label, plt, save, style_axes  # noqa: E402
from saa_ptmetad.reweight import metad_weights  # noqa: E402

COLORS = ["b", "g", "r", "c", "m", "y", "orange", "purple", "brown", "pink", "gray"]


def load_weighted_cvs(cfg):
    """CV columns of COLVARs.dat and the matching weights (lengths checked)."""
    c = cfg["colvar"]
    bias_file, cv_file = cfg.path(c["matched_colvar"]), cfg.path(c["trajectory_cvs"])
    require_files(bias_file, cv_file)
    bias = read_table(bias_file)[:, int(c["bias_column"])]
    table = read_table(cv_file)
    if len(bias) != len(table):
        sys.exit(f"{bias_file.name} has {len(bias)} rows but {cv_file.name} has "
                 f"{len(table)}. Run scripts/03_match_colvar.py first.")
    cvs = {name: table[:, int(col)] for name, col in c["cv_columns"].items()}
    return cvs, metad_weights(bias, float(cfg["system"]["kbt"]))


def profile_1d(cfg, cvs, w, cv, out, dpi):
    f_cfg, c = cfg["fes"], cfg["colvar"]
    bins, mode, empty = int(f_cfg["bins"]), f_cfg["bin_position"], f_cfg["empty_bin_value"]
    lab = f_cfg["labels"].get(cv, cv)
    eq = int(c["equilibration_frames"])
    sl = analysis_slice(eq, bool(f_cfg["include_last_frame"]))
    x = cvs[cv]

    f, edges = fes_1d(x[sl], w[sl], bins, empty)
    xs = bin_positions(edges, mode)
    np.savetxt(out / f"fes_1d_{cv}.dat", np.column_stack([xs, f]), fmt="%.6f",
               header=f"{cv}  F/RT  (bins at {mode})")
    fig, ax = plt.subplots(figsize=(10, 8))
    ax.plot(xs, f, "tab:red", linewidth=3)
    label(ax, lab, "Free Energy (RT)", "Free Energy Profile")
    ax.set_ylim(*f_cfg["ylim_1d"]); style_axes(ax); ax.grid(axis="y")
    save(fig, out / f"{cv}_FES.png", dpi)

    # cumulative profiles up to each checkpoint (convergence figure)
    frames_per_ns = 1000.0 / float(c["frame_interval_ps"])
    fig, ax = plt.subplots(figsize=(10, 8))
    for k, t_ns in enumerate(f_cfg["time_checkpoints_ns"]):
        end = int(round(t_ns * frames_per_ns))
        fk, ek = fes_1d(x[eq:end], w[eq:end], bins, empty)
        ax.plot(bin_positions(ek, mode), fk, linewidth=1, color=COLORS[k % len(COLORS)],
                label=f"Up to {t_ns:g} ns")
    lines = ax.get_lines()
    first = ax.legend(handles=lines[:5], loc="upper left", title="Time Intervals", frameon=False)
    ax.legend(handles=lines[5:], loc="lower right", title="Time Intervals", frameon=False)
    ax.add_artist(first)
    label(ax, lab, "Free Energy (RT)", "Free Energy Profile Over Time")
    ax.set_ylim(*f_cfg["ylim_1d"]); style_axes(ax); ax.grid(axis="y")
    save(fig, out / f"{cv}_FES_over_time.png", dpi)


def surface_2d(cfg, cvs, w, xname, yname, out, dpi):
    f_cfg = cfg["fes"]
    bins, mode = int(f_cfg["bins"]), f_cfg["bin_position"]
    sl = analysis_slice(int(cfg["colvar"]["equilibration_frames"]), bool(f_cfg["include_last_frame"]))
    x, y = cvs[xname], cvs[yname]
    f, xe, ye = fes_2d(x[sl], y[sl], w[sl], [bins, bins])
    write_fes_2d(out / f"2D_FES_{xname}_{yname}.dat", f, xe, ye, xname, yname, bins, mode)

    X, Y = np.meshgrid(bin_positions(xe, mode), bin_positions(ye, mode))
    fig, ax = plt.subplots(figsize=(10, 8))
    cs = ax.contourf(X, Y, f.T, levels=int(f_cfg["contour_levels"]), cmap=f_cfg["cmap_2d"])
    cbar = fig.colorbar(cs)
    cbar.set_label("Free Energy (RT)", fontsize=26); cbar.ax.tick_params(labelsize=22)
    labels = f_cfg["labels"]
    label(ax, labels.get(xname, xname), labels.get(yname, yname), "2D Free Energy Surface")
    style_axes(ax, x_minor=True)
    ax.set_xlim(x.min(), x.max()); ax.set_ylim(y.min(), y.max())
    save(fig, out / f"2D_FES_{xname}_{yname}.png", dpi)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    args = ap.parse_args(argv)
    cfg = load_config(args.config)
    apply_font(cfg["plots"].get("font_family"))
    out, dpi = cfg.out("fes"), int(cfg["plots"]["dpi"])
    cvs, w = load_weighted_cvs(cfg)
    print(f"{len(w)} frames; effective sample size {1.0 / np.sum(w**2):.0f}")
    for cv in cfg["fes"]["profiles_1d"]:
        profile_1d(cfg, cvs, w, cv, out, dpi)
    for xname, yname in cfg["fes"]["surfaces_2d"]:
        surface_2d(cfg, cvs, w, xname, yname, out, dpi)


if __name__ == "__main__":
    main()
