#!/usr/bin/env python
"""Step 7 - SASA of the reference and of each minimum (replaces the gmx sasa /
gmx analyze loops, sasa.py, sasa-total.py, lines_with_ref.py, bars_all_res.py,
bars_with_ref.py and av_with_ref.py).

For every pathway, as in the original commands:
  echo <group> | gmx sasa -f minimum_XX/fit_selected_frames.xtc -s topol_4.tpr
        -o area_minimum<i>.xvg -or sasa_minimum<i>-res.xvg -tv vol_minimum<i>.xvg
  (and the same for ref.pdb -> area_ref.xvg, sasa_ref-res.xvg, vol_ref.xvg)

Then (results/sasa/<pathway>/):
  sasa_summary.dat                     total SASA (first frame, mean, std), hydrophobic SASA
  minimum_averages_with_ref.dat/.png   mean total SASA per minimum (was gmx analyze -av
                                       + av_with_ref.py)
  total_and_hydrophobic_sasa_plot.png  Figures S8-S11
  sasa_<region>_plot.png               e.g. APR 42-48, Figure 3
  per-residue line and bar plots       if sasa.per_residue_plots

Total SASA in the bar plots: sasa.total_from = first_frame (what sasa.py read)
or mean (the gmx analyze average). The hydrophobic and region SASA come from
the per-residue file, which gmx sasa averages over all frames.

Usage: python scripts/07_sasa.py --config analysis.yaml [--pathway hlda] [--force]
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402

from saa_ptmetad.config import load_config, require_files  # noqa: E402
from saa_ptmetad.gmx import require_executable, run  # noqa: E402
from saa_ptmetad.io import pdb_residues_by_name, read_table  # noqa: E402
from saa_ptmetad.minima import structure_entries  # noqa: E402
from saa_ptmetad.plotting import label, plt, save, style_axes  # noqa: E402

HYDROPHOBIC_NAMES = {"LEU", "ILE", "VAL", "ALA", "MET", "PHE", "TRP", "PRO"}


def gmx_sasa(gmx, structure, tpr, out, tag, group, force):
    files = {k: out / f"{p}_{tag}{s}.xvg" for k, p, s in
             (("o", "area", ""), ("or", "sasa", "-res"), ("tv", "vol", ""))}
    if all(f.exists() for f in files.values()) and not force:
        return files
    run([gmx, "sasa", "-f", structure, "-s", tpr, "-o", files["o"].name,
         "-or", files["or"].name, "-tv", files["tv"].name],
        stdin=f"{group}\n", cwd=out, log=out / "gmx.log")
    return files


def bar_plot(values, labels, title, ylim, path, dpi, overlay=None):
    fig, ax = plt.subplots(figsize=(12, 8))
    x = np.arange(len(values))
    ax.bar(x, values, color="blue", alpha=0.7, label="Total SASA" if overlay is not None else None)
    if overlay is not None:
        ax.bar(x, overlay, color="red", alpha=0.7, label="SASA for Hydrophobic Residues")
        ax.legend(fontsize=18)
    label(ax, "Minimum Index with the Reference Structure", "SASA (nm²)", title)
    ax.set_xticks(x, labels)
    ax.set_ylim(*ylim); style_axes(ax); ax.grid(axis="y")
    save(fig, path, dpi)


def per_residue_plots(res, names, hyd, out, dpi):
    """The plots of lines_with_ref.py, bars_all_res.py and bars_with_ref.py."""
    gmax = max(r[:, 1].max() for r in res) * 1.1

    def ticks(ax, residues, offset=0.0):
        ax.set_xticks(residues + offset, [str(int(r)) for r in residues], fontsize=8, rotation=90)

    for r, name in zip(res, names):
        resid, s = r[:, 0], r[:, 1]
        is_h = np.isin(resid.astype(int), list(hyd))
        fig, ax = plt.subplots(figsize=(10, 6))
        ax.plot(resid, s, label="Average SASA", color="blue", marker="o")
        for x in resid[is_h]:
            ax.axvspan(x - 0.5, x + 0.5, color="lightgray", alpha=0.5)
        ticks(ax, resid)
        ax.set(xlabel="Residue", ylabel="Area (nm²)", title=f"SASA per Residue - {name}.xvg", ylim=(0, gmax))
        ax.grid(); ax.legend(loc="upper left", bbox_to_anchor=(1, 1))
        save(fig, out / f"{name}_line_plot.png", dpi)

        fig, ax = plt.subplots(figsize=(12, 8))
        ax.bar(resid, s, color="blue", label="SASA per Residue", alpha=0.7)
        ax.bar(resid[is_h], s[is_h], color="gray", alpha=0.5)
        ticks(ax, resid)
        ax.set(xlabel="Residue", ylabel="Area (nm²)", title=f"SASA per Residue - {name}.xvg", ylim=(0, gmax))
        ax.grid(axis="y"); ax.legend(loc="upper left", bbox_to_anchor=(1, 1))
        save(fig, out / f"{name}_bar_plot.png", dpi)

        fig, ax = plt.subplots(figsize=(10, 6))
        ax.bar(resid[is_h], s[is_h], color="blue", alpha=0.7)
        ticks(ax, resid[is_h])
        ax.set(xlabel="Residue", ylabel="Area (nm²)",
               title=f"SASA for Hydrophobic Residues - {name}", ylim=(0, gmax))
        ax.grid(axis="y")
        save(fig, out / f"{name}_hydrophobic_bar_plot.png", dpi)

    colors = plt.cm.tab20(np.linspace(0, 1, 20))
    markers = ["o", "s", "D", "^", "v", "<", ">", "*", "P", "X"]
    fig, ax = plt.subplots(figsize=(12, 8))
    for i, (r, name) in enumerate(zip(res, names)):
        ax.plot(r[:, 0], r[:, 1], label=f"{name}.xvg", color=colors[i % 20],
                marker=markers[i % 10], markersize=8)
    for x in res[-1][np.isin(res[-1][:, 0].astype(int), list(hyd)), 0]:
        ax.axvspan(x - 0.5, x + 0.5, color="lightgray", alpha=0.5)
    ticks(ax, res[-1][:, 0])
    label(ax, "Residue", "Area (nm²)", "SASA per Residue - Combined (Lines)", size=14)
    ax.set_ylim(0, gmax); ax.grid(); ax.legend(loc="upper left", bbox_to_anchor=(1, 1))
    save(fig, out / "combined_line_plot_with_ref.png", dpi)

    fig, ax = plt.subplots(figsize=(14, 10))
    width = 0.8 / len(res)
    bar_colors = plt.cm.tab20(np.linspace(0, 1, len(res)))
    for i, (r, name) in enumerate(zip(res, names)):
        ax.bar(r[:, 0] + i * width, r[:, 1], width, label=f"{name}.xvg", color=bar_colors[i])
    ticks(ax, res[-1][:, 0], width * (len(res) / 2 - 0.5))
    label(ax, "Residue", "Area (nm²)", "SASA per Residue - Combined (Bars)", size=14)
    ax.set_ylim(0, gmax); ax.grid(axis="y"); ax.legend(loc="upper left", bbox_to_anchor=(1, 1))
    save(fig, out / "combined_bar_plot_with_ref.png", dpi)

    fig, ax = plt.subplots(figsize=(12, 8))
    for r, name in zip(res, names):
        m = np.isin(r[:, 0].astype(int), list(hyd))
        ax.bar(r[m, 0], r[m, 1], label=f"{name}.xvg", alpha=0.7)
    label(ax, "Residue", "Area (nm²)", "SASA for Hydrophobic Residues - Combined", size=14)
    ax.set_ylim(0, gmax); ax.grid(axis="y"); ax.legend(loc="upper left", bbox_to_anchor=(1, 1))
    ax.tick_params(axis="x", labelsize=8, labelrotation=90)
    save(fig, out / "combined_hydrophobic_bar_plot.png", dpi)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--pathway")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args(argv)

    cfg = load_config(args.config)
    s = cfg.section("sasa")
    gmx = require_executable(cfg["software"]["gmx"])
    tpr = cfg.path(cfg["trajectory"]["tpr"])
    ref = cfg.path(cfg["system"]["reference_pdb"])
    require_files(tpr, ref)
    dpi, hyd = int(cfg["plots"]["dpi"]), set(s["hydrophobic_residues"])

    from_names = pdb_residues_by_name(ref, HYDROPHOBIC_NAMES)
    if from_names != hyd:
        print(f"WARNING: sasa.hydrophobic_residues differs from the {sorted(HYDROPHOBIC_NAMES)} "
              f"residues of {ref.name}: only in config {sorted(hyd - from_names)}, "
              f"only in PDB {sorted(from_names - hyd)}")

    for pw in ([args.pathway] if args.pathway else list(cfg["pathways"])):
        out = cfg.out("sasa", pw)
        rows, labels, residues, names = [], [], [], []
        for idx, lab, struct, tag in structure_entries(cfg, pw, "xtc"):
            f = gmx_sasa(gmx, struct, tpr, out, tag, s["group"], args.force)
            area, r = read_table(f["o"])[:, 1], read_table(f["or"])
            hydro = r[np.isin(r[:, 0].astype(int), list(hyd)), 1].sum()
            std = area.std(ddof=1) if len(area) > 1 else 0.0
            rows.append((idx, area[0], area.mean(), std, len(area), hydro))
            residues.append(r); labels.append(lab); names.append(f"sasa_{tag}-res")
        rows = np.array(rows)
        np.savetxt(out / "sasa_summary.dat", rows, fmt=["%d", "%.4f", "%.4f", "%.4f", "%d", "%.4f"],
                   header="index total_first_frame total_mean total_std n_frames hydrophobic"
                          "   (index 0 = reference; nm^2)")
        np.savetxt(out / "minimum_averages_with_ref.dat", rows[:, [0, 2, 3, 4]],
                   fmt=["%d", "%.6e", "%.6e", "%d"], header="minimum average std n_frames   (0 = reference)")

        totals = rows[:, 1] if s["total_from"] == "first_frame" else rows[:, 2]
        bar_plot(totals, labels, "SASA Over Minima", s["ylim_total"],
                 out / "total_and_hydrophobic_sasa_plot.png", dpi, overlay=rows[:, 5])
        for region, res_ids in s["regions"].items():
            vals = [r[np.isin(r[:, 0].astype(int), res_ids), 1].sum() for r in residues]
            bar_plot(vals, labels, f"SASA Over Minima for {region}", s["ylim_region"],
                     out / f"sasa_{region}_plot.png", dpi)
        if s.get("per_residue_plots"):
            per_residue_plots(residues, names, hyd, out, dpi)

        fig, ax = plt.subplots(figsize=(10, 6))
        ax.plot(rows[:, 0], rows[:, 2], marker="o", linestyle="-", color="blue", label="SASA Average")
        ax.set_xticks(rows[:, 0], [str(int(i)) for i in rows[:, 0]])
        ax.set_xlabel("Minimum Index", size=16); ax.set_ylabel("SASA Average (nm²)", size=16)
        ax.set_title("SASA Average for each Minimum", size=18); ax.grid(); ax.legend()
        save(fig, out / "av_sasa_plot_with_ref.png", dpi)


if __name__ == "__main__":
    main()
