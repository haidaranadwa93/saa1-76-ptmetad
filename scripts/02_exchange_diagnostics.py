#!/usr/bin/env python
"""Step 2 - replica-exchange diagnostics (replaces pe.py, pe_all.py,
diffusion.py, num_round_trips_in_temp_space.py, comb_CV_plot.py).

Inputs : replicas.energy_files     pe_XX.xvg from `gmx energy` (Potential)
         replicas.replica_temp_xvg, replica_index_xvg   from demux.pl
         colvar.ptmetad_colvar     COLVAR of the 310 K replica
Outputs (results/exchange/):
  pe.png, pe_1.png ...            potential-energy distributions (Figure S2)
  replica_06_diffusion.png/.txt   replica 06 in temperature space (Figure S4)
  Temp_310_diffusion.png/.txt     replicas visiting 310 K
  round_trips.png, round_trips.dat
  CV_rep_6.png                    HLDA CV vs time at 310 K (Figure S3)

Usage: python scripts/02_exchange_diagnostics.py --config analysis.yaml [--skip pe ...]
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402
from scipy.stats import gaussian_kde  # noqa: E402

from saa_ptmetad.config import load_config, require_files  # noqa: E402
from saa_ptmetad.io import read_table  # noqa: E402
from saa_ptmetad.plotting import label, plt, save  # noqa: E402

PARTS = ("pe", "diffusion", "round_trips", "cv")


def potential_energy(path):
    """Potential energy column; the first data line is skipped (as published)."""
    return read_table(path)[1:, 1]


def kde_curve(data):
    kde = gaussian_kde(data)
    x = np.linspace(data.min(), data.max(), 1000)
    return x, kde(x) * len(data)   # scaled by the number of points, as published


def plot_pe(cfg, out, dpi):
    r = cfg["replicas"]
    n = int(r["n_replicas"])
    files = [cfg.path(r["energy_files"].format(replica=i)) for i in range(n)]
    require_files(*files)
    curves = [kde_curve(potential_energy(f)) for f in files]

    fig, ax = plt.subplots(figsize=(15, 6))
    for i, (x, y) in enumerate(curves):
        ax.plot(x, y, linewidth=1, label=f"Replica_{i:02d}", alpha=0.5)
    ax.set_title("Potential Energy"); ax.set_xlabel("Potential Energy"); ax.set_ylabel("Frequency")
    ax.legend(loc="upper left", bbox_to_anchor=(1.05, 1), fontsize="small", ncol=3)
    save(fig, out / "pe.png", dpi)

    size = int(r["pe_group_size"])
    for g, start in enumerate(range(0, n, size), start=1):
        fig, ax = plt.subplots(figsize=(10, 6))
        for i in range(start, min(start + size, n)):
            ax.plot(*curves[i], label=f"Replica_{i:02d}", alpha=0.5)
        ax.set_title("Potential Energy"); ax.set_xlabel("Potential Energy"); ax.set_ylabel("Frequency")
        ax.legend(loc="upper right", fontsize="small", ncol=3)
        save(fig, out / f"pe_{g}.png", dpi)


def plot_diffusion(cfg, out, dpi):
    r = cfg["replicas"]
    rt_path, ri_path = cfg.path(r["replica_temp_xvg"]), cfg.path(r["replica_index_xvg"])
    require_files(rt_path, ri_path)
    rep, tidx = int(r["target_replica"]), int(r["target_temperature_index"])
    temp_k = cfg["system"]["temperature_K"]
    plt.rcParams["agg.path.chunksize"] = 10000

    replica_temp = read_table(rt_path)
    fig, ax = plt.subplots()
    ax.plot(replica_temp[:, 0] / 1000, replica_temp[:, rep + 1], linewidth=0.05)
    ax.set_title(f"Replica {rep:02d}"); ax.set_xlabel("Time (ns)"); ax.set_ylabel("Temperature index")
    save(fig, out / f"replica_{rep:02d}_diffusion.png", dpi)
    np.savetxt(out / f"replica_{rep:02d}_diffusion.txt", replica_temp[:, rep + 1], fmt="%.2f")

    replica_index = read_table(ri_path)
    fig, ax = plt.subplots()
    ax.plot(replica_index[:, 0] / 1000, replica_index[:, tidx + 1], linewidth=0.5)
    ax.set_title(f"Temperature {temp_k}"); ax.set_xlabel("Time (ns)"); ax.set_ylabel("Replica index")
    save(fig, out / f"Temp_{temp_k}_diffusion.png", dpi)
    np.savetxt(out / f"Temp_{temp_k}_diffusion.txt", replica_index[:, tidx + 1], fmt="%.2f")


def count_round_trips(temperature_index):
    """Arrivals at the lowest (down) / highest (up) temperature coming from
    the opposite end, per replica (same rule as the original script)."""
    t = np.asarray(temperature_index).astype(int)
    top = t.shape[1] - 1
    state = np.zeros(t.shape[1])
    up, down = np.zeros(t.shape[1]), np.zeros(t.shape[1])
    for row in t:
        bottom, high = row == 0, row == top
        down += bottom & (state == 1)
        up += high & (state == -1)
        state = np.where(bottom, -1, np.where(high, 1, state))
    return up, down


def plot_round_trips(cfg, out, dpi):
    path = cfg.path(cfg["replicas"]["replica_temp_xvg"])
    require_files(path)
    up, down = count_round_trips(read_table(path)[:, 1:])
    np.savetxt(out / "round_trips.dat", np.column_stack([np.arange(len(up)), up, down]),
               fmt="%d", header="replica  bottom->top  top->bottom(plotted)")
    fig, ax = plt.subplots()
    ax.bar(np.arange(len(down)), down)
    ax.set_xlabel("replica index"); ax.set_ylabel("# of round trips in temperature space")
    save(fig, out / "round_trips.png", dpi)


def plot_cv(cfg, out, dpi):
    path = cfg.path(cfg["colvar"]["ptmetad_colvar"])
    require_files(path)
    data = read_table(path)
    t = data[:, 0] / 1000
    rep, temp_k = int(cfg["replicas"]["target_replica"]), cfg["system"]["temperature_K"]
    fig, ax = plt.subplots(figsize=(15, 8))
    ax.plot(t, data[:, int(cfg["replicas"]["hlda_column"])], linewidth=0.5, color="black")
    label(ax, "time (ns)", "HLDA CV", f"The Diffusion of the HLDA CV at T={temp_k}K Over Time")
    ax.tick_params(labelsize=22)
    ax.set_xlim(t.min(), t.max())
    save(fig, out / f"CV_rep_{rep}.png", dpi)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--skip", nargs="*", default=[], choices=PARTS)
    args = ap.parse_args(argv)
    cfg = load_config(args.config)
    out, dpi = cfg.out("exchange"), int(cfg["plots"]["dpi"])
    for name, fn in zip(PARTS, (plot_pe, plot_diffusion, plot_round_trips, plot_cv)):
        if name not in args.skip:
            print(f"[{name}]")
            fn(cfg, out, dpi)


if __name__ == "__main__":
    main()
