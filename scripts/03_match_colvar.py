#!/usr/bin/env python
"""Step 3 - keep the COLVAR rows that belong to trajectory frames
(replaces the manual creation of modi_COLVAR.6).

COLVAR.6 is written every 1 ps, traj_comp_06.xtc every 10 ps. This script
writes the COLVAR lines whose time equals a trajectory frame time, unchanged
(same numbers, same columns), so that row i of the output and row i of
COLVARs.dat (plumed driver on the same trajectory) describe the same frame.

If the run was restarted, PLUMED may have written some times twice; the last
occurrence (the one from the continued run) is kept.

method: trajectory_times  frame times are read from colvar.trajectory_xtc
                          (needs mdtraj; only the time stamps are read)
        every_nth         every colvar.every_nth-th row from colvar.start_row

Output: colvar.matched_colvar, checked to have as many rows as colvar.trajectory_cvs.

Usage: python scripts/03_match_colvar.py --config analysis.yaml
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402

from saa_ptmetad.config import load_config, require_files  # noqa: E402
from saa_ptmetad.io import read_table  # noqa: E402


def read_colvar_lines(path):
    """Header line and {time: line}; later duplicates replace earlier ones."""
    header, rows = None, {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                if header is None and line.startswith("#! FIELDS"):
                    header = line
                continue
            if line.strip():
                rows[float(line.split()[0])] = line if line.endswith("\n") else line + "\n"
    times = np.array(sorted(rows))
    return header, times, [rows[t] for t in times]


def xtc_times(path, chunk=1000):
    import mdtraj as md
    times = []
    with md.formats.XTCTrajectoryFile(str(path)) as f:
        while True:
            _, t, _, _ = f.read(n_frames=chunk, atom_indices=[0])
            if len(t) == 0:
                break
            times.append(t)
    return np.concatenate(times).astype(float)


def match_times(colvar_times, frame_times, tol=1e-3):
    """Row index in colvar_times for every frame time (error if one is missing)."""
    idx = np.clip(np.searchsorted(colvar_times, frame_times), 0, len(colvar_times) - 1)
    prev = np.clip(idx - 1, 0, len(colvar_times) - 1)
    best = np.where(np.abs(colvar_times[prev] - frame_times) < np.abs(colvar_times[idx] - frame_times), prev, idx)
    bad = np.abs(colvar_times[best] - frame_times) > tol
    if bad.any():
        sys.exit(f"{bad.sum()} trajectory frame time(s) have no COLVAR row, e.g. "
                 f"t = {frame_times[bad][:5]} ps. Check the COLVAR stride.")
    return best


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    args = ap.parse_args(argv)
    cfg = load_config(args.config)
    c = cfg.section("colvar")
    src, cvs = cfg.path(c["ptmetad_colvar"]), cfg.path(c["trajectory_cvs"])
    require_files(src, cvs)

    header, times, lines = read_colvar_lines(src)
    if c.get("method", "trajectory_times") == "trajectory_times":
        xtc = cfg.path(c["trajectory_xtc"])
        require_files(xtc)
        keep = match_times(times, xtc_times(xtc))
    else:
        keep = np.arange(int(c["start_row"]), len(lines), int(c["every_nth"]))

    n_cv = len(read_table(cvs))
    if len(keep) != n_cv:
        sys.exit(f"Matched {len(keep)} COLVAR rows but {cvs.name} has {n_cv} rows. "
                 "They must describe the same frames.")

    dst = cfg.path(c["matched_colvar"])
    dst.parent.mkdir(parents=True, exist_ok=True)
    with open(dst, "w") as fh:
        if header:
            fh.write(header)
        fh.writelines(lines[i] for i in keep)
    print(f"Wrote {dst}: {len(keep)} rows (t = {times[keep[0]]} ... {times[keep[-1]]} ps), "
          f"aligned with {cvs.name}.")


if __name__ == "__main__":
    main()
