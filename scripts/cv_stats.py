#!/usr/bin/env python
"""Mean and standard deviation of COLVAR columns (replaces av_std.py).

Usage:
  python scripts/cv_stats.py all_CV
  python scripts/cv_stats.py all_CV --columns 1 2 3 4 5 6 7 \
         --names rmsd-a-1 rmsd-a-2 rmsd-a-3 CM-1 CM-2 CM-3 comb-CV --skip-lines 1

The default reproduces av_std.py: skip the first line, columns 1-7.
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402

DEFAULT_NAMES = ["rmsd-a-1", "rmsd-a-2", "rmsd-a-3", "CM-1", "CM-2", "CM-3", "comb-CV"]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file")
    ap.add_argument("--columns", type=int, nargs="+", default=[1, 2, 3, 4, 5, 6, 7])
    ap.add_argument("--names", nargs="+", default=DEFAULT_NAMES)
    ap.add_argument("--skip-lines", type=int, default=1)
    ap.add_argument("--out", help="also write the table to this file")
    args = ap.parse_args(argv)
    if len(args.names) != len(args.columns):
        sys.exit("--names must have one name per column")

    data = np.loadtxt(args.file, comments=("#", "@"), skiprows=args.skip_lines,
                      usecols=args.columns, ndmin=2)
    mean, std = data.mean(axis=0), data.std(axis=0, ddof=1)   # pandas .std() is ddof=1
    lines = [f"{n:<10} mean {m: .6f}  std {s: .6f}" for n, m, s in zip(args.names, mean, std)]
    print("\n".join(lines))
    if args.out:
        Path(args.out).write_text("# name mean std\n" + "\n".join(
            f"{n} {m:.6f} {s:.6f}" for n, m, s in zip(args.names, mean, std)) + "\n")


if __name__ == "__main__":
    main()
