"""Readers and writers for GROMACS .xvg, PLUMED COLVAR and index files."""
from __future__ import annotations

from pathlib import Path

import numpy as np

COMMENTS = ("#", "@")


def read_table(path, usecols=None) -> np.ndarray:
    """Numeric data of an .xvg or COLVAR file; '#' and '@' lines are skipped.

    Restarted PLUMED runs repeat the '#! FIELDS' header inside the file; those
    lines are skipped as well.
    """
    return np.loadtxt(path, comments=COMMENTS, usecols=usecols, ndmin=2)


def colvar_fields(path) -> list[str]:
    """Column names from the first '#! FIELDS' line of a COLVAR file."""
    with open(path) as fh:
        for line in fh:
            if line.startswith("#! FIELDS"):
                return line.split()[2:]
    return []


def write_ndx(path, frames_1based, title="Filtered_Frames", per_line=15) -> None:
    """GROMACS index file of frame numbers (same layout as the original script)."""
    with open(path, "w") as fh:
        fh.write(f"[ {title} ]\n")
        for j, frame in enumerate(frames_1based):
            fh.write(f"{int(frame)} ")
            if (j + 1) % per_line == 0:
                fh.write("\n")
        fh.write("\n")


def pdb_residues_by_name(pdb_path, names) -> set[int]:
    """Residue numbers in a PDB whose residue name is in `names`."""
    found = set()
    with open(pdb_path) as fh:
        for line in fh:
            if line.startswith("ATOM") and line[17:20].strip() in names:
                found.add(int(line[22:26]))
    return found


def ensure_dir(path) -> Path:
    p = Path(path)
    p.mkdir(parents=True, exist_ok=True)
    return p
