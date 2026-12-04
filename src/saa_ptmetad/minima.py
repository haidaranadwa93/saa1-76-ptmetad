"""Locate the structure files of the reference and of each minimum."""
from __future__ import annotations


def structure_entries(cfg, pathway: str, fmt: str = "pdb"):
    """[(index, label, structure_path, tag)] for the reference and each minimum.

    Minima (from step 5):
      fmt = "pdb" -> minimum_XX/selected_frames.pdb      (was minimum_<i>.pdb)
      fmt = "xtc" -> minimum_XX/fit_selected_frames.xtc  (was minimum_<i>.xtc)
    The reference (index 0) is always system.reference_pdb.
    Missing files are reported and skipped.
    """
    name = {"pdb": "selected_frames.pdb", "xtc": "fit_selected_frames.xtc"}[fmt]
    root = cfg.path(cfg["output_root"]) / "minima" / pathway
    out = [(0, "Ref", cfg.path(cfg["system"]["reference_pdb"]), "ref")]
    for idx in cfg["pathways"][pathway]["minima"]:
        i = int(idx)
        s = root / f"minimum_{i:02d}" / name
        if not s.exists():
            print(f"[{pathway}] minimum {i}: {s} not found (run step 5), skipped")
            continue
        out.append((i, str(i), s, f"minimum{i}"))
    return out
