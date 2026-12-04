#!/usr/bin/env python
"""Step 8 - residue contact maps of the reference and each minimum
(replaces the commands in SASA_readme.txt).

gmx mdmat -> .xpm/.xvg, gmx xpm2ps -> .eps, ghostscript -> .png (if `gs`
is installed; otherwise the .eps files are kept).

Structures: ref.pdb and minimum_XX/selected_frames.pdb (was minimum_<i>.pdb).
Outputs: results/contact_maps/<pathway>/{ref,minimum_<i>}.{xpm,xvg,eps,png}

Usage: python scripts/08_contact_maps.py --config analysis.yaml [--pathway hlda] [--force]
"""
import argparse
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from saa_ptmetad.config import load_config, require_files  # noqa: E402
from saa_ptmetad.gmx import require_executable, run  # noqa: E402
from saa_ptmetad.minima import structure_entries  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--pathway")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args(argv)

    cfg = load_config(args.config)
    gmx = require_executable(cfg["software"]["gmx"])
    gs = shutil.which("gs")
    tpr = cfg.path(cfg["trajectory"]["tpr"])
    require_files(tpr)
    group = f"{cfg['contact_maps']['group']}\n"

    for pw in ([args.pathway] if args.pathway else list(cfg["pathways"])):
        out = cfg.out("contact_maps", pw)
        for idx, lab, struct, tag in structure_entries(cfg, pw, "pdb"):
            name = "ref" if idx == 0 else f"minimum_{idx}"
            if (out / f"{name}.xpm").exists() and not args.force:
                continue
            run([gmx, "mdmat", "-f", struct, "-s", tpr, "-mean", f"{name}.xpm", "-no", f"{name}.xvg"],
                stdin=group, cwd=out, log=out / "gmx.log")
            run([gmx, "xpm2ps", "-f", f"{name}.xpm", "-rainbow", "red", "-size", "500",
                 "-o", f"{name}.eps"], cwd=out, log=out / "gmx.log")
            if gs:
                run([gs, "-dSAFER", "-dBATCH", "-dNOPAUSE", "-sDEVICE=pngalpha", "-r300",
                     f"-sOutputFile={name}.png", f"{name}.eps"], cwd=out, log=out / "gmx.log")
            print(f"[{pw}] {name}: contact map done")
        if not gs:
            print("ghostscript (gs) not found: .eps files kept, no .png made")


if __name__ == "__main__":
    main()
