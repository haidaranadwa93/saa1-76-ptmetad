"""Run GROMACS and PLUMED commands with error checking and logging."""
from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path


def require_executable(name: str) -> str:
    path = shutil.which(name)
    if path is None:
        sys.exit(
            f"'{name}' was not found on PATH. Load the module (Leonardo) or "
            f"activate the environment that provides it, or set the name in "
            f"the 'software' section of the config."
        )
    return path


def run(cmd, stdin: str | None = None, cwd=None, log=None) -> None:
    """Run a command; stop with the end of its output if it fails.

    stdin replaces the interactive group selection of GROMACS tools
    (e.g. "1\\n1\\n" answers two group prompts with group 1).
    """
    cmd = [str(c) for c in cmd]
    res = subprocess.run(cmd, input=stdin, text=True, cwd=cwd,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if log is not None:
        with open(log, "a") as fh:
            fh.write(f"$ {' '.join(cmd)}\n{res.stdout}\n")
    if res.returncode != 0:
        tail = "\n".join(res.stdout.splitlines()[-25:])
        sys.exit(f"Command failed (exit {res.returncode}) in {cwd or '.'}:\n"
                 f"  {' '.join(cmd)}\n--- last lines of output ---\n{tail}")


def link_plumed_inputs(cfg, run_dir: Path) -> None:
    """Make ref.pdb and a-helix-N.pdb visible in run_dir for MOLINFO."""
    files = [cfg.path(cfg["system"]["reference_pdb"])]
    files += [cfg.path(p) for p in cfg["system"]["helix_pdbs"]]
    for src in files:
        if not src.exists():
            sys.exit(f"Missing PLUMED structure file: {src}")
        dst = run_dir / src.name
        if dst.is_symlink() or dst.exists():
            dst.unlink()
        dst.symlink_to(src.resolve())
