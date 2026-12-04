"""Load the analysis configuration (YAML).

All relative paths in the configuration are resolved relative to the folder
that contains the configuration file, so the same repository can serve any
number of analysis folders (on Leonardo or on your own computer).
"""
from __future__ import annotations

import sys
from pathlib import Path

import yaml


class Config(dict):
    """A dict holding the YAML content plus the folder it was read from."""

    def __init__(self, data: dict, base: Path, source: Path):
        super().__init__(data)
        self.base = base
        self.source = source

    def path(self, value) -> Path:
        """Resolve a path from the config relative to the config file."""
        p = Path(str(value)).expanduser()
        return p if p.is_absolute() else (self.base / p)

    def out(self, *parts) -> Path:
        """Folder under `output_root`, created if needed."""
        d = self.path(self["output_root"]).joinpath(*map(str, parts))
        d.mkdir(parents=True, exist_ok=True)
        return d

    def section(self, name: str) -> dict:
        if name not in self:
            sys.exit(f"Config {self.source}: missing section '{name}'.")
        return self[name]


def load_config(path) -> Config:
    path = Path(path).expanduser().resolve()
    if not path.is_file():
        sys.exit(f"Configuration file not found: {path}")
    with open(path) as fh:
        data = yaml.safe_load(fh) or {}
    return Config(data, path.parent, path)


def require_files(*paths) -> None:
    """Stop with a clear message if any input file is missing."""
    missing = [str(p) for p in paths if not Path(p).exists()]
    if missing:
        sys.exit("Missing input file(s):\n  " + "\n  ".join(missing))
