"""Readers, COLVAR/trajectory matching and index files."""
import importlib.util
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from saa_ptmetad.io import colvar_fields, read_table, write_ndx  # noqa: E402

spec = importlib.util.spec_from_file_location("match", ROOT / "scripts" / "03_match_colvar.py")
match = importlib.util.module_from_spec(spec)
spec.loader.exec_module(match)


def write_colvar(path, t_start, t_end, restart_at=None):
    lines = ["#! FIELDS time a1 a2 a3 cm1 cm2 cm3 comb ptmetad.bias\n"]
    for t in np.arange(t_start, t_end + 0.5, 1.0):
        lines.append(f" {t:.6f} 1 2 3 0.1 0.2 0.3 {-t/1000:.4f} {t/100:.6f}\n")
        if restart_at is not None and t == restart_at:
            # PLUMED restart: header again, then a few times written twice
            lines.append("#! FIELDS time a1 a2 a3 cm1 cm2 cm3 comb ptmetad.bias\n")
            for t2 in np.arange(restart_at - 5, restart_at + 0.5, 1.0):
                lines.append(f" {t2:.6f} 1 2 3 0.1 0.2 0.3 {-t2/1000:.4f} {t2/100 + 1:.6f}\n")
    path.write_text("".join(lines))


def test_read_table_skips_headers_and_restarts(tmp_path):
    p = tmp_path / "COLVAR.6"
    write_colvar(p, 0, 100, restart_at=50)
    data = read_table(p)
    assert data.shape[1] == 9
    assert colvar_fields(p)[-1] == "ptmetad.bias"


def test_match_by_trajectory_times(tmp_path):
    p = tmp_path / "COLVAR.6"
    write_colvar(p, 0, 1000, restart_at=505)
    header, times, lines = match.read_colvar_lines(p)
    assert len(times) == len(set(times)) == 1001          # duplicates removed
    frame_times = np.arange(0, 1000.5, 10.0)
    keep = match.match_times(times, frame_times)
    np.testing.assert_allclose(times[keep], frame_times)
    # a time written twice keeps the line of the continued run
    t500 = float(lines[keep[50]].split()[0])
    assert t500 == 500.0 and float(lines[keep[50]].split()[-1]) == 6.0   # 500/100 + 1


def test_every_nth_equals_time_matching_without_restarts(tmp_path):
    p = tmp_path / "COLVAR.6"
    write_colvar(p, 0, 49990)
    _, times, _ = match.read_colvar_lines(p)
    by_time = match.match_times(times, np.arange(0, 49990.5, 10.0))
    np.testing.assert_array_equal(by_time, np.arange(0, len(times), 10))
    assert len(by_time) == 5000


def test_ndx_layout(tmp_path):
    p = tmp_path / "f.ndx"
    write_ndx(p, np.arange(1, 32))
    lines = p.read_text().splitlines()
    assert lines[0] == "[ Filtered_Frames ]"
    assert lines[1].split() == [str(i) for i in range(1, 16)]
    assert len(lines) == 4 and lines[3].split() == ["31"]
