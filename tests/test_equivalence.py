"""New code == original scripts on synthetic data."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "tests"))

import legacy  # noqa: E402
from saa_ptmetad.fes import analysis_slice, bin_positions, fes_1d, fes_2d  # noqa: E402
from saa_ptmetad.reweight import metad_weights  # noqa: E402


def load_script(name):
    spec = importlib.util.spec_from_file_location(name.replace(".py", ""), ROOT / "scripts" / name)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture
def traj():
    rng = np.random.default_rng(1)
    n = 5000
    comb = np.concatenate([rng.normal(-12, 1.0, n // 2), rng.normal(-4, 1.5, n - n // 2)])
    alpha = 55 + 3.5 * comb + rng.normal(0, 2, n)
    bias = np.clip(80 + 6 * comb + rng.normal(0, 3, n), 0, None)   # kJ/mol, large values
    return comb, alpha, bias


KBT = 2.57748


def test_weights_identical(traj):
    _, _, bias = traj
    np.testing.assert_allclose(metad_weights(bias, KBT), legacy.weights_1d_fes(bias, KBT), rtol=1e-12)


def test_weights_no_overflow():
    w = metad_weights(np.array([2000.0, 1990.0, 0.0]), KBT)   # exp(2000/2.58) overflows
    assert np.all(np.isfinite(w)) and abs(w.sum() - 1) < 1e-12


def test_fes_1d_identical(traj):
    comb, _, bias = traj
    w = metad_weights(bias, KBT)
    sl = analysis_slice(100, include_last_frame=False)
    f, edges = fes_1d(comb[sl], w[sl], 30, 1e-10)
    f0, e0 = legacy.fes_1d(comb, legacy.weights_1d_fes(bias, KBT), 100)
    np.testing.assert_allclose(f, f0, rtol=1e-10)
    np.testing.assert_allclose(bin_positions(edges, "left_edge"), e0[:-1])


def test_fes_time_checkpoints_identical(traj):
    comb, _, bias = traj
    w = metad_weights(bias, KBT)
    for t_ns in (5, 10, 45, 50):
        end = int(round(t_ns * 1000 / 10))
        f, _ = fes_1d(comb[100:end], w[100:end], 30)
        f0, _ = legacy.fes_1d_upto(comb, w, 100, end)
        np.testing.assert_allclose(f, f0, rtol=1e-10)


def test_fes_2d_identical(traj):
    comb, alpha, bias = traj
    w = metad_weights(bias, KBT)
    sl = analysis_slice(100, False)
    f, xe, ye = fes_2d(alpha[sl], comb[sl], w[sl], [30, 30])
    f0, xe0, ye0 = legacy.fes_2d(alpha, comb, w, 100)
    np.testing.assert_array_equal(np.isinf(f), np.isinf(f0))
    np.testing.assert_allclose(f[np.isfinite(f)], f0[np.isfinite(f0)], rtol=1e-10)
    np.testing.assert_allclose(xe, xe0); np.testing.assert_allclose(ye, ye0)


def test_minimum_windows_identical(traj):
    comb, alpha, _ = traj
    sel = load_script("05_select_minima.py")
    r = {"alpha_min": 10.0, "alpha_max": 16.0, "comb_min": -12.75, "comb_max": -11.25}
    new = sel.frames_in_window({"comb": comb, "alpha": alpha},
                               {"alpha": [10.0, 16.0], "comb": [-12.75, -11.25]})
    np.testing.assert_array_equal(new, legacy.select(comb, alpha, r))
    assert len(new) > 0


def test_round_trips_identical():
    rng = np.random.default_rng(3)
    nrep, nframes = 8, 3000
    idx = np.tile(np.arange(nrep), (nframes, 1))
    for j in range(1, nframes):              # random neighbour swaps
        idx[j] = idx[j - 1]
        a = rng.integers(0, nrep - 1)
        ia, ib = np.where(idx[j] == a)[0][0], np.where(idx[j] == a + 1)[0][0]
        idx[j, ia], idx[j, ib] = a + 1, a
    table = np.column_stack([np.arange(nframes) * 2.0, idx])
    up, down = load_script("02_exchange_diagnostics.py").count_round_trips(table[:, 1:])
    up0, down0 = legacy.round_trips(table)
    np.testing.assert_array_equal(up, up0)
    np.testing.assert_array_equal(down, down0)
    assert down.sum() > 0


def test_hlda_identical():
    rng = np.random.default_rng(7)
    a = rng.multivariate_normal([20, 15, 18, 0.9, 0.5, 0.6], np.diag([2, 2, 2, .01, .02, .02]), 2001)
    b = rng.multivariate_normal([5, 3, 4, 0.4, 0.3, 0.2], np.diag([4, 3, 3, .05, .05, .04]), 1999)
    new = list(load_script("01_hlda.py").hlda_chunks(a, b, 10))
    old = legacy.hlda(a, b)
    for (t, w, v), (t0, w0, v0) in zip(new, old):
        assert t == t0
        np.testing.assert_allclose(w, w0, rtol=1e-10, atol=1e-12)
        np.testing.assert_allclose(v[0], v0[0], rtol=1e-10, atol=1e-12)


def test_averages_identical(traj):
    comb, alpha, bias = traj
    data = np.column_stack([np.arange(len(comb)), comb, alpha, bias])
    np.testing.assert_allclose(data.mean(axis=0), legacy.averages(data))
