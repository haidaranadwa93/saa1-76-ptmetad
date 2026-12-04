#!/usr/bin/env python
"""Step 1 - HLDA collective variable (replaces 2_class_HLDA.py).

Inputs : hlda.native_colvar, hlda.unfolded_colvar (descriptor COLVARs of the
         310 K and 500 K unbiased runs, from hpc/02_descriptors.sh)
Outputs: results/hlda/eigenvalues.dat, eigenvectors.dat  (same format as before)
         results/hlda/hlda_result.txt                     (all eigenpairs)
         results/hlda/combine_line.dat                    (PLUMED COMBINE line)
         results/hlda/hlda_weights.png                    (weights, Figure S1b)

The algorithm is the published one: S_w^-1 = Sigma_A^-1 + Sigma_B^-1,
S_b from the class means, leading eigenvector of S_w^-1 S_b. The coefficients
are recomputed on growing chunks (1/n, 2/n, ... of the data) to check that
they have converged. As in the original script, the means use each chunk and
the covariances use all data; --chunk-covariance uses the chunk for both.

Usage: python scripts/01_hlda.py --config analysis.yaml
"""
import argparse
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402
from scipy import linalg  # noqa: E402

from saa_ptmetad.config import load_config, require_files  # noqa: E402
from saa_ptmetad.io import read_table  # noqa: E402
from saa_ptmetad.plotting import label, plt, save  # noqa: E402


def hlda_chunks(data_a, data_b, n_chunks, chunk_covariance=False):
    """Yield (rows_of_A_used, eigenvalues, eigenvectors as rows) per chunk."""
    na, nb = len(data_a) // n_chunks, len(data_b) // n_chunks
    for j in range(1, n_chunks + 1):
        a, b = data_a[: j * na], data_b[: j * nb]
        # column-by-column means, exactly as the original script (same rounding)
        mu_a = np.array([np.mean(a[:, i]) for i in range(a.shape[1])])
        mu_b = np.array([np.mean(b[:, i]) for i in range(b.shape[1])])
        cov_a = np.cov((a if chunk_covariance else data_a).T)
        cov_b = np.cov((b if chunk_covariance else data_b).T)
        within_inv = np.linalg.inv(cov_a) + np.linalg.inv(cov_b)
        mu = (mu_a + mu_b) / 2.0
        between = np.outer(mu_a - mu, mu_a - mu) + np.outer(mu_b - mu, mu_b - mu)
        w, v = linalg.eig(np.dot(within_inv, between))
        order = w.argsort()[::-1]
        w, v = np.real(w[order]), np.real(v[:, order])
        yield j * na, w, v.T


def combine_coefficients(template: Path):
    text = template.read_text()
    m = re.search(r"COMBINE\b.*?COEFFICIENTS=([-\d.,eE+]+)", text)
    return [float(c) for c in m.group(1).split(",")] if m else None


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--chunk-covariance", action="store_true",
                    help="use each chunk also for the covariances")
    args = ap.parse_args(argv)

    cfg = load_config(args.config)
    h = cfg.section("hlda")
    native, unfolded = cfg.path(h["native_colvar"]), cfg.path(h["unfolded_colvar"])
    require_files(native, unfolded)
    cols = h["descriptor_columns"]
    skip = int(h.get("skip_rows", 0))
    data_a = read_table(native, usecols=cols)[skip:]
    data_b = read_table(unfolded, usecols=cols)[skip:]
    print(f"HLDA: {len(data_a)} native and {len(data_b)} unfolded frames, "
          f"{len(cols)} descriptors")

    out = cfg.out("hlda")
    with open(out / "eigenvalues.dat", "w") as fe, open(out / "eigenvectors.dat", "w") as fv:
        for t, w, vt in hlda_chunks(data_a, data_b, int(h["n_chunks"]),
                                    args.chunk_covariance):
            fe.write(f"{t}\t" + "  ".join(map(str, w.tolist())) + "\n")
            fv.write(f"{t}\t" + "  ".join(map(str, vt[0].tolist())) + "\n")

    lines = [f"{w[i]} " + ",".join(f"{x:.3f}" for x in vt[i]) for i in range(len(w))]
    (out / "hlda_result.txt").write_text(
        "# eigenvalue  eigenvector (descriptors: "
        + ", ".join(h["descriptor_names"]) + ")\n" + "\n".join(lines) + "\n")
    coeffs = ",".join(f"{x:.3f}" for x in vt[0])
    names = ",".join(n for n in h["descriptor_names"] if not n.startswith("CM.")) + ",CM.*"
    combine = f"comb: COMBINE ARG={names} COEFFICIENTS={coeffs} PERIODIC=NO\n"
    (out / "combine_line.dat").write_text(combine)
    print("Eigenvalues and eigenvectors of S_w^-1 S_b:\n" + "\n".join(lines))
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.bar(range(len(vt[0])), vt[0], color="tab:blue")
    ax.set_xticks(range(len(vt[0])), [f"d{i + 1}\n{n}" for i, n in enumerate(h["descriptor_names"])])
    ax.axhline(0, color="black", linewidth=0.8)
    label(ax, None, "HLDA weight", "HLDA weights", size=18)
    save(fig, out / "hlda_weights.png", int(cfg["plots"]["dpi"]))
    print("PLUMED line:\n  " + combine.strip())

    tpl = h.get("check_template")
    if tpl and cfg.path(tpl).exists():
        old = combine_coefficients(cfg.path(tpl))
        new = [float(x) for x in coeffs.split(",")]
        if old is None:
            print(f"No COMBINE line found in {tpl}.")
        elif np.allclose(old, new, atol=1e-3) or np.allclose(old, [-x for x in new], atol=1e-3):
            print(f"OK: coefficients match {tpl} (up to the arbitrary overall sign).")
        else:
            print(f"WARNING: coefficients differ from {tpl}: {old}")


if __name__ == "__main__":
    main()
