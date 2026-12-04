"""Free-energy profiles and surfaces from weighted histograms (as published)."""
from __future__ import annotations

import numpy as np


def analysis_slice(eq_frames: int, include_last_frame: bool) -> slice:
    """Frames used for the FES. The published scripts used [eq:-1]."""
    return slice(eq_frames, None if include_last_frame else -1)


def fes_1d(x, weights, bins, empty_value: float | None = 1e-10):
    """F(x)/kBT = -ln p(x) from a weighted, normalised histogram.

    empty_value: probability assigned to empty bins before the log
    (1e-10 in the published scripts). None leaves empty bins as NaN.
    Returns (F, edges). F is not shifted, as in the published 1D plots.
    """
    p, edges = np.histogram(x, bins=bins, weights=weights, density=True)
    if empty_value is None:
        with np.errstate(divide="ignore"):
            f = -np.log(p)
        f[p == 0] = np.nan
    else:
        f = -np.log(np.where(p == 0, empty_value, p))
    return f, edges


def fes_2d(x, y, weights, bins):
    """F(x,y)/kBT = -ln p(x,y), shifted so that its minimum is 0 (as published).

    Empty bins are +inf. Returns (F, xedges, yedges); F[i, j] is bin (x_i, y_j).
    """
    h, xe, ye = np.histogram2d(x, y, bins=bins, weights=weights, density=True)
    with np.errstate(divide="ignore"):
        f = -np.log(h)
    f -= np.min(f)
    return f, xe, ye


def bin_positions(edges, mode: str = "left_edge") -> np.ndarray:
    """x values used for plotting/writing a histogram.

    'left_edge' reproduces the published figures; 'center' uses bin centres.
    """
    edges = np.asarray(edges)
    if mode == "left_edge":
        return edges[:-1]
    if mode == "center":
        return 0.5 * (edges[1:] + edges[:-1])
    raise ValueError(f"bin_position must be 'left_edge' or 'center', not {mode!r}")


def write_fes_2d(path, f, xe, ye, xname, yname, nbins, mode="left_edge") -> None:
    """Write a 2D FES with a PLUMED-style header (same layout as published)."""
    xs, ys = bin_positions(xe, mode), bin_positions(ye, mode)
    with open(path, "w") as fh:
        fh.write(f"#! FIELDS {xname} {yname} FES\n")
        fh.write(f"#! SET min_{xname} {xe[0]}\n#! SET max_{xname} {xe[-1]}\n")
        fh.write(f"#! SET nbins_{xname} {nbins}\n")
        fh.write(f"#! SET min_{yname} {ye[0]}\n#! SET max_{yname} {ye[-1]}\n")
        fh.write(f"#! SET nbins_{yname} {nbins}\n")
        fh.write(f"#! SET periodic_{xname} false\n#! SET periodic_{yname} false\n")
        for i in range(len(xs)):
            for j in range(len(ys)):
                fh.write(f"{xs[i]:.6f} {ys[j]:.6f} {f[i, j]:.6f}\n")
