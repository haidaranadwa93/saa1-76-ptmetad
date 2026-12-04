"""Reweighting of the biased PT-MetaD frames (as published)."""
from __future__ import annotations

import numpy as np


def metad_weights(bias, kbt: float) -> np.ndarray:
    """Normalised weights w_i = exp(V_i / kBT) / sum_j exp(V_j / kBT).

    This is the formula of the published scripts, applied to the metad.bias
    column. The largest exponent is subtracted before taking exp() only to
    avoid floating-point overflow; it cancels in the normalisation, so the
    weights are identical.
    """
    logw = np.asarray(bias, dtype=float) / kbt
    logw -= logw.max()
    w = np.exp(logw)
    return w / w.sum()
