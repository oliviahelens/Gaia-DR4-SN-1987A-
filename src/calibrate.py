"""Wrong-date calibration: per-star normalisation and the global threshold.

For star i and family k the K wrong-date window statistics give a location m_ik (median) and scale s_ik
(1.4826 MAD, floored). A window statistic S is normalised as
    Z = (S - m_ik) / s_ik            ('locscale', default)
or  Z = S / m_ik                     ('ratio').
All stars' wrong-date Z values, pooled, are the null distribution of Z for a random window. The threshold for
family k is the Z exceeded by a fraction alpha_k = EXPECTED_FA / N_stars of null windows, i.e. the value at which
the search of N stars at their real dates expects EXPECTED_FA false alarms in that family.
"""
import json
import numpy as np

SCALE_FLOOR_FRAC = 0.05   # s_ik >= 5 per cent of m_ik, and >= 0.05 in absolute units


def norm_params(null, method="locscale"):
    """null: (N, K, F) array -> (loc, scale) each (N, F)."""
    m = np.median(null, axis=1)
    s = 1.4826 * np.median(np.abs(null - m[:, None, :]), axis=1)
    s = np.maximum(s, np.maximum(SCALE_FLOOR_FRAC * np.abs(m), 0.05))
    if method == "ratio":
        return np.zeros_like(m), np.maximum(m, 1e-3)
    return m, s


def normalise(S, loc, scale):
    return (S - loc) / scale


def pooled_null_Z(null, method="locscale"):
    loc, scale = norm_params(null, method)
    return (null - loc[:, None, :]) / scale[:, None, :]


def thresholds(null, n_search, expected_fa=0.25, method="locscale"):
    """Per-family thresholds on Z for EXPECTED_FA false alarms per family among n_search stars."""
    Z = pooled_null_Z(null, method)
    F = Z.shape[2]
    alpha = expected_fa / n_search
    out = {}
    for k in range(F):
        z = np.sort(Z[:, :, k].ravel())
        n = len(z)
        idx = int(np.floor((1 - alpha) * n))
        out[k] = dict(threshold=float(z[min(idx, n - 1)]), alpha=alpha, n_null=n,
                      n_above=int(n - idx))
    return out


def global_fap(Zreal, null, k, n_search, method="locscale"):
    """Look-elsewhere false-alarm probability: expected number of stars (out of n_search) whose real-window Z
    in family k would be >= Zreal by chance, from the pooled null (capped at 1 from above via 1-exp(-x))."""
    Z = pooled_null_Z(null, method)[:, :, k].ravel()
    p = (np.sum(Z >= Zreal) + 1.0) / (len(Z) + 1.0)
    lam = p * n_search
    return float(1 - np.exp(-lam)), float(p)
