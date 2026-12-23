"""Wrong-date calibration: normalisation of the window statistic and the global threshold.

Every star has K wrong-date windows of its real window's width (never overlapping the real window). For star i and
family k they give a location m_ik (median) and a raw scale s_ik (1.4826 MAD). The window statistic S is turned
into a score by one of four methods, all calibrated on the same pooled wrong-date null:

  locscale : Z = (S - m_ik) / max(s_ik, 0.05 |m_ik|, 0.05)
  ratio    : Z = S / max(m_ik, 1e-3)
  hybrid   : Z = (S - m_ik) / max(s_ik, s_k)      s_k = median over stars of s_ik (a pooled scale floor), because
             wrong windows overlap when a star has little room and s_ik can then collapse to 0
  pooled   : Z = S, with the threshold depending on the number of transits in the window (log2 strata), since the
             maximum over more onsets is larger by chance

For each family the threshold is the Z exceeded by a fraction alpha = EXPECTED_FA / N_search of null windows (per
stratum for 'pooled'), so the search of N_search stars at their real dates expects EXPECTED_FA false alarms per
family. Scores are reported as the excess Z - threshold (> 0 is a detection).
"""
import numpy as np

SCALE_FLOOR_FRAC = 0.05
STRATA_EDGES = np.array([0, 2, 3, 5, 9, 17, 33, 65, 1 << 30])   # n_in_window bins for 'pooled'
METHODS = ("locscale", "ratio", "hybrid", "pooled")


def star_params(null):
    """null: (N, K, F) -> m, s_raw each (N, F)."""
    m = np.median(null, axis=1)
    s = 1.4826 * np.median(np.abs(null - m[:, None, :]), axis=1)
    return m, s


def to_Z(S, m, s, method, floor=None):
    """S, m, s broadcastable; floor (F,) for 'hybrid'."""
    if method == "locscale":
        return (S - m) / np.maximum(s, np.maximum(SCALE_FLOOR_FRAC * np.abs(m), 0.05))
    if method == "ratio":
        return S / np.maximum(m, 1e-3)
    if method == "hybrid":
        return (S - m) / np.maximum(np.maximum(s, floor), 0.05)
    if method == "pooled":
        return S + 0.0 * m
    raise ValueError(method)


def stratum(n):
    return np.clip(np.searchsorted(STRATA_EDGES, np.asarray(n), side="right") - 1, 0, len(STRATA_EDGES) - 2)


def _quantile_thr(z, alpha):
    z = np.sort(z[np.isfinite(z)])
    n = len(z)
    if n == 0:
        return np.inf, 0
    idx = int(np.floor((1 - alpha) * n))
    return float(z[min(idx, n - 1)]), n


def fit(null, n_win, n_search, method, expected_fa=0.25, families=None):
    """Return a calibration dict usable by score()."""
    N, K, F = null.shape
    m, s = star_params(null)
    floor = np.median(s, axis=0) if method == "hybrid" else None
    Z = to_Z(null, m[:, None, :], s[:, None, :], method, floor)
    alpha = expected_fa / n_search
    cal = dict(method=method, expected_fa=expected_fa, n_search=int(n_search), alpha=alpha,
               floor=None if floor is None else [float(x) for x in floor], thr={}, families=families)
    for k in range(F):
        if method != "pooled":
            thr, n = _quantile_thr(Z[:, :, k].ravel(), alpha)
            cal["thr"][k] = dict(all=thr, n_null=n)
        else:
            st = stratum(n_win).ravel()
            zk = Z[:, :, k].ravel()
            d = {}
            for b in range(len(STRATA_EDGES) - 1):
                sel = st == b
                # a stratum with too few null windows to resolve alpha borrows its upper neighbours' values
                bb = b
                while sel.sum() < 2.0 / alpha and bb < len(STRATA_EDGES) - 2:
                    bb += 1
                    sel |= st == bb
                thr, n = _quantile_thr(zk[sel], alpha)
                d[b] = dict(thr=thr, n_null=n)
            cal["thr"][k] = d
    return cal


def threshold_for(cal, k, n_in_window):
    t = cal["thr"][k] if k in cal["thr"] else cal["thr"][str(k)]
    if cal["method"] != "pooled":
        return np.full(np.shape(n_in_window), t["all"], float)
    st = stratum(n_in_window)
    return np.array([(t[b] if b in t else t[str(b)])["thr"] for b in np.ravel(st)]).reshape(np.shape(st))


def score(S, m, s, n_in_window, cal, k):
    """Excess over threshold (> 0 = detection) for family k."""
    fl = None if cal["floor"] is None else cal["floor"][k]
    Z = to_Z(np.asarray(S, float), np.asarray(m, float), np.asarray(s, float), cal["method"], fl)
    return Z - threshold_for(cal, k, n_in_window), Z


def null_excess(null, n_win, cal):
    """Excess over threshold for every null window: (N, K, F)."""
    m, s = star_params(null)
    out = np.empty_like(null, dtype=float)
    for k in range(null.shape[2]):
        out[:, :, k] = score(null[:, :, k], m[:, None, k], s[:, None, k], n_win, cal, k)[0]
    return out


def global_fap(excess_real, null_exc_k, n_search):
    """Look-elsewhere FAP for one star's best excess in family k: p = fraction of null windows with excess >= it,
    lambda = p * n_search, FAP = 1 - exp(-lambda)."""
    z = null_exc_k.ravel()
    p = (np.sum(z >= excess_real) + 1.0) / (len(z) + 1.0)
    return float(1 - np.exp(-p * n_search)), float(p)
