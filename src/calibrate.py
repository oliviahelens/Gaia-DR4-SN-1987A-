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
  maxloo   : Z = (S - m) / max(mx - m, 0.05), m and mx the median and MAXIMUM of the star's other wrong-date windows
             (added Dec 23 after the tune run: the null tail is set by stars, mostly variables, whose MAD is small
             but whose wrong windows hold occasional large excursions; scaling by the star's own largest excursion
             puts those stars on the same footing as quiet ones). The null is scored leave-one-out against the
             windows that do not overlap the held-out one within the buffer (null_loo.py), as at the real date.

For each family the threshold is the Z exceeded by a fraction alpha = EXPECTED_FA / N_search of null windows (per
stratum for 'pooled'), so the search of N_search stars at their real dates expects EXPECTED_FA false alarms per
family. Scores are reported as the excess Z - threshold (> 0 is a detection).
"""
import numpy as np

SCALE_FLOOR_FRAC = 0.05
STRATA_EDGES = np.array([0, 2, 3, 5, 9, 17, 33, 65, 1 << 30])   # n_in_window bins for 'pooled'
METHODS = ("locscale", "ratio", "hybrid", "pooled", "maxloo")


def star_params(null):
    """null: (N, K, F) -> m, s_raw each (N, F)."""
    m = np.median(null, axis=1)
    s = 1.4826 * np.median(np.abs(null - m[:, None, :]), axis=1)
    return m, s


def to_Z(S, m, s, method, floor=None, mx=None):
    """S, m, s (and mx for 'maxloo') broadcastable; floor (F,) for 'hybrid'."""
    if method == "locscale":
        return (S - m) / np.maximum(s, np.maximum(SCALE_FLOOR_FRAC * np.abs(m), 0.05))
    if method == "ratio":
        return S / np.maximum(m, 1e-3)
    if method == "hybrid":
        return (S - m) / np.maximum(np.maximum(s, floor), 0.05)
    if method == "pooled":
        return S + 0.0 * m
    if method == "maxloo":
        return (S - m) / np.maximum(mx - m, 0.05)
    raise ValueError(method)


def stratum(n):
    return np.clip(np.searchsorted(STRATA_EDGES, np.asarray(n), side="right") - 1, 0, len(STRATA_EDGES) - 2)


def _quantile_thr(z, alpha, w=None):
    """Threshold exceeded by a fraction alpha of the null windows; with weights w, by a weighted fraction alpha
    (used for 'maxloo', where w = 1 / (number of scorable windows of the star), so that every star counts once)."""
    fin = np.isfinite(z)
    if w is None:
        z = np.sort(z[fin])
        n = len(z)
        if n == 0:
            return np.inf, 0
        idx = int(np.floor((1 - alpha) * n))
        return float(z[min(idx, n - 1)]), n
    z, w = z[fin], w[fin]
    if len(z) == 0:
        return np.inf, 0
    o = np.argsort(z)
    tail = np.cumsum(w[o][::-1])[::-1] / w.sum()          # weighted fraction of windows >= z[o][i]
    i = np.searchsorted(-tail, -alpha, side="left")          # first i with tail[i] <= alpha
    return float(z[o][min(i, len(z) - 1)]), int(len(z))


def null_Z(null, method, floor=None, loo=None):
    """Z of every null window (N, K, F); 'maxloo' needs loo = dict(m_loo, mx_loo, cnt) from null_loo.py and leaves
    windows with no admissible neighbour as NaN (they are not used)."""
    if method == "maxloo":
        Z = to_Z(null, loo["m_loo"], None, method, mx=loo["mx_loo"])
        Z[loo["cnt"] == 0] = np.nan
        return Z
    m, s = star_params(null)
    return to_Z(null, m[:, None, :], s[:, None, :], method, floor)


def fit(null, n_win, n_search, method, expected_fa=0.25, families=None, loo=None):
    """Return a calibration dict usable by score()."""
    N, K, F = null.shape
    m, s = star_params(null)
    floor = np.median(s, axis=0) if method == "hybrid" else None
    Z = null_Z(null, method, floor, loo)
    alpha = expected_fa / n_search
    wts = None
    if method == "maxloo":
        ns = np.isfinite(Z[:, :, 0]).sum(1)
        wts = np.where(ns > 0, 1.0 / np.maximum(ns, 1), 0.0)[:, None] * np.ones((1, K))
    cal = dict(method=method, expected_fa=expected_fa, n_search=int(n_search), alpha=alpha,
               floor=None if floor is None else [float(x) for x in floor], thr={}, families=families)
    for k in range(F):
        if method != "pooled":
            thr, n = _quantile_thr(Z[:, :, k].ravel(), alpha, None if wts is None else wts.ravel())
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


def score(S, m, s, n_in_window, cal, k, mx=None):
    """Excess over threshold (> 0 = detection) for family k; mx (max of the wrong windows) for 'maxloo'."""
    fl = None if cal["floor"] is None else cal["floor"][k]
    Z = to_Z(np.asarray(S, float), np.asarray(m, float), None if s is None else np.asarray(s, float),
             cal["method"], fl, None if mx is None else np.asarray(mx, float))
    return Z - threshold_for(cal, k, n_in_window), Z


def null_excess(null, n_win, cal, loo=None):
    """Excess over threshold for every null window: (N, K, F) (NaN where a window cannot be scored)."""
    fl = None if cal["floor"] is None else np.array(cal["floor"])
    Z = null_Z(null, cal["method"], fl, loo)
    out = np.empty_like(Z, dtype=float)
    for k in range(null.shape[2]):
        out[:, :, k] = Z[:, :, k] - threshold_for(cal, k, n_win)
    return out


def global_fap(excess_real, null_exc_k, n_search):
    """Look-elsewhere FAP for one star's best excess in family k: p = fraction of null windows with excess >= it,
    lambda = p * n_search, FAP = 1 - exp(-lambda)."""
    z = null_exc_k.ravel()
    z = z[np.isfinite(z)]
    p = (np.sum(z >= excess_real) + 1.0) / (len(z) + 1.0)
    return float(1 - np.exp(-p * n_search)), float(p)
