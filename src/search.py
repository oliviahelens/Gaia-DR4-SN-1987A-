"""Change-at-arrival statistics for sparse Gaia G-band light curves.

For one light curve every statistic is computed once as a function of the onset time t0 (an "onset series");
the statistic of any window [lo, hi] (the real arrival window or a wrong-date window) is then the maximum of
the series over onsets inside the window. Four families:

  step   : |mean after - mean before| / sqrt(1/n_a + 1/n_b), means of clipped residuals over local baselines
           L in STEP_BASELINES on each side of t0 (persistent brightening or fading starting at t0).
  flare  : brightening in a box [t0, t0 + tau) for tau in BOX_DURATIONS; robust box mean * sqrt(n).
  dip    : the same for fading.
  period : a sinusoid present in [t0, t0 + P_SEG) but not in [t0 - P_SEG, t0): max over frequency of
           dchi2_after(f) - (n_a/n_b) dchi2_before(f) (Lomb-Scargle, floating mean), on a grid of split times.

Residuals are r = (f - median f) / sigma with a robust per-star sigma, so the series are in white-noise units;
red noise and intrinsic variability are absorbed later by normalising each star's real-window statistic by its
own wrong-date windows (see calibrate.py).
"""
import numpy as np
from astropy.timeseries import LombScargle

STEP_BASELINES = (60.0, 180.0, 730.0, 1.0e5)        # days on each side
BOX_DURATIONS = (0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0)   # days
CLIP = 5.0                                           # residual clip for means (single-transit outliers)
MIN_STEP_N = 5
P_SEG = 365.0                                        # days on each side of a periodicity split
P_SPLIT_STEP = 20.0                                  # days between periodicity split times
P_FMIN, P_FMAX = 1.0 / 200.0, 3.0                    # cycles/day
P_MIN_N = 20
FAMILIES = ("step", "flare", "dip", "period")


# ------------------------------------------------------------------------------------------------
# residuals
# ------------------------------------------------------------------------------------------------

def robust_sigma(x):
    x = np.asarray(x)
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def residuals(f, e=None, mode="hetero"):
    """Normalised residuals of relative flux f (=flux/median - 1).

    mode 'homo'  : r = (f - med) / (1.4826 MAD).
    mode 'hetero': r = (f - med) / (s e), with s chosen so that MAD(r) matches a unit Gaussian; falls back to
                   'homo' if errors are missing or non-positive.
    """
    f = np.asarray(f, float)
    med = np.median(f)
    if mode == "hetero" and e is not None and np.all(np.isfinite(e)) and np.all(np.asarray(e) > 0):
        z = (f - med) / e
        s = robust_sigma(z)
        if s > 0:
            return z / s
    s = robust_sigma(f)
    return (f - med) / (s if s > 0 else 1.0)


# ------------------------------------------------------------------------------------------------
# onset series
# ------------------------------------------------------------------------------------------------

def _cums(x):
    return np.concatenate([[0.0], np.cumsum(x)])


def step_series(t, r):
    rc = np.clip(r, -CLIP, CLIP)
    cs = _cums(rc)
    n = len(t)
    best = np.zeros(n)
    signed = np.zeros(n)
    idx = np.arange(n)
    for L in STEP_BASELINES:
        j0 = np.searchsorted(t, t - L, "left")       # before: [j0, i)
        j1 = np.searchsorted(t, t + L, "left")       # after:  [i, j1)
        nb = idx - j0
        na = j1 - idx
        ok = (nb >= MIN_STEP_N) & (na >= MIN_STEP_N)
        mb = np.where(ok, (cs[idx] - cs[j0]) / np.maximum(nb, 1), 0)
        ma = np.where(ok, (cs[j1] - cs[idx]) / np.maximum(na, 1), 0)
        z = np.where(ok, (ma - mb) / np.sqrt(1.0 / np.maximum(na, 1) + 1.0 / np.maximum(nb, 1)), 0)
        upd = np.abs(z) > best
        best = np.where(upd, np.abs(z), best)
        signed = np.where(upd, z, signed)
    return best, signed


def box_series(t, r):
    """Flare and dip series: best box z for boxes starting at each observation.

    n = 2..4 points: sqrt(n) * min (flare) or sqrt(n) * min(-r) (dip): every point must deviate.
    n >= 5: sqrt(n) * mean of clipped residuals.
    Single-point boxes are not used (a lone transit cannot be told from an artefact).
    """
    n = len(t)
    rc = np.clip(r, -CLIP, CLIP)
    cs = _cums(rc)
    idx = np.arange(n)
    flare = np.zeros(n)
    dip = np.zeros(n)
    flare_tau = np.zeros(n)
    dip_tau = np.zeros(n)
    # shifted copies for small-n minima
    pad = np.concatenate([r, np.full(4, np.nan)])
    sh = np.vstack([pad[k:k + n] for k in range(4)])          # sh[k, i] = r[i+k]
    for tau in BOX_DURATIONS:
        j1 = np.searchsorted(t, t + tau, "left")
        m = j1 - idx
        zf = np.zeros(n)
        zd = np.zeros(n)
        for k in (2, 3, 4):
            sel = m == k
            if sel.any():
                block = sh[:k, sel]
                zf[sel] = np.sqrt(k) * np.nanmin(block, axis=0)
                zd[sel] = np.sqrt(k) * np.nanmin(-block, axis=0)
        sel = m >= 5
        if sel.any():
            s = (cs[j1[sel]] - cs[idx[sel]]) / np.sqrt(m[sel])
            zf[sel] = s
            zd[sel] = -s
        u = zf > flare
        flare = np.where(u, zf, flare); flare_tau = np.where(u, tau, flare_tau)
        u = zd > dip
        dip = np.where(u, zd, dip); dip_tau = np.where(u, tau, dip_tau)
    return flare, dip, flare_tau, dip_tau


def freq_grid(span):
    df = 1.0 / (2.0 * max(span, 100.0))
    return np.arange(P_FMIN, P_FMAX, df)


def _dchi2(t, y, freq):
    if len(t) < P_MIN_N:
        return None
    ls = LombScargle(t, y - np.mean(y), np.ones_like(y), normalization="psd", fit_mean=True, center_data=True)
    return 2.0 * ls.power(freq, method="fast", assume_regular_frequency=True)


def period_series(t, r, splits=None):
    rc = np.clip(r, -CLIP, CLIP)
    freq = freq_grid(2 * P_SEG)
    if splits is None:
        splits = np.arange(t[0] + 30.0, t[-1] - 30.0, P_SPLIT_STEP)
    z = np.zeros(len(splits))
    fbest = np.zeros(len(splits))
    for k, s in enumerate(splits):
        b = (t >= s - P_SEG) & (t < s)
        a = (t >= s) & (t < s + P_SEG)
        pa = _dchi2(t[a], rc[a], freq)
        pb = _dchi2(t[b], rc[b], freq)
        if pa is None or pb is None:
            continue
        d = pa - (a.sum() / b.sum()) * pb
        j = int(np.argmax(d))
        z[k] = d[j]
        fbest[k] = freq[j]
    return splits, z, fbest


def onset_series(t, r, with_period=True):
    o = {"t": t}
    o["step"], o["step_signed"] = step_series(t, r)
    o["flare"], o["dip"], o["flare_tau"], o["dip_tau"] = box_series(t, r)
    if with_period:
        o["p_t"], o["period"], o["p_f"] = period_series(t, r)
    return o


def window_stats(o, lo, hi):
    """Maximum of each family's onset series over onsets inside [lo, hi].

    If no observation (or split) falls in the window, the nearest one to the window centre is used.
    """
    out = {}
    t = o["t"]
    sel = (t >= lo) & (t <= hi)
    if not sel.any():
        sel = np.zeros(len(t), bool)
        sel[np.argmin(np.abs(t - 0.5 * (lo + hi)))] = True
    for k in ("step", "flare", "dip"):
        v = o[k][sel]
        j = int(np.argmax(v))
        out[k] = float(v[j])
        out[k + "_t0"] = float(t[sel][j])
    out["step_sign"] = float(np.sign(o["step_signed"][sel][int(np.argmax(o["step"][sel]))]))
    out["flare_tau"] = float(o["flare_tau"][sel][int(np.argmax(o["flare"][sel]))])
    out["dip_tau"] = float(o["dip_tau"][sel][int(np.argmax(o["dip"][sel]))])
    out["n_in_window"] = int(((t >= lo) & (t <= hi)).sum())
    if "period" in o:
        pt = o["p_t"]
        ps = (pt >= lo) & (pt <= hi)
        if not ps.any() and len(pt):
            ps = np.zeros(len(pt), bool)
            ps[np.argmin(np.abs(pt - 0.5 * (lo + hi)))] = True
        if ps.any():
            v = o["period"][ps]
            j = int(np.argmax(v))
            out["period"] = float(v[j]); out["period_t0"] = float(pt[ps][j]); out["period_f"] = float(o["p_f"][ps][j])
        else:
            out["period"] = 0.0; out["period_t0"] = np.nan; out["period_f"] = np.nan
    return out


# ------------------------------------------------------------------------------------------------
# wrong-date windows
# ------------------------------------------------------------------------------------------------

def allowed_starts(t, w, exclude=(), min_edge_pts=5):
    """Intervals of window start times s such that [s, s+w] lies inside the light curve with at least
    `min_edge_pts` observations before and after it, and does not overlap any interval in `exclude`."""
    if len(t) < 2 * min_edge_pts + 2:
        return []
    a = t[min_edge_pts]
    b = t[-min_edge_pts - 1] - w
    if b <= a:
        return []
    segs = [(a, b)]
    for lo, hi in exclude:
        new = []
        for x, y in segs:
            # forbid s in (lo - w, hi)
            if y <= lo - w or x >= hi:
                new.append((x, y))
                continue
            if x < lo - w:
                new.append((x, lo - w))
            if y > hi:
                new.append((hi, y))
        segs = [(x, y) for x, y in new if y > x]
    return segs


def wrong_windows(t, lo, hi, K, rng, exclude=None, min_edge_pts=5):
    """K windows of width hi-lo at random dates inside the light curve (see allowed_starts), not overlapping
    [lo, hi] or any interval in `exclude`.

    Returns (windows, room) where room is the total length (days) of allowed start positions; if there is
    no room, windows is empty.
    """
    w = hi - lo
    ex = [(lo, hi)] + list(exclude or [])
    segs = allowed_starts(t, w, ex, min_edge_pts)
    if not segs:
        return [], 0.0
    lens = np.array([y - x for x, y in segs])
    pick = rng.choice(len(segs), size=K, p=lens / lens.sum())
    starts = np.array([rng.uniform(*segs[k]) for k in pick])
    return [(s, s + w) for s in starts], float(lens.sum())


# ------------------------------------------------------------------------------------------------
# injections (relative flux units)
# ------------------------------------------------------------------------------------------------

def inject(t, f, kind, amp, t0, dur=None, period=None, phase=0.0):
    """Add a synthetic signal to relative flux f (f = flux/median - 1). amp is a fraction of the star's flux.

    step  : f += amp for t >= t0 (amp may be negative)
    flare : f += amp * exp(-(t - t0)/dur) for t >= t0   (fast rise, exponential decay; dur = e-folding time)
    dip   : f -= amp for t0 <= t < t0 + dur            (box-shaped fading)
    period: f += amp * sin(2 pi (t - t0)/period + phase) for t0 <= t < t0 + dur   (semi-amplitude amp)
    """
    g = np.array(f, float)
    if kind == "step":
        g[t >= t0] += amp
    elif kind == "flare":
        m = t >= t0
        g[m] += amp * np.exp(-(t[m] - t0) / dur)
    elif kind == "dip":
        g[(t >= t0) & (t < t0 + dur)] -= amp
    elif kind == "period":
        m = (t >= t0) & (t < t0 + dur)
        g[m] += amp * np.sin(2 * np.pi * (t[m] - t0) / period + phase)
    else:
        raise ValueError(kind)
    return g
