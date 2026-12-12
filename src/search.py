"""Change-at-arrival statistics for sparse Gaia G-band light curves.

For one light curve every statistic is computed once as a function of the onset time t0 (an "onset series");
the statistic of any window [lo, hi] (the real arrival window or a wrong-date window) is then the maximum of
the series over onsets inside the window. Four families:

  step   : |median after - median before| / (1.2533 sqrt(1/n_a + 1/n_b)) over local baselines L in
           STEP_BASELINES on each side of t0 (persistent brightening or fading starting at t0).
  flare  : brightening in a box [t0, t0 + tau) for tau in BOX_DURATIONS; robust box median * sqrt(n).
  dip    : the same for fading.
  period : a sinusoid present in [t0, t0 + P_SEG) but not in [t0 - P_SEG, t0): max over frequency of
           dchi2_after(f) - (n_a/n_b) dchi2_before(f) (Lomb-Scargle, floating mean), on a grid of split times.

Residuals are r = (f - median f) / sigma with a successive-difference sigma (white-noise units). Each statistic's
denominator adds the star's red noise, measured robustly from the whole light curve (red_noise): the structure
function at the step baseline, or the slow-variability variance for boxes and periodicity. Remaining star-to-star
differences are calibrated on each star's own wrong-date windows (calibrate.py).
"""
import numpy as np
from astropy.timeseries import LombScargle

STEP_BASELINES = (60.0, 180.0, 365.0)               # days on each side (local only: no global baseline)
BOX_DURATIONS = (0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0)   # days
CLIP = 5.0                                           # residual clip for means (single-transit outliers)
MIN_STEP_N = 5
P_SEG = 730.0                                        # days on each side of a periodicity split (at most)
P_SPLIT_STEP = 20.0                                  # days between periodicity split times
P_FMIN, P_FMAX = 1.0 / 200.0, 3.0                    # cycles/day
P_MIN_N = 15
FAMILIES = ("step", "flare", "dip", "period")


# ------------------------------------------------------------------------------------------------
# residuals
# ------------------------------------------------------------------------------------------------

def robust_sigma(x):
    x = np.asarray(x)
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def diff_sigma(x):
    """Robust white-noise scale from successive differences: insensitive to steps, trends and slow variability."""
    d = np.diff(np.asarray(x, float))
    if len(d) == 0:
        return 0.0
    return 1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2.0)


def residuals(f, e=None, mode="hetero"):
    """Normalised residuals of relative flux f (=flux/median - 1), in short-timescale white-noise units.

    mode 'homo'  : r = (f - med) / s,     s = successive-difference scale of f.
    mode 'hetero': r = (f - med) / (s e), s = successive-difference scale of (f - med)/e; falls back to 'homo'
                   if errors are missing or non-positive.
    The successive-difference scale is used (not the MAD of f) so that a large step, flare or slow variation does
    not inflate the scale and suppress its own significance.
    """
    f = np.asarray(f, float)
    med = np.median(f)
    if mode == "hetero" and e is not None and np.all(np.isfinite(e)) and np.all(np.asarray(e) > 0):
        z = (f - med) / e
        s = diff_sigma(z)
        if s > 0:
            return z / s
    s = diff_sigma(f)
    if not s > 0:
        s = robust_sigma(f)
    return (f - med) / (s if s > 0 else 1.0)


# ------------------------------------------------------------------------------------------------
# onset series
# ------------------------------------------------------------------------------------------------

def _cums(x):
    return np.concatenate([[0.0], np.cumsum(x)])


MED_EFF2 = np.pi / 2.0    # variance of the median of n unit Gaussians is ~(pi/2)/n


def red_noise(t, r, lags):
    """Robust red-noise model of normalised residuals r (white scale 1 by construction).

    Returns slow2 = max(MAD(r)^2 - 1, 0), the variance of slow variability, and for each lag L the excess
    variance of a difference over that lag, ex2(L) = max(SF(L)^2 - 1, 0), where SF(L)^2 is the robust variance
    of r_j - r_i over pairs with lag in [L/2, 2L], halved. Medians are used so that a single event, which touches
    a minority of points and pairs, barely changes the scale it is measured against.
    """
    slow2 = max(robust_sigma(r) ** 2 - 1.0, 0.0)
    i, j = np.triu_indices(len(t), 1)
    dt = t[j] - t[i]
    d = r[j] - r[i]
    ex2 = {}
    for L in lags:
        m = (dt >= 0.5 * L) & (dt <= 2.0 * L)
        if m.sum() >= 10:
            sf2 = robust_sigma(d[m]) ** 2 / 2.0
            ex2[L] = max(sf2 - 1.0, 0.0)
        else:
            ex2[L] = 2.0 * slow2
    return slow2, ex2


def step_series(t, r, ex2=None):
    """Step statistic at each onset t_i over local baselines L on each side:
        z = (median after - median before) / sqrt((pi/2)(1/n_a + 1/n_b) + 2 ex2(L))
    with ex2(L) the red-noise excess variance at lag L (red_noise); medians, so single-transit outliers neither
    fake nor cap a step."""
    n = len(t)
    best = np.zeros(n)
    signed = np.zeros(n)
    for L in STEP_BASELINES:
        x2 = 0.0 if ex2 is None else ex2[L]
        j0 = np.searchsorted(t, t - L, "left")
        j1 = np.searchsorted(t, t + L, "left")
        for i in range(n):
            nb, na = i - j0[i], j1[i] - i
            if nb < MIN_STEP_N or na < MIN_STEP_N:
                continue
            z = (np.median(r[i:j1[i]]) - np.median(r[j0[i]:i])) / np.sqrt(
                MED_EFF2 * (1.0 / na + 1.0 / nb) + 2.0 * x2)
            if abs(z) > best[i]:
                best[i] = abs(z)
                signed[i] = z
    return best, signed


def box_series(t, r, slow2=0.0):
    """Flare and dip series: best box z for boxes starting at each observation, relative to the star's median.

    n = 2..4 points: min(r) / sqrt(1/n + slow2) (flare) or min(-r) / ... (dip): every point must deviate.
    n >= 5: median(r) / sqrt((pi/2)/n + slow2) (robust, does not saturate).
    slow2 is the star's slow-variability variance (red_noise). Single-point boxes are not used (a lone transit
    cannot be told from an artefact).
    """
    n = len(t)
    idx = np.arange(n)
    flare = np.zeros(n)
    dip = np.zeros(n)
    flare_tau = np.zeros(n)
    dip_tau = np.zeros(n)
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
                den = np.sqrt(1.0 / k + slow2)
                zf[sel] = np.nanmin(block, axis=0) / den
                zd[sel] = np.nanmin(-block, axis=0) / den
        for i in np.nonzero(m >= 5)[0]:
            v = np.median(r[i:j1[i]]) / np.sqrt(MED_EFF2 / m[i] + slow2)
            zf[i] = v
            zd[i] = -v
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
    freq = freq_grid(P_SEG)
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
    slow2, ex2 = red_noise(t, r, STEP_BASELINES)
    o = {"t": t, "slow2": slow2}
    o["step"], o["step_signed"] = step_series(t, r, ex2)
    o["flare"], o["dip"], o["flare_tau"], o["dip_tau"] = box_series(t, r, slow2)
    if with_period:
        # periodicity in units of the star's total (white + slow) scale
        o["p_t"], o["period"], o["p_f"] = period_series(t, r / np.sqrt(1.0 + slow2))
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


def wrong_windows(t, lo, hi, K, rng, exclude=None, min_edge_pts=5, buffer=0.0):
    """K windows of width hi-lo at random dates inside the light curve (see allowed_starts), not overlapping
    [lo - buffer, hi + buffer] or any interval in `exclude` (also widened by buffer), so that a signal in the
    real window leaks as little as possible into the star's own null.

    Returns (windows, room) where room is the total length (days) of allowed start positions; if there is
    no room, windows is empty.
    """
    w = hi - lo
    ex = [(lo - buffer, hi + buffer)] + [(a - buffer, b + buffer) for a, b in (exclude or [])]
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
