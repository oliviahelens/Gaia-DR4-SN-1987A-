"""Per-candidate vetting and light-curve figure.

Checks (each returns numbers; the README states which pass or fail):
  * window_points : the transits that drive the statistic (inside the window, or the first one after it)
  * scan_angle    : K2+K4 scan-angle harmonic fit to the residuals (delta-chi2), and whether the deviating
                    in-window transits are concentrated in scan angle compared with the rest
  * colour        : BP and RP flux change across the onset compared with G (a real change in brightness shows in
                    both; a G-only change points to a G-band processing artefact)
  * common_mode   : median residual, at the deviating transit times (+-0.02 d), of other sample stars within 1 deg
                    (an instrument or calibration event affects many stars at once)
  * fov           : whether the deviation is confined to one field of view
"""
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import lc as LC
import search as S
import ellipsoid as E

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"


def gaia_to_year(t):
    return E.gaia_time_to_jyear(np.asarray(t))


def band_step(t, f, t0, L=365.0):
    """Robust relative change of a band across t0 (median after / median before - 1) and its error."""
    if t is None or f is None:
        return np.nan, np.nan
    t, f = np.asarray(t, float), np.asarray(f, float)
    ok = np.isfinite(t) & np.isfinite(f) & (f > 0)
    t, f = t[ok], f[ok]
    b = f[(t >= t0 - L) & (t < t0)]
    a = f[(t >= t0) & (t < t0 + L)]
    if len(a) < 3 or len(b) < 3:
        return np.nan, np.nan
    mb = np.median(b)
    sd = S.diff_sigma(f / mb)
    return float(np.median(a) / mb - 1), float(sd * np.sqrt(np.pi / 2 * (1 / len(a) + 1 / len(b))))


def common_mode(sid, ra, dec, times, sample, radius=1.0, max_stars=60):
    """Median normalised residual of nearby sample stars at the given times (+-0.02 d)."""
    s = sample[(sample.source_id != sid)]
    d = np.degrees(np.arccos(np.clip(np.sin(np.radians(dec)) * np.sin(np.radians(s.dec)) +
                                     np.cos(np.radians(dec)) * np.cos(np.radians(s.dec)) *
                                     np.cos(np.radians(s.ra - ra)), -1, 1)))
    s = s[d < radius].head(max_stars)
    vals = []
    for x in s.source_id:
        df = LC.read(int(x))
        if df is None:
            continue
        c = LC.clean(df)
        if c is None or c["n"] < 20:
            continue
        r = S.residuals(c["f"], c["e"])
        for tt in times:
            m = np.abs(c["t"] - tt) < 0.02
            if m.any():
                vals.append(float(np.median(r[m])))
    vals = np.array(vals)
    return dict(n_star_epochs=len(vals), median=float(np.median(vals)) if len(vals) else np.nan,
                frac_beyond_3=float(np.mean(np.abs(vals) > 3)) if len(vals) else np.nan)


def figure(c, row, out, title, info=None, angles=None, t0=None):
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                         "text.color": INK, "axes.labelcolor": INK2})
    fig = plt.figure(figsize=(10, 7.2))
    gs = fig.add_gridspec(3, 2, height_ratios=[2.2, 1.2, 1.5], hspace=0.45, wspace=0.25)
    ax = fig.add_subplot(gs[0, :])
    y = gaia_to_year(c["t"])
    q = [row.get("t02_gaia"), row["t16_gaia"], row["t84_gaia"], row.get("t98_gaia")]
    if q[0] is not None and np.isfinite(q[0]):
        ax.axvspan(*gaia_to_year([q[0], q[3]]), color=ORANGE, alpha=0.08, lw=0, label="arrival, 2 sigma")
    ax.axvspan(*gaia_to_year([q[1], q[2]]), color=ORANGE, alpha=0.22, lw=0, label="arrival, 1 sigma")
    ax.errorbar(y, 100 * c["f"], yerr=100 * c["e"] if c["e"] is not None else None, fmt="o", ms=3.5,
                color=BLUE, ecolor="#9cc3ef", elinewidth=0.8, lw=0, label="G, per transit")
    if t0 is not None and np.isfinite(t0):
        ax.axvline(float(gaia_to_year(t0)), color=INK2, lw=0.8, ls="--", label="best onset")
    ax.set_ylabel("G flux change (%)")
    ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.legend(frameon=False, fontsize=8, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=4, labelcolor=INK2)
    ax.set_title(title, loc="left", fontsize=10, color=INK, pad=24)
    # BP / RP
    ax2 = fig.add_subplot(gs[1, :], sharex=ax)
    for band, col in (("bp", BLUE), ("rp", ORANGE)):
        if c.get(band + "_t") is not None:
            bt, bf = np.asarray(c[band + "_t"], float), np.asarray(c[band + "_f"], float)
            ok = np.isfinite(bt) & np.isfinite(bf) & (bf > 0)
            if ok.sum():
                ax2.plot(gaia_to_year(bt[ok]), 100 * (bf[ok] / np.median(bf[ok]) - 1), "o", ms=3, color=col,
                         label=band.upper())
    ax2.axvspan(*gaia_to_year([q[1], q[2]]), color=ORANGE, alpha=0.22, lw=0)
    # robust limits: faint BP/RP fluxes can be near zero, so a few transits run to thousands of per cent
    vals = [100 * (np.asarray(c[b + "_f"], float) / np.nanmedian(np.asarray(c[b + "_f"], float)) - 1)
            for b in ("bp", "rp") if c.get(b + "_f") is not None]
    vals = np.concatenate(vals) if vals else np.array([])
    vals = vals[np.isfinite(vals)]
    if len(vals) > 10:
        md = np.median(vals); lim = 8 * 1.4826 * np.median(np.abs(vals - md)) + 2
        ax2.set_ylim(md - lim, md + lim)
        n_off = int(np.sum(np.abs(vals - md) > lim))
        if n_off:
            ax2.text(0.99, 0.95, "%d transit%s off scale" % (n_off, "s" if n_off > 1 else ""), ha="right",
                     va="top", fontsize=7, color=INK2, transform=ax2.transAxes)
    ax2.set_ylabel("BP/RP change (%)"); ax2.set_xlabel("year")
    ax2.grid(True, color=GRID, lw=0.6)
    for sp in ("top", "right"):
        ax2.spines[sp].set_visible(False)
    if ax2.get_legend_handles_labels()[0]:
        ax2.legend(frameon=False, fontsize=8, loc="upper left", ncol=2, labelcolor=INK2)
    # scan angle
    ax3 = fig.add_subplot(gs[2, 0])
    if angles is not None and len(angles) == len(c["t"]):
        inwin = (c["t"] >= q[1]) & (c["t"] <= q[2])
        ax3.plot(angles[~inwin] % 180, 100 * c["f"][~inwin], "o", ms=3, color=BLUE, label="outside window")
        ax3.plot(angles[inwin] % 180, 100 * c["f"][inwin], "o", ms=3.5, color=ORANGE, label="in window")
        ax3.set_xlabel("scan angle mod 180 (deg)")
        ax3.legend(frameon=False, fontsize=7, labelcolor=INK2)
    else:
        ax3.text(0.5, 0.5, "scan angles not fetched", ha="center", va="center", color=INK2, transform=ax3.transAxes)
    ax3.grid(True, color=GRID, lw=0.6)
    for sp in ("top", "right"):
        ax3.spines[sp].set_visible(False)
    ax3.set_ylabel("G flux change (%)")
    if info:
        ax4 = fig.add_subplot(gs[2, 1])
        ax4.axis("off")
        ax4.text(0.0, 1.0, info, fontsize=8, color=INK, va="top", ha="left", family="monospace",
                 transform=ax4.transAxes)
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
