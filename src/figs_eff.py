"""Detection rate vs signal size and duration from scored injections.

  python3 src/figs_eff.py scored_injections.csv out_prefix

Input: injection results with columns kind, amp, dur, period, status and 'detected' (bool: the injection's own
family excess > 0 under the frozen calibration). Writes <out_prefix>.png and <out_prefix>_table.md.
"""
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
DUR_BINS = {
    "flare": [(0.0, 1.0, "e-fold < 1 d"), (1.0, 30.0, "1-30 d"), (30.0, 1e9, "> 30 d")],
    "dip": [(0.0, 3.0, "< 3 d"), (3.0, 100.0, "3-100 d"), (100.0, 1e9, "> 100 d")],
    "period": [(0.0, 200.0, "lasting < 200 d"), (200.0, 600.0, "200-600 d"), (600.0, 1e9, "> 600 d")],
    "step": [(-1, 1e9, "all")],
}
AMP_LABEL = dict(step="|step| (fraction of flux)", flare="peak (fraction of flux)", dip="depth (fraction of flux)",
                 period="semi-amplitude (fraction of flux)")


def wilson(k, n, z=1.0):
    if n == 0:
        return np.nan, np.nan
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def rate_grid(df, kind, nbins=6):
    x = df[df.kind == kind].copy()
    a = np.abs(x.amp.values)
    edges = np.logspace(np.log10(a.min()), np.log10(a.max()) + 1e-9, nbins + 1)
    rows = []
    for lo, hi, lab in DUR_BINS[kind]:
        d = x if kind == "step" else x[(x.dur >= lo) & (x.dur < hi)]
        ad = np.abs(d.amp.values)
        for i in range(nbins):
            m = (ad >= edges[i]) & (ad < edges[i + 1])
            n, k = int(m.sum()), int(d.detected.values[m].sum())
            l, h = wilson(k, n)
            rows.append(dict(kind=kind, dur=lab, amp_lo=edges[i], amp_hi=edges[i + 1], n=n, k=k,
                             rate=k / n if n else np.nan, lo=l, hi=h))
    return pd.DataFrame(rows)


def plot(df, out):
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                         "ytick.color": INK2, "text.color": INK})
    fig, axs = plt.subplots(1, 4, figsize=(13, 3.3), sharey=True)
    tabs = []
    for ax, kind in zip(axs, ("step", "flare", "dip", "period")):
        g = rate_grid(df, kind)
        tabs.append(g)
        for (lab, sub), col in zip(g.groupby("dur", sort=False), (BLUE, ORANGE, AQUA)):
            xc = np.sqrt(sub.amp_lo * sub.amp_hi)
            ok = sub.n > 0
            yerr = [np.clip(sub.rate[ok] - sub.lo[ok], 0, None), np.clip(sub.hi[ok] - sub.rate[ok], 0, None)]
            ax.errorbar(xc[ok], sub.rate[ok], yerr=yerr,
                        color=col, lw=2, marker="o", ms=4, capsize=0, elinewidth=1,
                        label=None if kind == "step" else lab)
        ax.set_xscale("log")
        ax.set_ylim(-0.03, 1.03)
        ax.grid(True, color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.set_title(kind, color=INK, fontsize=10, loc="left")
        ax.set_xlabel(AMP_LABEL[kind], color=INK2)
        if kind != "step":
            ax.legend(frameon=False, fontsize=8, loc="upper left", labelcolor=INK2)
    axs[0].set_ylabel("fraction detected", color=INK2)
    fig.tight_layout()
    fig.savefig(out + ".png", dpi=150)
    t = pd.concat(tabs)
    with open(out + "_table.md", "w") as fh:
        for kind, g in t.groupby("kind", sort=False):
            piv = g.assign(cell=[("%.2f (%d/%d)" % (r, k, n)) if n else "-" for r, k, n in zip(g.rate, g.k, g.n)],
                           amp=["%.1e-%.1e" % (a, b) for a, b in zip(g.amp_lo, g.amp_hi)])
            fh.write("\n**%s**\n\n" % kind)
            rows = piv.sort_values("amp_lo").amp.unique()
            cols = [lab for _, _, lab in DUR_BINS[kind]]
            fh.write(piv.pivot(index="amp", columns="dur", values="cell").reindex(index=rows, columns=cols)
                     .to_markdown() + "\n")
    return t


if __name__ == "__main__":
    df = pd.read_csv(sys.argv[1])
    df = df[df.status == "ok"]
    plot(df, sys.argv[2])
