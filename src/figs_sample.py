"""Figures of the selected sample: where the ellipsoid stars sit and how well their dates are known."""
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import ellipsoid as E

TEXT, TEXT2, GRID = "#191919", "#666666", "#e6e6e6"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": TEXT2, "axes.labelcolor": TEXT, "xtick.color": TEXT2,
                     "ytick.color": TEXT2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 150})


def main():
    d = pd.read_csv("data/sample_main.csv")
    os.makedirs("figs", exist_ok=True)

    # 1. distance vs angle from SN 1987A, coloured by arrival date; DR4 window band lines
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    sc = ax.scatter(d.theta_deg, d.r50_pc, c=d.t50, s=2, cmap="Blues", vmin=2013.5, vmax=2020.5, rasterized=True,
                    linewidths=0)
    th = np.linspace(2.5, 180, 400)
    omc = 1 - np.cos(np.radians(th))
    for dl, ls in ((27.42, "--"), (32.90, "--")):
        ax.plot(th, dl / omc / E.LY_PER_PC, color=ORANGE, lw=1.2, ls=ls)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("angle from SN 1987A (deg)")
    ax.set_ylabel("distance (pc, posterior median)")
    ax.set_title("59,147 DR4 stars whose 1-sigma arrival window lies inside DR4", fontsize=10, color=TEXT)
    cb = fig.colorbar(sc, ax=ax, pad=0.01)
    cb.set_label("median arrival (year)")
    ax.text(40, 60, "orange: arrival 2014-07-25\nand 2020-01-20 at the\nposterior median", color=TEXT2, fontsize=8)
    fig.tight_layout(); fig.savefig("figs/sample_theta_distance.png"); plt.close(fig)

    # 2. timing precision
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    w = (d.t84 - d.t16) * E.DAYS_PER_YEAR
    bins = np.logspace(0, np.log10(2100), 40)
    ax.hist(w, bins=bins, color=BLUE, edgecolor="white", linewidth=0.6)
    ax.set_xscale("log")
    ax.set_xlabel("width of the 1-sigma arrival window (days)")
    ax.set_ylabel("stars")
    ax.axvline(np.median(w), color=TEXT2, lw=1, ls=":")
    ax.text(np.median(w) * 1.08, ax.get_ylim()[1] * 0.9, "median %.0f d" % np.median(w), color=TEXT2, fontsize=8)
    fig.tight_layout(); fig.savefig("figs/sample_window_width.png"); plt.close(fig)


if __name__ == "__main__":
    main()
