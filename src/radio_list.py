"""Stars whose SN 1987A arrival date falls in 2027-2035, ranked for radio follow-up.

Input: data/sweep_arrivals.parquet (from arrival.py). Kept: median arrival 2027.0 <= t50 < 2036.0, RUWE < 1.4.
Rank: by distance (a radio EIRP limit scales as d^2), among stars whose 1-sigma window is no wider than
+-0.25 yr (a window an observing campaign can cover); stars with wider windows follow, also by distance.
Output: results/radio_2027_2035.csv.gz (all) and results/radio_2027_2035_top1000.csv.
"""
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import pandas as pd
import ellipsoid as E
import warnings
warnings.filterwarnings("ignore", module="erfa")
from astropy.time import Time

SIG_MAX = 0.25


def jy_to_date(jy):
    return Time(E.jyear_to_jd(np.asarray(jy)), format="jd").to_value("iso", subfmt="date")


def build():
    d = pd.read_parquet("data/sweep_arrivals.parquet")
    d = d[(d.t50 >= 2027.0) & (d.t50 < 2036.0) & (d.ruwe < 1.4)].copy()
    d["dist_pc"] = d.r50_pc
    d["window_days"] = (d.t84 - d.t16) * E.DAYS_PER_YEAR
    d["tight"] = d.sigma_yr <= SIG_MAX
    d = d.sort_values(["tight", "dist_pc"], ascending=[False, True])
    d["rank"] = np.arange(1, len(d) + 1)
    d["arrival_median"] = jy_to_date(d.t50.values)
    d["window_start_1sig"] = jy_to_date(d.t16.values)
    d["window_end_1sig"] = jy_to_date(d.t84.values)
    d["rel_eirp_limit"] = (d.dist_pc / 10.0) ** 2
    cols = ["rank", "source_id", "ra", "dec", "dist_pc", "phot_g_mean_mag", "bp_rp", "theta_deg",
            "arrival_median", "window_start_1sig", "window_end_1sig", "sigma_yr", "window_days", "t16", "t50",
            "t84", "plx_corr", "plx_err_eff", "ruwe", "phot_variable_flag", "rel_eirp_limit", "tight"]
    os.makedirs("results", exist_ok=True)
    d[cols].to_csv("results/radio_2027_2035.csv.gz", index=False, float_format="%.6g", compression="gzip")
    d[cols].head(1000).to_csv("results/radio_2027_2035_top1000.csv", index=False, float_format="%.6g")
    return d[cols]


if __name__ == "__main__":
    d = build()
    print(len(d), "stars; tight (sigma <= %.2f yr):" % SIG_MAX, int(d.tight.sum()))
    print(d.head(30).to_string(index=False))
