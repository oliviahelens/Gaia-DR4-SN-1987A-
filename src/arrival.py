"""Step 2b: arrival-date posteriors for every swept source, the preliminary DR4-window sample and the
2027-2035 list.

Parallax: DR4 parallax minus tentative_parallax_bias (median bias of the sweep where missing); error
inflated by PLX_INFLATE and a floor added in quadrature. Distance posterior with an exponentially decreasing
space density prior (L = 1.35 kpc); arrival quantiles at the 2.3/15.9/50/84.1/97.7 per cent points
(SN-distance error added in quadrature). The arrival window used everywhere is the 1-sigma interval
[t16, t84].
"""
import sys, os, glob
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import pandas as pd
import ellipsoid as E

PLX_INFLATE = 1.2
PLX_FLOOR = 0.006   # mas
DR4_T0, DR4_T1 = 1666.0, 3671.0         # Gaia time (BJD-2455197.5) of 2014-07-25 and 2020-01-20


def load_sweep():
    fs = sorted(glob.glob("data/select/tiles/*.csv"))
    dfs = [pd.read_csv(f) for f in fs if os.path.getsize(f) > 0]
    df = pd.concat([d for d in dfs if len(d)], ignore_index=True).drop_duplicates("source_id")
    return df


def add_arrivals(df):
    bias = df.tentative_parallax_bias.values
    med_bias = np.nanmedian(bias)
    p, e = E.effective_parallax(df.parallax.values, df.parallax_error.values, bias, PLX_INFLATE, PLX_FLOOR)
    df = df.copy()
    df["bias_used"] = np.where(np.isfinite(bias), bias, med_bias)
    df["plx_corr"] = p
    df["plx_err_eff"] = e
    df["theta_deg"] = np.degrees(np.arccos(np.clip(E.cos_angle_to_sn(df.ra.values, df.dec.values), -1, 1)))
    q, rq = E.arrival_quantiles(df.ra.values, df.dec.values, p, e)
    for j, name in enumerate(["t02", "t16", "t50", "t84", "t98"]):
        df[name] = q[:, j]                      # Julian years
    for j, name in enumerate(["r02", "r16", "r50", "r84", "r98"]):
        df[name + "_pc"] = rq[:, j]
    df["sigma_yr"] = 0.5 * (df.t84 - df.t16)
    for name in ["t16", "t50", "t84"]:
        df[name + "_gaia"] = E.jyear_to_gaia_time(df[name].values)
    return df


if __name__ == "__main__":
    df = load_sweep()
    print("swept rows:", len(df))
    df = add_arrivals(df)
    df.to_parquet("data/sweep_arrivals.parquet")
    lo, hi = E.jd_to_jyear(DR4_T0 + E.GAIA_T0_JD), E.jd_to_jyear(DR4_T1 + E.GAIA_T0_JD)
    print("DR4 window %.4f - %.4f" % (lo, hi))
    inwin = df[(df.t16 > lo) & (df.t84 < hi)]
    print("1-sigma window inside DR4 span:", len(inwin))
    good = inwin[(inwin.ruwe < 1.4) & (inwin.unreliable_g_photometry == False)]
    print("  and RUWE < 1.4, reliable G photometry:", len(good))
    inwin.to_csv("data/sample_pre.csv", index=False)
    radio = df[(df.t50 >= 2027.0) & (df.t50 < 2036.0)]
    print("median arrival 2027-2035:", len(radio), " of which sigma < 0.25 yr:", (radio.sigma_yr < 0.25).sum())
    radio.to_csv("data/radio_pre.csv", index=False)
