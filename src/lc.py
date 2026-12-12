"""Read and clean one Gaia DR4 epoch-photometry light curve (G band, FoV transits)."""
import os
import numpy as np
import pandas as pd

MIN_G_N_OBS = 5          # at least 5 of 9 AF CCDs in the transit-averaged flux
BAD_PROC_BITS = (1 << 14) | (1 << 15)   # initial-centroid problem, attitude problem


LC_ROOT = os.environ.get("LC_ROOT", "data/lc")   # override for the DR3 dress rehearsal


def path_for(sid):
    sid = str(sid)
    return os.path.join(LC_ROOT, sid[-3:], sid + ".csv.gz")


def read(sid):
    p = path_for(sid)
    if not os.path.exists(p):
        return None
    return pd.read_csv(p)


def clean(df):
    """Return dict with t (days, Gaia time), f (relative flux), e (relative error), and diagnostics."""
    d = df.copy()
    n0 = len(d)
    m = np.isfinite(d.g_obs_time) & np.isfinite(d.g_flux) & (d.g_flux > 0)
    if "g_n_obs" in d:
        m &= d.g_n_obs.fillna(0) >= MIN_G_N_OBS
    if "transit_proc_flags" in d:
        m &= (d.transit_proc_flags.fillna(0).astype(int) & BAD_PROC_BITS) == 0
    d = d[m].sort_values("g_obs_time")
    d = d.drop_duplicates("g_obs_time")
    if len(d) == 0:
        return None
    med = np.median(d.g_flux.values)
    out = dict(t=d.g_obs_time.values.astype(float), f=d.g_flux.values / med - 1.0,
               e=(d.g_flux_error.values / med) if "g_flux_error" in d else None,
               flux_med=med, n_raw=n0, n=len(d), transit_id=d.transit_id.values if "transit_id" in d else None)
    for band in ("bp", "rp"):
        if band + "_flux" in d:
            out[band + "_t"] = d[band + "_obs_time"].values
            out[band + "_f"] = d[band + "_flux"].values
    return out
