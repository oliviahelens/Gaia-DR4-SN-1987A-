"""DR3 dress rehearsal only (not used for tuning): convert one DR3 bulk epoch-photometry
file into DR4-style per-star light curves under data/dr3test/lc2/ and make fake windows."""
import sys, os, gzip, io
import numpy as np
import pandas as pd

src, out_root, n_max = sys.argv[1], sys.argv[2], int(sys.argv[3])
rows = []
with gzip.open(src, "rt") as fh:
    lines = (l for l in fh if not l.startswith("#"))
    df = pd.read_csv(io.StringIO("".join(lines)),
                     usecols=["source_id", "n_transits", "transit_id", "g_transit_time",
                              "g_transit_flux", "g_transit_flux_error", "g_transit_n_obs"])

def arr(s, dt=float):
    s = str(s).strip().strip("()[]")
    return np.array([float(x) if x.strip() not in ("", "null", "None", "nan", "NaN") else np.nan
                     for x in s.split(",")], dtype=dt)

df = df.sort_values("n_transits", ascending=False).head(n_max)
ok = []
for _, r in df.iterrows():
    sid = str(r.source_id)
    d = pd.DataFrame(dict(source_id=sid, transit_id=arr(r.transit_id).astype("int64"),
                          g_obs_time=arr(r.g_transit_time), g_flux=arr(r.g_transit_flux),
                          g_flux_error=arr(r.g_transit_flux_error),
                          g_n_obs=arr(r.g_transit_n_obs)))
    p = os.path.join(out_root, sid[-3:], sid + ".csv.gz")
    os.makedirs(os.path.dirname(p), exist_ok=True)
    d.to_csv(p, index=False)
    ok.append((sid, len(d)))
print(len(ok), "light curves; transits min/median/max",
      min(x[1] for x in ok), int(np.median([x[1] for x in ok])), max(x[1] for x in ok))
# fake windows: widths drawn from the real DR4 sample, centred uniformly inside the DR3 span
rng = np.random.default_rng(3)
real = pd.read_csv("data/sample_main.csv")
w = (real.t84_gaia - real.t16_gaia).values
w = w[w < 500]
c = rng.uniform(1800, 2550, len(ok))
ww = rng.choice(w, len(ok))
pd.DataFrame(dict(source_id=[x[0] for x in ok], t16_gaia=c - ww / 2, t84_gaia=c + ww / 2)).to_csv(
    os.path.join(os.path.dirname(out_root.rstrip("/")), "sample2.csv"), index=False)
