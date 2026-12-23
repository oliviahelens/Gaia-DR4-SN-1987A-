"""Score injections or the real-date statistics with the frozen calibration (results/threshold.json).

  python3 src/score.py inj  results/threshold.json injections_out.csv scored.csv
  python3 src/score.py real results/threshold.json data/null.npz real_stats.csv scored.csv

inj : each injection is scored in its own kind's frozen (method, family); 'detected' = excess > 0. Only hosts in the
      frozen search sample count (others get status 'not_searched'). The output feeds figs_eff.py.
real: process.py unblind's window statistics at each star's real window, normalised by the median and robust scale
      of the star's K wrong-date windows (null.npz), exactly as the injections were. For each kind: excess over the
      frozen threshold, the star-weighted tail probability p of that excess in the leave-out null, and the
      look-elsewhere FAP = 1 - exp(-p N_search) per kind; stars are ranked by their smallest p over the kinds
      (four kinds are searched, so the FAP of the best star over all kinds is about 1 - (1 - FAP)^4).
"""
import sys, os, json
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import pandas as pd
import calibrate as C
import evaluate as E


def frozen(path):
    fz = json.load(open(path))
    ss = os.path.join(os.path.dirname(path), "search_sample.txt")
    sample = set(int(x) for x in open(ss).read().split())
    return fz, sample


def score_inj(fz, sample, inj):
    inj = inj.copy()
    inj["detected"] = False
    inj["excess"] = np.nan
    inj.loc[~inj.source_id.isin(sample), "status"] = "not_searched"
    for kind, c in fz["kinds"].items():
        sel = (inj.kind == kind) & (inj.status == "ok")
        if c is None or not sel.any():
            continue
        f, k = c["family"], c["family_index"]
        r = inj[sel]
        ex = C.score(r[f + "_S"].values, r[f + "_m"].values, r[f + "_s"].values, r["n_in_window"].values,
                     c["calibration"], k)[0]
        inj.loc[sel, "excess"] = ex
        inj.loc[sel, "detected"] = ex > 0
    return inj


def score_real(fz, sample, null_path, stats):
    sid, null, n_win, loo, _ = E.load(null_path)
    assert set(int(x) for x in sid) == sample, "null does not match the frozen search sample"
    st = stats.set_index("source_id").loc[sid]
    m, s = C.star_params(null)
    out = pd.DataFrame(dict(source_id=sid, status=st["status"].values, n_in_window=st["n_in_window"].values))
    for kind, c in fz["kinds"].items():
        if c is None:
            continue
        f, k, cal = c["family"], c["family_index"], c["calibration"]
        ex = C.score(st[f].values, m[:, k], s[:, k], st["n_in_window"].values, cal, k)[0]
        fl = None if cal["floor"] is None else np.array(cal["floor"])
        Zn = C.null_Z(null, cal["method"], fl, loo)[:, :, k]
        nex = Zn - C.threshold_for(cal, k, n_win)
        W = C.star_weights(Zn)
        p = tail_p(ex, nex, W)
        fap = 1 - np.exp(-p * len(sid))
        out["S_" + kind] = st[f].values
        out["excess_" + kind] = ex
        out["fap_" + kind] = fap
        out["p_" + kind] = p
    kinds = [k for k, c in fz["kinds"].items() if c is not None]
    out["n_kinds_above"] = (out[["excess_" + k for k in kinds]] > 0).sum(axis=1)
    out["best_p"] = out[["p_" + k for k in kinds]].min(axis=1)
    out["best_kind"] = out[["p_" + k for k in kinds]].idxmin(axis=1).str.replace("p_", "")
    out["best_fap"] = 1 - np.exp(-out["best_p"] * len(sid))
    return out.sort_values("best_p")


def tail_p(ex, nex, W):
    """Vectorised calibrate.global_fap: star-weighted fraction of leave-out null windows with excess >= ex."""
    z = nex.ravel(); w = W.ravel(); fin = np.isfinite(z)
    z, w = z[fin], w[fin]
    o = np.argsort(z); zs = z[o]
    tail = np.r_[np.cumsum(w[o][::-1])[::-1], 0.0]
    idx = np.searchsorted(zs, ex, side="left")
    return (tail[idx] + 1.0 / len(z)) / (w.sum() + 1.0 / len(z))


if __name__ == "__main__":
    what = sys.argv[1]
    fz, sample = frozen(sys.argv[2])
    if what == "inj":
        res = score_inj(fz, sample, pd.read_csv(sys.argv[3]))
        res.to_csv(sys.argv[4], index=False)
        ok = res[res.status == "ok"]
        print("scored %d injections (%d on searched hosts and scorable): detected %s"
              % (len(res), len(ok), ok.groupby("kind").detected.mean().round(3).to_dict()))
    elif what == "real":
        res = score_real(fz, sample, sys.argv[3], pd.read_csv(sys.argv[4]))
        res.to_csv(sys.argv[5], index=False)
        print("scored %d stars; above threshold in any kind: %d" % (len(res), int((res.n_kinds_above > 0).sum())))
        print(res.head(10)[["source_id", "best_kind", "best_p", "best_fap", "n_kinds_above"]].to_string(index=False))
    else:
        sys.exit(__doc__)
