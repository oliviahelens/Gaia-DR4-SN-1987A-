"""Choose the calibration on the wrong-date null and the TUNE injections only.

  python3 src/evaluate.py null.npz injections_tune.csv [n_search] [out.json]

For every calibration method (calibrate.METHODS) and every family (search.FAMILIES: a white-noise '_w' and a
red-noise-aware '_r' version of each signal kind):
  * FA_cv : cross-validated false alarms, thresholds fit on a random half of the stars, applied to one random
            wrong window per star in the other half, scaled to n_search (nominal: EXPECTED_FA = 0.25);
  * rec   : fraction of tune injections of that kind whose excess in that family is > 0.
'maxloo' is compared only when <null>_loo.npz (null_loo.py) exists and the injections carry the *_max columns.
Pre-declared rule: for each kind, keep the (method, family) with the highest tune recovery among those with
FA_cv <= 2 x nominal; ties go to the simpler method (order of calibrate.METHODS) and to '_w'.
With a loo file the stars are split into two strata (see strata()) and the rule is applied in each; every star keeps
the same per-star false-alarm budget alpha = 0.25 / n_search, so a stratum's nominal FA is 0.25 x its share of stars.
"""
import sys, os, json
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import pandas as pd
import calibrate as C
import search as S

FAM = list(S.FAMILIES)


def _sub(loo, idx):
    return None if loo is None else {k: v[idx] for k, v in loo.items()}


def cv_false_alarms(null, n_win, method, n_search, rng, reps=20, loo=None):
    N = null.shape[0]
    fa = np.zeros(len(FAM))
    for _ in range(reps):
        p = rng.permutation(N); a, b = p[: N // 2], p[N // 2:]
        cal = C.fit(null[a], n_win[a], n_search, method, loo=_sub(loo, a))
        exc = C.null_excess(null[b], n_win[b], cal, loo=_sub(loo, b))
        # one random scorable wrong window per star in the held-out half
        ok = np.isfinite(exc[:, :, 0])
        u = rng.random(ok.shape) * ok
        j = np.argmax(u, axis=1)
        e1 = exc[np.arange(len(b)), j, :]
        has = ok.any(1)
        fa += (e1[has] > 0).sum(0) / has.sum() * n_search
    return fa / reps


def excess_table(inj, cal):
    inj = inj[inj.status == "ok"].copy()
    for k, f in enumerate(FAM):
        mx = inj[f + "_max"].values if f + "_max" in inj else None
        inj["exc_" + f] = (C.score(inj[f + "_S"].values, inj[f + "_m"].values, inj[f + "_s"].values,
                                   inj["n_in_window"].values, cal, k, mx)[0]
                           if (cal["method"] != "maxloo" or mx is not None) else np.nan)
    return inj


def compare(null, n_win, inj, n_search, seed=7, loo=None, frac=1.0):
    """frac = this stratum's share of the searched stars: FA_cv is the stratum's expected number of false alarms."""
    rng = np.random.default_rng(seed)
    rows = []
    for meth in C.METHODS:
        if meth == "maxloo" and loo is None:
            continue
        cal = C.fit(null, n_win, n_search, meth, loo=loo)
        r = excess_table(inj, cal)
        fa = cv_false_alarms(null, n_win, meth, n_search, rng, loo=loo) * frac
        for k, f in enumerate(FAM):
            kind = f.rsplit("_", 1)[0]
            rr = r[r.kind == kind]
            rows.append(dict(method=meth, family=f, kind=kind, FA_cv=float(fa[k]),
                             rec=float((rr["exc_" + f] > 0).mean()), n_tune=len(rr)))
    return pd.DataFrame(rows)


def strata(source_id, loo):
    """'A': stars whose null can be scored leave-one-out (some wrong window has an admissible neighbour; all five
    methods compete); 'B': the rest (too little room; the four original methods). Without a loo file: one stratum."""
    if loo is None:
        return {"all": np.ones(len(source_id), bool)}
    a = (loo["cnt"] > 0).any(1)
    return {"A": a, "B": ~a}


def choose(tab, expected_fa=0.25):
    out = {}
    for kind, g in tab.groupby("kind", sort=False):
        g = g[g.FA_cv <= 2 * expected_fa].copy()
        if not len(g):
            out[kind] = None
            continue
        g["mrank"] = [C.METHODS.index(m) for m in g.method]
        g["vrank"] = [0 if f.endswith("_w") else 1 for f in g.family]
        b = g.sort_values(["rec", "mrank", "vrank"], ascending=[False, True, True]).iloc[0]
        out[kind] = dict(method=b.method, family=b.family, rec_tune=b.rec, FA_cv=b.FA_cv)
    return out


if __name__ == "__main__":
    z = np.load(sys.argv[1], allow_pickle=True)
    null, n_win = z["null"].astype(float), z["n_win"]
    inj = pd.read_csv(sys.argv[2])
    assert set(inj["set"]) == {"tune"}, "evaluate.py is for tune injections only"
    n_search = int(sys.argv[3]) if len(sys.argv) > 3 else null.shape[0]
    loo = None
    lp = sys.argv[1].replace(".npz", "_loo.npz")
    if os.path.exists(lp):
        zl = np.load(lp)
        assert np.array_equal(zl["source_id"], z["source_id"]), "loo file does not match the null"
        loo = dict(m_loo=zl["m_loo"].astype(float), mx_loo=zl["mx_loo"].astype(float), cnt=zl["cnt"])
    sid = z["source_id"]
    host = pd.Series(np.arange(len(sid)), index=sid)
    pd.set_option("display.width", 250)
    res = dict(n_search=n_search, n_null=int(len(sid)), strata={})
    for name, sel in strata(sid, loo).items():
        frac = sel.sum() / len(sid)
        ins = inj[sel[host.loc[inj.source_id].values]]
        tab = compare(null[sel], n_win[sel], ins, n_search, loo=None if name == "B" else _sub(loo, sel), frac=frac)
        print("stratum %s: %d stars (%.1f%%), %d tune injections (%d scorable), nominal FA %.3f per family"
              % (name, sel.sum(), 100 * frac, len(ins), (ins.status == "ok").sum(), 0.25 * frac))
        print(tab.pivot(index="family", columns="method", values=["FA_cv", "rec"]).round(3).to_string())
        ch = choose(tab, 0.25 * frac)
        print(json.dumps(ch, indent=1))
        res["strata"][name] = dict(n_stars=int(sel.sum()), source_id=[int(x) for x in sid[sel]] if name == "B" else None,
                                   expected_fa=0.25 * frac, choice=ch, table=tab.to_dict("records"))
    if len(sys.argv) > 4:
        json.dump(res, open(sys.argv[4], "w"), indent=1)
