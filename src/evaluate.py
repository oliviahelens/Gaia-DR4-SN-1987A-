"""Choose the calibration on the wrong-date null and the TUNE injections only.

  python3 src/evaluate.py null.npz injections_tune.csv [n_search] [out.json]

For every calibration method (calibrate.METHODS) and every family (search.FAMILIES: a white-noise '_w' and a
red-noise-aware '_r' version of each signal kind):
  * FA_cv : cross-validated false alarms, thresholds fit on a random half of the stars, applied to one random
            wrong window per star in the other half, scaled to n_search (nominal: EXPECTED_FA = 0.25);
  * rec   : fraction of tune injections of that kind whose excess in that family is > 0.
Pre-declared rule: for each kind, keep the (method, family) with the highest tune recovery among those with
FA_cv <= 2 x nominal; ties go to the simpler method (order of calibrate.METHODS) and to '_w'.
"""
import sys, os, json
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import pandas as pd
import calibrate as C
import search as S

FAM = list(S.FAMILIES)


def cv_false_alarms(null, n_win, method, n_search, rng, reps=20):
    N = null.shape[0]
    fa = np.zeros(len(FAM))
    for _ in range(reps):
        p = rng.permutation(N); a, b = p[: N // 2], p[N // 2:]
        cal = C.fit(null[a], n_win[a], n_search, method)
        exc = C.null_excess(null[b], n_win[b], cal)
        j = rng.integers(0, null.shape[1], len(b))
        e1 = exc[np.arange(len(b)), j, :]
        fa += (e1 > 0).sum(0) / len(b) * n_search
    return fa / reps


def excess_table(inj, cal):
    inj = inj[inj.status == "ok"].copy()
    for k, f in enumerate(FAM):
        inj["exc_" + f] = C.score(inj[f + "_S"].values, inj[f + "_m"].values, inj[f + "_s"].values,
                                   inj["n_in_window"].values, cal, k)[0]
    return inj


def compare(null, n_win, inj, n_search, seed=7):
    rng = np.random.default_rng(seed)
    rows = []
    for meth in C.METHODS:
        cal = C.fit(null, n_win, n_search, meth)
        r = excess_table(inj, cal)
        fa = cv_false_alarms(null, n_win, meth, n_search, rng)
        for k, f in enumerate(FAM):
            kind = f.rsplit("_", 1)[0]
            rr = r[r.kind == kind]
            rows.append(dict(method=meth, family=f, kind=kind, FA_cv=float(fa[k]),
                             rec=float((rr["exc_" + f] > 0).mean()), n_tune=len(rr)))
    return pd.DataFrame(rows)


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
    tab = compare(null, n_win, inj, n_search)
    pd.set_option("display.width", 250)
    print(tab.pivot(index="family", columns="method", values=["FA_cv", "rec"]).round(2).to_string())
    ch = choose(tab)
    print(json.dumps(ch, indent=1))
    if len(sys.argv) > 4:
        json.dump(dict(choice=ch, table=tab.to_dict("records"), n_search=n_search), open(sys.argv[4], "w"), indent=1)
