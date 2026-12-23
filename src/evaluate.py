"""Choose the calibration on the wrong-date null and the TUNE injections only.

  python3 src/evaluate.py null.npz injections_tune.csv [n_search] [out.json]

For every calibration method (calibrate.METHODS) and every family (search.FAMILIES: a white-noise '_w' and a
red-noise-aware '_r' version of each signal kind):
  * FA_cv : cross-validated false alarms, thresholds fit on a random half of the stars, applied to one random
            wrong window per star in the other half, scaled to n_search (nominal: EXPECTED_FA = 0.25);
            all on the leave-out null (<null>_loo.npz from null_loo.py), which matches the real-date geometry;
  * rec   : fraction of tune injections of that kind whose excess in that family is > 0.
Only stars with at least one wrong window scorable out of sample are searchable (the rest have less room than
window width + buffer and cannot be calibrated); tune injections on other hosts are ignored.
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


def _sub(loo, idx):
    return {k: v[idx] for k, v in loo.items()}


def cv_false_alarms(null, n_win, method, n_search, rng, loo, reps=20):
    """Thresholds fit on a random half of the stars (leave-out null); false alarms counted on one random scorable
    wrong window per star of the other half, scaled to n_search."""
    N = null.shape[0]
    fa = np.zeros(len(FAM))
    for _ in range(reps):
        p = rng.permutation(N); a, b = p[: N // 2], p[N // 2:]
        cal = C.fit(null[a], n_win[a], n_search, method, loo=_sub(loo, a))
        exc = C.null_excess(null[b], n_win[b], cal, loo=_sub(loo, b))
        ok = np.isfinite(exc[:, :, 0])
        j = np.argmax(rng.random(ok.shape) * ok, axis=1)
        e1 = exc[np.arange(len(b)), j, :]
        has = ok.any(1)
        fa += (e1[has] > 0).sum(0) / has.sum() * n_search
    return fa / reps


def excess_table(inj, cal):
    inj = inj[inj.status == "ok"].copy()
    for k, f in enumerate(FAM):
        inj["exc_" + f] = C.score(inj[f + "_S"].values, inj[f + "_m"].values, inj[f + "_s"].values,
                                   inj["n_in_window"].values, cal, k)[0]
    return inj


def compare(null, n_win, inj, n_search, loo, seed=7):
    rng = np.random.default_rng(seed)
    rows = []
    for meth in C.METHODS:
        cal = C.fit(null, n_win, n_search, meth, loo=loo)
        r = excess_table(inj, cal)
        fa = cv_false_alarms(null, n_win, meth, n_search, rng, loo)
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


def load(null_path):
    """Null restricted to the searchable stars (some wrong window scorable out of sample) + its leave-out params."""
    z = np.load(null_path, allow_pickle=True)
    zl = np.load(null_path.replace(".npz", "_loo.npz"))
    assert np.array_equal(zl["source_id"], z["source_id"]), "loo file does not match the null"
    keep = (zl["cnt"] > 0).any(1)
    loo = dict(m_loo=zl["m_loo"][keep].astype(float), s_loo=zl["s_loo"][keep].astype(float), cnt=zl["cnt"][keep])
    return z["source_id"][keep], z["null"][keep].astype(float), z["n_win"][keep], loo, int((~keep).sum())


if __name__ == "__main__":
    sid, null, n_win, loo, n_drop = load(sys.argv[1])
    inj = pd.read_csv(sys.argv[2])
    assert set(inj["set"]) == {"tune"}, "evaluate.py is for tune injections only"
    n_all = len(inj)
    inj = inj[inj.source_id.isin(sid)]
    n_search = int(sys.argv[3]) if len(sys.argv) > 3 else null.shape[0]
    print("searchable stars %d (%d dropped: no out-of-sample wrong window); n_search %d; tune injections on "
          "searchable hosts %d of %d (%d scorable)" % (len(sid), n_drop, n_search, len(inj), n_all,
                                                       (inj.status == "ok").sum()))
    tab = compare(null, n_win, inj, n_search, loo)
    pd.set_option("display.width", 250)
    print(tab.pivot(index="family", columns="method", values=["FA_cv", "rec"]).round(3).to_string())
    ch = choose(tab)
    print(json.dumps(ch, indent=1))
    if len(sys.argv) > 4:
        json.dump(dict(choice=ch, table=tab.to_dict("records"), n_search=n_search, n_searchable=int(len(sid)),
                       n_dropped_no_room=n_drop), open(sys.argv[4], "w"), indent=1)
