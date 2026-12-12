"""Compare calibration methods on the wrong-date null and the TUNE injections only.

  python3 src/evaluate.py null.npz injections_tune.csv [n_search]

For each method: thresholds fit on the null for n_search stars; then
  * cross-validated false alarms: thresholds fit on a random half of the stars, applied to one random wrong window
    per star in the other half, scaled to n_search (should be ~ EXPECTED_FA per family);
  * tune-injection recovery: fraction of injections of each kind whose own family's excess is > 0, and whose
    excess in ANY family is > 0.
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


def recovery(inj, cal):
    inj = inj[inj.status == "ok"].copy()
    for k, f in enumerate(FAM):
        inj["exc_" + f] = C.score(inj[f + "_S"].values, inj[f + "_m"].values, inj[f + "_s"].values,
                                   inj["n_in_window"].values, cal, k)[0]
    inj["exc_own"] = [r["exc_" + r["kind"]] for _, r in inj.iterrows()]
    inj["exc_any"] = inj[["exc_" + f for f in FAM]].max(axis=1)
    return inj


if __name__ == "__main__":
    z = np.load(sys.argv[1], allow_pickle=True)
    null, n_win = z["null"].astype(float), z["n_win"]
    inj = pd.read_csv(sys.argv[2])
    assert set(inj["set"]) == {"tune"}, "evaluate.py is for tune injections only"
    n_search = int(sys.argv[3]) if len(sys.argv) > 3 else null.shape[0]
    rng = np.random.default_rng(7)
    rows = []
    for meth in C.METHODS:
        cal = C.fit(null, n_win, n_search, meth)
        r = recovery(inj, cal)
        fa = cv_false_alarms(null, n_win, meth, n_search, rng)
        row = dict(method=meth)
        for k, f in enumerate(FAM):
            row["FA_" + f] = round(float(fa[k]), 2)
        for kind in FAM:
            rr = r[r.kind == kind]
            row["rec_own_" + kind] = round(float((rr.exc_own > 0).mean()), 3)
            row["rec_any_" + kind] = round(float((rr.exc_any > 0).mean()), 3)
        rows.append(row)
    out = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    print(out.to_string(index=False))
