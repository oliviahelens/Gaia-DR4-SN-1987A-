"""Out-of-sample check of the false-alarm rate with zero-amplitude 'injections'.

  python3 src/oos_check.py null.npz eval.json zero.csv [out.csv]

Zero-amplitude injections (inject_run.py plan_zero / run --set zero) run the real-date test at random wrong dates in
exactly the real-date geometry: the tested window is kept out of the star's own wrong windows by the buffer. For
each kind's chosen (method, family), on the searchable stars, this compares the fraction of zero tests above
several levels of the null:
  * leave-out null (what the threshold is fit on; null_loo.py): should match (ratio ~ 1);
  * in-sample null (each window scored with the m, s of all K windows, itself included): understates;
and counts the zero tests above the frozen-style threshold (expected: len(zero) * 0.25 / n_search).
"""
import sys, os, json
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import pandas as pd
import calibrate as C
import search as S
import evaluate as E

FAM = list(S.FAMILIES)

if __name__ == "__main__":
    sid, null, n_win, loo, n_drop = E.load(sys.argv[1])
    ch = json.load(open(sys.argv[2]))
    n_search = ch["n_search"]
    zero = pd.read_csv(sys.argv[3])
    zero = zero[(zero.status == "ok") & zero.source_id.isin(sid)]
    print("zero-amplitude tests on searchable hosts, scorable: %d; expected above threshold per family: %.3f"
          % (len(zero), len(zero) * 0.25 / n_search))
    m_in, s_in = C.star_params(null)
    rows = []
    for kind, c in ch["choice"].items():
        if c is None:
            continue
        k, f, meth = FAM.index(c["family"]), c["family"], c["method"]
        cal = C.fit(null, n_win, n_search, meth, loo=loo)
        fl = None if cal["floor"] is None else cal["floor"][k]
        Zo = C.to_Z(zero[f + "_S"].values, zero[f + "_m"].values, zero[f + "_s"].values, meth, fl)
        Zl = C.null_Z(null[:, :, k:k + 1], meth, None if fl is None else np.array([fl]),
                      {kk: (v[:, :, k:k + 1] if v.ndim == 3 else v) for kk, v in loo.items()})[:, :, 0]
        W = C.star_weights(Zl)
        Zi = C.to_Z(null[:, :, k], m_in[:, None, k], s_in[:, None, k], meth, fl).ravel()
        if meth != "pooled":
            for lev in (1e-2, 1e-3, 1e-4):
                Ll = C._quantile_thr(Zl.ravel(), lev, W.ravel())[0]
                Li = np.quantile(Zi, 1 - lev)
                rows.append(dict(kind=kind, method=meth, family=f, level="%.0e" % lev,
                                 Z_leaveout=Ll, frac_zero_leaveout=np.mean(Zo > Ll), n_zero_leaveout=int(np.sum(Zo > Ll)),
                                 Z_insample=Li, frac_zero_insample=np.mean(Zo > Li)))
        ex = C.score(zero[f + "_S"].values, zero[f + "_m"].values, zero[f + "_s"].values,
                     zero["n_in_window"].values, cal, k)[0]
        rows.append(dict(kind=kind, method=meth, family=f, level="threshold (%.1e)" % cal["alpha"],
                         Z_leaveout=float(np.median(C.threshold_for(cal, k, zero["n_in_window"].values))),
                         frac_zero_leaveout=float(np.mean(ex > 0)), n_zero_leaveout=int(np.sum(ex > 0))))
    out = pd.DataFrame(rows)
    pd.set_option("display.width", 220)
    print(out.to_string(index=False, float_format=lambda x: "%.3g" % x))
    if len(sys.argv) > 4:
        out.to_csv(sys.argv[4], index=False)
