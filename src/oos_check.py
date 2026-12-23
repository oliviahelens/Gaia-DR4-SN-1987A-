"""Out-of-sample check of the false-alarm rate with zero-amplitude 'injections'.

  python3 src/oos_check.py null.npz eval.json zero.csv n_search [out.csv]

The wrong-date null is scored in-sample: each null window is one of the K windows that set its star's m and s.
At the real date the tested window is outside that set (kept away by the buffer). Zero-amplitude injections
(inject_run.py plan_zero / run --set zero) reproduce the real-date geometry at random wrong dates. For each kind's
chosen (method, family) this compares, on the same host stars, the fraction of windows above several levels of
the in-sample null (1e-2, 1e-3, 1e-4 and the frozen threshold): a ratio well above 1 would mean the null
understates the false-alarm rate.
"""
import sys, os, json
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import pandas as pd
import calibrate as C
import search as S

FAM = list(S.FAMILIES)

if __name__ == "__main__":
    z = np.load(sys.argv[1], allow_pickle=True)
    null, n_win, sid = z["null"].astype(float), z["n_win"], z["source_id"]
    ch = json.load(open(sys.argv[2]))["choice"]
    zero = pd.read_csv(sys.argv[3])
    n_search = int(sys.argv[4])
    print("zero-amplitude tests: %d, scorable %d" % (len(zero), (zero.status == "ok").sum()))
    zero = zero[zero.status == "ok"]
    pos = pd.Series(np.arange(len(sid)), index=sid)
    hosts = pos.loc[zero.source_id].values
    m_all, s_all = C.star_params(null)
    rows = []
    for kind, c in ch.items():
        if c is None:
            continue
        k = FAM.index(c["family"])
        cal = C.fit(null, n_win, n_search, c["method"])
        fl = None if cal["floor"] is None else cal["floor"][k]
        Zin = C.to_Z(null[:, :, k], m_all[:, None, k], s_all[:, None, k], c["method"], fl)
        Zin_h = Zin[hosts]                                    # same host stars, with multiplicity
        f = c["family"]
        Zout = C.to_Z(zero[f + "_S"].values, zero[f + "_m"].values, zero[f + "_s"].values, c["method"], fl)
        thr = C.threshold_for(cal, k, zero["n_in_window"].values)
        for lev in (1e-2, 1e-3, 1e-4):
            if c["method"] == "pooled":
                continue
            L = np.quantile(Zin_h, 1 - lev)
            pin = float(np.mean(Zin_h > L)); pout = float(np.mean(Zout > L))
            rows.append(dict(kind=kind, method=c["method"], family=f, level="in-sample %.0e" % lev, Z=float(L),
                             frac_in=pin, frac_out=pout, n_out=int(np.sum(Zout > L)),
                             ratio=pout / pin if pin > 0 else np.nan))
        thr_in = C.threshold_for(cal, k, n_win[hosts])
        pin = float(np.mean(Zin_h > thr_in))
        rows.append(dict(kind=kind, method=c["method"], family=f, level="threshold", Z=float(np.median(thr)),
                         frac_in=pin, frac_out=float(np.mean(Zout > thr)), n_out=int(np.sum(Zout > thr)),
                         ratio=np.nan))
    out = pd.DataFrame(rows)
    pd.set_option("display.width", 200)
    print(out.to_string(index=False, float_format=lambda x: "%.3g" % x))
    if len(sys.argv) > 5:
        out.to_csv(sys.argv[5], index=False)
