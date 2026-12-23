"""Injection-recovery on real light curves at wrong dates.

  python3 src/inject_run.py plan  null_summary.csv sample.csv injections.csv [N_PER_KIND]
  python3 src/inject_run.py run   injections.csv sample.csv out.csv --set tune|hidden|zero [--mode hetero]
  python3 src/inject_run.py plan_zero null_summary.csv zero.csv [N]    # zero-amplitude out-of-sample FA check

Each injection picks a host star that passed the null stage, a random wrong-date window of the host's real
window width (never overlapping the real window), an onset uniform inside it, and a signal. The search is
then run on the injected light curve exactly as on real data: onset series, the window statistic, and the
star's own wrong-date windows (avoiding both the injection window and the real window) for normalisation.
Half the injections (per kind) are 'hidden': they are run and scored only after every choice is frozen.
"""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
import search as S
import calibrate as C
import process as P

RANGES = dict(
    step=dict(amp=(1e-4, 0.3)),                       # |fractional step|, random sign
    flare=dict(amp=(1e-3, 1.0), dur=(0.02, 300.0)),   # peak fraction, e-folding days
    dip=dict(amp=(1e-3, 0.5), dur=(0.05, 500.0)),     # depth fraction, duration days
    period=dict(amp=(3e-4, 0.1), dur=(60.0, 1500.0), period=(0.35, 150.0)),
)


def loguni(rng, a, b, n):
    return np.exp(rng.uniform(np.log(a), np.log(b), n))


def plan(null_summary, sample, n_per_kind=600, seed=20261212):
    rng = np.random.default_rng(seed)
    ok = pd.read_csv(null_summary)
    ok = ok[ok.status == "ok"]
    smp = pd.read_csv(sample).set_index("source_id")
    rows = []
    for kind in ("step", "flare", "dip", "period"):
        hosts = rng.choice(ok.source_id.values, n_per_kind, replace=True)
        R = RANGES[kind]
        amp = loguni(rng, *R["amp"], n_per_kind)
        if kind == "step":
            amp *= rng.choice([-1, 1], n_per_kind)
        dur = loguni(rng, *R["dur"], n_per_kind) if "dur" in R else np.full(n_per_kind, np.nan)
        per = loguni(rng, *R["period"], n_per_kind) if "period" in R else np.full(n_per_kind, np.nan)
        phase = rng.uniform(0, 2 * np.pi, n_per_kind)
        sets = np.array(["tune"] * (n_per_kind // 2) + ["hidden"] * (n_per_kind - n_per_kind // 2))
        rng.shuffle(sets)
        for i in range(n_per_kind):
            rows.append(dict(kind=kind, source_id=int(hosts[i]), amp=amp[i], dur=dur[i], period=per[i],
                             phase=phase[i], set=sets[i], u_window=rng.uniform(), u_onset=rng.uniform(),
                             seed=int(rng.integers(1 << 30))))
    df = pd.DataFrame(rows)
    df.insert(0, "inj_id", np.arange(len(df)))
    return df


def plan_zero(null_summary, n=10000, seed=19870223):
    """Zero-amplitude 'injections': the real-date test run at random wrong dates exactly as at the real date (the
    tested window is kept out of the star's own null by the buffer), to check the false-alarm rate out of sample."""
    rng = np.random.default_rng(seed)
    ok = pd.read_csv(null_summary)
    ok = ok[ok.status == "ok"]
    df = pd.DataFrame(dict(kind="none", source_id=rng.choice(ok.source_id.values, n, replace=True), amp=0.0,
                           dur=np.nan, period=np.nan, phase=0.0, set="zero", u_window=rng.uniform(size=n),
                           u_onset=rng.uniform(size=n), seed=rng.integers(1 << 30, size=n)))
    df.insert(0, "inj_id", 100000 + np.arange(n))
    return df


def run_one(args):
    inj, srow, cfg = args
    out = dict(inj_id=int(inj["inj_id"]))
    try:
        c = P.prepare(int(inj["source_id"]))
        t, f, e = c["t"], c["f"], c["e"]
        lo, hi = srow["t16_gaia"], srow["t84_gaia"]
        w = hi - lo
        segs = S.allowed_starts(t, w, [(lo, hi)], cfg["min_edge_pts"])
        if not segs:
            out["status"] = "no_room"; return out
        lens = np.array([y - x for x, y in segs]); cum = np.cumsum(lens) / lens.sum()
        k = int(np.searchsorted(cum, inj["u_window"]))
        x, y = segs[k]
        frac = (inj["u_window"] - (cum[k - 1] if k else 0)) / (lens[k] / lens.sum())
        a = x + frac * (y - x); b = a + w
        t0 = a + inj["u_onset"] * w
        g = (np.array(f, float) if inj["kind"] == "none" else
             S.inject(t, f, inj["kind"], inj["amp"], t0, inj["dur"], inj["period"], inj["phase"]))
        # the injected error bars stay those of the original light curve
        r = S.residuals(g, e, cfg["mode"])
        o = S.onset_series(t, r)
        ws = S.window_stats(o, a, b)
        rng = np.random.default_rng(int(inj["seed"]))
        W, room = S.wrong_windows(t, a, b, cfg["K"], rng, exclude=[(lo, hi)], min_edge_pts=cfg["min_edge_pts"],
                                  buffer=cfg["buffer"])
        if not W:
            out["status"] = "no_room_null"; return out
        null = np.array([[S.window_stats(o, p, q)[kk] for kk in S.FAMILIES] for p, q in W])[None]
        m, sr = C.star_params(null)
        out.update(status="ok", win_lo=a, win_hi=b, t0=t0, n=len(t), sigma_rel=float(S.robust_sigma(f)),
                   n_in_window=ws["n_in_window"],
                   n_affected=0 if inj["kind"] == "none" else
                   int(np.sum(np.abs(g - f) > 0.5 * abs(inj["amp"]))) if inj["kind"] != "period"
                   else int(np.sum((t >= t0) & (t < t0 + inj["dur"]))))
        for j, kk in enumerate(S.FAMILIES):
            out[kk + "_S"] = ws[kk]
            out[kk + "_m"] = float(m[0, j])
            out[kk + "_s"] = float(sr[0, j])
    except Exception as ex:
        out["status"] = "error " + str(ex)[:120]
    return out


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "plan_zero":
        n = int(sys.argv[4]) if len(sys.argv) > 4 else 10000
        plan_zero(sys.argv[2], n).to_csv(sys.argv[3], index=False)
        sys.exit()
    if what == "plan":
        n = int(sys.argv[5]) if len(sys.argv) > 5 else 600
        df = plan(sys.argv[2], sys.argv[3], n)
        df.to_csv(sys.argv[4], index=False)
        print(df.groupby(["kind", "set"]).size())
    elif what == "run":
        inj = pd.read_csv(sys.argv[2])
        smp = pd.read_csv(sys.argv[3]).set_index("source_id")
        out = sys.argv[4]
        cfg = dict(P.CFG)
        which = None
        for i, a in enumerate(sys.argv):
            if a == "--set": which = sys.argv[i + 1]
            if a == "--mode": cfg["mode"] = sys.argv[i + 1]
            if a == "--K": cfg["K"] = int(sys.argv[i + 1])
            if a == "--buffer": cfg["buffer"] = float(sys.argv[i + 1])
        if which is None:
            sys.exit("--set tune|hidden required")
        if which == "hidden" and not os.path.exists("results/threshold.json"):
            sys.exit("refusing to run hidden injections before the threshold/config is frozen")
        inj = inj[inj.set == which]
        args = [(r, smp.loc[int(r["source_id"])].to_dict(), cfg) for r in inj.to_dict("records")]
        t0 = time.time()
        res = []
        with ProcessPoolExecutor(4) as ex:
            for i, o in enumerate(ex.map(run_one, args, chunksize=4)):
                res.append(o)
                if i % 200 == 0:
                    print("%d/%d %.0f s" % (i, len(args), time.time() - t0), flush=True)
        pd.DataFrame(res).merge(inj, on="inj_id").to_csv(out, index=False)
        print("done %.0f s" % (time.time() - t0))
