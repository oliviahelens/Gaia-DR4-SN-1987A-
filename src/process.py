"""Per-star processing: light-curve cleaning, the 'fits inside' cut, onset series, wrong-date null windows.

BLIND by default: real arrival windows are only used to (a) check that they fit inside the light curve and
(b) keep wrong-date windows away from them. Real-window statistics are computed only with --unblind, after
the threshold has been frozen in results/threshold.json.

Usage:
  python3 src/process.py null    sample.csv out.npz [--mode hetero|homo] [--K 200]
  python3 src/process.py unblind sample.csv out.csv
"""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
import search as S
import lc as LC

CFG = dict(mode="hetero", K=200, min_edge_pts=5, seed=1987, buffer=180.0)


def prepare(sid):
    df = LC.read(sid)
    if df is None:
        return None
    return LC.clean(df)


def fits_inside(t, lo, hi, min_edge_pts=5):
    """Real 1-sigma window inside the light curve with >= min_edge_pts good transits before and after."""
    return (np.sum(t < lo) >= min_edge_pts) and (np.sum(t > hi) >= min_edge_pts)


def null_one(row, cfg=CFG):
    sid = int(row["source_id"])
    c = prepare(sid)
    out = dict(source_id=sid)
    if c is None or c["n"] < 20:
        out["status"] = "no_lc" if c is None else "too_few"
        return out, None
    t, f, e = c["t"], c["f"], c["e"]
    lo, hi = row["t16_gaia"], row["t84_gaia"]
    out.update(n=len(t), t_first=float(t[0]), t_last=float(t[-1]), sigma_rel=float(S.robust_sigma(f)))
    if not fits_inside(t, lo, hi, cfg["min_edge_pts"]):
        out["status"] = "window_outside_lc"
        return out, None
    r = S.residuals(f, e, cfg["mode"])
    o = S.onset_series(t, r)
    rng = np.random.default_rng(cfg["seed"] + sid % 100000)
    W, room = S.wrong_windows(t, lo, hi, cfg["K"], rng, min_edge_pts=cfg["min_edge_pts"],
                              buffer=cfg["buffer"])
    out["room_days"] = room
    if not W:
        out["status"] = "no_room_for_wrong_dates"
        return out, None
    ws = [S.window_stats(o, a, b) for a, b in W]
    vals = np.array([[w[k] for k in S.FAMILIES] + [w["n_in_window"]] for w in ws])
    out["status"] = "ok"
    out["n_win_med"] = float(np.median(vals[:, -1]))
    for j, k in enumerate(S.FAMILIES):
        v = vals[:, j]
        out[k + "_med"] = float(np.median(v))
        out[k + "_mad"] = float(1.4826 * np.median(np.abs(v - np.median(v))))
    return out, vals


def unblind_one(row, cfg=CFG):
    sid = int(row["source_id"])
    c = prepare(sid)
    if c is None:
        return dict(source_id=sid, status="no_lc")
    t, f, e = c["t"], c["f"], c["e"]
    lo, hi = row["t16_gaia"], row["t84_gaia"]
    r = S.residuals(f, e, cfg["mode"])
    o = S.onset_series(t, r)
    w = S.window_stats(o, lo, hi)
    w["source_id"] = sid
    w["status"] = "ok"
    return w


def _null_wrap(args):
    row, cfg = args
    try:
        return null_one(row, cfg)
    except Exception as ex:
        return dict(source_id=int(row["source_id"]), status="error " + str(ex)[:100]), None


def _unblind_wrap(args):
    row, cfg = args
    try:
        return unblind_one(row, cfg)
    except Exception as ex:
        return dict(source_id=int(row["source_id"]), status="error " + str(ex)[:100])


if __name__ == "__main__":
    what, sample, out = sys.argv[1], sys.argv[2], sys.argv[3]
    cfg = dict(CFG)
    for i, a in enumerate(sys.argv):
        if a == "--mode": cfg["mode"] = sys.argv[i + 1]
        if a == "--K": cfg["K"] = int(sys.argv[i + 1])
        if a == "--buffer": cfg["buffer"] = float(sys.argv[i + 1])
        if a == "--workers": cfg["workers"] = int(sys.argv[i + 1])
    rows = pd.read_csv(sample).to_dict("records")
    t0 = time.time()
    nw = cfg.pop("workers", 4)
    if what == "null":
        summ, sids, arrs = [], [], []
        with ProcessPoolExecutor(nw) as ex:
            for i, (s, v) in enumerate(ex.map(_null_wrap, [(r, cfg) for r in rows], chunksize=8)):
                summ.append(s)
                if v is not None:
                    sids.append(s["source_id"]); arrs.append(v.astype(np.float32))
                if i % 500 == 0:
                    print("%d/%d %.0f s" % (i, len(rows), time.time() - t0), flush=True)
        pd.DataFrame(summ).to_csv(out.replace(".npz", "_summary.csv"), index=False)
        A = np.stack(arrs) if arrs else np.zeros((0, cfg["K"], len(S.FAMILIES) + 1), np.float32)
        np.savez_compressed(out, source_id=np.array(sids, dtype=np.int64),
                            null=A[:, :, :len(S.FAMILIES)], n_win=A[:, :, -1].astype(np.int32),
                            families=np.array(S.FAMILIES), cfg=json.dumps(cfg))
    elif what == "unblind":
        if not os.path.exists("results/threshold.json"):
            sys.exit("refusing to unblind: results/threshold.json (frozen threshold) does not exist")
        res = []
        with ProcessPoolExecutor(nw) as ex:
            for i, w in enumerate(ex.map(_unblind_wrap, [(r, cfg) for r in rows], chunksize=8)):
                res.append(w)
                if i % 1000 == 0:
                    print("%d/%d %.0f s" % (i, len(rows), time.time() - t0), flush=True)
        pd.DataFrame(res).to_csv(out, index=False)
    print("done %.0f s" % (time.time() - t0))
