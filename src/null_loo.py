"""Leave-one-out location and maximum for every wrong-date window, for the 'maxloo' calibration.

  python3 src/null_loo.py data/null.npz data/sample_main.csv data/null_loo.npz [--workers 4] [--check 200]

The 'maxloo' score of a window is Z = (S - m) / max(mx - m, 0.05), where m and mx are the median and the maximum of
the star's OTHER wrong-date windows. At the real date (and for injections) these are the star's K wrong-date
windows, none of which overlaps the tested window within the 180 d buffer. To calibrate the threshold the same way,
each null window j is scored against the windows that do not overlap it within the buffer (|start_p - start_j| >=
width + buffer). A plain leave-one-out would be optimistic: wrong windows overlap each other when a star has little
room, so an outlier in window j would also sit in its neighbours and inflate their maximum.

The window positions are not stored in null.npz, so they are regenerated exactly as process.null_one drew them
(same cleaned light curve, same RNG seed and call sequence); --check N recomputes the statistics of N random stars'
first windows and asserts they match the stored null.
"""
import sys, os, json
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
import search as S
import process as P


def windows_for(row, cfg):
    sid = int(row["source_id"])
    c = P.prepare(sid)
    t = c["t"]
    lo, hi = row["t16_gaia"], row["t84_gaia"]
    rng = np.random.default_rng(cfg["seed"] + sid % 100000)
    W, room = S.wrong_windows(t, lo, hi, cfg["K"], rng, min_edge_pts=cfg["min_edge_pts"], buffer=cfg["buffer"])
    return c, np.array([a for a, b in W]), hi - lo


def loo_one(args):
    row, vals, cfg, check = args
    c, a, w = windows_for(row, cfg)
    assert len(a) == vals.shape[0], "regenerated %d windows, stored %d" % (len(a), vals.shape[0])
    if check:
        r = S.residuals(c["f"], c["e"], cfg["mode"])
        o = S.onset_series(c["t"], r)
        for j in range(3):
            ws = S.window_stats(o, a[j], a[j] + w)
            got = np.array([ws[k] for k in S.FAMILIES], np.float32)
            assert np.allclose(got, vals[j], rtol=1e-4, atol=1e-4), (row["source_id"], j, got, vals[j])
    ok = np.abs(a[None, :] - a[:, None]) >= w + cfg["buffer"]          # (K, K): window p admissible for j
    V = np.where(ok[:, :, None], vals[None, :, :], np.nan)              # (K, K, F)
    cnt = ok.sum(1).astype(np.int16)
    with np.errstate(all="ignore"):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            m = np.nanmedian(V, axis=1).astype(np.float32)
            mx = np.nanmax(V, axis=1).astype(np.float32)
    return m, mx, cnt


if __name__ == "__main__":
    src, sample, out = sys.argv[1], sys.argv[2], sys.argv[3]
    nw = int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 4
    ncheck = int(sys.argv[sys.argv.index("--check") + 1]) if "--check" in sys.argv else 200
    z = np.load(src, allow_pickle=True)
    cfg = json.loads(str(z["cfg"]))
    sid, null = z["source_id"], z["null"]
    smp = pd.read_csv(sample).set_index("source_id").loc[sid].reset_index()
    rng = np.random.default_rng(11)
    chk = np.zeros(len(sid), bool); chk[rng.choice(len(sid), min(ncheck, len(sid)), replace=False)] = True
    rows = smp.to_dict("records")
    N, K, F = null.shape
    M = np.empty((N, K, F), np.float32); MX = np.empty((N, K, F), np.float32); CNT = np.empty((N, K), np.int16)
    import time; t0 = time.time()
    with ProcessPoolExecutor(nw) as ex:
        for i, (m, mx, cnt) in enumerate(ex.map(loo_one, [(rows[i], null[i], cfg, chk[i]) for i in range(N)],
                                                 chunksize=16)):
            M[i], MX[i], CNT[i] = m, mx, cnt
            if i % 5000 == 0:
                print("%d/%d %.0f s" % (i, N, time.time() - t0), flush=True)
    np.savez_compressed(out, source_id=sid, m_loo=M, mx_loo=MX, cnt=CNT, cfg=json.dumps(cfg))
    print("checked %d stars against stored null; windows with no admissible neighbour: %.2f%%; "
          "median admissible count %d; done %.0f s" % (chk.sum(), 100 * np.mean(CNT == 0), np.median(CNT),
                                                       time.time() - t0))
