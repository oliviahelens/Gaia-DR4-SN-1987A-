"""Run the blind wrong-date null in parts while the download continues, then merge.

  python3 src/null_parts.py sample <part.csv>   # rows of sample_main.csv with a light curve on disk, not in any earlier part
  python3 src/null_parts.py merge  <out.npz>    # concatenate data/null_part*.npz (+ the Dec 20 partial run) into one file

Per-star results do not depend on grouping (each star's RNG is seeded by its own source_id), so parts merge exactly.
"""
import sys, os, glob
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np, pandas as pd
import lc as LC

PARTS = ["data/null_partial.npz"] + sorted(glob.glob("data/null_part[0-9]*.npz"))

what, out = sys.argv[1], sys.argv[2]
if what == "sample":
    s = pd.read_csv("data/sample_main.csv")
    done = set()
    for p in PARTS:
        done |= set(pd.read_csv(p.replace(".npz", "_summary.csv")).source_id)
    keep = s[~s.source_id.isin(done) & s.source_id.map(lambda i: os.path.exists(LC.path_for(i)))]
    keep.to_csv(out, index=False)
    print("%d rows -> %s (%d already done)" % (len(keep), out, len(done)))
elif what == "merge":
    z = [np.load(p) for p in PARTS]
    sid = np.concatenate([a["source_id"] for a in z])
    assert len(set(sid)) == len(sid), "duplicate stars across parts"
    assert len({str(a["cfg"]) for a in z}) == 1, "parts were run with different settings"
    np.savez_compressed(out, source_id=sid, null=np.concatenate([a["null"] for a in z]),
                        n_win=np.concatenate([a["n_win"] for a in z]), families=z[0]["families"], cfg=z[-1]["cfg"])
    summ = pd.concat([pd.read_csv(p.replace(".npz", "_summary.csv")) for p in PARTS])
    assert summ.source_id.is_unique
    summ.to_csv(out.replace(".npz", "_summary.csv"), index=False)
    print("merged %d parts: %d stars with null, %d rows in summary" % (len(PARTS), len(sid), len(summ)))
