"""Freeze the search: method, family and threshold per signal kind, and the list of searched stars.

  python3 src/freeze.py data/null.npz data/eval.json results/threshold.json

Uses only the wrong-date null (leave-out, null_loo.py) and the tune-injection choice from evaluate.py. Writes
results/threshold.json (calibration per kind + provenance: git commit, UTC time, sha256 of the inputs) and
results/search_sample.txt (source_ids of the searchable stars). Refuses to overwrite an existing freeze.
After this file exists, inject_run.py will run the hidden injections and process.py will unblind.
"""
import sys, os, json, hashlib, subprocess, datetime
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import calibrate as C
import evaluate as E
import process as P


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def jsonable(x):
    if isinstance(x, dict):
        return {str(k): jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jsonable(v) for v in x]
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    return x


if __name__ == "__main__":
    null_path, eval_path, out = sys.argv[1], sys.argv[2], sys.argv[3]
    if os.path.exists(out):
        sys.exit("%s exists: the search is already frozen" % out)
    ev = json.load(open(eval_path))
    sid, null, n_win, loo, n_drop = E.load(null_path)
    n_search = int(ev["n_search"])
    assert n_search == len(sid), "eval.json n_search %d != searchable stars %d" % (n_search, len(sid))
    kinds = {}
    for kind, c in ev["choice"].items():
        if c is None:
            kinds[kind] = None
            continue
        cal = C.fit(null, n_win, n_search, c["method"], loo=loo)
        k = list(E.FAM).index(c["family"])
        kinds[kind] = dict(method=c["method"], family=c["family"], family_index=k, rec_tune=c["rec_tune"],
                           FA_cv=c["FA_cv"], calibration=cal)
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    ss = os.path.join(os.path.dirname(out) or ".", "search_sample.txt")
    with open(ss, "w") as f:
        f.write("\n".join(str(int(x)) for x in sid) + "\n")
    git = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    loo_path = null_path.replace(".npz", "_loo.npz")
    res = dict(frozen_utc=datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
               git_commit=git, expected_fa_per_kind=0.25, n_search=n_search, n_dropped_no_room=n_drop,
               process_cfg=P.CFG, kinds=kinds,
               inputs={p: sha256(p) for p in (null_path, loo_path, eval_path, ss)})
    json.dump(jsonable(res), open(out, "w"), indent=1)
    print("frozen: %d stars; %s" % (n_search, {k: (v["method"], v["family"]) if v else None
                                               for k, v in kinds.items()}))
