"""Fetch Gaia DR4 epoch photometry through DataLink, gently: one request at a time, batches of BATCH ids,
retries with backoff, resumable (skips ids already on disk). Each source's light curve is written to
data/lc/<source_id[-3:]>/<source_id>.csv.gz.

Usage: python3 src/fetch_lc.py ids.txt [max_ids]
"""
import sys, os, io, re, time, zipfile, gzip
import requests
import pandas as pd

URL = "https://gea.esac.esa.int/data-server/data"
UA = {"User-Agent": "sn1987a-ellipsoid-search/0.1 (python-requests)"}
BATCH = int(os.environ.get("LC_BATCH", 25))
OUT = "data/lc"


def path_for(sid):
    sid = str(sid)
    return os.path.join(OUT, sid[-3:], sid + ".csv.gz")


def error_text(t):
    """The useful part of an archive error page (drop style blocks, tags and Java stack frames)."""
    t = re.sub(r"<style.*?</style>", " ", t, flags=re.S)
    t = re.sub(r"<[^>]+>", " ", t)
    t = " ".join(w for w in t.split())
    return t[:500]


def fetch_batch(ids, fmt="csv"):
    data = dict(RETRIEVAL_TYPE="EPOCH_PHOTOMETRY", ID=",".join(str(i) for i in ids), FORMAT=fmt,
                RELEASE="Gaia DR4", DATA_STRUCTURE="DATAMODEL_STANDARD", VALID_DATA="false")
    r = requests.post(URL, data=data, headers=UA, timeout=900)
    if r.status_code != 200:
        raise RuntimeError("DataLink %d: %s" % (r.status_code, error_text(r.text)))
    return r.content


def split_and_save(content):
    """Unpack the DataLink zip (one file per source) and save each light curve."""
    n = 0
    if content[:2] != b"PK":  # a single-id request comes back as a bare CSV, not a zip
        files = [("single.csv", content)]
    else:
        zf = zipfile.ZipFile(io.BytesIO(content))
        files = [(name, zf.read(name)) for name in zf.namelist()]
    for name, raw in files:
        if name.endswith(".csv") or name.endswith(".ecsv"):
            txt = raw.decode()
            lines = [l for l in txt.splitlines() if not l.startswith("#")]
            df = pd.read_csv(io.StringIO("\n".join(lines)))
        else:
            continue
        if "source_id" not in df.columns or len(df) == 0:
            continue
        for sid, g in df.groupby("source_id"):
            p = path_for(sid)
            os.makedirs(os.path.dirname(p), exist_ok=True)
            g.to_csv(p, index=False, compression="gzip")
            n += 1
    return n


MISSING = "data/lc_missing.txt"   # ids a successful request returned no light curve for: not asked again
MAX_SECONDS = float(os.environ.get("LC_MAX_SECONDS", "inf"))   # stop cleanly after this long (chunked runs)


def run(ids, log=print, pause=2.0, max_seconds=MAX_SECONDS):
    missing = set(l.strip() for l in open(MISSING)) if os.path.exists(MISSING) else set()
    todo = [i for i in ids if not os.path.exists(path_for(i)) and str(i) not in missing]
    log("%d ids, %d to fetch (%d known missing)" % (len(ids), len(todo), len(missing)))
    t0 = time.time()
    got = 0
    for k in range(0, len(todo), BATCH):
        if time.time() - t0 > max_seconds:
            log("time limit reached: %d fetched this run, %d left" % (got, len(todo) - k))
            break
        b = todo[k:k + BATCH]
        for attempt in range(6):
            try:
                tb = time.time()
                content = fetch_batch(b)
                n = split_and_save(content)
                got += n
                gone = [i for i in b if not os.path.exists(path_for(i))]
                if gone:
                    with open(MISSING, "a") as fh:
                        fh.write("".join(str(i) + "\n" for i in gone))
                log("batch %d: %d/%d light curves, %.1f MB, %.1f s (total %d, %.0f s)" % (
                    k // BATCH, n, len(b), len(content) / 1e6, time.time() - tb, got, time.time() - t0))
                break
            except Exception as e:
                wait = 30 * 2 ** attempt
                log("batch %d attempt %d failed: %s; waiting %d s" % (k // BATCH, attempt, str(e)[:300], wait))
                time.sleep(wait)
        else:
            log("batch %d given up" % (k // BATCH))
        time.sleep(pause)
    else:
        log("all done: %d fetched this run" % got)
    return got


if __name__ == "__main__":
    ids = [l.strip() for l in open(sys.argv[1]) if l.strip()]
    if len(sys.argv) > 2:
        ids = ids[:int(sys.argv[2])]
    run(ids, log=lambda s: print(time.strftime("%H:%M:%S"), s, flush=True))
