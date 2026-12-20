"""Fetch Gaia DR4 epoch photometry through DataLink, gently: one request at a time per process, batches of
BATCH ids, retries with backoff, resumable (skips ids already on disk or in MISSING). Each source's light
curve is written to data/lc/<source_id[-3:]>/<source_id>.csv.gz.

Several processes can share one queue: each claims its next batch with a file per id in data/lc_claims
(created exclusively), so no id is requested twice. Claims of processes that have exited are cleared at start.
We run two (approved by the user on Dec 20).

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
            g.to_csv(p + ".tmp", index=False, compression="gzip")
            os.replace(p + ".tmp", p)   # atomic: a parallel stream never sees half a file
            n += 1
    return n


MISSING = "data/lc_missing.txt"   # ids a successful request returned no light curve for: not asked again
MAX_SECONDS = float(os.environ.get("LC_MAX_SECONDS", "inf"))   # stop cleanly after this long (chunked runs)
COOLDOWN = float(os.environ.get("LC_COOLDOWN", 1800))   # after a batch is given up, wait this long (archive likely down)


CLAIMS = "data/lc_claims"   # one empty-ish file per id a running process has taken: lets several streams share a queue


def _alive(pid):
    try:
        os.kill(pid, 0)
        return True
    except (OSError, ValueError):
        return False


def clean_claims():
    """Drop claims left by processes that are no longer running."""
    os.makedirs(CLAIMS, exist_ok=True)
    n = 0
    for f in os.listdir(CLAIMS):
        q = os.path.join(CLAIMS, f)
        try:
            pid = int(open(q).read().strip() or -1)
        except (OSError, ValueError):
            pid = -1
        if not _alive(pid):
            try:
                os.remove(q)
                n += 1
            except OSError:
                pass
    return n


def claim_next(todo, start, missing, size=BATCH):
    """Claim the next `size` ids, in queue order, that are not on disk, missing or claimed by another stream."""
    b, k = [], start
    while k < len(todo) and len(b) < size:
        i = todo[k]
        k += 1
        if os.path.exists(path_for(i)) or str(i) in missing:
            continue
        try:
            fd = os.open(os.path.join(CLAIMS, str(i)), os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        except FileExistsError:
            continue
        os.write(fd, str(os.getpid()).encode())
        os.close(fd)
        b.append(i)
    return b, k


def release(b):
    for i in b:
        try:
            os.remove(os.path.join(CLAIMS, str(i)))
        except OSError:
            pass


def run(ids, log=print, pause=2.0, max_seconds=MAX_SECONDS):
    missing = set(l.strip() for l in open(MISSING)) if os.path.exists(MISSING) else set()
    todo = [i for i in ids if not os.path.exists(path_for(i)) and str(i) not in missing]
    stale = clean_claims()
    log("%d ids, %d to fetch (%d known missing, %d stale claims cleared)" % (len(ids), len(todo), len(missing), stale))
    t0 = time.time()
    got, pos, j = 0, 0, 0
    while True:
        if time.time() - t0 > max_seconds:
            log("time limit reached: %d fetched this run" % got)
            break
        b, pos = claim_next(todo, pos, missing)
        if not b:
            log("all done: %d fetched this run" % got)
            break
        keep = []   # ids that came back empty keep their claim until this process exits (then they are in MISSING)
        try:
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
                        missing.update(str(i) for i in gone)
                        keep = gone
                    log("batch %d: %d/%d light curves, %.1f MB, %.1f s (total %d, %.0f s)" % (
                        j, n, len(b), len(content) / 1e6, time.time() - tb, got, time.time() - t0))
                    break
                except Exception as e:
                    wait = 30 * 2 ** attempt
                    log("batch %d attempt %d failed: %s; waiting %d s" % (j, attempt, str(e)[:300], wait))
                    time.sleep(wait)
            else:
                rest = max(0.0, min(COOLDOWN, max_seconds - (time.time() - t0)))
                log("batch %d given up; cooling down %.0f s" % (j, rest))
                time.sleep(rest)
        finally:
            release([i for i in b if i not in keep])
        j += 1
        time.sleep(pause)
    return got

if __name__ == "__main__":
    ids = [l.strip() for l in open(sys.argv[1]) if l.strip()]
    if len(sys.argv) > 2:
        ids = ids[:int(sys.argv[2])]
    run(ids, log=lambda s: print(time.strftime("%H:%M:%S"), s, flush=True))
