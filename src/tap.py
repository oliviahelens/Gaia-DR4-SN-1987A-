"""Small, polite client for the ESA Gaia archive TAP service (sync and async)."""
import io, time, re
import requests
import pandas as pd

TAP = "https://gea.esac.esa.int/tap-server/tap"
UA = {"User-Agent": "sn1987a-ellipsoid-search/0.1 (python-requests)"}


def sync(query, maxrec=2000000, timeout=600):
    r = requests.post(TAP + "/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=maxrec,
                                               QUERY=query), headers=UA, timeout=timeout)
    if r.status_code != 200 or r.text.lstrip().startswith("<"):
        raise RuntimeError("TAP sync failed %s: %s" % (r.status_code, r.text[:1000]))
    return pd.read_csv(io.StringIO(r.text))


def async_query(query, poll=15, max_wait=6 * 3600, log=print, maxrec=-1):
    data = dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", PHASE="RUN", QUERY=query)
    if maxrec is not None:
        data["MAXREC"] = maxrec
    r = requests.post(TAP + "/async", data=data, headers=UA, timeout=120, allow_redirects=False)
    if r.status_code not in (200, 303):
        raise RuntimeError("TAP async submit failed %s: %s" % (r.status_code, r.text[:1000]))
    url = r.headers.get("Location")
    if url is None:
        m = re.search(r"<uws:jobId>([^<]+)</uws:jobId>", r.text)
        url = TAP + "/async/" + m.group(1)
    log("job: " + url)
    t0 = time.time()
    while True:
        ph = requests.get(url + "/phase", headers=UA, timeout=60).text.strip()
        if ph == "COMPLETED":
            break
        if ph in ("ERROR", "ABORTED"):
            err = requests.get(url + "/error", headers=UA, timeout=60).text
            raise RuntimeError("TAP async %s: %s" % (ph, err[:2000]))
        if time.time() - t0 > max_wait:
            raise TimeoutError(url)
        time.sleep(poll)
    log("completed in %.0f s" % (time.time() - t0))
    res = requests.get(url + "/results/result", headers=UA, timeout=1800)
    res.raise_for_status()
    return pd.read_csv(io.StringIO(res.text))
