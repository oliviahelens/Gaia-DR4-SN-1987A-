"""Per-transit scan angle and FoV from the DR4 commanded scan law (for vetting candidates only).

For each transit time (barycentric Gaia time, as g_obs_time) the scan law rows within +-0.01 d are fetched; the
FoV whose centre passes closest to the star is taken, and its scan position angle is interpolated at the transit's
barycentric time (bjd_fov1/2). Queries are batched (OR of time ranges), a few per star.
"""
import sys, os, time
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import pandas as pd
import tap

COLS = "jd_time, bjd_fov1, bjd_fov2, ra_fov1, dec_fov1, scan_angle_fov1, ra_fov2, dec_fov2, scan_angle_fov2"


def _sep(ra1, de1, ra2, de2):
    r1, d1, r2, d2 = map(np.radians, (ra1, de1, ra2, de2))
    c = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return np.degrees(np.arccos(np.clip(c, -1, 1)))


def fetch(times, half=0.01, per_query=60):
    out = []
    times = np.sort(np.asarray(times))
    for k in range(0, len(times), per_query):
        cl = " OR ".join("jd_time BETWEEN %.5f AND %.5f" % (x - half, x + half) for x in times[k:k + per_query])
        out.append(tap.sync("SELECT %s FROM gaiadr4.commanded_scan_law WHERE %s" % (COLS, cl), maxrec=200000))
        time.sleep(1.0)
    return pd.concat(out, ignore_index=True).drop_duplicates("jd_time").sort_values("jd_time")


def transit_angles(ra, dec, times, law=None):
    """Return DataFrame(time, fov, scan_angle_deg, sep_deg) for each transit time."""
    if law is None:
        law = fetch(times)
    rows = []
    for x in times:
        best = None
        for fov in (1, 2):
            tb = law["bjd_fov%d" % fov].values
            j = np.searchsorted(tb, x)
            if j <= 0 or j >= len(tb) or tb[j] - tb[j - 1] > 0.002:
                continue
            w = (x - tb[j - 1]) / (tb[j] - tb[j - 1])
            ra_c = law["ra_fov%d" % fov].values[[j - 1, j]]
            de_c = law["dec_fov%d" % fov].values[[j - 1, j]]
            sep = _sep(ra, dec, ra_c[0] + w * (((ra_c[1] - ra_c[0] + 180) % 360) - 180), de_c[0] + w * (de_c[1] - de_c[0]))
            pa = law["scan_angle_fov%d" % fov].values[[j - 1, j]]
            ang = pa[0] + w * (((pa[1] - pa[0] + 180) % 360) - 180)
            if best is None or sep < best[2]:
                best = (fov, ang, sep)
        rows.append(dict(time=x, fov=best[0] if best else -1, scan_angle=best[1] if best else np.nan,
                         sep_deg=best[2] if best else np.nan))
    return pd.DataFrame(rows)


def harmonic_fit(psi_deg, r):
    """Least-squares K2+K4 scan-angle harmonics on residuals r: returns amplitude (r units) and delta-chi2."""
    p = np.radians(np.asarray(psi_deg))
    A = np.vstack([np.ones_like(p), np.cos(2 * p), np.sin(2 * p), np.cos(4 * p), np.sin(4 * p)]).T
    ok = np.isfinite(p) & np.isfinite(r)
    c, *_ = np.linalg.lstsq(A[ok], r[ok], rcond=None)
    res0 = r[ok] - np.mean(r[ok])
    res1 = r[ok] - A[ok] @ c
    return dict(amp2=float(np.hypot(c[1], c[2])), amp4=float(np.hypot(c[3], c[4])),
                dchi2=float(np.sum(res0 ** 2) - np.sum(res1 ** 2)))


if __name__ == "__main__":
    import lc as LC
    sid, ra, dec = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
    c = LC.clean(LC.read(sid))
    a = transit_angles(ra, dec, c["t"])
    print(a.describe().to_string())
