"""Drop, before download, stars that cannot be searched, and order the rest narrowest window first.

A star is searchable only if (a) its 1-sigma window has >= 5 good transits before and after it (process.fits_inside)
and (b) wrong-date windows of the same width fit in the light curve at least `buffer` days from the real window
(search.wrong_windows). Both need the star's own transit times, which we don't have before download, so this
approximates them with the DR4 photometric span [T0, T1] and an edge margin M (days) for the 5 transits.

On the 100-star pilot, M = 40 kept all 56 searchable stars and removed 30 of the 44 unsearchable ones.
The exact cuts are applied again after download, so the filter only saves download time.

Output: data/fetch_ids_prefiltered.txt (one source_id per line, ordered by window width).
"""
import pandas as pd

T0, T1 = 1666.44, 3671.92   # DR4 epoch-photometry span, Gaia time (commanded_scan_law jd_time range)
BUFFER = 180.0              # process.CFG["buffer"]
M = 40.0


def searchable(lo, hi, t0=T0, t1=T1, m=M, buffer=BUFFER):
    w = hi - lo
    inside = (lo - t0 >= m) & (t1 - hi >= m)
    room = ((lo - buffer - w) - (t0 + m) >= 0) | ((t1 - m - w) - (hi + buffer) >= 0)
    return inside & room


if __name__ == "__main__":
    s = pd.read_csv("data/sample_main.csv")
    k = s[searchable(s.t16_gaia, s.t84_gaia)].copy()
    k["w"] = k.t84_gaia - k.t16_gaia
    k = k.sort_values("w", kind="stable")
    k.source_id.to_csv("data/fetch_ids_prefiltered.txt", index=False, header=False)
    print("kept %d of %d" % (len(k), len(s)))
