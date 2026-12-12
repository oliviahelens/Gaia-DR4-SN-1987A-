"""Step 2a: pull every Gaia DR4 source whose parallax puts its SN 1987A arrival delay roughly near the DR4 window.

The archive caps anonymous queries at 60 s and full-table predicates on parallax time out, so the sky is swept in
HEALPix level-3 tiles by source_id range (primary key; ~1M rows/s), splitting a tile into its 4 children if it
times out. Loose cuts here (parallax_over_error > 8, not unreliable_astrometry, first-order delay
d1 (1 - cos theta) in [10, 36] ly); exact delays and the posterior-based cut are computed afterwards in Python.

delay = d1 + d2 - D >= d1 (1 - cos theta) and the second-order term is < 30 ly * d1/D, so [10, 36] in first order
keeps every star with an exact delay in [25, 36] ly out to d1 ~ 100 kly. The DR4 window is 27.42-32.90 ly.
"""
import sys, os, time, json
sys.path.insert(0, os.path.dirname(__file__))
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
import tap
import ellipsoid as E

RA0, DEC0 = E.SN_RA_DEG, E.SN_DEC_DEG
COLS = """source_id, ra, dec, parallax, parallax_error, parallax_over_error, tentative_parallax_bias,
 pmra, pmdec, phot_g_mean_mag, bp_rp, ruwe, unreliable_astrometry, unreliable_g_photometry,
 astrometric_excess_noise, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, ipd_frac_odd_win,
 phot_variable_flag, phot_variable_score, phot_variable_best_class, phot_g_n_obs, visibility_periods_used,
 astrometric_params, blended, astrometry_origin, g_photometry_origin, l, b, radial_velocity"""
OMC = "(1-COS(RADIANS(DISTANCE(POINT(ra,dec),POINT(%.6f,%.6f)))))" % (RA0, DEC0)
LO, HI = 10.0, 50.0   # first-order delay bounds, ly (DR4 window 27.4-32.9; radio list 2027-2035 = 39.9-48.9)
OUT = "data/select/tiles"


def rng(level, pix):
    f = 4 ** (12 - level) * 2 ** 35
    return pix * f, (pix + 1) * f - 1


def query(level, pix):
    a, b = rng(level, pix)
    return ("SELECT %s FROM gaiadr4.gaia_source WHERE source_id BETWEEN %d AND %d AND parallax_over_error > 8 "
            "AND unreliable_astrometry='false' AND parallax > 0.01 AND %s * %.4f BETWEEN %.1f*parallax AND %.1f*parallax"
            % (COLS, a, b, OMC, E.LY_PER_PC * 1000, LO, HI))


def do_tile(level, pix, depth=0):
    fn = "%s/L%d_%06d.csv" % (OUT, level, pix)
    if os.path.exists(fn):
        return [(level, pix, "have")]
    for attempt in range(3):
        try:
            t = time.time()
            df = tap.sync(query(level, pix), timeout=180)
            df.to_csv(fn, index=False)
            return [(level, pix, "ok %d rows %.1fs" % (len(df), time.time() - t))]
        except Exception as e:
            msg = str(e)
            if "408" in msg or "timeout" in msg.lower() or "aborted" in msg.lower():
                if level < 7:
                    res = []
                    for c in range(4):
                        res += do_tile(level + 1, 4 * pix + c, depth + 1)
                    return res
            time.sleep(10 * (attempt + 1))
    return [(level, pix, "FAILED " + msg[:200])]


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    tiles = list(range(768))
    log = open("data/select/sweep.log", "a")
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=2) as ex:
        for i, res in enumerate(ex.map(lambda p: do_tile(3, p), tiles)):
            for r in res:
                log.write("%s\n" % (r,))
            log.flush()
            if i % 20 == 0:
                print("%d/768 tiles, %.0f s" % (i + 1, time.time() - t0), flush=True)
    print("done %.0f s" % (time.time() - t0))
