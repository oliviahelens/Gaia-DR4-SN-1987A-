"""SN 1987A SETI Ellipsoid geometry.

A civilization at distance d1 from Earth and d2 from SN 1987A sees the supernova d2/c after the explosion and
answers at once; the answer reaches Earth d1/c later. Earth saw the supernova D/c after the explosion, so the
answer arrives (d1 + d2 - D)/c after Earth saw the supernova. Distances in light years give a delay in years.

Times are kept in two units:
  * decimal Julian years (J2000 = 2000.0, 365.25 d), for reporting;
  * Gaia epoch-photometry time, BJD(TCB) - 2455197.5 days, for comparison with light curves.
The ~1 min TCB/UTC difference and the barycentric correction (< 8.3 min) are irrelevant at the
precision of the arrival dates (weeks to years).
"""
import numpy as np

LY_PER_PC = 3.261563777
DAYS_PER_YEAR = 365.25

# SN 1987A: position (ICRS) and the Earth-observation epoch.
SN_RA_DEG = 83.86675      # 05h35m28.02s
SN_DEC_DEG = -69.26974    # -69d16m11.1s
# Neutrino burst 1987 Feb 23.316 UT = JD 2446849.816; the optical rise followed within ~1 day.
SN_JD = 2446849.816
# Distance: Panagia (1999), 51.4 +- 1.2 kpc, as used by Davenport+2022 and Cabrales+2024.
SN_DIST_KPC = 51.4
SN_DIST_ERR_KPC = 1.2

GAIA_T0_JD = 2455197.5    # zero point of Gaia epoch-photometry times
J2000_JD = 2451545.0


def jd_to_jyear(jd):
    return 2000.0 + (np.asarray(jd) - J2000_JD) / DAYS_PER_YEAR


def jyear_to_jd(jy):
    return J2000_JD + (np.asarray(jy) - 2000.0) * DAYS_PER_YEAR


def gaia_time_to_jyear(t):
    return jd_to_jyear(np.asarray(t) + GAIA_T0_JD)


def jyear_to_gaia_time(jy):
    return jyear_to_jd(jy) - GAIA_T0_JD


SN_JYEAR = float(jd_to_jyear(SN_JD))


def cos_angle_to_sn(ra_deg, dec_deg):
    """Cosine of the angle on the sky between a star and SN 1987A."""
    ra = np.radians(ra_deg)
    dec = np.radians(dec_deg)
    ra0 = np.radians(SN_RA_DEG)
    dec0 = np.radians(SN_DEC_DEG)
    return np.sin(dec) * np.sin(dec0) + np.cos(dec) * np.cos(dec0) * np.cos(ra - ra0)


def one_minus_cos(ra_deg, dec_deg):
    """1 - cos(theta), computed stably for small theta via the haversine."""
    ra = np.radians(ra_deg)
    dec = np.radians(dec_deg)
    ra0 = np.radians(SN_RA_DEG)
    dec0 = np.radians(SN_DEC_DEG)
    hav = np.sin((dec - dec0) / 2) ** 2 + np.cos(dec) * np.cos(dec0) * np.sin((ra - ra0) / 2) ** 2
    return 2.0 * hav


def delay_ly(d1_ly, omc, D_ly):
    """d1 + d2 - D in light years, with omc = 1 - cos(theta).

    d2 - D = (d2^2 - D^2)/(d2 + D) and d2^2 - D^2 = d1^2 - 2 d1 D cos(theta), which avoids
    cancellation when d1 << D.
    """
    d1 = np.asarray(d1_ly, dtype=float)
    cos_t = 1.0 - omc
    d2 = np.sqrt(D_ly ** 2 + d1 ** 2 - 2.0 * d1 * D_ly * cos_t)
    return d1 + (d1 ** 2 - 2.0 * d1 * D_ly * cos_t) / (d2 + D_ly)


def d2_minus_D_ly(d1_ly, omc, D_ly):
    d1 = np.asarray(d1_ly, dtype=float)
    cos_t = 1.0 - omc
    d2 = np.sqrt(D_ly ** 2 + d1 ** 2 - 2.0 * d1 * D_ly * cos_t)
    return (d1 ** 2 - 2.0 * d1 * D_ly * cos_t) / (d2 + D_ly)


def arrival_jyear(d1_ly, omc, D_ly=SN_DIST_KPC * 1000 * LY_PER_PC):
    return SN_JYEAR + delay_ly(d1_ly, omc, D_ly)


# ---------------------------------------------------------------------------------------------
# Distance posterior from a parallax: p(r | plx) ~ r^2 exp(-r/L) N(plx | 1/r, sigma).
# The exponentially decreasing space density prior (Bailer-Jones 2015) with L = 1.35 kpc.
# Arrival delay is monotonic in r at fixed direction (d/dd1 (d1 + d2) = 1 + (d1 - D cos)/d2 >= 0),
# so quantiles of the delay are the delay at the distance quantiles.
# ---------------------------------------------------------------------------------------------

def distance_quantiles(plx_mas, plx_err_mas, qs=(0.02275, 0.15866, 0.5, 0.84134, 0.97725), L_pc=1350.0,
                       ngrid=2000, chunk=20000):
    """Quantiles (pc) of the EDSD-prior distance posterior for each star, on a per-star grid.

    The grid spans plx +- 8 sigma in parallax (clipped to plx > 0.02 sigma above zero), mapped to distance.
    Intended for parallax_over_error >~ 3; returns NaN where the parallax is not positive.
    """
    plx = np.asarray(plx_mas, dtype=float)
    err = np.asarray(plx_err_mas, dtype=float)
    out = np.full((plx.size, len(qs)), np.nan)
    qs = np.asarray(qs)
    u = np.linspace(-8, 8, ngrid)
    for s in range(0, plx.size, chunk):
        p = plx[s:s + chunk, None]
        e = err[s:s + chunk, None]
        lo = np.maximum(p - 8 * e, 0.05 * e)
        hi = p + 8 * e
        w = lo + (hi - lo) * (u[None, :] + 8) / 16.0        # parallax grid (mas), increasing
        r = 1000.0 / w                                        # pc, decreasing
        # posterior in r times |dr/dw| = 1000/w^2 -> density in w
        logp = 2 * np.log(r) - r / L_pc - 0.5 * ((p - w) / e) ** 2 + np.log(1000.0 / w ** 2)
        logp -= logp.max(axis=1, keepdims=True)
        dens = np.exp(logp)
        # cumulative in r (increasing r = decreasing w): reverse
        dens_r = dens[:, ::-1]
        r_r = r[:, ::-1]
        dw = np.abs(np.diff(w, axis=1))[:, ::-1]
        mid = 0.5 * (dens_r[:, 1:] + dens_r[:, :-1]) * dw
        cdf = np.concatenate([np.zeros((mid.shape[0], 1)), np.cumsum(mid, axis=1)], axis=1)
        cdf /= cdf[:, -1:]
        for j, q in enumerate(qs):
            idx = np.argmax(cdf >= q, axis=1)
            idx = np.clip(idx, 1, r_r.shape[1] - 1)
            c0 = cdf[np.arange(len(idx)), idx - 1]
            c1 = cdf[np.arange(len(idx)), idx]
            r0 = r_r[np.arange(len(idx)), idx - 1]
            r1 = r_r[np.arange(len(idx)), idx]
            f = np.where(c1 > c0, (q - c0) / np.where(c1 > c0, c1 - c0, 1), 0.0)
            out[s:s + chunk, j] = r0 + f * (r1 - r0)
        bad = ~(p[:, 0] > 0)
        out[s:s + chunk][bad] = np.nan
    return out


def effective_parallax(plx, plx_err, bias, inflate=1.2, floor_mas=0.006):
    """Bias-corrected parallax and an inflated error.

    DR4 tentative_parallax_bias is subtracted (documentation: 'to be subtracted from parallax').
    Errors are inflated by `inflate` and a floor added in quadrature, for underestimated formal errors
    (El-Badry+2021 found EDR3 errors low by 10-30% for bright stars) and the zero-point's own uncertainty.
    """
    b = np.where(np.isfinite(bias), bias, np.nanmedian(bias) if np.any(np.isfinite(bias)) else -0.02)
    p = np.asarray(plx) - b
    e = np.sqrt((inflate * np.asarray(plx_err)) ** 2 + floor_mas ** 2)
    return p, e


def arrival_quantiles(ra, dec, plx, plx_err, L_pc=1350.0, D_kpc=SN_DIST_KPC, D_err_kpc=SN_DIST_ERR_KPC):
    """Arrival-date quantiles (Julian years) at -2,-1,0,+1,+2 sigma-equivalent probabilities.

    The supernova-distance error is added in quadrature to each side using the numerical derivative of
    the delay with respect to D at the median distance (it is a second-order effect for d1 << D).
    """
    omc = one_minus_cos(ra, dec)
    rq = distance_quantiles(plx, plx_err, L_pc=L_pc)            # pc
    D_ly = D_kpc * 1000 * LY_PER_PC
    dly = np.stack([delay_ly(rq[:, j] * LY_PER_PC, omc, D_ly) for j in range(rq.shape[1])], axis=1)
    dD = D_err_kpc * 1000 * LY_PER_PC
    med = rq[:, 2] * LY_PER_PC
    sD = 0.5 * np.abs(delay_ly(med, omc, D_ly + dD) - delay_ly(med, omc, D_ly - dD))
    centre = dly[:, 2:3]
    k = np.array([2, 1, 0, 1, 2])[None, :]
    half = dly - centre
    half = np.sign(half) * np.sqrt(half ** 2 + (k * sD[:, None]) ** 2)
    return SN_JYEAR + centre + half, rq
