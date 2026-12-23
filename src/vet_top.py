"""Vet the top-ranked stars of the real-date search and draw their light curves.

  python3 src/vet_top.py results/real_scored.csv N figs/candidates

For the N stars with the smallest best_p (and every star above threshold, if more), records:
  gaia    : DR4 variability flag and class, spurious-signal scan-angle significance and IPD/EXF correlations,
            image-shape (multi-peak, odd-window) fractions, sea_env_flag (from data/vet_bulk.csv)
  nbrs    : Gaia sources within 5 and 10 arcsec, brighter ones within 20 arcsec, G < 10 within 60 arcsec (TAP)
  drivers : in-window transits that drive the statistic (|residual| > 3, else the 3 largest)
  colour  : G, BP and RP change across the best onset (median 365 d after / before - 1, with error)
  scan    : K2+K4 scan-angle harmonic fit to all residuals (delta-chi2 per transit) and the mean |residual| of the
            driving transits against transits within +-15 deg of the same scan angle outside the window
  common  : median residual of other sample stars within 1 deg at the driving transit times
  fov     : fraction of driving transits in the majority field of view vs. the star's overall fraction
Writes out_dir/top_vetting.csv and one figure per star (out_dir/rank<i>_<source_id>.png).
"""
import sys, os, json
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import pandas as pd
import lc as LC
import search as S
import vet as V
import scanangle as SA
import vet_candidate as VC

T0_COL = {"step": "step_w_t0", "flare": "flare_w_t0", "dip": "dip_w_t0", "period": "period_w_t0"}


def drivers(t, r, lo, hi):
    j = np.searchsorted(t, hi, "right")
    hi_ext = t[j] if j < len(t) else hi
    win = np.where((t >= lo) & (t <= hi_ext))[0]
    if not len(win):
        return win
    big = win[np.abs(r[win]) > 3]
    return big if len(big) else win[np.argsort(-np.abs(r[win]))[:3]]


def vet_star(rank, srow, samp, bulk, stats, sample_all, out_dir):
    sid = int(srow.source_id)
    row = samp.loc[sid]
    c = LC.clean(LC.read(sid))
    t, f, e = c["t"], c["f"], c["e"]
    r = S.residuals(f, e, "hetero")
    lo, hi = row.t16_gaia, row.t84_gaia
    kind = srow.best_kind
    t0 = float(stats.loc[sid, T0_COL[kind]])
    d = drivers(t, r, lo, hi)
    out = dict(rank=rank, source_id=sid, best_kind=kind, best_p=srow.best_p, best_fap=srow.best_fap,
               n_kinds_above=int(srow.n_kinds_above), t0_gaia=t0, t0_year=float(VC.gaia_to_year(t0)),
               win_lo_year=float(VC.gaia_to_year(lo)), win_hi_year=float(VC.gaia_to_year(hi)),
               dist_pc=float(row.r50_pc), theta_deg=float(row.theta_deg),
               G=float(row.phot_g_mean_mag), bp_rp=float(row.bp_rp), ruwe=float(row.ruwe), n_transits=len(t),
               n_drivers=len(d), driver_max_absr=float(np.max(np.abs(r[d]))) if len(d) else np.nan)
    for k in ("step", "flare", "dip", "period"):
        out["excess_" + k] = srow.get("excess_" + k, np.nan)
        out["p_" + k] = srow.get("p_" + k, np.nan)
    if sid in bulk.index:
        b = bulk.loc[sid]
        for k in ("phot_variable_flag", "vari_class", "vari_class_prob", "phot_g_scanangle_sig24",
                  "phot_g_corr_ipd", "phot_g_corr_exf", "ipd_frac_multi_peak", "ipd_frac_odd_win", "sea_env_flag",
                  "non_single_star"):
            out[k] = b.get(k, np.nan)
    try:
        nb = V.neighbours(row.ra, row.dec, 60.0)
        nb = nb[nb.source_id != sid]
        out.update(n_nb_5=int((nb.sep < 5).sum()), n_nb_10=int((nb.sep < 10).sum()),
                   n_brighter_20=int(((nb.sep < 20) & (nb.phot_g_mean_mag < row.phot_g_mean_mag)).sum()),
                   n_bright_lt10_60=int((nb.phot_g_mean_mag < 10).sum()),
                   nearest_sep=float(nb.sep.min()) if len(nb) else np.nan,
                   nearest_dG=float(nb.loc[nb.sep.idxmin(), "phot_g_mean_mag"] - row.phot_g_mean_mag) if len(nb) else np.nan)
    except Exception as ex:
        out["nbrs_error"] = str(ex)[:80]
    # colour at the driving transits: BP and RP of the same transit rows (aligned with t by lc.clean)
    for band, ff in (("g", f + 1), ("bp", c.get("bp_f")), ("rp", c.get("rp_f"))):
        if ff is None or not len(d):
            out["drv_" + band] = np.nan
            continue
        ff = np.asarray(ff, float)
        out["drv_" + band] = float(np.nanmedian(ff[d] / np.nanmedian(ff) - 1))
    tc = t0 if kind != "period" else 0.5 * (lo + hi)
    for band, (bt, bf) in (("g", (t, f + 1)), ("bp", (c.get("bp_t"), c.get("bp_f"))), ("rp", (c.get("rp_t"), c.get("rp_f")))):
        v, ve = VC.band_step(bt, bf, tc)
        out["chg_" + band], out["chg_" + band + "_err"] = v, ve
    angles = None
    try:
        a = SA.transit_angles(row.ra, row.dec, t)
        angles = a.scan_angle.values
        h = SA.harmonic_fit(angles, r)
        out.update(scan_amp2=h["amp2"], scan_amp4=h["amp4"], scan_dchi2_per_transit=h["dchi2"] / len(t))
        inwin = (t >= lo) & (t <= hi)
        if len(d):
            dd = []
            for i in d:
                ref = (~inwin) & (np.abs(((angles - angles[i] + 90) % 180) - 90) < 15)
                if ref.sum() >= 3:
                    dd.append(np.mean(np.abs(r[ref])))
            out["driver_absr_mean"] = float(np.mean(np.abs(r[d])))
            out["same_angle_absr_mean"] = float(np.mean(dd)) if dd else np.nan
            fov = a.fov.values
            maj = np.bincount(fov[d][fov[d] > 0]).argmax() if (fov[d] > 0).any() else -1
            out["driver_fov_frac"] = float(np.mean(fov[d] == maj))
            out["all_fov_frac"] = float(np.mean(fov == maj))
    except Exception as ex:
        out["scan_error"] = str(ex)[:80]
    if len(d):
        cm = VC.common_mode(sid, row.ra, row.dec, t[d], sample_all)
        out.update(cm_n=cm["n_star_epochs"], cm_median=cm["median"], cm_frac_beyond_3=cm["frac_beyond_3"])
    info = "\n".join([
        "source_id %d   G %.2f   BP-RP %.2f" % (sid, out["G"], out["bp_rp"]),
        "best: %s   p %.2g   FAP %.2g" % (kind, out["best_p"], out["best_fap"]),
        "onset %.2f   window %.2f-%.2f" % (out["t0_year"], out["win_lo_year"], out["win_hi_year"]),
        "DR4 flag %s   class %s" % (out.get("phot_variable_flag"), out.get("vari_class")),
        "drivers G/BP/RP %+.1f/%+.1f/%+.1f %%" % tuple(100 * np.array([out["drv_g"], out["drv_bp"], out["drv_rp"]])),
        "drivers |r| %.1f; same angle, outside %.1f" % (out.get("driver_absr_mean", np.nan), out.get("same_angle_absr_mean", np.nan)),
        "nearest source %.2f\" (dG %+.2f), multi-peak %s%%" % (out.get("nearest_sep", np.nan), out.get("nearest_dG", np.nan), out.get("ipd_frac_multi_peak")),
        "scan dchi2/transit %.2f" % out.get("scan_dchi2_per_transit", np.nan),
        "nearby stars at driver times: median r %.2f" % out.get("cm_median", np.nan)])
    title = "Rank %d: Gaia DR4 %d (%s)" % (rank, sid, kind)
    VC.figure(c, row.to_dict(), os.path.join(out_dir, "rank%d_%d.png" % (rank, sid)), title, info, angles, t0)
    return out


if __name__ == "__main__":
    scored, N, out_dir = pd.read_csv(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    os.makedirs(out_dir, exist_ok=True)
    samp = pd.read_csv("data/sample_main.csv").set_index("source_id")
    bulk = pd.read_csv("data/vet_bulk.csv").drop_duplicates("source_id").set_index("source_id")
    stats = pd.read_csv("data/real_stats.csv").set_index("source_id")
    sample_all = samp.reset_index()[["source_id", "ra", "dec"]]
    scored = scored.sort_values("best_p")
    n = max(N, int((scored.n_kinds_above > 0).sum()))
    rows = []
    for i, (_, s) in enumerate(scored.head(n).iterrows()):
        rows.append(vet_star(i + 1, s, samp, bulk, stats, sample_all, out_dir))
        print("rank %d %d done" % (i + 1, s.source_id), flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(out_dir, "top_vetting.csv"), index=False)
