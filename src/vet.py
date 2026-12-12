"""Vetting information for candidate stars, from the Gaia DR4 archive (TAP), by source_id.

  known variables : gaia_source.phot_variable_flag / best_class, vari_summary, vari_classifier_result
  scan-angle      : spurious_signal (K2/K4 scan-angle model fits to the G photometry, significance)
  crowding        : neighbours in gaia_source within 5 and 10 arcsec, all_source_flags.sea_env_flag,
                    ipd_frac_multi_peak, ipd_frac_odd_win
  bright neighbour: gaia_source G < 10 within 60 arcsec, G < G_star within 20 arcsec
  unreliable      : unreliable_astrometry, unreliable_g_photometry, RUWE
  LMC/SMC member  : lmc_smc_members
"""
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import pandas as pd
import tap


def _ids(ids):
    return ",".join(str(int(i)) for i in ids)


def basic(ids):
    q = ("SELECT g.source_id, g.ra, g.dec, g.phot_g_mean_mag, g.bp_rp, g.ruwe, g.unreliable_astrometry, "
         "g.unreliable_g_photometry, g.ipd_frac_multi_peak, g.ipd_frac_odd_win, g.phot_variable_flag, "
         "g.phot_variable_score, g.phot_variable_best_class, g.astrometric_excess_noise, f.sea_env_flag, "
         "f.non_single_star FROM gaiadr4.gaia_source AS g JOIN gaiadr4.all_source_flags AS f USING (source_id) "
         "WHERE g.source_id IN (%s)" % _ids(ids))
    return tap.sync(q)


def table(name, ids, cols="*"):
    return tap.sync("SELECT %s FROM gaiadr4.%s WHERE source_id IN (%s)" % (cols, name, _ids(ids)))


def neighbours(ra, dec, radius_arcsec=60.0):
    q = ("SELECT source_id, ra, dec, phot_g_mean_mag, DISTANCE(POINT(ra,dec), POINT(%.8f,%.8f))*3600 AS sep "
         "FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec), CIRCLE(%.8f,%.8f,%.6f))"
         % (ra, dec, ra, dec, radius_arcsec / 3600.0))
    return tap.sync(q)


def vet(ids):
    b = basic(ids).set_index("source_id")
    out = []
    try:
        ss = table("spurious_signal", ids).set_index("source_id")
    except Exception:
        ss = pd.DataFrame()
    try:
        vs = table("vari_summary", ids, "source_id, num_selected_g_fov, std_dev_mag_g_fov, abbe_mag_g_fov, "
                   "stetson_mag_g_fov").set_index("source_id")
    except Exception:
        vs = pd.DataFrame()
    try:
        vc = table("vari_classifier_result", ids, "source_id, classifier_name, classifier_best_class_name, "
                   "classifier_best_class_prob")
    except Exception:
        vc = pd.DataFrame()
    try:
        lm = table("lmc_smc_members", ids, "source_id, probability_lmc, probability_smc").set_index("source_id")
    except Exception:
        lm = pd.DataFrame()
    for sid in ids:
        sid = int(sid)
        r = dict(source_id=sid)
        if sid in b.index:
            x = b.loc[sid]
            r.update(x.to_dict())
            nb = neighbours(x.ra, x.dec)
            nb = nb[nb.source_id != sid]
            r["n_nb_5"] = int((nb.sep < 5).sum())
            r["n_nb_10"] = int((nb.sep < 10).sum())
            r["n_brighter_20"] = int(((nb.sep < 20) & (nb.phot_g_mean_mag < x.phot_g_mean_mag)).sum())
            r["n_bright_lt10_60"] = int((nb.phot_g_mean_mag < 10).sum())
            r["nearest_sep"] = float(nb.sep.min()) if len(nb) else np.nan
            r["nearest_dG"] = float(nb.loc[nb.sep.idxmin(), "phot_g_mean_mag"] - x.phot_g_mean_mag) if len(nb) else np.nan
        if len(ss) and sid in ss.index:
            s = ss.loc[sid]
            for c in ("phot_g_scanangle_sig24", "phot_g_scanangle_ampl24", "phot_g_corr_ipd", "phot_g_corr_exf",
                      "phot_g_freq_fap"):
                r[c] = s.get(c, np.nan)
        if len(vs) and sid in vs.index:
            r.update({k: vs.loc[sid, k] for k in vs.columns})
        if len(vc):
            v = vc[vc.source_id == sid]
            r["vari_class"] = ";".join("%s:%s(%.2f)" % (a, c, p) for a, c, p in
                                       zip(v.classifier_name, v.classifier_best_class_name, v.classifier_best_class_prob))
        if len(lm) and sid in lm.index:
            r["prob_lmc"] = lm.loc[sid, "probability_lmc"]; r["prob_smc"] = lm.loc[sid, "probability_smc"]
        out.append(r)
    return pd.DataFrame(out)


if __name__ == "__main__":
    ids = [int(x) for x in sys.argv[1:]]
    print(vet(ids).T.to_string())
