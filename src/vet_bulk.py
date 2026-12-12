"""Star-level vetting columns for the whole search sample, by source_id batches (TAP sync, gentle).

  python3 src/vet_bulk.py data/sample_main.csv data/vet_bulk

Writes one CSV per table and batch under the output directory (resumable), then vet_bulk.csv joined on source_id.
vari_summary times out on this archive even for a single source_id, so it is not used; the variability flag,
score and best class come from all_source_flags, classifier results from vari_classifier_result.
"""
import sys, os, time
sys.path.insert(0, os.path.dirname(__file__))
import pandas as pd
import tap

TABLES = {
    "flags": ("all_source_flags", "source_id, sea_env_flag, non_single_star, has_epoch_photometry, "
              "phot_variable_flag, phot_variable_score, phot_variable_best_class"),
    "spur": ("spurious_signal", "source_id, phot_g_n_obs, phot_g_scanangle_sig24, phot_g_scanangle_ampl24, "
             "phot_g_scanangle_red_chi2, phot_g_corr_ipd, phot_g_corr_exf, phot_g_freq, phot_g_freq_ampl, "
             "phot_g_freq_fap"),
    "src": ("gaia_source", "source_id, ipd_frac_multi_peak, ipd_frac_odd_win, ipd_gof_harmonic_amplitude, "
            "ipd_frac_high_gof, astrometric_excess_noise, visibility_periods_used"),
    "vcls": ("vari_classifier_result", "source_id, classifier_name, classifier_best_class_name, "
             "classifier_best_class_prob"),
}
BATCH = 400

if __name__ == "__main__":
    ids = pd.read_csv(sys.argv[1]).source_id.astype("int64").values
    out = sys.argv[2]
    os.makedirs(out, exist_ok=True)
    nb = (len(ids) + BATCH - 1) // BATCH
    t0 = time.time()
    for b in range(nb):
        chunk = ",".join(str(x) for x in ids[b * BATCH:(b + 1) * BATCH])
        for key, (tab, cols) in TABLES.items():
            p = os.path.join(out, "%s_%04d.csv" % (key, b))
            if os.path.exists(p):
                continue
            for attempt in range(5):
                try:
                    tap.sync("SELECT %s FROM gaiadr4.%s WHERE source_id IN (%s)" % (cols, tab, chunk)).to_csv(p, index=False)
                    break
                except Exception as ex:
                    print("batch %d %s attempt %d: %s" % (b, key, attempt, str(ex)[:80]), flush=True)
                    time.sleep(30 * 2 ** attempt)
            time.sleep(1.5)
        if b % 10 == 0:
            print("%d/%d %.0f s" % (b, nb, time.time() - t0), flush=True)
    parts = {}
    for key in TABLES:
        fs = sorted(f for f in os.listdir(out) if f.startswith(key + "_"))
        parts[key] = pd.concat([pd.read_csv(os.path.join(out, f)) for f in fs if os.path.getsize(os.path.join(out, f)) > 0],
                               ignore_index=True)
    v = parts["vcls"]
    if len(v):
        v = (v.sort_values("classifier_best_class_prob", ascending=False)
              .groupby("source_id").agg(vari_class=("classifier_best_class_name", "first"),
                                        vari_class_prob=("classifier_best_class_prob", "first")).reset_index())
    df = pd.DataFrame(dict(source_id=ids))
    for key in ("flags", "spur", "src"):
        df = df.merge(parts[key], on="source_id", how="left")
    df = df.merge(v, on="source_id", how="left")
    df.to_csv(os.path.join(os.path.dirname(out.rstrip("/")), "vet_bulk.csv"), index=False)
    print("done", len(df), "%.0f s" % (time.time() - t0))
