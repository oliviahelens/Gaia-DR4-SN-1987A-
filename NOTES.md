# NOTES — SN 1987A SETI Ellipsoid search with Gaia DR4

Running log of what was tried, what worked and what failed. Newest entries at the bottom of each section.

## 2026-12-12 — Prior-work check
- Web search (Dec 2026) for SETI Ellipsoid / SN 1987A with Gaia DR4: nothing. Only Davenport+2022 (GCNS/EDR3 + alerts),
  Nilipour+2023 (DR3 variables, split light curve at crossing time), Cabrales+2024 (TESS CVZ, 32 stars).
- CharlesCNorton/seti-tools LEDGER.md / RESULTS.md (fetched raw from GitHub, HEAD on 2026-12-12): ellipsoid searches
  for T CrB and other novae, SN 1572/1604, SN 2023ixf, SN 1054/1006/Cas A, all with TESS 2-min or FFI light curves.
  No SN 1987A ellipsoid search and nothing with Gaia DR4 epoch photometry. -> not done before; proceeding.
- Useful notes from seti-tools: DR3 DataLink epoch photometry answers HTTP 500 with VALID_DATA=true when every
  transit is flagged; sync TAP selections on gaia_source by anything but source_id hit the archive time cap.

## 2026-12-12 — Access
- Session network initially refused gea.esac.esa.int, arxiv.org, CDS. Created a personal environment allowing
  gea.esac.esa.int, cdn.gea.esac.esa.int, tapvizier.cds.unistra.fr, simbad.cds.unistra.fr, arxiv.org.
  www.cosmos.esa.int (DR4 known-issues page) is NOT allowed.
- TAP (gaiadr4.*) works. DR4 schema: 120 tables incl. gaia_source, all_source_flags (has_epoch_photometry),
  spurious_signal (per-source scan-angle model fits to G photometry), vari_*, lmc_smc_members, dr3_neighbourhood.
- DataLink (data-server/data, RETRIEVAL_TYPE=EPOCH_PHOTOMETRY, RELEASE=Gaia DR4) returns HTTP 500
  "Could not retrieve data from table dl_auxiliary_schema.join_tap_aux / Unable to create connection to database".
  Same error for RELEASE=Gaia DR3 -> archive-side outage of the DataLink service, not a request problem.
  Retrying periodically.
- DR4 docs (gea.esac.esa.int/archive/documentation/GDR4): epoch_photometry = per-FoV-transit G (g_obs_time,
  g_flux, g_flux_error, g_n_obs), BP, RP, transit_acq_flags, transit_proc_flags, phot_ccd_proc_flags[12].
  Times are BJD(TCB) - 2455197.5. Flux errors are subject of a DR4 "known issue" (page not reachable) -> use
  empirical robust scatter, not the reported errors, for significance.
  tentative_parallax_bias: "to be subtracted from parallax" (Lindegren+2026 recipe); also a known issue.

## 2026-12-12 — Step 1: geometry check against Davenport+2022
- Geometry: delay = d1 + d2 - D (ly -> yr), d2 - D computed as (d1^2 - 2 d1 D cos)/(d2 + D) to avoid cancellation.
  SN 1987A at RA 83.86675, Dec -69.26974; D = 51.4 +- 1.2 kpc (Panagia 1999, as in Davenport/Cabrales);
  Earth epoch = neutrino burst 1987 Feb 23.316 UT.
- GCNS (external.gaiaedr3_gcns_main_1, dist_50) at date 2022.422 (2022 June 3, the week the paper went to arXiv):
  seen SN 192,489 (paper 192,489); not seen 138,823 (138,823); inside 25,816 (25,817); within 0.1 ly 134 (134).
  Crossings since "mid-2014": 5,656 counting from 2014.65 (end of EPSL), 5,768 from 2014.50 (paper 5,658).
  Rate: 732/yr (= inside / elapsed time; paper 734). Geometry reproduced. Result is insensitive to D (+-1.4 kpc
  changes 'inside' by 1 star).
- `src/reproduce_davenport.py`, output in data/davenport_repro.json.

## 2026-12-12 — Step 2: DR4 selection, first attempt
- Putting the exact delay formula in ADQL failed: "Cannot parse query" (expression too long/nested for the
  archive's parser). Switched to cone/annulus + parallax-range TAP queries (bounds derived from
  delay >= d1(1-cos theta)) and exact delays computed in Python (`src/select_candidates.py`).
- Archive limits (2026-12-12, ten days after DR4 release): anonymous async jobs are ABORTED at 60 s execution;
  sync queries return 408 at ~60 s. Cone (q3c) over the 2 deg LMC core: aborted. Full-table predicates on
  parallax ranges: 37-50 s, then timeouts for slices as narrow as 30-31 mas (planner/load dependent).
- DR4 gaia_source holds many spurious large-parallax solutions (e.g. 1.2M rows with parallax > 17.5 mas and
  parallax_over_error > 8, versus ~60k real stars within 57 pc): faint sources with unreliable_astrometry = true
  and astrometry_origin = gaia_source_environment. All selections require unreliable_astrometry = 'false'.
- ADQL on this archive: CASE is refused ("Cannot parse"); an expression dividing by parallax fails with
  "division by zero" because Greenplum segments evaluate it on all rows (rewrite as a multiplication).
- What works: source_id-range scans (HEALPix level-3 tiles via source_id >> 35), ~1M rows/s, 2-8 s per tile.
  Swept all 768 tiles, 2 at a time, keeping parallax_over_error > 8, reliable astrometry and
  first-order delay d1 (1 - cos theta) in [10, 50] ly (both the DR4 window and 2027-2035).
- Parallax: corrected parallax = parallax - tentative_parallax_bias (median of the sweep where null);
  error inflated x1.2 plus 0.006 mas in quadrature (conservative; El-Badry+2021 found EDR3 errors low by
  up to ~30% for bright stars; no DR4 figure found in the documentation pages I could reach).
  Distance posterior with an EDSD prior (L = 1.35 kpc), checked against Monte Carlo (agrees to < 0.1%).

## 2026-12-12 — Step 2: DR4 selection result
- Sweep: 768 level-3 tiles, all succeeded first time (2-8 s each, 41 min total, 2 at a time); 854,659 rows.
- `src/arrival.py`: arrival quantiles for every row. 1-sigma window [t16, t84] inside the DR4 span
  (2014-07-25 .. 2020-01-20): 62,772 stars; with RUWE < 1.4 and unreliable_g_photometry = false: 59,147
  (data/sample_main.csv; first 100 rows = random pilot). Median distance 443 pc, 5-95%: 95-1440 pc; theta
  5-20 deg for 88%; 3,431 within 100 pc (Davenport's ~730/yr x 5.5 yr ~ 4,000 in GCNS, before the 1-sigma cut).
  Windows: median 331 d (5-95%: 36-1314 d); 74% narrower than a third of the DR4 span.
  DR4 phot_variable_flag: VARIABLE 15,244, POSSIBLE 3,352, NON_VARIABLE 43,637.
- No star within 3.2 deg of SN 1987A qualifies: there the needed distance (> ~20 kpc) has no parallax at S/N > 11.
- 2027-2035 list (`src/radio_list.py`): 179,657 stars with median arrival 2027.0-2035.99 and RUWE < 1.4,
  22,706 of them with sigma <= 0.25 yr. Nearest are stars opposite the LMC at 6-10 pc (e.g. beta CVn at 8.5 pc,
  2033 Aug 20 +- 6 d).
- Fallback considered while DataLink is down: the DR4 bulk repository (cdn.gea.esac.esa.int) does hold the
  FoV-level epoch_photometry (only epoch_astrometry, epoch_image, epoch_photometry_ccd, xp_epoch_spectrum,
  xp_epoch_crowding and rvs_epoch_spectrum are excluded), as Parquet partitioned into 1,788 HEALPix
  'regions' (levels 2-6, <= 3.5M sources each). Our 59k targets cover ~1,200 deg^2 around the LMC plus a thin
  shell elsewhere, so whole-region downloads would be hundreds of GB: over budget. The directory listing is served
  by gaia-dr4.eu-1.cdn77-storage.com (not allowed), so file names can't be discovered either. Not pursued.
- DR4 epoch data run from OBMT revolution 1076 (2014 July) to 9103 (2020 January).

## 2026-12-12 — DR3 dress rehearsal while DataLink is down (debugging only, nothing tuned or frozen)
- Purpose: run the null/injection code end to end on real Gaia light curves before DR4 arrives. Used one DR3
  bulk epoch-photometry file from the CDN covering a field 10 deg from the LMC
  (EpochPhotometry_541067-542174.csv.gz, 28 MB); 300 longest light curves (46-52 transits) converted to the DR4
  layout under data/dr3test/lc2 (`src/dr3_rehearsal_convert.py`, `LC_ROOT` env var in lc.py), with fake windows
  drawn from the real DR4 window widths. DR3 is not DR4: no thresholds or choices are taken from these numbers.
- Found and fixed (all before any DR4 light curve exists, so no real-date information is involved):
  1. Periodicity never fired: +-365 d segments held < 20 transits at this field's sampling. Now up to +-730 d
     segments with >= 15 transits per side.
  2. Residual scale came from the MAD of the whole light curve, so a large step inflated the scale and
     suppressed itself; residual clipping at +-5 sigma also capped large steps and boxes. Now: white-noise
     scale from successive differences, and medians (not clipped means) in the step and box statistics.
  3. The infinite-baseline step let a real step leak into every wrong-date window of the same star (raising the
     star's own null location). Step baselines are now local (60/180/365 d), and wrong-date windows keep a
     180 d buffer from the real window (and from the injection window in injection runs).
  4. With white-noise units, slowly varying stars dominated the null tail (20-33% of stars had a wrong-date
     Z > 10). Each statistic's denominator now includes the star's red noise, measured robustly from the whole
     light curve: the robust structure function at the step baseline, and the slow-variability variance
     (MAD^2 - 1 in white units) for boxes and periodicity. After this the raw null is tame (max over 142 stars x 200
     windows: step 6, flare 12, dip 3.7).
  5. Per-star location/scale from wrong windows collapses for zero-inflated families (flare/dip/period are 0 in
     many windows; MAD = 0 for 17-45% of stars), which made 'locscale' thresholds huge. Added two calibration
     options to compare on DR4 tune injections: 'hybrid' (pooled scale floor) and 'pooled' (raw statistic with
     thresholds stratified by the number of transits in the window). `src/evaluate.py` compares them with
     split-half cross-validated false-alarm counts and tune-set recovery.
- Timing on DR3 (46-52 transits): null with K = 200 ~0.6 CPU-s per star; injections ~0.9 CPU-s each. DR4 has
  ~2x the transits; expect ~1-2 CPU-s per star, i.e. ~4-8 h for 59k stars on 4 cores, to be confirmed on the pilot.
- Second rehearsal round (same DR3 data, still debugging only):
  6. The red-noise scale is estimated from the same light curve, so a large step or long dip inflates it and is
     then not detected (a 29% step on a star with 8% noise scored z = 1.4). Both versions of each statistic are
     now computed: '_w' (white-noise units; red noise handled only by the star's own wrong-date windows) and '_r'
     (red-noise-aware denominator). Which one each signal kind uses, and with which calibration method, is chosen
     on the DR4 tune injections by a rule fixed now (src/evaluate.py: highest tune recovery among options with
     cross-validated false alarms <= 2 x nominal).
  7. Gaia visits this field as pairs of transits (0.07 d apart) roughly every 30 d, so a 60 d baseline rarely had
     5 points per side; minimum lowered to 4.
  8. A change that starts inside a window first shows at the next observation, which may fall after the window;
     the window statistic now also takes the first onset after the window (same rule for real and wrong windows).
  9. 'pooled' calibration (raw statistic, stratified thresholds) gave 2-4 cross-validated false alarms per family
     against 0.25 nominal: the null tail is dominated by a few stars, so a pooled threshold does not transfer to
     other stars. Per-star methods (locscale, hybrid, ratio) were within 0.1-1.0 on this small sample.
- Star-level vetting pull for all 59,147 stars over TAP (`src/vet_bulk.py`: all_source_flags, spurious_signal,
  gaia_source IPD columns, vari_classifier_result; vari_summary times out even for one source_id, so not used).
- Per-transit scan angle (`src/scanangle.py`) from gaiadr4.commanded_scan_law (17.3M rows at ~10 s cadence, so
  fetched only around a candidate's transit times); tested on a DR3 light curve: nearest FoV centre 0.15-0.6 deg.

## Bulk vetting table (2026-12-12, 19:14 UTC)

`src/vet_bulk.py` finished: `data/vet_bulk.csv`, 59,147 rows (all sample stars), 3,385 s over 148 TAP batches, no failures after the column fix.
- All 59,147 have `has_epoch_photometry = True`.
- `phot_variable_flag`: 42,718 NON_VARIABLE, 13,356 VARIABLE, 2,992 POSSIBLE, 81 NOT_AVAILABLE.
- Classifier best class present for 6,237 stars (5,861 SOLARLIKE, 187 YSO, 115 ECL, 36 WD, 16 LPV, others < 10).
- `non_single_star` ≠ 0 for 3,308.
- `phot_g_scanangle_ampl24` median 0.0018, max 9.8 (spurious-signal table covers 52,104 stars).
These are used at vetting only; nothing is cut from the search sample on them, because a beacon star could itself be flagged variable. A candidate that is a known periodic/eclipsing variable, has a scan-angle signal, or high `ipd_frac_multi_peak` / `ipd_frac_odd_win` is marked as failed with the reason.

Added `t02_gaia` / `t98_gaia` columns to `data/sample_main.csv` for the 2σ shading in candidate figures.

## DataLink outage log (2026-12-12/13)
- 2026-12-12 17:16 to 21:29 UTC: 24 probes, every 10-11 min, all HTTP 500 ("Could not retrieve data from table
  dl_auxiliary_schema.join_tap_aux / Unable to create connection to database"). TAP worked throughout.
- The container restarted between 21:29 and 00:26 UTC and the probe loop died with it; restarted 00:30 UTC.
- 2026-12-13 00:26 UTC: behaviour changed. DataLink (DR4 and DR3) now accepts the TLS connection and closes it after
  ~10 s with no HTTP response (curl 52, "Empty reply from server"). A 15 s TAP query through the same proxy
  returns 200, so the cut is on ESA's side, not this session's proxy.
- No ESA status page is reachable from here (www.cosmos.esa.int and support.cosmos.esa.int are outside the session's
  allowed hosts). Gaia helpdesk form, per web search: support.cosmos.esa.int/gaia (no login needed); not contacted.
- 2026-12-13 00:30 UTC: HTTP 500 again (same DB-connection message). The container is reclaimed whenever this
  session is idle, so the background probe loop does not survive between check-ins; probes are now made at
  scheduled check-ins (~3 h apart).
- 2026-12-13 03:30 UTC: empty reply after ~10 s twice, then HTTP 500 after 69 s with the same DB-connection
  message. The empty replies look like the same backend failure surfacing as a front-end timeout.
- 2026-12-13 06:34 UTC: three DataLink tries, all empty replies after ~10.6 s; TAP answers in 1.4 s.
  A helpdesk ticket was drafted (unsent) in the user's Gmail at their request; no contact made from here.
- 2026-12-13 09:37 UTC: HTTP 500 after 68 s, same DB-connection message. Unchanged.
- 2026-12-13 12:39 UTC: three empty replies after ~10.5 s; TAP fine. Unchanged (~19.5 h of outage).
- 2026-12-13 15:42 UTC: HTTP 500 after 69 s, same DB-connection message (~22.5 h of outage).
- 2026-12-13 18:44 UTC: two empty replies, then HTTP 500 with the same DB-connection message (~25.5 h of outage).
- 2026-12-13 21:47 UTC: one empty reply, then HTTP 500 with the same DB-connection message (~28.5 h of outage).
- 2026-12-14 00:41 UTC: paused DataLink checks at the user's request; one check scheduled for 2026-12-17 15:00 UTC.
- 2026-12-17 15:00 UTC (after the user's pause): DataLink now answers quickly, with a different error.
  `DATA_STRUCTURE=INDIVIDUAL` is refused: "The 'INDIVIDUAL' data structure has been deprecated - use
  'DATAMODEL_STANDARD' instead". With `DATAMODEL_STANDARD` (FORMAT csv, votable and ecsv; sample star
  4736075559880622976) every request returns HTTP 500 after 26-32 s: a Tomcat page with
  `IllegalStateException: getOutputStream() has already been called` from
  `esavo.sl.controller.DataRetrievalController.dumpException`, i.e. the retrieval failed and the error report then
  failed too, hiding the real cause. The `datalink/links` endpoint timed out at 90 s (twice). TAP is fine.
  `src/fetch_lc.py` and `src/datalink_probe.sh` now use `DATAMODEL_STANDARD`; the response layout under this
  structure is unknown until a request succeeds, so the parser in `fetch_lc.py` must be checked at the pilot.

## 2026-12-20 — DataLink back; 100-star pilot
- 00:18 UTC: DataLink works again with `DATA_STRUCTURE=DATAMODEL_STANDARD`. One id gives a bare CSV; several ids
  give a zip with one CSV per source (`EPOCH_PHOTOMETRY_Gaia_DR4_<id>.csv`). One row per FoV transit, columns
  solution_id, source_id, transit_id, g_n_obs, g/bp/rp _obs_time, _flux, _flux_error, _flux_over_error, _mag,
  transit_acq_flags, transit_proc_flags, phot_ccd_proc_flags, xp_ccd_info_flags. `fetch_lc.py` handles both.
- A 100-id request failed with HTTP 500 after 4 min; batches of 25 work. Error pages are now reduced to their text.
- Pilot (first 100 rows of sample_main = random): 100/100 light curves, 607 s total = 6.1 s per star
  (server time per id is ~6 s whatever the batch size: 1 id 6.6 s, 3 ids 22 s, 25 ids 147-157 s). 12 kB/star.
  Median 79 good transits per star (5-95%: 68-114).
- transit_proc_flags bits re-checked against the DR4 datamodel page: bit 14 = initial-centroid problems,
  bit 15 = attitude problems, as already used in `lc.py` (unchanged).
- Null on the pilot (K = 200, 4 workers): 24 s wall for 100 stars. Status: ok 56, window_outside_lc 19,
  no_room_for_wrong_dates 25 (windows 477-1549 d, median 918 d).
- `src/prefilter.py`: geometric pre-download version of both cuts (DR4 span, 40 d edge margin). On the pilot it keeps
  all 56 searchable stars and drops 30 of the 44 others. Full sample: 42,902 of 59,147 kept (expected searchable
  ~34,000), ordered narrowest window first in data/fetch_ids_prefiltered.txt.
- Runtime estimate: download 42,902 x 6.1 s = 72 h, one request at a time; processing (null ~3 h on 4 cores,
  injections ~1 h) ~4 h. Total ~3 days: over the 24 h limit -> asked the user.
  Narrowest-first subsets: windows <= 60 d 5,816 stars (9.8 h); <= 120 d 12,310 (20.8 h); <= 180 d 17,704 (29.9 h).
- 2026-12-20 01:08 UTC: user approved the full ~3-day download. Running `fetch_lc.py data/fetch_ids_prefiltered.txt`
  (batches of 25, one request at a time, 2 s pause) in chunks of <= 5,000 s each (`LC_MAX_SECONDS`), so each
  chunk ends inside the session's 2 h background limit; the container is reclaimed when nothing runs. Ids that a
  successful request returns nothing for go to data/lc_missing.txt and are not re-requested. Log: data/fetch_full.log.

### Dec 20, chunk 1
- 650 stars in 5,040 s, with no failures and no empty results.
- Batches 0–18 took 146–192 s each (about 6.6 s per star). Batches 19–25 took 243–292 s (about 10.5 s per star). The slowdown is on ESA's side, and the request pattern did not change.
- At 10.5 s per star, the remaining 42,182 stars take about 5 days instead of 3. The download continues unchanged; I'll re-estimate after chunk 2.
- Dec 20: the user approved the longer ~5-day download.

### Dec 20, looking for a faster route
- Bulk files on cdn.gea.esac.esa.int: ruled out. The stars span the whole sky, so we'd need nearly all of DR4's epoch photometry, which is far over 100 GB.
- TAP: DR4 has no epoch-photometry table, so DataLink is the only way to get the light curves.
- DATA_STRUCTURE=COMBINED is refused; DR4 accepts only DATAMODEL_GAIA or DATAMODEL_STANDARD.
- DATAMODEL_GAIA, 5 IDs: 58 s, about 11.6 s per star, no faster than the current format.
- That test ran alongside the main download, whose batch rate did not drop (12.4 s per star). So the server seems to handle a second request in parallel.
- Requests are anonymous. It's unknown whether a logged-in account would be faster.
- Options for the user: two parallel streams (about 3 days, but twice the load on ESA), or stop the queue at a window-width cut. The queue is sorted narrowest first: ≤300 d is 26.3k stars, ≤400 d is 31.7k.
- Not proposed: skipping stars Gaia flags as VARIABLE (11,531 of 42,902). A real beacon could itself trigger that flag.

### Dec 20, two download streams (approved by the user)
- fetch_lc.py now uses a shared claim queue. Each process claims its next 25 ids by creating a file per id in data/lc_claims with O_EXCL.
- Stars that come back empty keep their claim until the process exits, by which time they are in lc_missing.txt. Claims left by exited processes are cleared when a process starts.
- Light-curve files are written to a .tmp file and then renamed.
- A simulated test (two threads, fake server, ids reserved by a "live" process) requested each id exactly once.
- Stream B started at 03:17 UTC and logs to data/fetch_s1.log. The 450 ids that chunk 2 (old code, pid 671) could still reach were reserved under pid 671.
- When chunk 2 exits, stream A restarts on the new code and logs to data/fetch_s0.log.

### Dec 20, null check on the first 4,595 downloaded stars
- Blind: wrong dates only. 1,864 s on 3 workers, about 1.2 s per star per worker, so about 3.6 h for the full set on 4 workers.
- Status: 4,147 ok (90%), 445 window_outside_lc, 3 no_room_for_wrong_dates, 0 errors.
- These are the narrowest windows, median 30 d. The 445 failures fail the "≥5 points on each side" test on real sampling, which the 40 d prefilter margin can't guarantee.
- Median number of good transits per star: 87.
- Wrong windows: 31% contain 0 points, 26% contain 1, and 12% contain 3 or more.
  - For an empty window, window_stats uses the first observation after the window, as designed. The flare and dip statistics are 0 in about 30% of these windows.
  - Sparse windows are expected for narrow windows at Gaia's cadence. The injection tests will show what that costs in sensitivity.

### Dec 20, second outage (from about 10:23 UTC)
- Both streams began failing at about 10:23 UTC. The failures were proxy resets, "Response ended prematurely", and DataLink 500 `IllegalStateException: getOutputStream() has already been called` (the same error as Dec 17).
- At 11:07, TAP also answered `503 Server overloaded`, so the whole archive was down, not only DataLink.
- Before the outage: 6,600 light curves, 0 missing. Stream A gave up one batch, which will be retried in a later run.
- Response, to go easy on the server:
  - Stopped stream B.
  - Added LC_COOLDOWN to fetch_lc.py: after a batch is given up, wait 30 min before the next one.
  - A single stream continues as the probe.
- The second stream restarts only once batches succeed again.
- 11:06–12:55 UTC: the single stream with cooldown got 0 of 2 batches, every attempt a DataLink 500. I've switched to src/datalink_probe.sh: one single-star request every 30 min, run as bounded background chunks, stopping at the first success. Both streams restart when it succeeds.
- DataLink came back at 22:24 UTC (the probe got a 200), about 12 h after the outage began. Stream A restarted at 22:24, with its first batch of 25 in 68.5 s (2.7 s per star, faster than before). Stream B restarted after that.

### Dec 21: null run in parts while the download continues
The download is network-bound and leaves 3 of 4 cores idle, so the blind wrong-date null now runs in parts on stars
already on disk (`src/null_parts.py`). Each star's random wrong dates are seeded by its own source_id, so the parts
merge into exactly what one full run would give. Part 0 is the Dec 20 partial run (4,595 stars; the null code has not
changed since Dec 12); part 1 is the next 9,030 stars, run on 2 workers at low priority. The download itself slowed
again overnight (to ~170-290 s per 25-star batch per stream around 01:00 UTC, ~130-160 s by 04:00) with only
occasional connection resets that recovered on the first retry.
Part 1 done (4,794 s on 2 workers): 8,013 ok, 964 window_outside_lc, 30 too_few, 22 no_room_for_wrong_dates, 0 errors,
and 1 "no_lc" that is really a light curve with zero good transits after cleaning (status label reused; treated as too_few).
The share of window_outside_lc (11%) is a little higher than in part 0 (10%), as expected: the queue is sorted narrowest
window first, so later stars have wider windows that more often run past the light curve's ends.
Part 2 done (2,398 s, 3,925 stars): 3,474 ok, 434 window_outside_lc, 17 too_few, 0 errors. Parts 0-2 cover 17,550 stars.

### Dec 21 morning: DataLink slowing again
From ~08:15 UTC batch times rose from ~150-250 s to 620 s, then ~730 s by 09:05 (about 29 s per star per stream), with
no errors. With stream B stopped for a few minutes, stream A alone was just as slow (443 s), so our load is not the
cause; TAP answered a TOP 1 query in 4 s. This looks like yesterday's run-up to the 10:23 UTC outage. If it stays at
~730 s per batch, the remaining ~25,000 stars would take ~100 h and run past the approved 5 days (to Dec 25 01:00 UTC);
earlier slow spells recovered within a few hours, so the download continues and I re-estimate at each chunk.
Part 3 done (1,836 s, 3,100 stars): 2,731 ok, 356 window_outside_lc, 11 too_few, 1 no_room, 1 no_lc (zero good
transits), 0 errors. Parts 0-3 cover 20,650 stars. DataLink: a 2-minute burst of 500/503 errors at 12:04 UTC that both
streams rode out on retry, then fast (~60-90 s per batch) until ~13:00, ~190-200 s after.
Part 4 done (1,879 s, 3,150 stars): 2,807 ok, 333 window_outside_lc, 8 too_few, 2 no_room, 0 errors. Parts 0-4 cover
23,800 stars.
Part 5 done (2,105 s, 3,650 stars): 3,176 ok, 460 window_outside_lc, 10 too_few, 3 no_room, 1 no_lc (zero good
transits), 0 errors. Parts 0-5 cover 27,450 stars. DataLink steady at ~150-220 s per batch since 17:00 UTC, no errors.

### Dec 21 23:18 UTC: container restart
The cloud container restarted. data/ survived (31,850 light curves, null parts 0-5). Lost: two download batches in
flight and null part 6, which was 3,500/3,875 stars in (process.py writes only at the end). Recovery: removed the 50
claim files left by the dead fetchers (pids 7848/7949; nothing else was running), checked that the 60 newest light
curves read cleanly (writes go through a .tmp file and an atomic rename, so no partial files), restarted both streams,
and reran part 6 on 4,400 stars (everything downloaded since part 5).
Part 6 rerun done (2,407 s, 4,400 stars): 3,836 ok, 541 window_outside_lc, 17 too_few, 4 no_room, 2 no_lc, 0 errors.
Parts 0-6 cover 31,850 stars. DataLink after the restart: ~330-370 s per batch; TAP answered 503 (overloaded) at 23:22.
Part 7 done (1,417 s, 2,525 stars, started 07:00 UTC Dec 22): 2,153 ok, 325 window_outside_lc, 40 no_room, 5 too_few,
2 no_lc, 0 errors. Parts 0-7 cover 34,375 stars. no_room jumps from ~0.1% to 1.6% because the queue is sorted narrowest
window first: these stars' 1-sigma windows are ~1.2 yr wide, which with the 180 d buffer leaves no place for a wrong-date
window of the same width inside the light curve. They cannot be calibrated, so they are not searched (by design).
DataLink on Dec 22: ~550-720 s per batch per stream, with a proxy disconnect every few batches (recovers on retry).
Part 8 done (1,690 s, 3,000 stars, started 17:02 UTC Dec 22): 2,233 ok, 411 window_outside_lc, 343 no_room, 10 too_few,
3 no_lc, 0 errors. Parts 0-8 cover 37,375 stars. no_room is now 11% as windows keep widening down the queue (see part 7).
DataLink Dec 22 afternoon: ~380-560 s per batch, plus a rough patch 15:07-15:30 UTC when up to four attempts in a row
failed on proxy disconnects; both streams got through on later attempts, no batch given up.

### Dec 22 ~21:44 UTC: second container restart
Same recovery as Dec 21: no process survived; removed 50 stale claim files; the 60 newest light curves read cleanly;
no .tmp files. 38,750 light curves on disk, 4,182 left. Both streams restarted at 21:44. No null part was running.
Just before the restart both streams were failing on proxy disconnects (21:39-21:43), which may have been the
container's network going down rather than ESA.
Part 9 done (1,557 s, 2,775 stars, started 00:35 UTC Dec 23): 1,755 ok, 569 no_room, 440 window_outside_lc, 10 too_few,
1 no_lc, 0 errors. Parts 0-9 cover 40,150 stars. no_room is now 21%. DataLink: ~240-280 s per batch 22:00-23:10 UTC,
back to ~600-670 s by midnight.
Part 10 done (934 s, 1,800 stars, started 06:23 UTC Dec 23): 847 ok, 548 no_room, 399 window_outside_lc, 5 too_few,
1 no_lc, 0 errors. Parts 0-10 cover 41,950 stars. no_room is now 30% and only 47% of this part is searchable: the tail
of the queue (widest windows) adds few searchable stars.

### Dec 23 ~06:35 UTC: DataLink failing again
From 06:35 UTC every DataLink request returns HTTP 500 ("IllegalStateException: getOutputStream() has already been
called"), the same server-side fault as the Dec 20 outage; a single-star probe at 07:47 also got 500. Each stream gave
up one batch and cooled down. 932 of 42,902 light curves are still missing (these are the widest-window stars at the end
of the queue; from parts 8-10 most of them will be no_room). Stream A was not restarted, to keep load down; stream B
keeps retrying with backoff, and a single-star probe runs every 15 min (data/datalink_probe.log).

### Injection plan and tune run (started 07:50 UTC Dec 23, while DataLink is down)
Merged parts 0-10 provisionally into data/null_prov.npz (35,172 stars with a null; 41,950 summary rows). Planned the
injections from that: 600 per kind (step, flare, dip, period) = 2,400, half tune and half hidden per kind, seed 20261212,
2,325 distinct host stars drawn from the 35,172 null-stage 'ok' stars (data/injections.csv). Drawing hosts before the last
~930 stars arrive changes nothing in the method: each injection uses only its host's own light curve and wrong-date
windows. The hidden half stays unrun until results/threshold.json exists (inject_run.py refuses otherwise).
Started the tune half (1,200 injections, 4 workers).
Tune run done (422 s): 876 of 1,200 scorable; 324 (27%) 'no_room_null', where the host has no room for wrong-date
windows once both the injection window and the real window are kept out (with the 180 d buffer). These are mostly
wide-window hosts; at the real date those stars are still searched, so recovery is quoted on scorable injections.

Provisional evaluate.py (null of parts 0-10, n_search 35,172), pre-declared rule:
step -> hybrid/step_w (tune rec 0.147), flare -> hybrid/flare_r (0.045), dip -> locscale/dip_w (0.069),
period -> hybrid/period_w (0.039). 'pooled' fails the FA_cv <= 0.5 cut in every family (2.0-4.1).
Recovery is low, and binned by size it is still low for big signals: steps of 7.5-28% are found 71% of the time,
dips of 17-47% deeper than 46 d 35%, flares with 32-99% peak 18%, periodicities of 4-9% 15%. Signals shorter than a
few days are essentially never found: Gaia has a median of 5 transits inside a window.

Why: the thresholds are huge (hybrid Z of 46-146; the 50th-largest of ~7M null windows). Two thirds of the stars
behind the top of the null tail are DR4 VARIABLE-flagged (9,915 of the 35,172, mostly SOLARLIKE); without them the
hybrid thresholds would drop ~3x. I did NOT drop variable stars to lower the threshold: a strong signal at the
arrival date could itself make Gaia flag a star as variable, so that cut would remove exactly the stars we want.

### Tried and rejected: 'maxloo' calibration (commits e4081cd, reverted in 9d587d4)
Idea: scale each window by the star's own largest wrong-date excursion, Z = (S - m)/(max - m), so stars whose
null holds occasional big excursions (variables) are put on the same footing as quiet ones. A first look with a
naive leave-one-out (other windows of the star, overlapping or not) gave 2-3x the recovery at FA_cv ~0.4-0.6, but
that is biased: wrong windows overlap each other when room is short, so an excursion in the held-out window also
sits in its neighbours and inflates their maximum. At the real date no wrong window overlaps the tested one
(buffer), so the fair null scores each window only against windows that do not overlap it within the buffer
(null_loo.py, which regenerated the window positions exactly: 300/300 checked stars matched the stored null).
- 8,507 stars (24%) have no such windows at all (room 275 d vs width 476 d, medians). They were split off as a
  separate stratum on the original four methods, keeping the per-star alpha.
- On the remaining 26,665 stars, maxloo recovers 0-3% of tune injections, because isolated one-off excursions in
  otherwise quiet light curves dominate its null. The original methods win, with recovery as before.
- In the wide-window stratum only 26 of 297 tune injections were scorable, too few to choose anything.
Conclusion: the low sensitivity is set by how common isolated excursions are at random dates, not by the
normalisation. Reverted to the single-stratum original; the pre-declared choice above stands.

### Out-of-sample false-alarm check (zero-amplitude injections)
The null scores wrong-date windows in-sample (each window belongs to the set that sets its star's m and s), while
the real-date window is outside that set. To check that this does not understate false alarms, 10,000
zero-amplitude 'injections' run the real-date test at random wrong dates exactly as at the real date
(inject_run.py plan_zero, seed 19870223; data/inj_zero.csv). The tail of their Z, for the chosen
methods, will be compared with the in-sample null.
Result (3,593 s; 7,362 of 10,000 scorable): the in-sample null badly UNDERSTATES false alarms. For the choice above,
zero tests exceed the in-sample 1% level 4.5-10% of the time and the 0.1% level 0.3-1.2%; at the frozen-style
threshold, 2 of 7,362 exceeded for flare_r and 2 for period_w, against 0.05 expected: ~10 false alarms per family
in the real search instead of 0.25. Cause: an in-sample window belongs to the set that sets its own m and s and
overlaps many of its members, so its own excursions are partly absorbed; at the real date the window is kept out.
Nothing at a real date had been looked at; this is exactly what the check was for.

Fix (src/null_loo.py, calibrate.null_Z): score every null window like the real date, with the median and robust
scale of the star's wrong windows that do not overlap it within the 180 d buffer, and weight each star's scorable
windows as one star in the threshold quantile. Window positions are regenerated exactly (300/300 checked stars
match the stored null). Check against the zero tests on the same stars: at the leave-out null's 1% level the zero
tests exceed 0.8-1.1% (hybrid/locscale, all families), at 0.1% 0.6-1.4% (4-10 events), at 0.01% 0-2 events: it
matches within counting noise, while the in-sample levels were 2-4x too low in Z.
- 8,507 of 35,172 stars (24%) have no wrong window that avoids another by width + buffer (room 275 d vs width
  476 d, medians). Their false-alarm rate cannot be measured this way, so they are NOT searched. Searchable from
  parts 0-10: 26,665. Tune injections on dropped hosts are ignored (903 of 1,200 remain, 850 scorable).

evaluate.py on the leave-out null (n_search 26,665), pre-declared rule:
step -> hybrid/step_w (tune rec 0.090, FA_cv 0.3), flare -> hybrid/flare_w (0.037, 0.1),
dip -> pooled/dip_w (0.052, 0.4), period -> locscale/period_w (0.015, 0.3). Thresholds are higher than before
(hybrid Z ~120), so recovery is lower again. Zero tests above these thresholds (oos_check.py): step 0, flare 1,
dip 0, period 0, of 7,170, against 0.067 expected each. The one flare exceedance (Poisson p ~ 6%) is noted; FA
rates will be quoted from this check with their uncertainty.
These are provisional: the choice is redone on the final null once the last ~930 light curves arrive.
DataLink still returns 500 (probe every 15 min since 07:47 UTC).
Prepared, tested on the provisional null in a scratch folder (nothing written to results/):
- src/freeze.py: writes results/threshold.json (per kind: method, family, full calibration; git commit, UTC time,
  sha256 of null, leave-out null, eval and sample list) and results/search_sample.txt; refuses to overwrite.
- src/score.py inj: scores injections in their own kind's frozen family (tune check reproduces evaluate's recovery
  exactly: step 0.090, flare 0.037, dip 0.052, period 0.015).
- src/score.py real: real-date statistics normalised by the star's K wrong windows (as for injections); per kind the
  excess, the star-weighted tail probability p in the leave-out null and FAP = 1 - exp(-p N); stars ranked by their
  smallest p over kinds. Tested only on a WRONG-date window (window 7 of each star): 0 above threshold, best FAP 0.39.

## 2026-12-23 13:00-13:30 UTC: final null and frozen threshold (DataLink still down)
- DataLink 500 at every probe since 06:35 UTC (last 13:15). 932 light curves are still missing.
- They cannot change the search. All 932 have arrival windows 724-870 d wide. No star wider than 600 d has a
  scorable leave-out window (0 of 1,206 in parts 0-10). Geometry: a w > 720 d window plus 180 d buffers takes over
  half of the ~2,005 d span, so two wrong windows w + 180 d apart cannot both fit.
- Check: null part 11 on the 50 remaining on-disk stars (widths 720-724 d). 11 got a null; none has room.
- Merged null (data/null.npz): 35,183 stars with a null, 42,000 summary rows. data/null_loo.npz recomputed
  (--check 300 passed); parts 0-10 identical to the provisional leave-out null.
- evaluate.py (data/eval.json): same choice as provisional. step hybrid/step_w 0.090, flare hybrid/flare_w 0.037,
  dip pooled/dip_w 0.052, period locscale/period_w 0.015 (tune recovery), FA_cv 0.3/0.1/0.4/0.3.
- oos_check.py (data/oos.log): zero tests above threshold: step 0, flare 1, dip 0, period 0 of 7,170.
- FROZEN 13:27:25 UTC: results/threshold.json (git 0fede90), results/search_sample.txt. Search sample 26,665
  stars; 8,518 stars with a null dropped for no room. No real-date statistic has been computed yet.
- If the 932 arrive later they are downloaded for completeness only; they are not searchable.

## 2026-12-23 13:35 UTC: hidden injections (after freeze)
- inject_run.py run --set hidden: 1,200 injections, 439 s. 857 on searched hosts and scorable; 300 on hosts not in
  the search sample; 43 no_room_null.
- score.py inj (results/inj_hidden_scored.csv): detected step 0.083, flare 0.042, dip 0.047, period 0.005
  (tune: 0.090, 0.037, 0.052, 0.015). figs/efficiency_hidden.png and _table.md.
- Next: unblind the 26,665 searched stars.

## 2026-12-23 13:51-16:30 UTC: unblinding, vetting, report
- process.py unblind on results/search_sample.txt (26,665 stars, all status ok): 6,128 s with 4 workers.
  The first attempt was stopped after ~15 min and restarted with progress output, because it could have hit the
  1-hour cap on foreground-moved commands with no output written. No results were read from it.
- score.py real -> results/real_scored.csv.gz. Above threshold: 1 star (4614848355605277440, flare; FAP 0.18 for
  flare; ~0.5 over the four kinds). Counts below p: step 209/30/1 at 1e-2/1e-3/1e-4, flare 247/22/6, dip 292/22/0,
  period 11/2/0; chance 267/27/2.7. Real dates behave like wrong dates for step, flare and dip.
- Found after unblinding (not changed; reported in README): the period test is conservative at the real dates.
  - Raw period_w S has the same distribution at real dates, zero tests and wrong windows (99%: 91/93/94).
  - The locscale Z differs because of how each window is scaled. The real window uses the star's full 200-window
    null. Leave-out null windows and zero tests use fewer, clustered windows (median 75 admissible; zero tests also
    exclude the real window). Their scale is tiny more often (s < 0.05 for 24% of zero tests vs 6% of real-date
    stars), which fattens the null tail.
  - Hybrid (floored scale) and pooled are not affected: real, zero and null Z quantiles agree for step, flare, dip.
  - Consequence: the period test can't give false alarms, but it is less sensitive at the real dates than the
    injections (0.5%) indicate.
- Position check (scratch): the window centre's distance from the light-curve edges has the same distribution for
  real and wrong windows (median 0.28 of the span), so position is not the cause.
- src/vet_top.py on the 10 best (figs/candidates/, top_vetting.csv).
  - Ranks 1-7 and 10 have a Gaia source 0.2-0.72" away (dG 0.0-1.0) and multi-peak IPD in 21-80% of transits.
    Their G jumps of 41-96% (about the companion's flux) occur at fixed scan-angle ranges inside and outside the
    window, with BP/RP flat: blend/scan-angle artefacts.
  - Rank 8: 1.6% step on a 0.68" pair.
  - Rank 9: the only isolated star (G 19.4, 36 pc, NON_VARIABLE); a noise-level 'dip', FAP 0.96.
  - Added a colour check at the driving transits (BP/RP of the same rows). band_step (365-d medians) is the wrong
    check for flares.
  - The BP/RP panel now uses MAD-based limits, because faint red stars have BP near zero flux.
- Tail composition: multi-peak > 10% in 9 of the top 10, 41 of the top 100, 1.7% of all searched stars.
- No-signal-test rate scaled to the search: flare 1/7,170 -> ~3.7 (95% 0.1-21); others 0 -> < 11.1 (95%).
- README: verdict, funnel, method as run, hidden-half efficiency, top 5 with figures.
- DataLink still 500 (probe every 15 min). The 932 missing light curves are not searchable (windows > 720 d).
