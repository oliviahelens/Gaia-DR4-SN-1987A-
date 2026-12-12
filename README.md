# SN 1987A SETI Ellipsoid × Gaia DR4 light curves

**Status (2026-12-12): the search has not run yet.** Everything up to the light-curve download is done and checked. The ESA archive's DataLink service, the only source of DR4 per-star epoch photometry, has returned HTTP 500 on every request since this work began. The verdict, detection rates and candidates below will be filled in once the light curves can be downloaded. Nothing in the method will change after that point.

## The idea

A civilization that saw SN 1987A could send a beacon timed to it. Earth would then receive the signal on a date that depends only on the star's distance and its angle from the supernova on the sky. Gaia DR4 photometry covers 2014-07-25 to 2020-01-20. For every star whose predicted date falls inside that span, we ask whether the light curve changes at that date more than it does at random dates.

## Prior work

A web search on 2026-12-12 found no SN 1987A ellipsoid search using DR4. The `LEDGER.md` and `RESULTS.md` files in [CharlesCNorton/seti-tools](https://github.com/CharlesCNorton/seti-tools) list ellipsoid searches for other events, all using TESS data, and none for SN 1987A or with Gaia DR4. Earlier SN 1987A work: Davenport et al. 2022 (geometry, 100 pc), Nilipour et al. 2023 (DR3 variables) and Cabrales et al. 2024 (32 TESS stars).

## Geometry check (reproducing Davenport et al. 2022)

We used the Gaia Catalogue of Nearby Stars (GCNS) on the date the paper was written:

| | This work | Davenport et al. 2022 |
|---|---:|---:|
| Have seen SN 1987A | 192,489 | 192,489 |
| Have not yet seen it | 138,823 | 138,823 |
| Inside the ellipsoid | 25,816 | 25,817 |
| Within 0.1 ly of the surface | 134 | 134 |
| Average crossing rate | 732 / yr | 734 / yr |

The geometry is reproduced (`src/reproduce_davenport.py`).

## Stars searched

The predicted date carries the full parallax uncertainty. Each star's distance probability comes from its bias-corrected parallax, with the error inflated by a factor of 1.2 plus 0.006 mas added in quadrature, under an exponentially-decreasing-density prior. The arrival window is the 16th–84th percentile range of the predicted date. The search is not limited to 100 pc: the whole DR4 source catalogue was scanned in sky tiles. That scan found 854,659 stars with precise parallaxes (S/N > 8) and delays in a relevant range.

- **59,147 stars** have their whole 1σ arrival window inside the DR4 span, RUWE < 1.4 and reliable G photometry. Median distance is about 450 pc (5–95%: 95–1,440 pc), and the median window is 333 days wide.
- All 59,147 have DR4 epoch photometry. A last cut, requiring the window to lie inside each star's own first-to-last observation, will be made after download.
- No usable star lies within 3.2° of SN 1987A itself. There the required distances exceed about 20 kpc, and no parallax is precise enough.

![Sample: distance vs angle from SN 1987A](figs/sample_theta_distance.png)
![Sample: width of the 1σ arrival window](figs/sample_window_width.png)

## Method (fixed before any DR4 light curve is seen)

1. **Statistics:** four kinds of change are tested at each date in the window: a step in brightness, a dip, a flare, and a new periodicity. Each test has two forms. One measures noise from transit-to-transit scatter. The other also allows for the star's own slow variability.
2. **False alarms:** each star is tested at 200 random dates of the same window width. These dates are kept at least 180 days away from the real window. The threshold for each test is set so that about 0.25 false detections are expected over the whole sample.
3. **Fake signals:** 2,400 fakes (600 of each kind) are injected into real light curves, covering a range of sizes and durations. Half are set aside before anything is tuned. The method and form used for each kind of signal are chosen on the other half, by a rule written down in advance (`src/evaluate.py`). The rule picks the best recovery among options whose cross-validated false-alarm rate is no more than twice nominal. Thresholds are then frozen (`results/threshold.json`). Only after that are the set-aside fakes scored and the real dates opened.
4. **Vetting:** every detection is checked against:
   - Gaia's variability flags and classifications
   - the spurious-signal table (photometry correlated with scan angle)
   - crowding and image-shape indicators
   - neighbours within 60″
   - BP/RP agreement
   - whether nearby stars change at the same time, and whether the change lines up with scan angle

   These flags were downloaded in advance for all 59,147 stars.

A dress rehearsal on 300 Gaia DR3 light curves from a nearby field found and fixed nine problems before the DR4 run. The DR3 rehearsal was used only for debugging, never for choosing thresholds. Details are in `NOTES.md`.

## Verdict, detection rates and top candidates

*Pending DR4 light curves.*

## Stars whose dates fall in 2027–2035 (for radio follow-up)

**179,657 stars** have a median arrival date from 2027 through 2035 (RUWE < 1.4). Of these, **22,706** have a 1σ date uncertainty of ±0.25 yr or less. The list is ranked by distance among those 22,706, because a radio transmitter-power limit scales as distance squared. The other stars follow, also ranked by distance.

- Full list: `results/radio_2027_2035.csv.gz`
- Top 1,000: `results/radio_2027_2035_top1000.csv`

Most of the nearest stars lie roughly opposite the LMC on the sky. There the delay is about twice the star's distance in light years, so even nearby stars arrive now. Hipparcos numbers come from Gaia DR3's Hipparcos cross-match.

The top 25:

| Rank | Gaia DR4 source_id | Name | Dist (pc) | G | Arrival (median) | ±1σ (d) | DR4 var. flag |
|---:|---:|:---|---:|---:|:---|---:|:---|
| 1 | 1638979384378696704 | | 6.21 | 13.80 | 2027-08-23 | 1.0 | POSSIBLE |
| 2 | 1428427236986209024 | HIP 80459 | 6.48 | 9.17 | 2028-06-24 | 1.0 | POSSIBLE |
| 3 | 2195886971653527168 | HIP 103096 | 7.04 | 7.79 | 2031-07-21 | 1.4 | NON_VARIABLE |
| 4 | 999747822484300800 | | 7.73 | 10.45 | 2028-03-19 | 1.5 | VARIABLE |
| 5 | 786834302080370304 | | 8.04 | 11.70 | 2032-02-23 | 1.5 | VARIABLE |
| 6 | 1954170404122975232 | | 8.10 | 19.74 | 2032-09-19 | 37.8 | NON_VARIABLE |
| 7 | 4550763526539955712 | HIP 86287 | 8.16 | 8.78 | 2030-08-17 | 1.6 | NON_VARIABLE |
| 8 | 2879455480942629248 | | 8.35 | 11.19 | 2029-04-23 | 1.6 | VARIABLE |
| 9 | 1534011998572555776 | HIP 61317 (β CVn) | 8.46 | 4.10 | 2033-08-20 | 6.3 | NON_VARIABLE |
| 10 | 1165479168642900992 | | 8.61 | 13.10 | 2027-11-30 | 1.9 | VARIABLE |
| 11 | 4031586157514097024 | HIP 57802 | 8.76 | 8.89 | 2031-09-21 | 1.7 | VARIABLE |
| 12 | 4519789081415296128 | HIP 93899 | 8.83 | 9.84 | 2034-04-29 | 1.8 | NON_VARIABLE |
| 13 | 4519789321942643072 | HIP 93873 | 8.83 | 9.85 | 2034-05-02 | 1.8 | POSSIBLE |
| 14 | 922225002820369152 | HIP 38956 | 8.85 | 10.70 | 2027-08-02 | 1.9 | VARIABLE |
| 15 | 954697944875755136 | | 9.10 | 18.75 | 2030-06-05 | 26.5 | VARIABLE |
| 16 | 1893189736896880640 | HIP 108706 | 9.10 | 10.66 | 2033-09-09 | 2.1 | VARIABLE |
| 17 | 1460229442589223424 | HIP 64394 (β Com) | 9.16 | 4.10 | 2033-12-04 | 8.6 | VARIABLE |
| 18 | 4034171629042489088 | HIP 57939 (Groombridge 1830) | 9.17 | 6.22 | 2034-10-20 | 1.8 | NON_VARIABLE |
| 19 | 4371611781971072768 | | 9.21 | 18.29 | 2027-08-31 | 20.1 | NON_VARIABLE |
| 20 | 1227133699053734528 | | 9.30 | 18.27 | 2030-12-18 | 21.6 | VARIABLE |
| 21 | 4485574134969389312 | | 9.35 | 18.61 | 2034-12-01 | 23.1 | VARIABLE |
| 22 | 3727748630418952320 | | 9.36 | 11.08 | 2030-01-16 | 2.2 | VARIABLE |
| 23 | 1810616448010879488 | | 9.53 | 11.86 | 2033-04-27 | 2.1 | VARIABLE |
| 24 | 970354749937140736 | | 9.54 | 12.70 | 2033-06-11 | 1.9 | VARIABLE |
| 25 | 4025850731201819392 | HIP 56997 (61 UMa) | 9.57 | 5.13 | 2034-12-22 | 5.5 | VARIABLE |

Caveats:
- The dates assume the beacon was sent the moment the sender saw the supernova.
- The supernova's distance (51.4 ± 1.2 kpc) is included in the uncertainty. It matters little for stars far from the LMC on the sky.
- DR4 parallax errors are a documented known issue. The 1.2× inflation is a judgement call, not a measured value.
- Close pairs such as ranks 12–13 share a date to within a few days.
