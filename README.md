# SN 1987A SETI Ellipsoid × Gaia DR4 light curves

**Verdict (2026-12-23): no beacon-like signal found.** 26,665 stars were searched at their predicted SN 1987A arrival dates in Gaia DR4 photometry. One star crossed the pre-set threshold, about what chance alone predicts. It is an unresolved 0.3″ double whose G-band photometry jumps with Gaia's scan angle. No other star crossed, and the real dates as a whole look like random dates. The search can only see large, long-lasting changes; most small or short signals would have been missed (see detection rates).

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

- **59,147 stars** have their whole 1σ arrival window inside the DR4 span, RUWE < 1.4 and reliable G photometry.
- **42,902** of them could pass the light-curve cut below on geometry alone and were downloaded; 42,000 arrived. The other **932** were lost to a DataLink outage (HTTP 500 since 2026-12-23 06:35 UTC). All 932 have windows 724–870 days wide, which the method below cannot calibrate, so they would not have been searched anyway.
- **35,183** have at least 5 good transits on each side of their window and room for 200 random wrong-date windows of the same width. 5,126 failed the transit test, 1,556 had no room and 135 had too few points.
- **26,665 searched.** 8,518 more have no wrong-date window that can be checked independently of the others (see Method, step 2), so their false-alarm rate can't be measured. These are the widest windows: all of those wider than 600 days, 94% of those 400–600 days wide, 17% at 200–400 days, and almost none narrower (median 476 days). This was decided from geometry alone, before the real dates were opened.
- **The searched stars:** median window 147 days (5–95%: 23–352 d), median distance 318 pc (5–95%: 71–962 pc). 2,536 lie within 100 pc and 1,099 beyond 1 kpc. Gaia flags 8,561 as VARIABLE and 1,529 as POSSIBLE. They are kept, because a beacon could itself trip the flag, and checked at the vetting stage.
- No usable star lies within 3.2° of SN 1987A itself. There the required distances exceed about 20 kpc, and no parallax is precise enough.

![Sample: distance vs angle from SN 1987A](figs/sample_theta_distance.png)
![Sample: width of the 1σ arrival window](figs/sample_window_width.png)

## Method (fixed before the real dates were opened)

1. **Statistics:** four kinds of change are tested at each date in the window: a step in brightness, a dip, a flare, and a new periodicity. Each test has two forms. One measures noise from transit-to-transit scatter. The other also allows for the star's own slow variability.
2. **False alarms:** each star is tested at 200 random wrong dates with the same window width, kept at least 180 days from the real window.
   - The first check on 10,000 tests without any signal found that this in-sample null understated false alarms by 3–17×. Wrong-date windows overlap each other, and the real window never overlaps them.
   - **Fix:** each wrong-date window is scored only against that star's windows that don't overlap it, allowing for width plus 180 days. That reproduces how the real window is scored. Stars with no such window are not searched.
   - The threshold for each test is set so that about **0.25 false detections** are expected over the whole sample, so about one across the four tests.
3. **Fake signals:** 2,400 fakes (600 of each kind) were injected into real light curves at random dates, across a range of sizes and durations.
   - Half were set aside before anything was tuned.
   - The method and form for each kind of signal were chosen on the other half, by a rule written in advance (`src/evaluate.py`): the best recovery among options whose cross-validated false-alarm rate is no more than twice nominal.
   - Thresholds were then frozen in `results/threshold.json`, at 2026-12-23 13:27 UTC, git `e6db531`. Only after that were the set-aside fakes scored and the real dates opened.
4. **Vetting:** every top-ranked star is checked against:
   - Gaia's variability flags and classifications
   - the spurious-signal table (photometry correlated with scan angle)
   - crowding and image-shape indicators
   - Gaia sources within 60″
   - whether BP and RP change at the same transits as G
   - whether the same jump appears at the same scan angle outside the window
   - whether nearby stars change at the same time

A dress rehearsal on 300 Gaia DR3 light curves from a nearby field found and fixed nine problems before the DR4 run. It was used only for debugging, never for choosing thresholds. Details are in `NOTES.md`.

## Verdict, detection rates and top candidates

### What was found

At the frozen thresholds, **1 of 26,665 stars** crossed, in the flare test. That is consistent with chance: about one false detection was expected across the four tests. Its look-elsewhere false-alarm probability is 0.18 for the flare test alone and about 0.5 counting all four. Vetting shows it is an instrumental artefact (rank 1 below).

The real dates as a whole behave like random wrong dates. Number of stars below each p-value:

| Test | p < 0.01 | p < 0.001 | p < 0.0001 | Above threshold |
|---|---:|---:|---:|---:|
| Step | 209 | 30 | 1 | 0 |
| Flare | 247 | 22 | 6 | 1 |
| Dip | 292 | 22 | 0 | 0 |
| Periodicity | 11 | 2 | 0 | 0 |
| *Expected by chance* | *267* | *27* | *2.7* | *0.25* |

- **Flare:** the small excess at p < 10⁻⁴ (6 against 2.7) consists entirely of close doubles, ranks 1–6 below.
- **Periodicity:** this test is conservative at the real dates, a limit noticed only after unblinding.
  - The raw statistic is distributed the same at real and wrong dates.
  - But each wrong-date window is scaled against fewer, more clustered comparison windows than the real window is (median 75 against 200). Its scale is then often tiny, which inflates the tail of the null.
  - So the periodicity test cannot produce false alarms, but at the real dates it is even less sensitive than the fake signals below suggest. The other three tests use a floor on the scale, and their real-date, wrong-date and no-signal distributions agree.

**Measured false-alarm rate:**
- **No-signal tests:** in 10,000 tests on real light curves at random dates (7,170 on searched stars), the frozen thresholds were crossed once (flare) and never in the other three tests.
- **Scaled to the full search:** that gives about 4 flare false alarms (95% range 0.1–21) and fewer than about 11 (95%) for each other test. 7,170 tests are too few to confirm a rate as low as 0.25 directly.
- **Supporting evidence:** the same tests agree with the null at the 1%, 0.1% and 0.01% levels, from which the threshold extrapolates. The real-date counts in the table above also match chance.

### Detection rate vs. signal size and duration (hidden half of the fakes)

Scored only after the thresholds were frozen: 857 fakes on searched stars, with sizes drawn log-uniformly over the ranges shown.

| Test | Hidden half | Tuning half |
|---|---:|---:|
| Step | 8.3% | 9.0% |
| Flare | 4.2% | 3.7% |
| Dip | 4.7% | 5.2% |
| Periodicity | 0.5% | 1.5% |

![Detection rate vs. signal size](figs/efficiency_hidden.png)

What the search can and can't see:
- **Steps:** caught 37% of the time at 8–29% of the star's flux, 10% at 2–8%, never below 2%.
- **Flares:** 31–99% brightenings lasting over a month are caught 75% of the time (6 of 8). Flares lasting under a day are never caught.
- **Dips:** 18–49% deep and over 100 days long are caught (2 of 2). At 6–18% deep, a quarter are caught. Dips shorter than 3 days are never caught (0 of 92).
- **New periodicities:** essentially undetectable (1 of 5 at 4–10% semi-amplitude lasting over 600 days, otherwise none).

Gaia measured each searched star only about 80 times (5–95%: 70–110) in 5.5 years, so any change shorter than the gaps between transits is easily missed. Full table: `figs/efficiency_hidden_table.md`.

### The five best candidates

Ranked by their smallest p-value over the four tests. All five fail, on significance and on vetting.

| Rank | Gaia DR4 source_id | Test | FAP | Dist (pc) | G | Change seen | Nearest Gaia source | Verdict |
|---:|---:|:---|---:|---:|---:|:---|:---|:---|
| 1 | 4614848355605277440 | flare | 0.18 | 293 | 10.5 | G +87%, BP/RP −1% | 0.32″, ΔG +0.10 | Fail: double, scan angle |
| 2 | 4634131556172437760 | flare | 0.39 | 286 | 12.4 | G +86%, BP/RP 0% | 0.33″, ΔG +0.09 | Fail: double, scan angle |
| 3 | 4783452725646003712 | flare | 0.70 | 185 | 11.7 | G +96%, BP/RP −1% | 0.31″, ΔG 0.00 | Fail: double, scan angle |
| 4 | 4618675618142749440 | flare | 0.79 | 243 | 16.2 | G +72%, BP −15%, RP −1% | 0.72″, ΔG +0.25 | Fail: double, scan angle |
| 5 | 4695295189002159488 | flare | 0.82 | 236 | 16.7 | G +68%, BP −5%, RP −2% | 0.72″, ΔG +0.32 | Fail: double, scan angle |

All five share one signature:
- **A close companion:** each star has a Gaia neighbour within 0.3–0.7″, nearly as bright. Gaia saw multiple image peaks in 21–80% of transits.
- **G-only jumps:** G jumps by 70–100%, close to the companion's flux. That happens only when Gaia scans the pair at particular angles, inside and outside the arrival window alike. At those angles the G measurement includes the companion's light.
- **No change in BP or RP:** their wider windows always include both stars, so they stay flat.

A real brightening would show in all three bands and would not depend on scan angle. Each star in detail:

1. **4614848355605277440**, the only star above threshold. The +87% G readings all fall at scan angles 140–170° (2015 and 2018–2020); every other angle is flat. Gaia's spurious-signal table gives it a scan-angle significance of 24.
   ![Rank 1](figs/candidates/rank1_4614848355605277440.png)
2. **4634131556172437760:** the same jump at scan angles 55–105°, on six dates outside the window.
   ![Rank 2](figs/candidates/rank2_4634131556172437760.png)
3. **4783452725646003712:** an equal-brightness 0.31″ pair. The high state at scan angles 25–85° appears throughout 2016–2019. The flagged transit is the first one after the window.
   ![Rank 3](figs/candidates/rank3_4783452725646003712.png)
4. **4618675618142749440:** jumps at scan angles 25–47°, also outside the window (2016.0, 2017.6, 2017.9).
   ![Rank 4](figs/candidates/rank4_4618675618142749440.png)
5. **4695295189002159488:** jumps at scan angles 105–125°, also in 2017 and 2018 outside the 1σ window.
   ![Rank 5](figs/candidates/rank5_4695295189002159488.png)

Ranks 6–10, with figures in `figs/candidates/` and all vetting numbers in `figs/candidates/top_vetting.csv`:
- **Ranks 6, 7 and 10:** the same double-star pattern.
- **Rank 8:** a 1.6% step on a 0.68″ pair.
- **Rank 9:** the only isolated star (no Gaia source within 29″, no scan-angle signal). Its "dip" is a few scattered transits at G = 19.4, with a false-alarm probability of 0.96.

In the whole tail of the search, 9 of the top 10 stars and 41 of the top 100 show multiple image peaks in over 10% of transits, against 1.7% of all searched stars. **Close doubles, not beacons, set the limit of a Gaia photometric search like this.**

Per-star results for all 26,665 stars: `results/real_scored.csv.gz`.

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
