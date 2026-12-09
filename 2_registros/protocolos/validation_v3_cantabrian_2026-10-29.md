# Validation v3, the Cantabrian estuaries: design of 2026-10-29, before any window is computed

The first author refocused the validation on 2026-10-29: Spanish Cantabrian estuaries, PNOA LiDAR as the elevation
truth, and windows centred on the LiDAR flight. This file fixes the design before any number exists; the git history
dates it. Every constant is fixed here; none is chosen per site or by looking at the truth. The Dutch validation
(notebooks 01 and 05 on Westerschelde, Wadden, Ems) is kept as it is, as a supplementary set.

## Sites and truth

The truth files are those the second author (F. García-González) listed on 2026-10-29, used unless he states that
the flight was at high water:

| site | coverage | product, sheets | his note | use |
|---|---|---|---|---|
| Villaviciosa | 2nd, 2020 | MDT02 ETRS89 HU30 0015-3, 0030-1 | low water | truth |
| Mundaka (Urdaibai) | 2nd, 2020 | MDT02 ETRS89 HU30 0038-3, 0038-4 | very good low water on the right bank, noise on the left bank | truth |
| Mundaka (Urdaibai) | 3rd, 2023 | MDT50CM ETRS89 H30 0038 4-5, 4-6, 4-7, 5-5, 5-6, 5-7, 5-8, 6-8; 0062 5-1 | good low water | truth |
| Foz | 2nd, 2020 | MDT02 ETRS89 HU29 0009-4 | low water, a composite of two flights at different low waters | truth |
| Eo | 2nd, 2020 | MDT02 ETRS89 HU29 0010-3, 0010-4, 0025-1 | low water tending to mid tide | truth |
| Santander | 2nd 2020, 3rd 2023 | none | high water, no useful data | maps only |
| Santoña | 2nd 2020, 3rd 2023 | none | high water | maps only |

**Truth date.** The flight month is not known yet. Provisional truth date: 15 July of the coverage year (2020-07-15,
2023-07-15), the middle of the summer when the flights are scheduled (the second author's rule). When the CNIG
metadata give the flight dates, they replace it in a dated amendment written before the windows are recomputed.

**Truth processing** (`experiments/benchmark/truth.py`, `pnoa_ground` and `aggregate_ground`, unchanged): the sheets
of a site and coverage are mosaicked; water at flight time is masked (4-connected patches of at least 50 cells whose
values round to the same mm; and, when a flight time is known, every cell below the flight-time water level + 0.15 m);
the remaining ground cells are averaged to the site's 10 m Sentinel-2 grid. Mundaka's two coverages are two truths,
each with its own windows. The heights are orthometric (REDNAP); the levels are the boundary's (EOT20 with the site's
gauges), so a datum offset common to every method may appear as bias: the centred RMSE does not see it, and the bias is
reported as it is.

## Windows

For each n in (20, 40, 60, 80, 100, 120), the window is the n screened scenes nearest in time to the truth date d
(sorted by |t - d|, ties by the earlier t): the smallest window [d - T, d + T] symmetric in time that holds n scenes.
Its half-width T and the scenes before and after d are reported. A window is computed only if the cube covers
[d - T, d + T] entirely; otherwise it is not reachable.

## The pixels scored

As in the n-tables (the production extraction's pixels; the truth inside the no-delay product's range +- 0.25 m;
a larger F is the seeded 200,000-pixel subsample), and in addition, the first author's request: **a pixel is scored
only when neither class dominates its record in the window**: its wet share f = wet looks / clear looks (wet = clear and
NDWI > 0) satisfies 0.10 <= f <= 0.90. The same pixels for every method. The sensitivity is reported: the scores at
q = 0, 0.05, 0.10, 0.15 and 0.20 (0.10 <= f <= 0.90 being q = 0.10).

## Methods

The ten of the n-tables (MAREA, MAREA-0, NIDEM, DEA, LT2D, F2T, Tseng, SE, CXR, WDB), MAREA-B, MAREA-BL and V15s
(MAREA-S with the smoothed delay, the one-model MAREA of the variants addendum), as notebook 01 and notebook 05 run
them, with the site's production configuration (screening, clear mask SCL 4-7, NDWI, the boundary).

## Outputs

1. Per site, truth and n: RMSE, bias = median(p - t) and centred RMSE, on each method's pixels and on the pixels common
   to all; tables as the short report's, and error curves against n in one figure.
2. Per site and method, a map of the per-pixel error p - t on the 10 m grid (diverging colour scale, the same limits for
   every method of a site), at n = 100 and at the smallest n, with the decomposition of the mean squared error
   (offset, relief, scatter) of each method.
3. The class-dominance sensitivity: the scores against q.

## Judging

Descriptive, per site and n, against the best of the eight other methods; the variants against MAREA (V0) with the
rule of the variants files. Santander and Santoña get elevation maps without scores.

## Amendments

- 2026-10-29, before any computation: the water-patch rule is an area, the one the MDT02 rule implies: 4-connected
  patches of at least 200 m2 whose values round to the same mm (50 cells at 2 m, 800 cells at 0.5 m for MDT50CM).
- 2026-10-30, before any computation: the cubes. Villaviciosa: the production 10-year cube (2016-2025, the 915 x 915 px
  frame of every Villaviciosa product). Urdaibai, Foz and Eo: B03, B08 and SCL at 10 m, the netCDF process of the
  existing cubes, one job per year (`experiments/download_cube_v3.py`), on lon/lat boxes drawn from the head of the
  tide to the open sea with the sea on the north edge (its `BOXES`: Urdaibai 2.735-2.625 W, 43.300-43.435 N; Foz
  7.300-7.215 W, 43.525-43.600 N; Eo 7.095-6.985 W, 43.440-43.580 N), wider than the registry polygons, which leave
  Gernika out at Urdaibai and do not exist for the Eo. Years 2017-2025 at Urdaibai, 2017-2023 at Foz and Eo, fetched
  nearest the truths first; a window the cube does not cover stays not reachable, as above.
- 2026-10-30, before any computation: the truth years. The CNIG page of each of the 17 files (`detalleArchivo?sec=`,
  read one by one on 2026-10-30) gives its year, and three are not the coverage years of the second author's e-mail:
  Villaviciosa 2020 (0015-3, 0030-1) and Eo 2020 (0010-3, 0010-4, 0025-1) as written, but Foz **2016** (0009-4), Mundaka
  2nd coverage **2017** (0038-3, 0038-4) and Mundaka 3rd coverage **2024** (all nine MDT50CM sheets). The provisional
  truth dates are 15 July of those years: 2020-07-15 (Villaviciosa, Eo), 2016-07-15 (Foz), 2017-07-15 and 2024-07-15
  (Mundaka). Sentinel-2 L2A starts in July 2015 on the Copernicus Data Space (its catalogue holds ~20 scenes over each
  site in 2015, ~65 in 2016 and ~125 a year from 2017), so the larger windows of Foz and of Mundaka 2017 will not be
  reachable, and are reported as such. The years downloaded follow, replacing those of the amendment above: Urdaibai
  2015-2019 and 2022-2026 (2026 up to the download date), Foz 2015-2019, Eo 2017-2023.
- 2026-11-03, before any window is computed (the cubes were downloaded on 2026-11-01, 305 credits): the cubes and
  their production. One cube per truth, holding only the years around it, so that no window spans a gap: Urdaibai
  2015-2019 (truth 2017) and 2022-2026 (truth 2024; 2026 up to 2026-10-31), Foz 2015-2019, Eo 2017-2023; Villaviciosa
  its 10-year cube. Each new cube's production is Ferrol's (`notebooks/validation/v3_production_site.ipynb`, built
  from the code of `tide_boundary_comparison_ferrol.ipynb`, its sections 0-8 and its products): NDWI > 0, the
  transition-zone cloud screening, EOT20 + the nearest IOC gauge (Bilbao3 for Urdaibai, Ferrol2 for Foz and the Eo;
  none held out, as no gauge lies inside these estuaries), the sea on the north edge, the download box as the AOI, a
  lag-fit record of at least 40 scenes. Villaviciosa keeps its production (EOT20 at the AOI centroid, no gauge). Each
  truth is built on its cube's grid. Keys and paths: `experiments/v3/sites.py`.
- 2026-11-03, before any map is made: Santander and Santoña (maps only, their LiDAR flown at high water). Their cubes
  are 2023-2025 (the production period of the other sites' products, as no truth date centres them), B03, B08 and
  SCL on the registry boxes (`download_cube_v3.py`, `BOXES` None: the registry polygon's box), and their production
  is the new sites' (EOT20 + the nearest IOC gauge, the box as the AOI). The maps are the elevations of the design's
  methods on the window of the 100 screened scenes nearest 2024-07-15, the middle of the period; no score.
- 2026-11-03, on the first author's request after the Foz windows came out (only n = 20 reachable: the archive starts
  in July 2015, a year before its truth): a window the cube cannot hold symmetric about the truth date d is centred
  at the nearest date c that lets it fit, the days d + 1, d - 1, d + 2, ... (the later first), with d still inside
  [c - T, c + T] (`experiments/v3/windows.py`, `fitting_window`). A window reachable about d does not move; a moved
  one is reported with its centre and its shift c - d. It applies to every truth (Foz; Mundaka 2017 at the archive's
  start and Mundaka 2024 at the cube's end, where they need it).
- 2026-11-03, before Santander's map is made: a maps-only cube that holds fewer screened scenes than 100 gets its map
  at the largest n of NS it holds. Santander's 2023-2025 cube holds 51 (the transition-zone screening over its large
  box): its map is at n = 40. Santoña's stays at n = 100.
- 2026-11-04, before either variant is computed on these sites (their Dutch results of 2026-10-28 were known; V0, the
  rivals and MAREA-B on these sites too): V4 (MAREA-H) and V14 (MAREA-B + Otsu), on the first author's request, as
  `experiments/variants_addendum_2026-10-28.md` defines them, no definition changed.
  - **Computed.** Notebook 05 with the method list of the v3 run plus V4, V4-0 and V14 on every wet/dry estimator v3
    computes (MAREA-B, MAREA-BL, LT2D, sampled exceedance, the wet/dry bracket; MAREA-M is not a v3 method, so
    V14's MAREA-M is not run), in a folder of its own (`results/v3_variants`), so the report's inputs do not change.
    The variants stay out of the report; they are judged in the research notebook `v3_variants`, which also checks that
    everything the two runs share is the same, bit for bit.
  - **The rule, read for v3.** The addendum's: "both RMSE and centred RMSE decrease at two of the three sites or more
    and no site gets worse by more than 0.02 m in either", on V0, with the block bootstrap as declared there. v3 has
    other windows and other sites, so:
    * the windows judged are n = 120, 100 and 80, the nearest to the confirmatory 125, 100 and 75; n = 20, 40 and 60
      are reported and not judged. A window a truth cannot reach (the Eo at n = 120) does not count for that truth;
    * a site is a truth: Villaviciosa 2020, Eo 2020, Foz 2016, Mundaka 2017, Mundaka 2024. "Two of the three or more"
      is the same majority here: three truths or more, at every window, also where only four reach it;
    * at one truth and window, "decrease" is d RMSE < 0 and d centred RMSE < 0 together (the same truth for both), and
      "worse" is d RMSE > 0.02 m or d centred RMSE > 0.02 m, with d the paired difference variant - V0 on the pixels both
      have (`v13.block_bootstrap`, `<truth>_bootstrap.csv`), on the point estimates; the 95 % intervals are reported
      and do not decide;
    * a variant meets the rule when, at each of the three windows, it decreases at three truths or more and is worse
      at none. Each window's result is reported as well.
    Mundaka counts twice: its two truths share the estuary, not the images (2015-2019 and 2022-2026). The verdict is
    also given, as a sensitivity that does not change it, without Mundaka 2024, whose survey disagrees with 2017's
    (notebook `v3_method_comparison`); there the majority is three of the remaining four, and three of three at n = 120.
  - **The two questions asked, not part of the rule.** Scored on the common pixels of the report's methods and of the
    variants compared, with the decomposition of `pyintertidal.accuracy`: does V4 lower V0's scatter² without raising its
    mean error² (the midpoint read-off kept); does V14 raise MAREA-B's mean error towards 0 where it reads low without
    raising its scatter².
  - **Also reported, not part of the rule, as the addendum says.** Each variant against MAREA-B and against the best of
    the eight other methods, on the common pixels and on the error-coverage curves of V13; V14 on each rival against
    that rival; the pixels each variant gives up; the Otsu thresholds and the scenes that fell back to 0.
  - Adoption stays the first author's decision, whatever the rule says.
- 2026-11-05, after the variants' results, with the rule and its verdict as they stood: how the run went and what its reading
  adds. A wiring check at n = 20 (not judged) on Foz and Villaviciosa ran before the full run (`results/v3_variants_pilot`). Foz's
  kernel died at start on a port already taken, before any cell ran, and Foz was run again on the same commit. Almost every pixel
  of V4 reaches the cap of 20 refits, because the stop asks for a fit that repeats bit for bit: V4 is run again with a cap of 60
  (`NB_HUBER_ITER`, `results/v3_variants_h60`) as a check of the verdict, not as another variant. The notebook also reports, deciding
  nothing: MAREA-H and MAREA-B + Otsu as primary and the rest as secondary; the windows not judged; the counts at two thirds of
  the truths and with Mundaka as one estuary; the rule on each product's own pixels and on the common pixels; the size of the
  decreases; centred RMSE against the spread of the error; and the two questions on all the pixels both variants have. These
  follow a review of the comparison made without seeing the variants' outputs.
- 2026-11-05, before these windows are computed, on the first author's request: the report's error curves (RMSE and bias
  against n) also show n = 15, 10 and 5. Same definition as the other windows (the n screened scenes nearest the truth date,
  moved only if the cube cannot hold them), the same class mask (q = 0.10), the same methods with their own rules unchanged,
  so a method that cannot run in so few scenes leaves a gap: MAREA keeps its guard of at least 8 clear looks per pixel, which
  gives no value at n = 5. Computed by notebook 05 in a folder of their own (`NB_NS=15,10,5`, `results/v3_nb05_small`), so the
  inputs for n >= 20 do not change. The tables, maps and every other figure stay at n >= 20.
- 2026-11-05, after those windows were computed: how the run went. The first run (19ca54a) failed at all five truths in the
  notebook's uncertainty-map cell, which expected MAREA at n = 5. The notebook now skips that map where MAREA has no value
  (7050b53) and the run was repeated from the start: nothing left from the failed run, the same estimates. A review of the
  report against the raw arrays found the new points right and some of the text wrong or short once these windows are shown, and
  the text now says it: the delays' maximum and the counts of windows hold from n = 20; the pixels scored change with n, so the
  height of a point at n = 5 is not compared along its curve; how far in time the small windows reach; CXR's nearly flat maps;
  MAREA's coverage at the Eo; and the points off the scale, which are in no table.
- 2026-11-05 (written and committed on 2026-11-09, before computing), on the first author's request ("elimina estas
  restricciones para poder hacerlo con esos n"): at n = 15, 10 and 5 every method runs without the minimum of images that
  left it without a point. MAREA: no minimum of clear looks per pixel (`invert_series` `min_obs` 0, was 8) and none in its
  delay fit (`m2a_rasch` `min_looks` 0, was 6, which at n = 5 left every lag at 0); its amplitude guards stay. NIDEM: a
  tidal interval with no scene is dropped and the method runs on the K that hold one (`waterline_contour.nidem_sparse`);
  a pixel with no observation in one of them gets the surface's value where its other intervals show it both wet and dry,
  the rule R in 1..K - 1 where it has them all. LT2D: no minimum of images (`min_scenes` 0, was 27). CXR: a tide bin with
  one image is used (`min_images` 1, was 3). DEA: no minimum of observations per moving window (`min_count` 0, was more
  than 5). Every other rule stays (MAREA's amplitudes, LT2D's MSR and range, DEA's frequency and correlation filters,
  NIDEM's confidence filter), and so do the windows, the class mask and the pixels. These are not the published methods
  at these n, and the report says so. Notebook 05 with `NB_NO_LIMITS=1` (the strict functions of notebook 01 unchanged),
  run by `run_v3_small_nolimits_on_server.sh` into `results/v3_nb05_nolimits`; the report's curves take n = 15, 10 and 5
  from there, and nothing from n = 20 changes. As a check, not shown in the report, n = 20 and 40 the same way into
  `results/v3_nb05_nolimits_check`, to tell the first author what lifting the limits does where they also leave gaps.
- 2026-11-09, after the run without the minimums (`results/v3_nb05_nolimits`, every truth ok): every method gives a value at
  n = 15, 10 and 5; the report's curves take those windows from there, on a shaded band, with each method's line broken where
  it gives no value (NIDEM and LT2D at n = 20 under their own rules). The same day, on the first author's request, notebook
  `v3_window_tide_levels` redraws `intertidal.visualization.plot_tide_distribution` for the windows n = 5, 10 and 20 of
  every truth (the scenes' production levels against the level every 10 min over the cube period); exploratory, nothing
  in it is judged.
- 2026-11-09, before computing, on the first author's decision: Urdaibai's overpass file gives 2019-02-16 the instant
  22:26:01 UTC, impossible for Sentinel-2. The catalogue search returned first a product of tile 01MAV (UTM zone 1, by the
  antimeridian) whose footprint wrongly crossed the box, and the downloader kept the first product of the day; the scene of
  the cube is Sentinel-2B's at 11:11:29 UTC (relative orbit 137, tiles 30TWP and 30TWN). Every method of the Mundaka 2017
  windows n = 100 and 120, the only ones holding that scene, read its level at the wrong instant. The correction is listed in
  `configs/overpass_corrections.json` with its source and applied when the file is read (`pyintertidal.overpass.load_overpass`,
  used by notebook 05 and by the truth loader); the downloader's file stays as it is, and the catalogue search now ignores
  tiles from far UTM zones. Notebook 05 runs Mundaka 2017 again, every window, into `results/v3_nb05_overpassfix`: the windows
  n <= 80 do not hold the scene and must come out bit for bit as in `results/v3_nb05` (the check); the report then takes
  Mundaka 2017 from there. Not recomputed here: the production of Mundaka 2017 (`products_v3_urdaibai_2017_10m`), whose record
  also holds the scene at the wrong instant and whose no-delay product sets the range of the scored pixels F (not checked);
  the variants of the 2026-11-04 amendment; the search notebook. Only one such instant was found in the overpass files of all
  the sites (Cantabrian, Dutch, Santander, Santoña).
- 2026-11-09, after the review of the run without the minimums: what was lifted, exactly. Of the report's methods only MAREA,
  NIDEM, DEA, LT2D and CXR had a minimum of images, and only theirs was lifted (with MAREA, its diagnostics MAREA-0 and MAREA
  without delay); F2T, Tseng, SE and WDB have none and their small-window results are the strict run's, bit for bit. MAREA-B,
  MAREA-BL and V15s keep their minimums (8 clear looks; 6 for V15s), so they give no value at n = 5 and lose the pixels below
  them at n = 10 and 15; none of them is in the report. NIDEM's sparse version also drops the per-pixel rule, as the amendment
  of 2026-11-05 says: that gives NIDEM 0.4-33 % of its values in these windows and moves its RMSE by up to 0.11 m, and the
  report now says so. The report breaks the five methods' lines at the band's edge, where their rules change.
- 2026-11-09, before computing, on the first author's request ("te pediria que ajustases el datum que se usa al de
  referencia de alicante, que es el del lidar, por lo menos para la validacion"): the datum.
  - **The problem.** The truths are PNOA heights on NMMA (REDNAP, with EGM08-REDNAP). Every method's elevation is
    on the zero of the water level instead. That zero is about the local mean sea level at the scenes (EOT20's mean
    surface and, at the gauge truths, half the gauge's median), not a levelling datum.
  - **The rule.** The scores are recomputed with both sides on NMMA: z_NMMA = z_level + C. There is one constant C
    per truth, the same for every method and window.
  - **C at the gauge truths.** C is the median over the truth's windows (n = 5 to 120) of the mean zero of the
    level at the window's scenes (`experiments/v3/datum_nmma.py`):
    - zero_k = Z0 + 0.5 D_k + 0.5 med where the gauge reads, and Z0 + D_k where it does not;
    - Z0 is the height of CERO REDMAR above NMMA, from the REDMAR datum sheets tied to REDNAP: Bilbao3 −2.063 m,
      Ferrol2 −1.880 m;
    - D_k is the 25-hour mean of gauge − EOT20 around the scene;
    - med is the gauge median the boundary subtracts. Notebook 05 asserts at run time that it is the one used.
  - **C at Villaviciosa.** Its level is EOT20 alone, and its gauge, Gijón2, has only a 1998 tie. C is 0.288 m, the
    REDNAP-tied mean sea level of 2011 on this coast (Ferrol2, A Coruña, Bilbao3), plus Ferrol2's non-tidal level at
    the windows' scenes against its 2011 mean.
  - **Expected values.** About +0.31 m (Foz), +0.32 (Eo), +0.35 (Mundaka 2017), +0.38 (Mundaka 2024) and +0.34
    (Villaviciosa). The 1-sigma uncertainty is 4 to 6 cm, mostly from EGM08-REDNAP (3.8 cm). The windows' zeros of a
    truth differ by about 1 cm, hence one constant per truth.
  - **Notebook 05** subtracts C from the truth (`NB_DATUM`). Both sides then sit on the level's zero, and the range
    filter F becomes consistent: it compared the NMMA truth with the production's range on the level's zero.
    Estimates, windows, class masks and methods are unchanged.
  - **Runs.** `notebooks/validation/run_v3_nmma_on_server.sh`: n >= 20 into `results/v3_nb05_nmma`, and n = 15, 10
    and 5 without the minimums into `results/v3_nb05_nolimits_nmma`. The earlier folders stay.
  - **Report.** It shows the NMMA scores and, beside them as sensitivity:
    - one constant per truth from the truth year's annual gauge mean: Foz +0.329, Eo +0.345, Mundaka 2017 +0.353,
      Mundaka 2024 +0.401;
    - Villaviciosa on Gijón2's own 1998 tie: +0.433.
  - **How the rule was fixed.** From the gauge records, the datum sheets and the code only, before any score was
    computed with it.
  - **Recorded, not acted on.** The Eo "2020" truth sheet (MDT02 0010-3) has land heights where only the 2016 flight
    (lot GAL E) flew, so that truth is at least partly a 2016 survey.
- 2026-11-18, before any window is recomputed, the first author's decisions: the dated amendment that replaces the
  provisional truth date. Amendment 22 of `experiments/v3_index_transition_and_coverage_2026-11-10.md` holds the rule
  and what is recomputed. The window of n holds the n screened scenes nearest the real flight date, chosen from the
  whole Sentinel-2 archive up to 2026-10-31; the centre is never moved (the window shifted to fit of 2026-11-03 is not
  used in new runs, and stays reproducible). Mundaka 2017 is dropped, and the Eo is restricted to its Asturian part.
