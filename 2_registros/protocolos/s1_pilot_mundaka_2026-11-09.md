# Sentinel-1 pilot at Mundaka 2017: pre-registration (2026-11-09)

Written before any Sentinel-1 pixel was downloaded or scored. Exploratory: nothing here enters the validation
report unless the first author decides so.

## Question

Does adding the Sentinel-1 passes of a window to its Sentinel-2 scenes make MAREA's elevations more accurate at
Mundaka 2017 than MAREA V0 on Sentinel-2 alone, above all above the highest level the window's Sentinel-2 scenes
sample?

Why it may: Sentinel-2 passes the Cantabrian coast at 10:54-11:36 UTC, when only neap high waters occur, so its
scenes reach about +1.0 to +1.2 m over the period's mean and never the spring high waters (+1.4 to +1.7 m and more)
(notebooks/validation/v3_tide_by_hour.ipynb, results/v3_tide_by_hour). V0's elevation grid stops at the window's
highest Sentinel-2 level, so a pixel above it cannot be placed. At Urdaibai the Sentinel-1 passes come at 06:16 UTC
(descending, relative orbit 81) and 18:02-18:11 UTC (ascending, orbits 103 and 1); their levels reach +1.9 to +2.1 m.

## Approval and site

The first author, 2026-11-09: "Usa mi cuenta, con el cluster y en un sitio de los de ahora, el mas representativo y
con mejor producto de validacion". So: Jorge's Copernicus Data Space account (the server's default openEO token,
checked with `--expect-account`), run on the server, one site. Site: Mundaka 2017 (urdaibai_2017), because it has
the cleanest truth of validation v3 (no flight-water floor), a production level from the Bilbao gauge, its one wrong
overpass time already corrected, the largest delays of the five truths, and Sentinel-1A and 1B both flying.

## Data

- **Sentinel-2:** the Urdaibai cube and notebook 05's windows, through `pyintertidal.truth_inputs.open_truth`:
  results/v3_nb05 for n = 20, 40, 60 and results/v3_nb05_nolimits for n = 5, 10, 15 (the report's sources). n = 80,
  100 and 120, the judged windows, are not used.
- **Sentinel-1:** `experiments/download_s1_cube.py` (openEO only): SENTINEL1_GRD IW, VV and VH, `sar_backscatter`
  sigma0-ellipsoid (the backend's only coefficient: Orfeo Toolbox, thermal noise removed, bilinear), resampled to the
  Sentinel-2 cube's grid (EPSG:32630, 10 m, the same pixel edges), one job per pass direction and year, 2016-2018.
  That covers every window up to n = 80 (n = 60 spans 2016-08-22 to 2018-06-26). The instants, directions and
  relative orbits come from the STAC catalogue (`cubes_s1/urdaibai/passes.csv`, metadata only).
- **Credits:** a test job first (July 2017, descending) to check the grid, the direction filter and the cost per date.
  The queue runs only if the test projects at most 1,000 credits for it; above that the first author decides.

## The Sentinel-1 looks

- **Level:** the production level of the truth (the same boundary as its Sentinel-2 scenes) at the pass's instant,
  read τ_px minutes earlier, τ_px being V0's delay for that pixel in that window (the window's `tau_px`). Both
  sensors share the delay; it is not refitted with Sentinel-1.
- **Signal:** y = 10 log10(σ0) in dB, per look and pixel. A missing or non-positive σ0 is a missing look.
- **Speckle:** two treatments. **f**, the primary, is the 3 × 3 boxcar mean of σ0 in linear power per look, ignoring
  missing values, before the dB. **u** is the unfiltered 10 m pixel.
- **Window:** a window's Sentinel-1 looks are the passes from its first to its last Sentinel-2 instant.

## Estimators, per pixel and window

- **V0:** MAREA as the report runs it (notebook 05's stored estimate).
- **S1:** MAREA on Sentinel-1 alone: y = c_k + d_k Φ((h − z)/σ), with an offset c_k and a contrast d_k for each
  relative orbit k.
- **J**, the joint fit: one group for Sentinel-2 (NDWI = a + b Φ((h − z)/σ)) and one per relative orbit, sharing z
  and σ (and τ).
  - For every (z, σ) on the grid, each group's intercept and slope are its least-squares solution, with the slope's
    sign constrained: at least 0 for Sentinel-2, at most 0 for Sentinel-1. A slope of the wrong sign is set to 0.
  - The groups combine by the profile likelihood with an unknown variance per group:
    L = Σ_g n_g log max(RSS_g / n_g, v_g), where v_g is 0.01² for NDWI and 0.25² dB² for Sentinel-1.
  - z is the grid value that minimises L.
- **Grids:**
  - σ: `marea.SG_GRID`.
  - z: V0's grid (50 points from the window's lowest to its highest Sentinel-2 level), extended by whole steps to
    cover the lowest and the highest level of every look used.
- **Looks and guards:**
  - A group enters a pixel's fit with at least 4 looks there; the pixel needs at least 8 looks over its groups.
  - J is kept if its Sentinel-2 group passes V0's guards (0.15 < b < 2.5, |a| < 2.5), or if some Sentinel-1 group has
    −25 < d_k < −1 dB, and no group is absurd (Sentinel-2: b ≥ 2.5 or |a| ≥ 2.5; Sentinel-1: d_k ≤ −25 dB).
  - S1 is kept on the same Sentinel-1 rule.
- **Implementation check:** J with no Sentinel-1 group must give V0's z on the pixels where V0's fit has b > 0 and an
  RMSE above 0.01.
- **Variants:** J and S1, each on VV and on VH, each with f and with u.
  - **Primary:** J-VV-f.
  - The rest are descriptive.

## Scoring

The truth is the Mundaka 2017 LiDAR raster on the cube grid (`V3['urdaibai_2017']['truth']`), in the report's datum
convention. The scores are RMSE, bias and centred RMSE; the centred RMSE does not change with a datum offset. When
the NMMA datum rule of the validation is adopted, RMSE and bias are recomputed with it.

- **R1, the report's pixels:** the window's scored pixels where V0, S1 and J all give a value.
- **R2, all the band:** the extraction's pixels whose truth lies within the period's lowest and highest production
  level ± 0.25 m.
  - The number of pixels each estimator gives a value for.
  - Its RMSE and bias on its own pixels.
  - The same by the truth's position against the window's Sentinel-2 levels: below the lowest, inside, above the
    highest.
- **Resolution:** at 10 m, and at 20 m (2 × 2 means of truth and estimate where all four pixels have both).

**The primary comparison** is J-VV-f against V0 at n = 5, 10, 15, 20, 40 and 60, on R1 and on R2 above the
Sentinel-2 ceiling. The hypothesis: J lowers the error above the ceiling and does not raise it elsewhere.

## Not done

- No window of 80 or more scenes.
- No tuning after seeing a score.
- No refit of the delay with Sentinel-1.
- No change to the validation report.
- No second site until the first author asks.

## Amendment 1 (2026-11-09, the same day; before any Sentinel-1 pixel was scored)

**The first author's requirement:** "De la forma en la que integres el sentinel 1, busca una forma que tenga buena
explicabilidad, es decir, que tenga sentido y se integre bien con los demas y se entienda cuando se explique".

J meets it by being V0's own model with more looks, explained in one paragraph:

> For every pixel MAREA asks at which water level it gets wet. Each image gives one answer: the level at that
> moment, and whether the pixel looked wet. Sentinel-2 shows water as a higher NDWI; Sentinel-1 as a darker radar
> return, because calm water reflects the pulse away like a mirror. Each sensor has its own dry and wet values, and
> each radar orbit has its own as well, since it looks from another angle. So each source gets its own S-curve, and
> all of them must switch at the same elevation z, with the same sharpness σ and the same delay τ as V0, because it
> is the same ground. Each source counts according to how well its own curve explains it (inverse-variance weights
> estimated from the fit, none chosen by hand). The radar passes at 06:16 and 18:03 UTC see the spring high waters
> that Sentinel-2 never sees, so the curve can be anchored above Sentinel-2's highest level.

**Changes to J, so that it stays explainable and well behaved** (found while writing its tests, before any data):

- **Slope bounds replace the sign constraint.** Each group's slope is bounded to what its sensor can physically
  show, with the physical sign: 0 ≤ b ≤ 2.5 for NDWI (V0's own guard), −25 ≤ b ≤ 0 dB for the radar. Within the
  bounds the slope is the least-squares one; beyond them it is the bound, with the intercept refitted. Without the
  upper bound, the Sentinel-2 group of a pixel above every Sentinel-2 level fits its noise with an enormous slope.
  That pulls z, and V0's guard then rejects the pixel, which is exactly the pixel the radar should place.
- **Acceptance:**
  - at least 8 looks over the groups in the fit;
  - at least one group showing the transition: Sentinel-2 with 0.15 < b < 2.5 and |a| < 2.5, or a radar group with
    1 < |b| < 25 dB;
  - the Sentinel-2 group, when in the fit, with |a| < 2.5.
- **Implementation check:** J with Sentinel-2 alone equals V0 where V0's minimum has 0 < b < 2.5 and an RMSE above
  0.01 (`tests/test_marea_joint.py`, `pyintertidal/marea_joint.py`).

**The known limits of the radar, shown as limits and not built into the estimator** (from the sensors survey of
2026-11-09):

- **Flooded marsh** brightens the C-band return (double bounce between the water and the stems): there the slope's
  sign is reversed.
  - Diagnostic map: S1-VV-f fitted with a free slope (−25 to 25 dB), marking the pixels with b > +1 dB.
- **Wind** roughens water until it is as bright as land.
  - Descriptive variant J-VV-f-calm: J-VV-f without the radar looks whose sea pixels (the extraction's sea mask)
    are not dark, i.e. whose median VV over them is above −15 dB.
- **Explanatory figure:** one pixel in two stacked panels sharing the level axis, never a second y axis. Top: the
  Sentinel-2 NDWI against the level. Bottom: the radar VV in dB against the level, by orbit. Both panels show their
  fitted curves and the shared z.

## Amendment 2 (2026-11-09, the same day; before any Sentinel-1 pixel was scored)

**R2 is defined on the cube's frame, not on the production's extraction.**

- **Why.** The extraction keeps only the pixels that Sentinel-2 sees wet in 10 to 90 % of its clear looks over
  2015-2019 (`pyintertidal.marea.extract`). By construction it leaves out most pixels above Sentinel-2's highest
  levels, which are the pixels this pilot is about.
  - Of the Mundaka 2017 truth pixels between the period's lowest and highest level ± 0.25 m, about two thirds lie
    outside it.
  - Above +1.2 m only about one in eight lies inside it.
  - (Mask counts read on 2026-11-09; no estimate was looked at.)
- **R2 becomes:** every pixel of the frame whose truth, on the level's zero, lies within the period's lowest and
  highest production level ± 0.25 m.
- **Their Sentinel-2 looks** are read from the cube exactly as the extraction reads them: NDWI = (B03 − B08) /
  (B03 + B08), and clear = SCL 4 to 7.
- **Delay.** A pixel outside the window's scored pixels takes τ from the nearest scored pixel (Euclidean distance
  on the frame).
- **V0 on R2** is recomputed with `marea.invert_series` exactly as notebook 05's `run_marea`: the window's grid,
  guards and minimum of looks. On the window's scored pixels it must equal notebook 05's stored V0, as a check.

**Datum.** The truth is put on the level's zero with the validation's NMMA rule (the datum amendment of
2026-11-09): z_level = z_NMMA − C, with Mundaka 2017's C from `results/v3_datum/datum_nmma.json`. So RMSE and
bias are on NMMA; the centred RMSE does not depend on it.

## Amendment 3 (2026-11-10; before any Sentinel-1 pixel was scored)

**The window sources are the NMMA runs.** The design names the report's sources for the Sentinel-2 windows:
results/v3_nb05 (n = 20, 40, 60) and results/v3_nb05_nolimits (n = 5, 10, 15). Since the datum amendment of
2026-11-09, those sources are the NMMA runs: results/v3_nb05_nmma and results/v3_nb05_nolimits_nmma.

- **Unchanged** from the earlier runs: the windows' scenes, delays and V0 estimates. Notebook 05's methods do not read
  the truth.
- **Different:** the scored pixels (R1), which now follow the range filter on the NMMA-consistent truth. Their truth
  is already on the level's zero (z_NMMA − C), as amendment 2 asks.
- **The notebook:** `notebooks/validation/s1_pilot_mundaka_2017.ipynb`, written directly, executed on the server
  by `notebooks/validation/run_s1_pilot_on_server.sh` into results/s1_pilot.

## Amendment 4 (2026-11-11; a second pilot, before any of its numbers was computed)

**Why.** The first pilot failed its hypothesis: the joint fit was worse than V0. Above the Sentinel-2 ceiling it gave
values with RMSE 1.4-1.7 m. One question was left open: do those pixels flood at all, or can the radar not see it?

Validation v3's amendment 8 (B) then showed how much is at stake. At Mundaka 2017, 53-57 % of the true intertidal is
never seen wet by Sentinel-2, at any n. The first author approved a second, simpler pilot on 2026-11-11, before any
new elevation fit: "vamos con estas". If Sentinel-1 fails here too, another sensor is sought.

**Question.** On the true-intertidal pixels above the highest level the window's Sentinel-2 scenes see, does the radar
go dark when the level of its pass is above the pixel's LiDAR elevation, and stay bright when it is below?

**Data:** no new download and no credits.
- **Radar:** the Sentinel-1 cube of the first pilot, `cubes_s1/urdaibai/*.nc`, 2016-2018, with its catalogue
  `passes.csv`.
- **Optical:** the Sentinel-2 windows n = 20, 40 and 60 (results/v3_nb05_nolimits_nmma_large; only their scenes are
  used).
- **Signal:** VV-f, the 3 × 3 boxcar mean in linear power, then dB, as the first pilot's primary signal. VH-f is
  secondary.

**Pixels:** M, the true-intertidal mask of validation v3's amendment 7, on the level's zero (truth − C). Per window:
- **U, above the ceiling:** LiDAR z > hi(n) + 0.15 m, where hi(n) is the highest Sentinel-2 level of the window (no
  delay).
- **I, the reference:** z in [lo(n) + 0.5, hi(n) − 0.5] m. These pixels Sentinel-2 sees both wet and dry, so they show
  what the radar does where we know the intertidal works.

**Looks:** every Sentinel-1 pass between the window's first and last Sentinel-2 instant, both directions.
- **Expected state:** wet when the production level at the pass instant is above z + 0.15 m, dry when it is below
  z − 0.15 m. Looks in between are not used.
- **No delay:** around high water the level changes slowly, so the delay matters little there; this is stated, not
  corrected.

**Contrast per pixel.**
- Per relative orbit, with at least 2 expected-wet and 2 expected-dry looks: d = median(VV wet) − median(VV dry), in
  dB.
- The pixel's d is the median over its orbits.

**Scores per window and group (U, I):**
- the pixels with a d;
- the median d;
- the share with d ≤ −3 dB (dark when flooded);
- the share with d ≥ +1 dB (brighter when flooded, as the 10.9 % seen in the first pilot).

**Criterion, fixed now, on VV-f at n = 60.** The radar sees the upper intertidal flood when all three hold:
1. U's median d ≤ −3 dB;
2. at least half of U's pixels with a d have d ≤ −3 dB;
3. U's median d is at least half of I's median d (both negative).

If it fails, the next step is another sensor, not a new Sentinel-1 fit. Every other number is reported, not judged.

**Notebook:** `notebooks/validation/s1_pilot2_upper_mundaka_2017.ipynb`, into `results/s1_pilot2`.
