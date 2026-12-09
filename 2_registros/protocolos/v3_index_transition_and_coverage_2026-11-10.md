# Two diagnostics of validation v3: the index across the waterline, and coverage against n

Written 2026-11-10, before any number below was computed. Both answer the first author's questions of that day; they
are diagnostics and change no method. Real data only. Nothing here enters the validation report unless the first
author decides so.

## 1 · The index across the waterline, flood against ebb

**Question.** How does a pixel's NDWI change as the water reaches it on a rising tide (dry to wet), and as the water
leaves it on a falling tide (wet to dry)? Are the two transitions the same?

- **Truths:** Villaviciosa 2020 and Mundaka 2017 (the report's NMMA runs, `results/v3_nb05_nmma`).
- **Pixels:** the scored pixels of each truth's largest window (n = 120). Each pixel has:
  - its LiDAR truth on the level's zero (NMMA − C), which is independent of the images;
  - its delay τ from notebook 05's run.
- **Looks:** every clear look of that window (NDWI from B03 and B08, clear = SCL 4 to 7, as the extraction).
- **Water over the pixel:** d = h(t − τ) − z_LiDAR, with h the production level.
- **Phase:** the slope of the level at t − τ, from the level 15 minutes either side.
  - flood: rising faster than 0.15 m/h;
  - ebb: falling faster than 0.15 m/h;
  - in between: slack, left out of the comparison.
- **The index's signature:** per 5 cm bin of d from −0.8 to +0.8 m, separately in flood and ebb:
  - the median NDWI with its quartiles;
  - the share of looks with NDWI > 0;
  - the number of looks.
- **The waterline per phase:** the d at which half of the looks are wet. Its difference between ebb and flood is the
  hysteresis.
- **The phase mix:** the share of each truth's looks in flood, ebb and slack.
- **One real pixel,** chosen by rule: the scored pixel with the most clear looks within |d| ≤ 0.25 m in its rarer
  phase. Ties go to the lowest index. Its looks are drawn as NDWI against d, flood and ebb apart.

**Limits.**
- The LiDAR was flown once, while the looks span about three years; any change of the bed blurs the transition.
- That blur is the same for flood and ebb, so the comparison between the two phases holds.

## 2 · Coverage against the true intertidal mask, n up to every scene, and why small n has small errors

**Question.** On how much of the real intertidal area is each error of the report's curves computed, as n grows to
every screened scene? Why is the error not high at very small n?

- **The true intertidal mask** of a truth: the frame pixels whose LiDAR truth (on the level's zero) lies between the
  lowest and the highest production level over the cube's period (every 10 min), and that water can reach.
  - "Can reach" means 8-connected to the production's sea mask through pixels that are sea or whose truth is at
    most the highest level.
  - The mask by elevation alone is reported next to it.
- **The windows:**
  - the report's n = 5, 10, 15 (`results/v3_nb05_nolimits_nmma`);
  - n = 20 to 120 (`results/v3_nb05_nmma`);
  - a new window of every screened scene ("n = ∞"): `NB_NS=all`, the methods' own rules, NMMA datum, into
    `results/v3_nb05_nmma_ninf`.
- **Per truth, method and window:**
  - the RMSE on the method's own pixels, as the report;
  - **coverage**, the share of the true mask's pixels where the method gives a scored value;
  - the share of the method's own pixels that fall outside the mask.
- **Why the error is low at small n:**
  - **Selection.** Per method, the RMSE on a fixed set of pixels: those with a value in every window where the
    method has any, including n = ∞. Also, per window, the standard deviation and the 5–95 % range of the scored
    pixels' truth.
  - **Bracketing (MAREA, n = 5, 10, 15, 20).** For each scored pixel, at its delay:
    - the highest level of a dry look and the lowest level of a wet look;
    - when the first is below the second, the bracket width between them;
    - the share of pixels with such a consistent bracket;
    - the RMSE by bracket width.
  - The expectation, to be checked: with few scenes, only pixels with at least one wet and one dry look are scored
    (the class mask). Their elevation is held between two sampled levels, so the error is bounded by the gaps
    between the few levels, and coverage is what pays for it.
- **Figures:** one row per truth, with three panels:
  - RMSE against n, as figure 1 of the report, plus n = ∞;
  - coverage against n;
  - the RMSE on the fixed set against n.

## Amendment 1 (2026-11-10, the same day; before any time-based number was computed)

**Part 1 is also drawn against time** (the first author: the index's signature "con respecto al tiempo, para así ver
cómo decae y si tienen forma distinta de hacer esa transición"). Same truths, window, pixels, looks and phases as
part 1; only the x axis changes.

- **Time since the transition** of a look:
  - Take the level curve at the pixel's delay, h(t' − τ), every 5 min for ±4 h around the look.
  - Find the crossing of the pixel's truth z nearest to the look: rising (water arrives) for a flood look, falling
    (water leaves) for an ebb look. Interpolate linearly between the 5-min steps.
  - The look's time is minutes after that crossing (negative: before it).
  - A look with no such crossing within ±4 h is left out and counted.
- **A composite, not one pixel's series.** Sentinel-2 sees a pixel once per pass, so the curves stack thousands of
  pixel-looks taken at different times from their own crossing.
- **Per 10-minute bin, from −180 to +180 min, by phase:**
  - the median NDWI with its quartiles;
  - the share of wet looks;
  - the median B03 and B08 reflectance, the index's two bands (the cached `results/v3_search/<truth>_bands.npz`);
  - the number of looks.
- **Timing per phase:**
  - flood: t50, the time from the crossing at which half of the looks are wet;
  - ebb: t50, the time at which half of the looks are dry;
  - the transition's duration, from 20 % to 80 % wet (flood) or dry (ebb);
  - 95 % intervals by resampling pixels.
  - A difference between the phases' durations is a difference of shape; a difference of t50 is a shift.
- **One real pixel,** chosen by part 1's rule restated in time: the most clear looks within ±60 min of a crossing in
  its rarer phase, ties to the lowest index.
- **Notebook:** `notebooks/validation/v3_ndwi_transition_time.ipynb`, into `results/v3_ndwi_transition_time`.

## Amendment 2 (2026-11-10, the same day; before the other truths' signatures were computed)

**The time-based signature for every truth** (the first author: "hazlo para otros sitios").

- **The other three truths** are added: Eo 2020, Foz 2016 and Mundaka 2024.
  - Each takes its largest window: 120 scenes, or 100 at the Eo, where 120 is not reachable.
  - Everything else is amendment 1 unchanged.
- **The notebook** takes the truths from `NB_KEYS`. Its default is still Villaviciosa 2020 and Mundaka 2017, whose run
  stays as it was.
- **The figure of the two signatures** (`v3_ndwi_transition_figure`) reads both runs and draws one panel per truth.

## Amendment 3 (2026-11-10, the same day; before any NIR signature was computed)

**The same two signatures for the near-infrared band, B08** (the first author: "haz lo mismo para el NIR"; SWIR was
asked and then dropped by the first author: "no uses swir").

- **Inputs:** every truth, with its largest window, pixels, looks, phases and crossing times as in amendments 1 and 2.
- **The value:** the B08 reflectance of each clear look, from the cached `results/v3_search/<truth>_bands.npz`.
- **Per 10-minute bin and phase:** its median and quartiles.
- **The figure:** one panel per truth, flood and ebb.
- **Notebook:** `notebooks/validation/v3_nir_transition_time.ipynb`, into `results/v3_nir_transition_time`.

## Amendment 4 (2026-11-10, the same day): coverage relative to n = 120, and why the error curves are irregular

**What the first author asked.**
- Coverage measured against n = 120 as 100 %, without the fixed set.
- An investigation of why the error curves are neither a decreasing exponential nor an off-centre parabola. If
  something is wrong, correct it; if it cannot be corrected, say why.
- Show the images of a small window (n = 5 at Villaviciosa).

**Attribution read before this amendment** (MAREA's per-pixel delays and its estimate without delay, both already
stored by notebook 05):
- In the windows without minimums, MAREA's delay is fitted from 5 to 15 images.
  - It can be erratic: Villaviciosa, n = 5, median 59 min and maximum 113 min, where every window from n = 10 gives
    2 to 15 min.
  - At Mundaka 2024, n = 5 it is 0 min, then 18 min at n = 10.
- MAREA without delay, stored as `MAREA_nodelay`, decreases steadily at Villaviciosa: 1.02, 0.97, 0.72, 0.68, 0.61,
  0.61, 0.60, 0.57, 0.55 m.

**Notebook `notebooks/validation/v3_error_curves_attribution.ipynb`** (into `results/v3_error_curves_attribution`):
- **Coverage relative to n = 120 (100 at the Eo):**
  - per truth, method and window, the method's own scored pixels over its own pixels at n = 120;
  - drawn next to the RMSE curves of the nine methods, n = ∞ included.
- **MAREA with and without its delay against n,** with the delay's median and 95th percentile per window.
- **The span of each window:** days from the truth date to its farthest scene.
- **Villaviciosa, n = 5 and n = 10, scene by scene.** Each scene's NDWI map with the waterline the LiDAR predicts at
  the scene's level, z = h(t). Per scene, on the window's scored pixels:
  - the shares wet as observed and as predicted (h(t − τ) > z), with the agreement and the false wet and false dry;
  - MAREA without delay re-estimated with that scene left out (leave-one-out RMSE).
- **The correction proposed:** with too few images to fit a delay, MAREA runs without one.
  - It is drawn as a separate curve from the stored `MAREA_nodelay` (n = 5, 10, 15) and MAREA (n ≥ 20).
  - Adopting it in the report is the first author's decision.

## Amendment 5 (2026-11-10, the same day; before any number below was computed)

**What the first author said.**
- The MAREA correction looks good. Leave n = ∞ out of the curves.
- The question: what about the other methods?

**The analogue for the other methods: their rules change at the n = 15 → 20 edge.**
- NIDEM, DEA, LT2D and CXR run without their minimums of images at n = 5, 10, 15, and with them from n = 20.
- At n = 20, DEA gives a value on a small share of its n = 120 pixels, and NIDEM and LT2D on none. Their points
  there come from other pixels or are missing.
- F2T, Tseng, SE and WDB have no minimum.

**The test.** Notebook 05 is run on n = 20, 40, 60, 80, 100 and 120 without the minimums, as the small windows
already are (`NB_NO_LIMITS=1`, NMMA datum), into `results/v3_nb05_nolimits_nmma_large`.
- Each method then has one set of rules for every n from 5 to 120.
- Its curve, with coverage relative to n = 120 under the same rules, says whether the remaining irregularities come
  from the switch of rules or from the method itself.
- **MAREA:**
  - without its minimums from n = 20, its delay fit can take every pixel, which it already does from n = 20 in the
    report run;
  - the correction of amendment 4 (no delay at n ≤ 15) is drawn with it.
- **The figures leave n = ∞ out.**

## Amendment 6 (2026-11-10, the same day; before the final curves were drawn)

**The MAREA correction is narrowed to n = 5.** Amendment 4 operationalised "too few images to fit a delay" as
n ≤ 15. The stored delays say otherwise:
- At Mundaka 2024, n = 10 and 15 give 18 and 14 min, as every larger window does (16 to 19 min).
- There the delay lowers the RMSE: 0.491 and 0.488 m, against 0.572 and 0.560 m without it.
- At Villaviciosa, the delays at n = 10 and 15 (3 and 2 min) are those of the larger windows too.

Only n = 5 is erratic (Villaviciosa: median 59 min). There the delay fit's own published rule cannot be met: a
pixel needs 6 clear looks to enter the fit, and 5 scenes give at most 5. The correction is therefore MAREA without
delay at n = 5 only, which is what that rule gives, and MAREA as run from n = 10.

## Amendment 7 (2026-11-10, the same day; before the figure below was computed)

**The error against n read through the tidal range the window samples.** The first author's point: fewer images
cover less of the tidal range, and the elevation error should grow. Each window's RMSE is split into its bias (mean
of p − t) and its spread (SD of p − t).

**What a quick read of the stored estimates showed first:**
- **NIDEM, DEA and SE:** their spread barely changes with n.
- **MAREA:**
  - Both its bias and its spread grow at small n. Villaviciosa: 0.84 and 0.58 m at n = 5, against 0.41 and 0.34 m
    at n = 120.
  - Its fit has four parameters per pixel, and its published rule asks for 8 clear looks.

**Notebook `notebooks/validation/v3_error_vs_n_components.ipynb`** (into `results/v3_error_vs_n_components`), with
the same rules at every n: no minimums, and MAREA without delay at n = 5 (amendment 6).
- **Per truth and window:**
  - the sampled level range (lowest and highest no-delay level of its scenes) and the median gap between its sorted
    levels;
  - the share of the true intertidal mask whose LiDAR elevation lies inside that range. The mask is the coverage
    notebook's, with the tidal range from the production level every 30 min.
- **Per method:**
  - bias, spread and RMSE on its own pixels;
  - the spread the gaps predict: SD(n)² = SD(120)² + (gap/√12)². This is the error of placing a ground uniformly
    inside one gap, added to the method's own spread at n = 120.
- **The figure:** one row per truth. Its panels are the sampled range with the intertidal share inside it, the
  spread with its gap prediction for MAREA and NIDEM, and the bias.

## Amendment 8 (2026-11-10, night; before any number below was computed)

**What the first author asked.**
- The variation with n must show in the curve. If it does not, add resolution: points between the current n.
- Go on with the three steps:
  1. take the water at flight time out of the truth, from the LAZ point clouds;
  2. make the curves interpretable;
  3. evaluate the whole true intertidal, its high part included.

**What amendment 7's figure showed, read before this amendment** (`results/v3_error_vs_n_components`):
- **The top of the sampled range barely moves.** The highest level of the windows stays at 1.0-1.2 m from n = 5 to
  120, while the highest tide is 2.3-2.5 m.
- **The bottom moves down with n:** from −1.4 to −1.6 m at n = 5 to −1.9 to −2.4 m at n = 120 (the Eo from −0.4 m).
- **Share of the true intertidal inside the range, n = 5 → 120:**

  | Truth | n = 5 | n = 120 |
  |---|---|---|
  | Villaviciosa | 54 % | 84 % |
  | Eo | 15 % | 86 % (n = 100) |
  | Foz | 81 % | 93 % |
  | Mundaka 2017 | 48 % | 54 % |
  | Mundaka 2024 | 65 % | 67 % |

- **The scored domain F lies inside the range already at n = 5:** coverage relative to n = 120 is 90-100 %, except
  at the Eo and at Foz with n = 5.
- **Reading:** the few-image deficit falls on pixels that F never scores. That is why the curves on F are flat.

**A · Points between the current n.**
- **The run:** notebook 05 without minimums with the NMMA datum, as amendment 5, on n = 6, 7, 8, 9, 12, 17, 25, 30,
  35, 50, 70, 90 and 110. It goes into `results/v3_nb05_nolimits_nmma_dense`, through
  `notebooks/validation/run_v3_nolimits_dense_on_server.sh`.
- **MAREA:** as amendment 6, without delay at n = 5 only and with its delay from n = 6. Its stored estimate without
  delay is drawn as a thin line, so that a delay artefact at n = 6-9 can be seen and not hidden.
- **The figure:** notebook `notebooks/validation/v3_error_curves_dense.ipynb`, into
  `results/v3_error_curves_dense`. It shows the nine methods' RMSE on their own pixels and the coverage relative to
  n = 120 on all 22 windows from 5 to 120, with the layout of the final curves.

**B · The whole true intertidal, with censored answers (step 3).** Notebook
`notebooks/validation/v3_full_intertidal.ipynb`, into `results/v3_full_intertidal`, on the 22 windows.
- **Domain:** M, amendment 7's true intertidal mask: LiDAR between the lowest and highest production level every
  30 min, connected to the sea.
- **Per window and pixel of M:** its clear looks and wet looks, read from the cube. A look is clear by the production
  classes and wet when NDWI > 0, as the production extraction.
- **Each method's answer on every pixel of M:**
  - **its own estimate,** where notebook 05 stored one;
  - **the window's censored answer elsewhere:**
    - never wet in its clear looks: the window's highest level hi(n), the lowest the ground can be as far as those
      scenes tell;
    - never dry: the lowest level lo(n);
  - **no answer** when the pixel was seen both wet and dry but has no stored estimate, or has no clear look. These
    pixels are counted and reported, not scored.
- **Scores per truth, n and method:**
  - RMSE and bias over M;
  - the shares of M answered by estimate, censored high, censored low, and unanswered;
  - the RMSE of each part.
- **The method-free floor:** per window, the RMS distance from the LiDAR elevation to the sampled range [lo, hi] over
  M. No method that reads only those scenes can do better on the pixels outside the range.
- **Caveat on the low end:** the truth still holds the water surface at flight time, because step 1 is not applied.
  The low censored part is read with that in mind.

**C · The water at flight time (step 1).**
- **What it needs:** a LAZ reader. The server's environments have none, and installing one is the first author's
  decision.
- **Once authorised,** notebook `notebooks/validation/v3_flight_water.ipynb` covers Mundaka 2017 (the 29 tiles of
  the PNOA 2016 PV lot, already downloaded) and the one Villaviciosa tile:
  - the class-9 (water) points are gridded on the truth's 10 m grid;
  - a truth cell is flight water when it holds class-9 points;
  - the RMSE of every method and n is given with and without those cells.
- **The truth is not changed.** The mask is an extra, reported column.

## Amendment 9 (2026-11-11, morning; before any LAZ number below was computed)

**Authorisation.** The first author authorised the LAZ reader on 2026-11-11, in an environment in their own server
directory: `[omitido]/venv-laz` (laspy 2.7.0 with lazrs), outside the repository and the project's
environment.
- `experiments/v3/laz_flight_water.py` runs in that environment. It counts every point, the ground points (class 2)
  and the water points (class 9) per truth cell, and sums the water points' heights.
- Notebook `notebooks/validation/v3_flight_water.ipynb` runs it and does the rest in the project's environment, into
  `results/v3_flight_water`.
- **First truth:** Mundaka 2017 (29 tiles of the PNOA 2016 PV lot). The Villaviciosa tiles follow when downloaded.

**What amendment 8's part B left open.** At Foz and Mundaka the pixels never seen dry have their LiDAR 1-2 m above the
lowest level seen. Two readings fit:
- (a) the LiDAR measured the water surface at flight time;
- (b) the water there never drains to the sea's low tide.

**Added to part C, all on the same mask (a cell is flight water when it holds a class-9 point):**
1. **Truth against water surface.** In flight-water cells: the truth minus the mean height of their water points. The
   LAZ heights are orthometric, as the truth, so it is compared in NMMA, before the level's C. A difference near 0
   says the truth is the water surface.
2. **The never-dry pixels of M at n = 5, 20, 60 and 120:**
   - their share that is flight water;
   - their bias against lo(n) with and without the flight-water cells.

   A high share supports (a); a low share with the bias unchanged supports (b).
3. **Shares of flight water** in M and in each window's scored pixels.

## Amendment 10 (2026-11-11, morning; before any number below was computed)

**What the first author asked.** Some methods discard more pixels as they get more images, so relative coverage
passes 100 %. The RMSE must therefore be computed on common pixels, with a separate figure for the number of pixels of
each method.

**Common pixels.**
- **Definition:** per window, the scored pixels where all nine methods give a value. MAREA counts as in amendment 6:
  without delay at n = 5.
- **No fixed set across n.** The common set is per window, as the first author asked on 2026-11-10 (no fixed set).
  Across n the set can change; its size is drawn.

**Notebook `notebooks/validation/v3_error_curves_common.ipynb`,** into `results/v3_error_curves_common`, on the 22
windows of amendment 8:
- **Per truth, two panels:**
  - the RMSE of the nine methods on the common pixels;
  - the number of pixels: each method's own, and the common ones.
- **Table:** median over the truths of RMSE(n) / RMSE(120) on the common pixels (Eo: 110).
- **Also kept:** each method's bias on the common pixels.

## Amendment 11 (2026-11-11, before any number below was computed): MAREA variants and Foz without flight water

**What the first author asked (2026-11-11).** Work on MAREA's known weak points, except anything with MAREA-B, and
test the minimum of clear looks at 10 instead of 8.

**Status.** These are DEVELOPMENT variants. They were chosen after looking at these five truths, so no gain here can be
claimed as confirmed. Confirmation is on new sites, with the version fixed in writing first (part E).

**The variants.** Every variant is MAREA as notebook 05 runs it:
- the window's delays per pixel (τ_px stored by notebook 05), none at n = 5 (amendment 6);
- `marea.invert_series` between the window's lowest and highest level without delay;
- no minimum of looks unless stated.

| Name | What changes |
|---|---|
| V0 | Nothing. It must reproduce the stored MAREA (with delay; without at n = 5) on ≥ 99.9 % of the pixels. |
| R8 | The published rule: a pixel needs ≥ 8 clear looks. |
| R10 | ≥ 10 clear looks, the first author's test. |
| F, fixed shape with few looks | See below. |
| S, abstain at the σ cap | V0 with no value where the fitted σ is the grid's largest (0.65 m). |
| K, NDWI clipped | V0 with the NDWI clipped to [−1, 1] before the fit (the Eo's B08 < 0 scenes). |

**F, fixed shape with few looks.** It fights the 4-parameter fit on few looks.
- Pixels with ≥ 8 clear looks keep V0.
- Pixels with fewer get z alone, by least squares of NDWI = a0 + b0 Φ((h − z)/σ0) on V0's z grid.
- The shape (a0, b0, σ0) is the median of V0's (a, b, σ) over the window's pixels that pass V0's guards with ≥ 8
  looks.
- With fewer than 500 such pixels, the medians come from all the pixels that pass the guards, with any number of
  looks.
- Only the window's own images are used.

**Also reported:** V9 of the pre-registration of 2026-10-27, σ as uncertainty for V0:
- the share of pixels with |p − t| ≤ σ and ≤ 2σ;
- the Spearman correlation of |p − t| with σ.

**Scoring, on the 22 windows of amendment 8:**
- each variant's own RMSE and pixel count;
- its rank among the nine methods when it replaces MAREA, on the common pixels of amendment 10 where the variant has
  a value;
- the mean rank over all cases;
- the median RMSE(n) / RMSE(largest n).

**Foz without flight water** (amendments 8 C and 9: cells with class-9 points). The same scores and ranks at Foz, with
those cells removed for every method. Reported as a sixth row next to Foz; the truth file is not changed.

**Notebook `notebooks/validation/v3_marea_variants.ipynb`,** into `results/v3_marea_variants`. The fitting code is in
`pyintertidal/marea_shape.py`.

**Correction to the reproduction check (2026-11-11, after the first run failed it; no variant score had been
computed).**
- **What failed:** V0 matched the stored MAREA on ≥ 99.99 % of the pixels in every window with n ≥ 6. At n = 5 it
  matched only 99.0-99.95 %, Mundaka 2024 lowest.
- **Why:** with 5 looks, the four-parameter fit is exactly determined for many pixels. The loss then ties at several
  grid points, and which one wins depends on floating-point summation order. A separate run of that window
  reproduced the stored values on 100 % of the pixels.
- **The new check:** ≥ 99.9 % for n ≥ 6 and ≥ 99 % at n = 5. The run goes into `results/v3_marea_variants_r2`.
- **Why it matters beyond the check:** these ties are themselves evidence for item 1, that MAREA's fit on few looks is
  degenerate.

**Not in this amendment.** Each gets a written design before it is computed:
- (B) the Eo water mask cut near Ribadeo, which leaves 82 % of its pixels without a delay. Fixing it means re-running
  the production's delay fit.
- (D) the common offset per site: datum C and the production level against in-estuary gauges. The sites referenced
  through Ferrol (Villaviciosa, Eo, Foz) carry the largest offsets. Amendment 12 tests part of it.
- (D) a water rule for Mundaka 2024, whose LAZ has no water class (amendment 14).
- (E) the new sites.

## Amendment 12 (2026-11-11, before any number below was computed): the common offset as a timing error, tested
without the truth

**The clue (amendments 1-3).** The NDWI signatures against time since the modelled crossing are offset between flood
and ebb. The offset ranks the truths exactly as their common bias does:
- half-difference of t50: Eo +48 min, Villaviciosa +28, Foz +12, Mundaka 2017 +8, Mundaka 2024 −20;
- common bias: +0.45, +0.37, +0.23, +0.09, −0.04 m.

**The hypothesis.** A pixel looks wet when the real water passes it. Suppose the local real tide runs Δt behind the
production level.
- On the flood, the modelled level is then higher than the real one at the moment of the crossing.
- On the ebb, the reverse happens.
- An estimate from flood scenes alone and one from ebb scenes alone then differ by roughly twice the level change in
  Δt.
- If the window's scenes are not split evenly between flood and ebb, the mixture keeps a net offset. Sentinel-2 passes
  at a fixed hour, so the split is uneven.

**The test (truth-free calibration, then checked against the truth).**
- **Scenes and pixels:** per truth, the window n = 120 (Eo 110). Its scenes are split into flood and ebb (the
  production level 30 min later is higher or lower, as V6 of 2026-10-27). The pixels are its scored pixels.
- **Shifts:** for each common shift s from −90 to +90 min in 10-min steps, every scene's level is read s minutes
  earlier (one shift for the whole estuary, no per-pixel delay).
- **Two estimates per shift:** V0's fit (`marea_shape.fit_parts` and its guards, no minimum) on the flood scenes alone
  gives z_f; on the ebb scenes alone it gives z_e.
- **The calibrated shift s\*** is where the median of z_f − z_e over the pixels crosses 0, linearly interpolated. It
  uses no truth.
- **Reported against the truth, per truth:**
  - the bias and RMSE of V0 on all scenes at s = 0 and at s\*;
  - the same for V0 with MAREA's own per-pixel delays, as stored;
  - the shares of flood and ebb scenes;
  - the curve of median(z_f − z_e) against s.
- **What would support the hypothesis:** the bias at s\* is closer to 0 than at s = 0 at four of the five truths,
  and s\* ranks like the signature shift.
- **Scope:** a diagnostic of the level. If it holds, a timing correction of the level would apply to every method,
  and its adoption is the first author's decision.

**Notebook `notebooks/validation/v3_offset_timing.ipynb`,** into `results/v3_offset_timing`.

## Amendment 13 (2026-11-11, before any number below was computed): the Eo's mouth distance across its bridge

**What was found (read-only checks, 2026-11-11).** The water path from the Eo's mouth is cut in one row of pixels
(rows 420-421, 43.543 N 7.036 W). That is where the Ribadeo bridge (Puente de los Santos) crosses the ría.
- Only 25 % of the Eo's intertidal pixels connect to the mouth, so the rest get no delay.
- A 3 × 3 morphological closing of the water-occupiable mask (sea ∪ intertidal) connects 98 %.
- The same closing changes the other truths by 1-2 points: Foz 96 → 97 %, Mundaka 2017 95 → 96 %, Villaviciosa
  97 → 99 %.

**The change:** notebook 05 gets an option `NB_BRIDGE=1`.
- The mouth distance is measured through the closed mask; the closing is used for the distance only.
- Everything else is unchanged; without the option nothing changes.
- It is applied to the Eo only, where the cut is a structure (a bridge), not water.

**The run.** Notebook 05 for eo_2020, without minimums, NMMA datum, `NB_BRIDGE=1`, on the 21 reachable windows of
amendment 8. It goes into `results/v3_nb05_nolimits_nmma_eo_bridge`, through
`notebooks/validation/run_v3_eo_bridge_on_server.sh`.

**Compared with the run without the option:**
- MAREA's delays (median and range);
- MAREA's RMSE and rank on the common pixels of amendment 10;
- the same for the other delayed estimates (E4_delay).

The comparison goes into notebook `notebooks/validation/v3_marea_variants.ipynb`'s successor
`v3_eo_bridge_compare.ipynb`, into `results/v3_eo_bridge_compare`.

## Amendment 14 (2026-11-11, before any number below was computed): a colour water rule for LAZ without a water class

**Why.** Mundaka 2024's 3rd-coverage LAZ (13 of its 14 tiles; NPC01, point format 8) has no water class. Every point
carries the colour of the orthophoto taken in the same flight, including the near-infrared.

**The rule.**
- **Per point:** NDWI_c = (G − NIR) / (G + NIR) from the point's colour. The fields are:
  - format 8 (NPC01): G = green, NIR = nir;
  - format 3 IRC/CIR files (2nd coverage, false colour NIR-R-G): G = blue, NIR = red.
- **Water point:** NDWI_c > 0, the Sentinel-2 production's threshold, fixed and not tuned.
- **Flight-water cell (10 m):** at least half of its points (noise, class 7, excluded) are water points.

**Calibration.** At Mundaka 2017, whose IRC tiles carry class 9, the colour mask is compared with amendment 9's
class-9 mask on the truth's cells:
- the share of class-9 cells the colour rule finds (recall);
- the share of colour cells that are class 9 (precision).

The rule is applied to Mundaka 2024 only if both are ≥ 0.6; otherwise it is reported and not applied. No other
threshold is tried.

**At Mundaka 2024,** with the colour mask, the same outputs as amendment 9:
- the truth against the water surface;
- the RMSE of every method and n with and without the cells;
- the never-dry check.

**Code.**
- `experiments/v3/laz_flight_water.py` also counts the colour-water points per cell, in the files that carry G and
  NIR.
- `notebooks/validation/v3_flight_water.ipynb` takes `NB_WATER_RULE=class9|colour`.
- **Runs:** into `results/v3_flight_water_colour_mundaka2017` (the calibration) and
  `results/v3_flight_water_mundaka2024`.

## Amendment 15 (2026-11-12, before any number below was computed): an error budget

**What the first author asked (2026-11-12).** Why does the error stop falling at some level, and why is it not high
with few images?

**Already known.**
- A common offset per site is shared by every method: +0.37 m at Villaviciosa, +0.45 m at the Eo. It is vertical,
  not timing (amendment 12).
- The scored pixels already lie inside the level range that five images sample (amendment 7).
- The few-image term adds in quadrature, about gap/√12.
- MAREA's four-parameter fit degrades with few looks.

**The budget.** Per truth, window (the 22 of amendment 8) and method (the nine), on the common pixels of
amendment 10:
1. **RMSE² = bias² + SD²** (exact).
2. **Bias** = the common part (the median of the nine methods' biases in that window) + the method's own part.
3. **The few-image excess:** SD²(n) − SD²(largest n), against the gap term (median gap between the window's sorted
   no-delay levels)² / 12.
4. **The time span:** the error against the window's span in days around the truth date. With more images the window
   reaches further from the truth date, so a changing bed can add error. This tests whether drift offsets the gain.

**Pixel-side parts of the floor** (method-free, on the same pixels, largest window):
5. **Sub-pixel relief.** The SD, and the median minus the mean, of the fine LiDAR DTM inside each 10 m cell. The fine
   DTM is each truth's source sheets: MDT02 at 2 m, MDT50CM at 0.5 m for Mundaka 2024.
6. **Flight water** (amendments 9 and 14; Foz and Mundaka 2017): the share of pixels and the RMSE without them.
7. **Truth disagreement where two truths exist** (Mundaka 2017 against 2024): the RMS of the difference after
   removing its median, on pixels both truths score. It bounds truth noise plus real bed change over seven years, and
   gives a change rate per year.
8. **Level noise at the scene instants:** the production level minus the observed level of the nearest gauge with a
   cached record. The cache holds Bilbao3 for Mundaka; Gijón2 2023-2025 and Ferrol2 for the Asturian and Galician
   sites. Report its mean and SD. Where the production level already blends that gauge, the comparison is partly
   circular, and this is said.

**Steps.**
- Exploratory read-only scripts first, with an adversarial check of the budget, so that the parts add up and no
  remainder is left unnamed.
- Then the final numbers go in notebook `notebooks/validation/v3_error_budget.ipynb`, into `results/v3_error_budget`.

## Amendment 16 (2026-11-12, after the exploratory budget and its adversarial check, before the notebooks)

**Status.** The adversarial check of amendment 15's exploratory budget reproduced its numbers. It refuted two of its
readings:
- that the named parts close the budget;
- that the few-image excess is a gap/√12 term added in quadrature.

It also added the tests below. They are written here before the final notebooks run. Their exploratory values were
already seen, so they are **diagnostics added after looking**, not confirmations.

**Where they go.** A second notebook, `notebooks/validation/v3_error_budget_checks.ipynb`, writes into
`results/v3_error_budget_checks`. All tests use amendment 10's common pixels and the 22 windows.

1. **The common error.**
   - Per pixel, the median of the errors of SE, LT2D, NIDEM and DEA, the four best by mean rank.
   - The share of each method's SD² that this median carries.
   - The pairwise correlation of the methods' per-pixel errors.
2. **A method-free reference.**
   - Per pixel, the level threshold that best separates its wet looks from its dry looks, on no-delay levels. Best
     means the fewest misclassified looks; ties take the midpoint.
   - Its RMSE, and its correlation with the common error.
3. **Skill against a constant.** 1 − MSE / var(truth), per method and window.
4. **Selection.** In the largest window, the RMSE on the pixels that n = 5 also scores against the RMSE on the rest.
5. **The quadrature test with the per-pixel gap.**
   - The gap is the one, among the window's sorted no-delay levels, that contains each pixel's elevation.
   - δ is the change of each pixel's estimate from the largest window.
   - Report q = ΔSD² / var(δ) and the correlation of δ with the largest-window error.
6. **Epoch.**
   - The method-free reference on the n scenes nearest the truth date, against 5 random n-scene subsets of the
     largest window.
   - The same reference on 30- and 60-scene windows centred at other epochs.
7. **Apparent surface wetness.**
   - Per pixel, the median NDWI of its dry looks taken with the level at least 0.3 m below its method-free threshold.
   - Its partial correlation with the common error, given truth and truth².
8. **Mundaka 2024's truth.**
   - The slope of estimate against truth in the central 80 % of truths.
   - The water floor against the production level at the GPS start time of the flight, read from the LAZ.
   - How well the 2017 and 2024 satellite estimates agree with each other, against how well the two LiDAR truths
     agree.
   - A triple collocation of the two truths and the satellite estimate. It depends on a model and is approximate.
9. **Mundaka 2017's flight water** (amendment 9).
   - Recounted only on the cells that its downloaded LAZ tiles cover.
   - The earlier 2-4 % divided by all scored cells, but the 29 tiles cover about a quarter of the area.

**Left out.** The class-mask band (truth outside the [k-th lowest, k-th highest] level band) belongs to amendment 17.

## Amendment 17 (2026-11-12, before any number below was computed): coverage at very small n and the intertidal determination

**What the first author asked (2026-11-12).**
- Why is coverage at very small n not much lower than at the largest n?
- Show the maps of the bathymetry (the LiDAR truth), of the water frequency and of the intertidal mask, and the
  vertical distribution of the tide levels, for those small n.
- Does our way of determining the intertidal region let an error in?

**Already known (to be confirmed by the first step).**
- **The scored domain F** is the archive extraction intersected with truth inside the production's level range ± 0.25 m.
  The extraction keeps pixels wet in 10-90 % of the clear looks of the whole archive. By the deep review of
  2026-11-10, F is the same at every n.
- **Five scenes** already span 85-99.5 % of F's elevations, except at the Eo (amendment 8).
- **The window's class mask** (`pyintertidal/windows.py:294`) keeps a pixel when 0.10 ≤ f ≤ 0.90, where f is the wet
  share of its clear looks in the window.
  - With ≤ 10 clear looks, one wet and one dry look suffice. The detectable band is then the window's
    [lowest, highest] level.
  - From 11 clear looks it needs 2 of each. This is the step seen at Villaviciosa, n = 12.
- **In the largest window**, the common pixels whose truth lies outside that band carry 13-24 % of the good methods'
  squared error at Villaviciosa, the Eo and Mundaka 2017. This comes from the exploratory adversarial check of
  amendment 15.

**First step, read-only.** No number from it is a result. It establishes:
- how each of the nine methods treats a pixel of F that, in a window, is all wet, all dry, or has 0-2 clear looks:
  whether it abstains or returns a censored value;
- where the class mask filters what is scored;
- which arrays exist to draw full-box maps.

**Then, per truth, at n = 5, 6, 7, 8, 10, 12, 20 and the largest window.**
1. **Maps of the whole box,** at n = 5, 10 and the largest window:
   - the LiDAR truth (NMMA), with the true intertidal mask M outlined;
   - the window's water frequency f;
   - the window's class mask, F and the common pixels;
   - the class-mask pixels whose truth lies outside the window's detectable band, which should not pass;
   - the band's pixels that the mask misses.
2. **The vertical distribution,** at every window listed above:
   - the window's n no-delay levels;
   - against the histograms of truth elevation in M, F, the class mask and the common pixels;
   - with the band [k-th lowest, k-th highest level] marked for k = 1 and k = 2.
3. **Counts,** at every window listed above:
   - **Coverage** of M and of F by the class mask and by the common pixels, absolute and relative to the largest
     window.
   - **Outside the band:** the share of the class mask, and of the common pixels, whose truth lies outside the band;
     and how many of those passed with a single wet or a single dry look.
   - **An ideal mask,** assuming perfect water detection. It keeps a pixel when at least k of its clear looks have the
     level above its truth and at least k below, with k = ⌈0.10 × clear looks⌉. It is computed with no-delay levels,
     and also with MAREA's per-pixel delay where that delay is not zero. Its agreement with the real mask is reported.
   - **The RMSE of the nine methods** on the common pixels outside the band, against the rest.

**Output.** Notebook `notebooks/validation/v3_low_n_mask.ipynb`, into `results/v3_low_n_mask`. Real data only.

**After the read-only step (2026-11-13, before any number of the notebook was computed).** The step read the code and
checked it against the stored arrays. Its verification is still running. It established five things.
- **F is fixed and comes from the whole archive.** The extraction behind F uses every scene of the cube (498-1379, not
  the window): wet in 10-90 % of more than 30 clear looks. The range filter uses the production's no-delay elevation
  map ± 0.25 m, not the level series. F is identical in every run and every n, so at any n the coverage of M is capped
  at |F ∩ M| / |M| = 28-44 %.
- **The window's class mask filters what is scored.** At n ≤ 10 it asks for one wet and one dry look. In the stored
  n = 5 masks, a third to four fifths of the pixels pass with a single look of the minority class. At the largest
  window almost none do.
- **Censored values never reach the scores.** F2T, Tseng, SE, CXR and MAREA return censored values on all-wet or
  all-dry pixels, and the mask removes them before scoring. LT2D, WDB, DEA and NIDEM abstain there.
- **Two wet rules disagree where B03 + B08 ≤ 0.** Notebook 05 uses NDWI > 0, with NaN where the sum is 0. The archive
  extraction uses (B03 − B08) / max(B03 + B08, 1) > 0.
- **The mask counts an undefined NDWI as dry; the competitors drop it.** So a few masked pixels are all wet for F2T,
  Tseng, SE and CXR (114 at the Eo, n = 5).

**What this adds to the plan.**
- **The window's own mask over the whole box.** It is mapped and counted, split into inside F, outside F and outside M.
  It is the domain that a user with only those n images would have; F borrows that domain from the archive.
- **Scoring outside F.** For the window-mask pixels outside F, the notebook reports where the truth lies against the
  band. Two method-free estimates are scored there: the midpoint between the highest dry and the lowest wet level, and
  SE's quantile. They are labelled as outside the validation's domain.
- **Single-look pixels.** Pixels with one wet look or one dry look are a class of their own in maps and counts, with
  the width of their bracket.
- **Wet rule.** f and the masks use notebook 05's rule, which reproduces the scored mask. The number of looks where the
  archive's rule differs is reported, not changed.
- **The undefined-NDWI leak** is counted per window.
- **M** uses the 30-minute levels (amendments 7 and 8). Maps are cropped to M's bounding box plus 20 pixels.
- **Delayed levels outside the class mask** come from the window's band lags, rounded to the minute, and are said to
  be approximate.

**Simpler maps (2026-11-13, at the first author's request).** The maps keep three panels:
- the LiDAR truth;
- the water frequency f, unchanged;
- the window's intertidal mask over the whole box, in blue on white, with its size in pixels.

The panels for F and the common pixels, for the truth against the band, and for the band the mask misses are dropped.
Their counts stay in the tables.

**Two intermediate windows (2026-11-13, at the first author's request).** n = 50 and n = 70 are added to the tables,
the vertical distributions, the maps and the summary. n = 75 does not exist; the nearest windows are 70 and 80.

**Fixes after the independent verification (applied 2026-11-13, checked 2026-11-16).** The verification confirmed
every table. The confirmed problems were then fixed in the notebook, which ran end to end (server test
[omitido]). The changes:
- `mascara_caja.csv` splits "outside M" into pixels without LiDAR and pixels with LiDAR outside M.
- At n = 5 the "with delay" variant uses no delay (amendment 6), so it equals "without delay".
- The checks on E12, E5c, the reconstructed delay and the LiDAR grid are asserts.
- `horquilla.csv` adds the share computed on coherent brackets only. An incoherent bracket counts as "outside".
- The texts now say what the code does (the leak, the network cut), and the dead code of the dropped panels is removed.
- The vertical distributions draw the levels in purple and mark merged levels with ×k. They also give the box mask
  pixels without LiDAR.

Against the previous run, only the n = 5 "with delay" rows change. All other numbers are identical.

## Amendment 18 (2026-11-13, before any number below was computed): an alternative rule for the window's mask

**What the first author asked (2026-11-13).** How can the determination of the intertidal region be corrected so that
the coverage of F does not shrink when n grows? Coverage here counts pixels in F only. The noise outside F, mostly sea
pixels at n ≤ 10, is never scored.

**The rules compared.** Every rule works per pixel and window, on the clear looks, with notebook 05's wet rule and
no-delay levels.
- **A, the current rule:** at least ⌈0.10 × clear⌉ wet looks and as many dry looks.
- **B, a fixed minimum:** at least 2 wet and 2 dry looks, whatever n.
- **C, tide coherence:** at least 1 wet and 1 dry look, and the best level threshold misclassifies at most
  ⌊0.10 × clear⌋ looks. A misclassified look is a wet look below the threshold or a dry look above it. With 10 clear
  looks or fewer, C therefore asks for perfect separation.
- **D, the proposal:** B and C together.

**Reported per truth, over the ten windows of amendment 17** (n = 5, 6, 7, 8, 10, 12, 20, 50, 70 and the largest):
1. **Coverage of F** by each rule, and how many times it falls from one window to the next by more than 0.5 points.
2. **Truth outside the band:** for each rule, the pixels of F whose truth lies outside the band the rule can detect.
   The band is [m-th lowest, m-th highest level of the pixel's clear looks], where m is the rule's minimum count:
   k for A, 2 for B and D, 1 for C.
3. **Errors:**
   - The RMSE of the nine methods on the common pixels that each rule keeps. These exist only where rule A holds.
   - The RMSE of the two method-free estimates (the bracket midpoint and SE's quantile) on every pixel of F that each
     rule keeps.
4. **Outside F:** the box pixels outside M that each rule lets in.

**Output.** Notebook `notebooks/validation/v3_mask_rule_test.ipynb`, into `results/v3_mask_rule_test`. It is a
diagnostic: nothing changes in the methods or in the scoring.

**Two flaws in rule C, found after the run (2026-11-16).** The text above stays as registered.
- **Exactly 10 clear looks.** The sentence "with 10 clear looks or fewer, C asks for perfect separation" is wrong at
  exactly 10 clear looks, because ⌊0.10 × 10⌋ = 1. The notebook follows the formula.
- **C cannot remove noise.** The best threshold never misclassifies more than min(wet, dry) looks: placing it below
  or above every level misclassifies only the minority. So C accepts every pixel whose minority is at most 10 % of
  its clear looks, which are exactly the pixels rule A rejects. As formulated, C therefore cannot remove sea noise,
  and D inherits that.

## Amendment 19 (2026-11-16, the first author's decision, before anything below was computed): the validation domain

**What the first author decided.**
- The validation domain becomes the intertidal mask of the largest window: n = 120, or 110 at the Eo.
- Fer cleans by hand the noise that the water frequency leaves in it. The cleaned mask is the zone on which the real
  coverage is stated and every method is scored.
- A window whose mask covers more than that domain is truncated to it.
- A window that covers less reports its coverage as a percentage below 100.

**First step: an export for Fer, one per truth.** The truths are villaviciosa_2020, eo_2020, foz_2016, urdaibai_2017
and urdaibai_2024. Every layer is a GeoTIFF on the cube's grid (10 m, the cube's UTM CRS), over the whole box:
- the largest window's class mask, rule A as in notebook 05, without restricting it to F or M;
- its water frequency f = wet / clear;
- the clear and wet counts.

No truth enters the export.

**The export, done (2026-11-17).** Notebook `notebooks/validation/v3_mask_export.ipynb`, into `results/v3_mask_export`.
- Windows: n = 120 from `v3_nb05_nolimits_nmma_large`; the Eo's n = 110 from `_dense`.
- Mask coding: 1 = mask, 0 = not, 255 = no clear look.
- Checks (asserts): inside F, the mask and both counts reproduce the stored ones. The GeoTIFFs share the LiDAR's grid; only its header is read, not its values.
- Mask sizes (px), with how many lie in F:
  - Villaviciosa: 29 799 (28 073 in F);
  - the Eo: 63 274 (54 309);
  - Foz: 32 380 (27 101);
  - Mundaka 2017: 41 183 (25 862);
  - Mundaka 2024: 40 448 (29 807).
- Sent to Fer as a zip with a LEEME.txt.

**Then.** The scoring with the cleaned domain is a new notebook. It is written after Fer returns the masks and before
any number with them is read.

## Amendment 20 (2026-11-16, the first author's request, before anything below was computed): a report on five methods

**Methods.** CXR (E7), DEA, NIDEM, MAREA and MAREA without delay (the same inversion with τ = 0). The reason is to
understand first why some of them do better than MAREA. The other methods stay in the full tables.

**Content.**
- Error curves against n.
- Per-pixel error maps titled with the MAE, much larger than in validacion_v3 (at most two per page).
- The split of each method's error into a common part and its own part.
- Where each method wins or loses: elevation band, distance from the mouth, single-look pixels.

**Rules.**
- Same windows, truths and scoring as validacion_v3m, unless amendment 19's domain is ready first; if so, say which
  domain is used.
- Real data only.
- A reproducible notebook on the server, and a PDF report built from its outputs.

**Done (2026-11-17).** Notebook `notebooks/validation/v3_cinco_metodos.ipynb`, into `results/v3_cinco_metodos`; report
`reports/cinco_metodos_2026-11-17/cinco_metodos_2026-11-17.pdf`, 56 pages.
- **Domain:** validacion_v3m's, because amendment 19's domain is not ready.
- **Reproduction:** the 35 inputs carry v3m's sha256, and the 2 560 recomputed scores match v3m's tables (max diff
  2.2e-16 m).
- **Discrepancy found:** validacion_v3m scored MAREA at n = 5 with its fitted delay, not with amendment 6's no-delay
  rule. The report shows both values, and the first author decides which one stands.

## Amendment 21 (2026-11-16, the first author's request, before anything below was computed): the datum and the error floor

**Question.** EOT20's zero and the PNOA's NMMA are different datums. How much bias does that bring? Does it explain
the high error floor? Could the tide model be put on NMMA beforehand, and corrected?

**Already in place.** Since 2026-11-09, z_NMMA = z_level + C, with one C per truth (experiments/v3/datum_nmma.py):
- C runs from about +0.31 to +0.35 m, with a 1σ of about 0.055 m;
- it is built from the REDMAR gauge zeros tied to REDNAP and the 2011 mean sea level of this coast;
- Villaviciosa goes through Ferrol2, because Gijon2 has only a 1998 tie.

The common part c of the error remains after C: +0.41 / +0.45 / +0.18 / +0.05 / −0.17 m (Villaviciosa, Eo, Foz,
Mundaka 2017, Mundaka 2024; notebook v3_error_budget).

**What is studied, in order.**
1. **C's chain, link by link.** The REDMAR datum sheets, the 2011 mean-sea-level reference and its drift to each
   truth's year, the EGM08-REDNAP geoid of the PNOA heights, and the Ferrol2 route used for Villaviciosa against a
   Gijón route.
2. **Mean water level inside each ría against the open coast.** Estuarine set-up, from the inner gauges and the
   literature where they exist.
3. **The split of c into the parts each link can explain,** with what remains.
4. **The error floor.** How much the floor (RMSE² = c² + SD²) would fall if the explained part were removed with an
   independent reference, never with the truth.

**Rules.**
- No datum correction is adopted until it is attributed and the first author decides ("attribute before
  correcting").
- A correction fitted on the truth is excluded: it would be circular.

**First, exploratory pass (2026-11-16, one agent, local data only, not yet verified independently; scratch
scripts and outputs under the session scratchpad, datum_study/).**
- **C's range.** C runs from +0.31 to +0.38 m, not +0.31 to +0.35: Mundaka 2024 has C = 0.380.
- **An erratum in experiments/v3/datum_nmma.py.** The docstring cites A Coruna's 2011 mean sea level as +0.287; its
  REDMAR sheet gives +0.336. That changes Villaviciosa's C by about +0.017 m.
- **End to end, the datum is right within about ±0.05 m where it could be tested.** The test compares the LiDAR's
  water surface with the coastal level in NMMA at flight time:
  - Foz 2016, −0.02 m;
  - Mundaka 2024, +0.03 m against Bilbao3 and −0.02 m against EOT20 + C.
  - The Asturias 2020 block (Villaviciosa, the Eo) is untested.
- **c cannot be explained by C.** C would have to be off by 7.5σ (Villaviciosa) and 9.6σ (the Eo). Every alternative
  route through the chain raises C, and so raises c. Estuarine set-up has the opposite sign.
- **Putting the tide model on NMMA beforehand is equivalent to C.** It leaves c unchanged and only removes
  scene-to-scene non-tidal noise (at most 7 % of the variance).
- **Candidates for the remainder (+0.23 m at Villaviciosa, +0.28 m at the Eo, unattributed):**
  - a minimum water depth before NDWI turns positive: an optical hypothesis, with indications;
  - an Asturias 2020 LiDAR block that reads low: terrain below the lowest astronomical tide at both Asturian
    mouths, an indication only.
- **The decisive test.** Asturias 2020 LAZ tiles at the two mouths, with flight times, compared against the
  Gijon2/Ferrol2 gauges.

## Amendment 22 (2026-11-18, the first author's decisions, before anything below was computed): the window centred on the flight date, never moved

**What the first author decided** ("olvídate de desplazar el centro de ventana").
- The window of n holds the n screened scenes nearest in time to the real LiDAR flight date d: symmetric in time, a
  tie to the earlier scene, as `windows.symmetric`.
- The scenes come from the whole Sentinel-2 L2A archive, from its first scene to a fixed end, 2026-10-31. When one
  side runs out, the rest come from the other side. The centre is never moved: the window shifted to fit (the
  design's amendment of 2026-11-03) is not used in new runs.
- Only the missing years at the ends of a record are downloaded.

**Why.** The truth date was a placeholder, 15 July of the coverage year (the design, "Truth date"). The shifted window
can leave out a scene nearer the flight than scenes it keeps.

**The rule** (`pyintertidal.windows.nearest_in_archive`, tested in `tests/test_windows_archive.py`).
- **The archive:** every L2A acquisition over the truth's box up to 2026-10-31, the last day the downloads of
  2026-11-01 hold. No scene precedes the launch of Sentinel-2A (2015-06-23), so the archive from that day is the
  archive from its first scene.
- **The record:** the screened scenes held, screened as now (the production's transition-zone cloud share ≤ 10 %, an
  overpass time, a finite level). It is complete over its cover: the union of its yearly parts' requested extents
  (`cubes_v3/<site>/<year>.job.json`, one calendar year each), capped at 2026-10-31. Villaviciosa's 10-year cube has
  no ledger, so its cover is its first to its last date, 2016-01-01 to 2025-12-29.
- **Window(n):** the record's scenes sorted by |t − d|, a tie to the earlier t; the first n. T is the distance of the
  n-th.
- **Computed only when provable:** when [max(2015-06-23, d − T), min(2026-10-31, d + T)] lies in the cover. Every
  archive scene outside the record is then farther from d than T, so the window is the archive's.
  - Otherwise the window is reported, not computed, with the spans of that interval outside the cover. Those are the
    downloads. After them the window is computable, because adding scenes can only shrink T.
  - A record with fewer than n screened scenes is extended on the side nearest d, one year at a time.
- **Reported per window:** d and its rule; the scenes before, on and after d; the reach before and after d; T; the side
  that ran out; the span needed; the cover; the scenes' dates.

**The flight date d.** Recorded in `experiments/v3/sites.py` (`truth_date_a22`, `truth_date_rule_a22`,
`flight_days`). The truth files keep the provisional date in their records.
- **Several flight days:** d is the mean flight instant over the truth's scored pixels, rounded to a day. Each pixel
  takes the day, or the mean of the days, of the LiDAR points that formed it ("si superponemos todos los sobrevuelos,
  coger el día medio").
- **Villaviciosa 2020:** d = 2020-11-20, the GPS time of the LAZ points (one flight day; two tiles, 5.5 % of the
  mask).
- **Eo 2020:** d = 2021-03-15, the first author's choice: the middle of the PNOA Asturias lot (flown November 2020 to
  July 2021). Its flight day over the Eo is not published.
- **Foz 2016** (2016-08-23, about 70 % of the mask; 2017-02-25, about 22 %; both, 7 %) **and Mundaka 2024**
  (2024-08-11, about 96 % of the LAZ sample; 2024-09-14): d by the rule above, measured by
  `notebooks/validation/v3_flight_dates.ipynb` and written to `sites.py` before any of their windows is computed.

**The truths.**
- **Mundaka 2017 is dropped** (`urdaibai_2017`). Its entry stays, marked inactive. Four truths remain: Villaviciosa
  2020, Eo 2020, Foz 2016 and Mundaka 2024.
- **The Eo is restricted to its Asturian part:** the extent of the PNOA second-coverage Asturias lot
  (`Ambito_Asturias`, https://pnoa.ign.es/resources/archivos/estadoLidar/2Cobertura/), as a raster on the cube's grid
  (`data_v4/truth/pnoa_v3/fer_denoised/eo_2020_asturias_extent.tif`). Notebook 05 removes the truth outside it before
  F is built, so no window scores a pixel of the Galician lot (flown 2016-2017).

**The scored domain.** Window n scores M_n ∩ Q: M_n is its class mask (rule A, q = 0.10) on F, and Q is Fer's
hand-cleaned masks. A pixel new to a window's mask that Fer never reviewed is not in Q, so it is excluded. The
analysis with Q is amendment 23.

**Downloads.**
- Only the Eo needs one. Its record (2017-2023) holds 114 screened scenes, fewer than 120, and with d = 2021-03-15
  its larger windows reach into 2024.
- Eo 2024 (one yearly part, about 8-14 credits) is approved, on the first author's own openEO account.
- It is merged with 2017-2023, and the Eo's production is run again on the merged cube, into a new folder
  (`products_v3_eo_2020_a22_10m`). Under this amendment, the Eo's screened list, F and MAREA products are that
  production's; they are compared with the current ones.
- If the exact computation shows that any other year is needed (2016, 2025 or another), it is not downloaded. That
  window stays not computed and is reported, and the first author decides.

**Recomputed,** each into a new folder (`results/v3_datum_a22`, `results/v3_nb05_a22_*`, ...), nothing overwritten:
- the flight dates of Foz and Mundaka 2024;
- the datum constant C, by its own rule (the median over the windows), on the new windows;
- notebook 05 in its four setups, for the four truths: strict on NMMA (n = 20-120); n = 15, 10 and 5 without the
  minimums; the large (n = 20-120) and the dense (n = 6-110) windows without the minimums;
- then the derived notebooks, the mask export for Fer, and every figure and table taken from these runs.

**Not recomputed:**
- the cubes and productions of Villaviciosa, Foz and Mundaka 2024, and every truth file (the Eo's restriction is
  applied when the truth is read);
- the methods, the class mask, the datum rule, the scoring and the window sizes;
- the Dutch validation; the maps-only sites (their windows lie inside their cubes and no side runs out, so they do not
  change); Mundaka 2017;
- the diagnostics of amendments 1-21: their records stand for the windows they used.

**The old rule stays reproducible.** `windows.symmetric` and `windows.shifted_to_fit` are unchanged and remain the
default of every entry point, so the runs of record can be repeated as they were. A new run selects this amendment
explicitly: `NB_WINDOW_RULE=a22` (notebook 05, the production, the mask export), `--rule a22`
(`experiments/v3/datum_nmma.py`) or `window_rule="a22"` (`open_truth`).

**Checks.**
- Planning check (dates only, 2026-11-18): at the provisional dates, the rule gives every window of record that the
  old rule computed, Foz's shifted ones included. The Eo's n = 120 stays not computed (114 screened scenes).
- Each window's scene dates are stored with its arrays (`<key>_n<n>_scene_dates`), and `open_truth` asserts that it
  rebuilds the same window.
- The gauge median of every boundary is unchanged (notebook 05 asserts it against the datum record).

**The flight dates, measured: the details fixed before computing (2026-11-19, before any d was computed).** Notebook
`notebooks/validation/v3_flight_dates.ipynb`, into `results/v3_flight_dates`. The LAZ are read by
`experiments/v3/laz_flight_days.py` in the LAZ environment.
- **The scored pixels:** the n = 120 domain (the Eo's n = 110). It is the exported class mask (`results/v3_mask_export`)
  on F (`results/v3_nb05_nolimits_nmma`), asserted equal to that window's stored mask.
  - When Fer's mask Q is on the server (`data_v4/truth/pnoa_v3/fer_denoised/`), the domain is also cut to Q, and that d
    is the one used. d without Q is given beside it.
  - The Eo's domain is cut to its Asturian extent.
- **The points that formed a pixel:** the LAZ points of class 2 (ground) and 9 (water) in its 10 m cell, neither withheld
  nor flagged overlap. Class 12, the overlap class of these files, is left out.
  - A pixel without such points takes those of its 3 × 3 neighbours.
  - Failing those, it takes its own points of any class but noise (7, 18).
- **Time:** each tile's GPS time is checked against its values, not only against the header bit. Adjusted standard GPS
  time goes to UTC with the leap seconds in force (17 s in 2016, 18 s from 2017). A point's day is its UTC day.
- **A pixel's day:** the mean of its points' days, each point counting once. Check: each day present counting once.
- **d:** the mean of the pixels' days, each pixel counting once, rounded half up to a day. Check: the UTC day that holds
  the mean of the points' instants.
- **Where the LAZ cannot tell** (no tile holds the pixel, or no point is near it):
  - **Foz:** the official dated trajectories of the Galicia-Este lot (`VLC_graf_real_GAL_E_trayectorias_fecha`, in
    "2016 GALICIA E H29.rar"). Each is widened by the swath half-width measured on the LAZ: per LAZ line, the 99th
    percentile of the distance from its cells to its nearest trajectory of the same day; the largest over the lines.
    A pixel takes the mean of the dates of the trajectories that cover it.
  - **Elsewhere, and in Foz beyond the trajectories:** no official file dates the passes (the third coverage
    publishes none; Asturias publishes only its flight plan). Each LAZ flight line is extended as a straight strip:
    along its track (the regression of its points' positions on their GPS time) across the box, and across the track
    over the extent of its cells. A pixel takes the mean of the days of the strips that cover it. This is an inference
    from the flight geometry, not a record, and it is reported apart.
  - A pixel covered by none stays undated.
- **Uncertainty:**
  - the shares of the domain dated by the LAZ, by the trajectories and by the strips, and the undated share;
  - the shares by day and the spread of the pixels' days;
  - d from the LAZ-dated pixels only;
  - bounds: every pixel with several candidate days at its earliest or at its latest, and every undated pixel at the
    first or the last day of its lot's published flight period (Galicia-Este August 2016 to February 2017; Asturias
    November 2020 to July 2021; País Vasco, third coverage, July to September 2024).
- **The fixed values stay:** Villaviciosa d = 2020-11-20 (the notebook gives its LAZ measurement and share), and the Eo
  d = 2021-03-15 (no LAZ; the notebook gives the Asturian domain).
- **The Eo's Asturian extent** (`data_v4/truth/pnoa_v3/fer_denoised/eo_2020_asturias_extent.tif`), if not there yet:
  - the source is the official `Ambito_Asturias.zip` (sha256 5af53be5…);
  - it is projected to ETRS89 / UTM 29N, the LiDAR's frame and the numbers of the Eo grid;
  - it is burned by pixel centre (1 inside, 0 outside) on the grid of `results/v3_mask_export/eo_2020_n110_mascara.tif`;
  - it is written only if absent, with its source URL and sha256 in its tags.
- **The official files** are kept with their URL and sha256 in `data_v4/truth/pnoa_v3/pnoa_flight_info/`. The four
  members of the trajectory shapefile match the CRC32s stored in the RAR.

**The flight dates, measured (2026-11-19).** The notebook ran on [omitido] into `results/v3_flight_dates`
(`fechas_vuelo.csv`, `reparto_dias.csv`, `laz_teselas.csv`, `laz_pasadas.csv`, the executed HTML). Fer's Q was on the
server, so the domain is M ∩ F ∩ Q. Without Q every d is the same.
- **Time encoding.** Foz's 11 tiles (LAS 1.2) set the header bit to GPS week time, but their values are adjusted
  standard GPS time. The 2 Villaviciosa tiles and the 13 Mundaka 2024 tiles agree with their bit. Every day falls in
  its lot's published period.
- **Foz 2016: d = 2016-10-07** (27 065 pixels).
  - The LAZ date 99.99 % of the pixels: 2016-08-23 alone 70.1 %, 2017-02-25 alone 22.4 %, both 7.4 %. Three pixels
    are dated by the official trajectories (half-width 1 567 m).
  - The mean of the pixels' days is 2016-08-23 + 45.2 days. The LAZ-only d and the day of the points' mean instant
    are the same day.
  - Counting each day present once, instead of each point, gives 2016-10-11.
  - No pixel is undated, so the bounds are d itself. The pixels' days spread with an SD of 78 days.
- **Mundaka 2024: d = 2024-08-11** (29 708 pixels).
  - Every dated pixel is 2024-08-11. The LAZ date 11.5 %, and the straight strips of their lines 76.1 %.
  - 12.4 % stay undated, in two east-west bands (northings 4 798-4 799 and 4 804-4 805 km) between lines of that day.
  - The only line of 2024-09-14 (211, 10:34 UTC) flew over Gernika (northings 4 795-4 796 km), at least 1.8 km south
    of the domain's southern edge (4 797.8 km). No scored pixel holds a point of it. The 4.3 % share of 2024-09-14 in
    the report of 2026-11-18 was of the truth pixels in the tiles held, not of the scored domain.
  - Bounds, with the undated pixels at the ends of the lot's period (July-September 2024): 2024-08-06 to 2024-08-17.
- **Villaviciosa 2020: d = 2020-11-20, as fixed.**
  - Of the 28 017 pixels, the LAZ date 5.2 % and the strips 10.1 %, all 2020-11-20. 84.7 % stay undated.
  - Bounds with the lot's period: 2020-11-04 to 2021-06-22.
- **Eo 2020: d = 2021-03-15, as fixed.** No LAZ. The Asturian extent keeps 37 672 pixels and removes 16 631 of
  M ∩ F (30.6 %). Bounds: the lot's period, 2020-11-01 to 2021-07-31.
- **The Asturian extent** was already on the server, written by `notebooks/validation/v3_fer_masks_qa.ipynb` (sha256
  184a9a94…). This notebook's rule gives the same raster: 0 pixels differ.

**The Eo's record with 2024: the details fixed before computing (2026-11-19, before Eo 2024 was downloaded).**
- **The years, on the 2017-2023 record.** A dates-only check with the committed `nearest_in_archive`: 114 screened
  scenes, the cover the ledgers prove (2017-01-01 to 2023-12-31), d = 2021-03-15.
  - n = 5-97 are computable now; n = 98-111 need 2024 only.
  - n = 112-120 need 2024 and, as an upper bound, 2025 (and 2026 from n = 115, where the record holds fewer than n
    scenes and the rule extends the side nearest d, the future, one year at a time). No n needs 2016.
- **What 2024 must hold.** The catalogue lists 73 acquisitions of 2024 over the box (STAC metadata, no download).
  - Every window n = 5-120 is computable on 2017-2024 when 2024 holds at least 9 screened scenes: the record holds
    111 within 1 387 days of d, the distance of 2024-12-31. With none, n = 112-120 would need 2025.
  - The Eo's years held 10-23 screened scenes each.
  - So 2024, which every n >= 98 needs whatever it holds, is downloaded. If it holds fewer than 9, the windows that
    then need 2025 are not computed and are reported, and nothing else is downloaded.
- **The download:** `experiments/download_cube_v3.py eo:2024` with the server's default openEO configuration (the first
  author's account, checked with `--expect-account`).
  - Its ledger is `cubes_v3/eo/2024.job.json`. The overpass times of its dates are added to
    `products_eo_10m/overpass_times.json`; the entries already there are checked unchanged.
  - It is merged with 2017-2023 into `ndwi_cube_eo_2017-2024_10m.nc`. The parts and the 2017-2023 cube are kept.
- **The screening: the production reference map kept fixed.** The map is the 2017-2023 production's: pass 1 of
  `reference_and_clouds` over the 2017-2023 cube, with the production's settings. It is not redone with 2024, the policy
  of `experiments/light_to_extraction.py`.
  - Every scene of the merged cube is screened by pass 2 on that map: its cloud share over the whole frame when at
    most 5 % of it is bad, else over the transition zone; usable at most 10 %.
  - So a 2017-2023 scene keeps its screening. Checked: the map's class counts are the production's; the 2017-2023
    cloud shares are those of the 2017-2023 cube; the usable list equals `results/v3_search/eo_2020_S.json`.
  - Beside it, the screening with the map recomputed over 2017-2024 (what the production notebook and notebook 05
    compute on a cube) is computed and compared. It is not the record.
  - The screened list (the usable scenes, as `results/v3_search` lists them) goes to
    `results/v3_search_a22/eo_2020_S.json`, where `config('eo_2020', 'a22')` reads it.
- **The production** of the merged cube goes to `products_v3_eo_2020_a22_10m` (the production notebook with
  `NB_WINDOW_RULE=a22`).
  - Its MAREA record is the list above, with an overpass time and a finite level. Its other steps are the
    production's on the 2017-2024 record: the extraction and its pixels, the no-delay range, MAREA's lags and
    inversions.
  - When the recomputed map gives the same usable list, the notebook runs as committed, and its record is asserted
    equal to the list.
  - When it does not, the fixed map's list stays the record of the production and of every amendment-22 run of the
    Eo, and the notebooks are given it before they run.
- **The gauge.** The boundary of 2017-2024 makes `make_boundary` look for fer2's record of that exact period. It is not
  cached: fer2 is cached for 2015-2025, in other periods.
  - It is fetched from the IOC into a temporary folder. It is put in `data_v4/gauges` only if the station's merged
    record (`load_cached_ioc`: its samples and their levels) stays the same. Then the gauge median (2.226 m) and every
    boundary of every truth are unchanged.
  - Otherwise it is not put there and the production is not run; this is reported.
- **Reported, against the current production:** the screened list (the scenes added, and any changed), the
  extraction's pixels, the no-delay range and MAREA's lags; the windows n = 5-120 by `nearest_in_archive` on the
  cover the ledgers then prove (2017-01-01 to 2024-12-31); the credits and the times. Notebook
  `notebooks/validation/v3_eo_a22_record.ipynb`, into `results/v3_eo_a22_record`.

**The reruns of Villaviciosa 2020, Foz 2016 and Mundaka 2024: the checks fixed before their scores were read
(2026-11-19).** Written after the datum and the windows' dates below were computed, before any score of the reruns was
read.
- **The runs** (`notebooks/validation/run_v3_a22_on_server.sh`, at commit 8defd3e; logs in `logs/v2/claude/v3_a22_runs`):
  - the datum: `experiments/v3/datum_nmma.py --rule a22`, its committed `main()` restricted to these three truths (the
    Eo's record with 2024 is a run of its own), into `results/v3_datum_a22/datum_nmma.json`;
  - notebook 05 in the four setups, with `NB_WINDOW_RULE=a22`, `NB_DATUM` that file and `OMP_NUM_THREADS=4` as in the
    runs of record, into `results/v3_nb05_a22_nmma`, `results/v3_nb05_a22_nolimits_nmma`,
    `results/v3_nb05_a22_nolimits_nmma_large` and `results/v3_nb05_a22_nolimits_nmma_dense`.
- **Already computed (dates and the datum, no score).**
  - Every window n = 5-120 of the three truths is computable on its record: no download.
  - Scenes replaced against the runs of record: Villaviciosa 5-14 at every n (all of them up to n = 12); Mundaka 2024
    1-5 at every n; Foz 2-6 for n = 5-50 and none from n = 60, where the past runs out. The planning's "none from
    n = 45" was for d = 2016-08-23.
  - C, in m above NMMA, before and after: Foz +0.3133 and +0.3121; Mundaka 2024 +0.3802 and +0.3795; Villaviciosa
    +0.3405 and +0.3548. Villaviciosa's windows n = 5-20 moved from summer to autumn and winter, and their mean zero
    rose 3-5 cm; its median moved from the n = 10 window to the n = 40 one.
- **Checked** in `notebooks/validation/v3_a22_rerun_checks.ipynb` (into `results/v3_a22_rerun_checks`), asserted unless
  said otherwise:
  - every window of the datum and of notebook 05 (`<key>_windows.json`, the scene dates in the npz, the score rows'
    first and last dates) is `nearest_in_archive` on S at d, with the S each run printed;
  - the old rule (`shifted_to_fit` at the provisional date, the cube's span as the cover) gives every window of the runs
    of record: its dates, half-width, scenes before and after, centre and shift;
  - at the windows whose scenes do not change (Foz n >= 60), the truth on the common pixels moves by exactly −ΔC.
    Reported: the pixels that leave or enter F at the edges of its range, the per-pixel arrays that differ on the
    common pixels, and MAREA's RMSE and bias against those of the old estimates with the truth moved by −ΔC;
  - reported: MAREA's RMSE and bias before and after at every n, and the run times.

**The reruns of Villaviciosa 2020, Foz 2016 and Mundaka 2024: results (2026-11-19).** All 12 runs of notebook 05
finished. `notebooks/validation/v3_a22_rerun_checks.ipynb` ran on [omitido] into `results/v3_a22_rerun_checks`, and every
assert held.
- **The windows.** All 84 windows of the four setups, and the 27 of the datum, are `nearest_in_archive`'s on S at d
  (S as each run printed it: 305, 140 and 197 scenes). The old rule gives every window of the runs of record. The
  scenes replaced are those given above.
- **C** in m above NMMA, before and after (its spread over the 9 windows): Villaviciosa +0.3405 and +0.3548, +1.43 cm
  (spread 2.7 and 5.4 cm); Foz +0.3133 and +0.3121, −0.12 cm; Mundaka 2024 +0.3802 and +0.3795, −0.07 cm.
- **The windows whose scenes did not change** (Foz n = 60-120 in the strict, large and dense setups, 11 windows):
  - no pixel left or entered F;
  - every per-pixel array (50-51 per window) is the same on every pixel, and the truth moved by −ΔC (to 6e-17 m);
  - MAREA's bias and RMSE are those of the old estimates with the truth moved by −ΔC, to 0.0 mm: the bias moved
    −0.12 cm and the RMSE −0.04 to −0.05 cm.
- **MAREA (V0), strict setup:** RMSE and bias in m, before and after.

  | truth | n = 20 | n = 60 | n = 120 |
  |---|---|---|---|
  | Villaviciosa 2020 | 0.674 / +0.468 → 0.549 / +0.303 | 0.590 / +0.384 → 0.593 / +0.383 | 0.534 / +0.372 → 0.601 / +0.439 |
  | Foz 2016 | 0.420 / +0.215 → 0.387 / +0.224 | 0.432 / +0.281 → 0.432 / +0.280 | 0.387 / +0.234 → 0.386 / +0.233 |
  | Mundaka 2024 | 0.462 / +0.039 → 0.426 / +0.066 | 0.510 / +0.017 → 0.504 / +0.038 | 0.487 / +0.046 → 0.495 / +0.045 |

  - The large setup gives the same to 0.4 cm at these n.
  - The small windows change more. Villaviciosa n = 6-12 went from 0.96-1.01 m to 0.60-0.73 m, and n = 5 from 0.690
    to 0.734 m. Foz n = 5-6 went from 0.31-0.33 m to 0.47-0.48 m, with 14 900 then about 23 400 pixels scored. Mundaka
    2024 n = 5 went from 0.763 to 0.595 m.
  - Every n and setup: `results/v3_a22_rerun_checks/marea_antes_ahora.csv`.
- **Times.**
  - The datum took 2 min 16 s.
  - Notebook 05 took 151 kernel-minutes (4.9-22.2 min per run). That was 34.5 min of wall time, with six kernels at
    once (two lanes per truth, `OMP_NUM_THREADS=4`) beside other jobs (load up to 29 on 20 threads).
  - Peak kernel memory, sampled every 20 s, was about 3.8 GB; at least 44.9 GB of memory stayed free.
- **The datum file holds these three truths only.** The Eo's record must be added to it without changing them.

## Amendment 23 (2026-11-19, Fer's plan, adopted by the first author, before any number below was computed): the validation on Fer's cleaned masks

**The plan** (Fer, adopted by the first author on 2026-11-19): "primero comparar MAREA vs LIDAR: a nivel global con
RMSE y bias y a nivel espacial con los mapas de error. Segundo correr otros métodos (2 o 3, no más) y ver cómo se
comparan [...] con el LIDAR y con MAREA, [...] a nivel global con el RMSE. [...] usar diferentes ventanas (no muchas) y
ver si se aprecia alguna tendencia en los errores; ejecutarla solo dentro de estas máscaras intermareales_n120_denoised,
donde además haya datos del lidar y datos de los métodos para esa ventana en concreto." The choices below are this
amendment's defaults. The first author can change any of them before the final run; a change is dated here.

**Done before this amendment, on the masks only** (no truth or method value was read together with Q).
- `notebooks/validation/v3_fer_masks_qa.ipynb` (into `results/v3_validation_fer/qa_mascaras`). Fer's four masks are in
  `data_v4/truth/pnoa_v3/fer_denoised/`, unchanged (sha256 in its `SHA256SUMS`), on the export grids. Fer only removed
  pixels, almost all of them whole blobs far from the rest. Q, the value 1: 29 613 (Villaviciosa), 62 041 (the Eo),
  31 417 (Foz) and 38 823 px (Mundaka 2024). At Mundaka 2024, 744 no-look pixels (255) became 0, one block at sea; Q
  does not change with them.
- The Eo's Asturian extent (`eo_2020_asturias_extent.tif`, sha256 184a9a94…), burned by pixel centre from
  `Ambito_Asturias.zip`: 43 774 of the Eo's 62 041 Q pixels lie inside.
- A read-only map of the runs. In every run of record F (indices and truth) is the same, the methods have values only
  on F ∩ M_n, and a window's pixels are not nested across n.
- The flight-dates notebook (amendment 22) used Q only to choose the pixels it dates.

**Truths.** Villaviciosa 2020, the Eo 2020 (its Asturian part), Foz 2016 and Mundaka 2024 (amendment 22).

**Methods.** MAREA as run (with its delay at every n ≥ 20), and CXR (E7), DEA and NIDEM, the three of amendment 20.
MAREA without delay is a variant of MAREA that shows what the delay does. It is reported beside MAREA, never counted as
a fourth method, and it does not narrow the common domain.

**Windows.** n = 20, 40, 80 and 120 of the amendment-22 runs without the minimums
(`results/v3_nb05_a22_nolimits_nmma_large`): one set of rules at every n (amendment 5), every method computable at
every window, and the setup Fer's masks came from. If the Eo's n = 120 is not computed, its fourth window is its
largest computed one (`_dense`), labelled. The strict runs (`results/v3_nb05_a22_nmma`, each method with its own
minimums, as validacion_v3m) are scored by the same code into one extra table, for comparison with earlier reports;
they enter no figure.

**The sets, per truth.** At the Eo every set is cut to the Asturian extent.
- **Q:** Fer's mask = 1, as delivered, never rebuilt from new windows. **E:** the exported mask Fer reviewed
  (`results/v3_mask_export`); Q ⊂ E.
- **F:** the run's scored domain: the archive extraction ∩ valid LiDAR ∩ truth inside the range of the production's
  no-delay map ± 0.25 m.
- **M_n:** window n's class mask (rule A, q = 0.10) over the whole box, rebuilt from the cube as `v3_mask_export`
  does. Inside F it must equal the stored mask.
- **A(n, m) = F ∩ M_n ∩ {m has a value}:** what notebook 05 scores.
- **The validation domain D(n, m) = Q ∩ A(n, m):** inside Fer's mask, with LiDAR, and with a value of method m in
  window n.
- **The common domain C(n):** the pixels of D where all four methods have a value. **The fixed domain Φ(m):** the
  pixels in D(n, m) at all four windows.

**How F interacts with Q.** Notebook 05 stores truth and estimates only on F, so F caps the part of Q that can be
scored. A pixel of Q outside F has no value from any method and is not scored. It is counted, split into: outside the
extraction; inside it without LiDAR; with LiDAR outside the range. In the runs of record that part is at most 1 726 /
8 965 / 5 279 / 10 641 px (E outside F; Villaviciosa, the Eo, Foz, Mundaka 2024), of which 1 299 / 451 / 140 / 777
lie outside the extraction. F depends on C through the range filter, and amendment 22 changes C, so F is read from
each amendment-22 run, never from a run of record. At the Eo, notebook 05 (amendment 22) removes the truth outside the
extent before building F, so F is already Asturian.

**Primary results.**
1. **MAREA against the LiDAR,** per truth and window, on D: N, RMSE, bias (mean and median of p − t), MAE and SD
   (population, so RMSE² = mean² + SD²). No score on fewer than 30 pixels.
2. **Error maps** of p − t on D: MAREA at every window; MAREA without delay, CXR, DEA and NIDEM at n = 120. Q without a
   value is light grey and outside Q is dark (the `accuracy` colours). The scale is PuOr_r from −L to +L, with one L
   per truth: the 90th percentile of |p − t| over that truth's maps, rounded up to 0.1 m. PNG and GeoTIFF.
3. **The other methods:** the same scores on each method's own D and on C(n); RMSE(m) − RMSE(MAREA) on C(n); and, for
   the delay, RMSE(MAREA without delay) − RMSE(MAREA).
4. **The trend:** RMSE and mean bias against n, per truth and method, on D(n, m). They are also given on Φ(m), because
   the pixels change with n.
5. **A compact summary table.**

**Uncertainty: a spatial block bootstrap.**
- **Unit:** squares of 50 × 50 pixels (500 m) of the cube's grid, counted from its top-left pixel. Sensitivity:
  100 × 100 (1 km).
- **Resamples:** per truth, the blocks holding any pixel of any A(n, m) are drawn with replacement, as many as there
  are, 2000 times. The generator is `numpy.random.default_rng(20261119)`, started afresh for each truth and block
  size. The same draws serve every window, method and set, so differences are paired.
- **Interval:** the 2.5th to 97.5th percentiles, for RMSE, mean bias and their differences. A resample in which a set
  has fewer than 30 pixels gives no value for it. An interval is not given when more than 5 % of the resamples give
  none.
- **Verdicts:** a difference is a fall or a rise only when its interval excludes 0; otherwise it is "not
  distinguishable". A verdict that changes with 1 km blocks is marked. The trend reads RMSE(20) − RMSE(largest); the
  comparison reads RMSE(m) − RMSE(MAREA) on C(n).

**Secondary analyses** (the first author's questions of 2026-11-18, from the same run).
1. **Coverage per n:** |M_n ∩ Q| / |Q| over the box; |D(n, m)| / |Q| and / |Q ∩ F|; |C(n)| / |Q|.
2. **Noise share:** |M_n \ Q| / |M_n| over the box. It is split into removed by Fer (E \ Q) and never reviewed
   (outside E), each inside and outside F.
3. **Error of the noise pixels where they have values** (inside F only): the scores of p − t on A(n, m) \ Q, with the
   same split.
4. **Compensation:** do few-image windows look better because noise pixels with a low error lower their RMSE?
   - Per truth, method and window: R_all, the RMSE on A(n, m) (no Q; the run's own score, asserted equal to it);
     R_Q, the RMSE on D(n, m); Δ = R_all − R_Q; and the noise share of A(n, m).
   - **Rule:** for a truth and method, compensation explains part of the small-n advantage when Δ(20) < 0 and
     Δ(20) − Δ(largest) ≤ −0.01 m, both with intervals below 0. Per method, the answer is "yes" when this holds at
     three or more of the four truths, "no" when it holds at none, and "mixed" otherwise.
5. **The archive** ("si eso afecta al archivo también"): the same noise share, with the same split, for the production
   mask (the extraction behind F, from every cube scene) and for the class mask of every screened scene of the run's
   record. F \ Q, the part of the scored domain outside Fer's mask, is counted.

**Runs.**
- **The final** runs on the amendment-22 outputs once they exist, into `results/v3_validation_fer/` (its
  `qa_mascaras/` untouched). A truth whose amendment-22 run does not exist is reported as pending; no run of record
  stands in for it.
- **Before that, a code test** runs on the windows of record (`results/v3_nb05_nolimits_nmma_large`), Villaviciosa
  2020 only, into `results/v3_validation_fer_test/`. Its centre moves by 128 days under amendment 22 (2020-07-15 to
  2020-11-20), so the test's numbers say little about the final ones. They are not results, they are not reported, and
  they change nothing here. A fix the test needs is dated below.

**Not done.**
- No method, window, datum, class mask, F or Q is changed or tuned, and no offset is removed or centred (amendment 21).
- Notebook 05 is not rerun: Q outside F is counted, not scored.
- No other method (LT2D, F2T, Tseng, SE, WDB), no other window, and no download.
- The 255 pixels are not Q and are never scored.

**Notebook:** `notebooks/validation/v3_validation_fer.ipynb`. The run's folders are a parameter: `NB_WINDOW_RULE=a22`
for the final, `shifted` for the test.

**Code test (2026-11-19; it changes nothing above).**
- The notebook was tested on **Foz 2016**, not Villaviciosa 2020: the workflow that built it assigned Foz. Foz's
  windows of record for n = 40-120 are shifted, so the test also ran them; under amendment 22 its n = 60-120
  windows hold the same scenes as those of record (first and last dates of
  `results/v3_nb05_a22_nmma/foz_2016_windows.json`; n = 20 and 40 differ).
- Run on [omitido] at commit 8defd3e9 (the amendment-22 code; the notebook also opens the truths with 8fdec37's code)
  with `NB_WINDOW_RULE=shifted NB_TRUTHS=foz_2016`, into `results/v3_validation_fer_test/` (mirrored locally), in
  0.9 min. Every assert passed: the masks' and the extent's sha256, the grids, |Q|, F's truth = LiDAR − C, the
  rebuilt M_n with its clear and wet looks equal to the stored ones inside F, the n = 120 M_n equal to the exported E
  over the whole box, the all-scenes mask equal to `v3_nb05_nmma_ninf`'s inside F, 60 scores reproducing
  `foz_2016_scores.csv`, RMSE² = mean² + SD², the bootstrap with every block once giving the point values, and the
  GeoTIFFs reread as p − t on D.
- Its numbers are not results and are not reported. No fix to this design was needed. Two debug runs in /tmp
  (deleted) changed only the figure code: the test heading goes on two lines in a one-column figure.
- Choices inside this amendment: every table carries a `modo` column (`final` or `PRUEBA`); MAREA without delay is
  scored on C(n) where it has a value, and the delay difference is paired on those pixels; R_all is asserted equal
  to the run's own score wherever A is not cut by the Asturian extent (everywhere under amendment 22); each map PNG
  has a one-line key to its greys under the title.
- The final run is the same command with `NB_WINDOW_RULE=a22` (the default) and no `NB_TRUTHS`, once
  `results/v3_datum_a22` and the four truths' `results/v3_nb05_a22_nolimits_nmma_large`, `_dense` and `_nmma`
  exist.

## Amendment 24 (2026-11-19, before any number below was computed): the water reading as the source of the common offset

**What the first author asked.**
- On 2026-11-18 ("investiga esto"), about the candidate put to them: the satellite reads a pixel as wet only once some
  water lies on it, which raises the elevation; the flood/ebb shift of the NDWI ranks like the offset; if confirmed,
  the offset could be estimated from the images and corrected beforehand, as a pre-registered change tested on a
  separate site.
- On 2026-11-19 ("continúa por esas líneas de investigación"): the detection depth at the four truths, its relation
  with bed brightness and turbidity, its sensitivity to the NDWI threshold, and the Eo's Asturian part against its
  Galician part, with this amendment's rules fixed before computing. Two lines come from the evidence they read and
  are added here: the RTK at Villaviciosa (e) and the physical bound (f).

**Status.** Attribution, not correction. Nothing is corrected, for the [omitido] or for the report. The
four truths are development data, so no number here can confirm a correction (part G).

**Read before this amendment** (exploratory reads of stored outputs, 2026-11-18 and 19).
- **What is attributed.** c (amendment 21) mixes the reading with each method's own choices: MAREA's midpoint, for
  one, sits above its own NDWI = 0 crossing (pixel median +0.06 to +0.20 m). The part that belongs to the NDWI = 0
  reading is the bias of the method-free threshold (amendment 16 item 2): +0.238 / +0.279 / +0.042 / −0.239 m at
  Villaviciosa, the Eo, Foz and Mundaka 2024, where c is +0.410 / +0.447 / +0.177 / −0.173 m. This amendment
  attributes that part.
- **The clue does not discriminate.** The flood/ebb shift that ranks like the offset (amendments 1-2: half the
  difference of t50, +28 / +48 / +12 / −20 min) is timed from the crossing modelled with the truth. It is the vertical
  offset written in minutes, and it needs the truth. A pure detection depth and a pure reference error both give that
  symmetric signature, so the reading of 2026-11-10/11 ("a reference error, not index physics") does not follow from
  it. Amendment 12's truth-free test (z_f − z_e) cannot see a symmetric offset.
- Depth waterlines exist only for Villaviciosa (flood +0.224 m, ebb +0.244 m) and the dropped Mundaka 2017.
- **Bed brightness, seen.** Within each truth, pixels whose exposed looks are brighter in the NIR (lower NDWI) carry
  larger errors (amendment 16 item 7: partial r −0.37 to −0.56). Across the four truths, the site median of that NDWI
  (−0.290 / −0.399 / −0.295 / −0.203) correlates with the offset (r = −0.86; slope −2.55 m per unit NDWI on the
  threshold's bias, −3.05 on c), with Foz the misfit. The second relation is tested below as a prediction, not used as
  evidence.
- **The reference side is bounded, not closed.**
  - EOT20 at the overpasses: ±2 cm, in the tidal band only.
  - EOT20 minus Gijón at Villaviciosa's scenes: +0.06 m, each on its own zero.
  - EOT20 + C against the gauges' sea at the 2020 flight: within about ±0.1 m, its sign depending on the gauge and its
    tie (one afternoon).
  - The datum closes within ±0.05 m at Foz and Mundaka 2024, and is untested in the Asturias 2020 block.
  - LiDAR minus RTK at Villaviciosa: −0.002 m (both use the same geoid).

**The two readings.** Where a pixel turns wet, the modelled depth of water over its truth, d = h(t − τ) − z, is
d50 = δ + ε.
- **H_w, the water reading:** δ ≠ 0. Either NDWI > 0 needs some water over the bed (δ > 0: a film or turbid shallow
  water still reads dry), or a wet bed reads wet before the water arrives (δ < 0). δ varies with the optics: the
  bed's and the water's brightness in the NIR, and floating plants.
- **H_ref, a reference error:** ε ≠ 0. ε is the level's error (positive when the model is too high), plus C's excess,
  plus how far the truth lies below the bed (negative on a water surface).
- Both can hold. A constant ε cannot make d50 follow the optics within a truth, physics sizes δ without the truth, and
  the NIR band bounds ε.

**Data** (all on the server; nothing is downloaded).
- **Truths:** Villaviciosa 2020, Eo 2020, Foz 2016 and Mundaka 2024. Mundaka 2017 is out (amendment 22), and its
  earlier numbers are history only.
- **Windows.**
  - Primary: the windows of record, `results/v3_nb05_nmma`, n = 120 (the Eo's n = 100). They are the windows of
    amendments 1-3 and of c.
  - Robustness: the all-scenes window, `results/v3_nb05_nmma_ninf` (n = 305 / 114 / 140 / 197).
  - Amendment 22's windows change which scenes are used, not the mechanism, and are not used here.
- **Pixels:** each window's scored pixels. The primary version of each truth:
  - the Eo: its Asturian part (`data_v4/truth/pnoa_v3/fer_denoised/eo_2020_asturias_extent.tif`, value 1, sha256
    184a9a94…); its Galician lot enters (d) only;
  - Foz: without its flight-water cells (class-9 points, `results/v3_flight_water_foz/puntos.npz`, n_water ≥ 1);
  - Mundaka 2024: without its floor zone, truth ≤ −0.07 + 0.10 m on the level's zero (the floor of amendment 16
    item 8);
  - Villaviciosa: all its scored pixels.

  Reported beside: Foz with its water, Mundaka 2024 with its floor, the whole Eo, and each truth inside Fer's Q
  (amendment 23). Q is not primary here because the offsets to attribute were measured without it.
- **Looks:** every clear look (SCL 4-7) with a defined NDWI. A look is wet when NDWI > 0. B03 and B08 come from
  `results/v3_search/<key>_bands.npz`. The cubes hold no red band, and SWIR is not used, so the water's turbidity is
  read from B08.
- **Level:** the production level at the pixel's delay τ, h(t − τ), with notebook 05's τ (primary); τ = 0 is reported.
  The phase is flood or ebb when the level changes faster than 0.15 m/h over ±15 min (amendment 1).
- **Per pixel, without the truth:**
  - L_θ: the level that best separates its looks with NDWI > θ from the rest (amendment 16 item 2's rule, on
    h(t − τ));
  - its exposed looks (h ≤ L_0 − 0.30 m) and covered looks (h ≥ L_0 + 0.50 m), with their median NDWI, B03 and B08,
    at least 3 looks each. NDWI_dry and B08_dry are the exposed medians; B08_wet, the covered one, is the turbidity
    proxy.
- **Intervals:** 95 %, from 2000 draws of 500 m blocks (50 × 50 pixels of the cube's grid) within each truth, as in
  amendment 23. The generator is `numpy.random.default_rng(20261119)`, started afresh for each truth. 1 km blocks are
  the sensitivity check: a verdict that changes with them is marked. (b3) draws scenes, and (e) draws the survey's
  150 m blocks.
- **Sizes in the rules:** negligible means ≤ 0.05 m; meaningful means ≥ 0.10 m.
- **How the rules apply.** Code applies each rule to the primary version and window. A verdict that changes on the
  all-scenes window becomes "inconclusive (window)". The other versions are reported, not ruled on. Verdicts on an
  offset are optical, non-optical (+), non-optical (−) or inconclusive.

**(a) The detection depth d50.** Per truth and version: the share of wet looks per 5 cm bin of d, from −0.8 to
+0.8 m, in flood, in ebb and pooled. d50 is where that share crosses 0.5, nearest 0. Also reported: the median NDWI's
zero crossing, the 20-80 % width, and d50 by thirds of the truth.
- d50 measures δ + ε and does not choose between them; (c), (e) and (f) split it.
- Rule: half of |d50 ebb − d50 flood| ≤ 0.05 m → the offset is vertical. Above 0.05 m, with its interval above
  0.05 m → a part that depends on the phase (timing, or optics that differ between flood and ebb). Otherwise
  inconclusive.
- Check: Villaviciosa gives +0.224 and +0.244 m again (±0.003 m).

**(b) Bed optics: what a constant ε cannot produce.** The response is the threshold's error per pixel, e = L_0 − z.
m4, the median error of SE, LT2D, NIDEM and DEA, is reported beside it.
- **(b1) Within each truth.** Least squares of e on NDWI_dry, with z, z² and block fixed effects (blocks with at least
  30 pixels). A second model adds B08_dry and B08_wet.
  - H_w predicts β < 0: a bed brighter in the NIR needs more water. A constant or smoothly varying ε predicts β = 0
    within a block.
  - Sharing looks between e and NDWI_dry pushes β up, against H_w. Water-surface truths pull it down. They are
    removed at Foz and Mundaka 2024 but cannot be found at Villaviciosa and the Eo, where (e2) is the check.
  - Rule: β < 0 with its interval below 0 at 3 or 4 of the 4 truths, and at none above 0 → an optical part exists
    (H_w). At most 1 truth → not supported. Otherwise inconclusive.
- **(b2) Across truths, with site effects.** The four truths pooled, with one slope on NDWI_dry (and on z and z²) and
  one intercept per truth, read at NDWI_dry = −0.30 and z = 0.
  - Rule: every pair of intercepts within 0.10 m → the bed optics account for the site differences (H_w). A pair at
    least 0.15 m apart, with its interval excluding 0 → a site-level part that the bed optics do not explain (a
    reference error, or site-level optics not measured). Otherwise inconclusive.
- **(b2′) The post hoc candidate, as a prediction.** If the four-site relation is bed optics, its slope holds between
  blocks within each truth. Block medians of e are regressed on block medians of NDWI_dry, z and z², with truth
  fixed effects (blocks with at least 100 pixels).
  - Rule: the interval holds −2.55 m per unit NDWI and excludes 0 → it passes, and goes forward only to a held-out
    test (part G). The interval excludes −2.55 → it fails, and the site median NDWI_dry is dropped as an estimator.
  - Drawn beside it: the clear-water slope (part f, about −0.3 m per unit). m4 is tested against −3.05 and reported.
- **(b3) Between scenes, within each truth.** Each scene's waterline d50_s (its looks with |d| ≤ 0.8 m, pooled) is
  regressed on W_s, the median B08 of its covered looks, with the scene's level and its share of flood looks as
  covariates. A scene enters with at least 200 covered pixels, at least 500 looks with |d| ≤ 0.4 m, and a crossing.
  A reported model adds the gauge's residual against EOT20 (the Eo, Foz and Mundaka 2024).
  - H_w predicts a positive slope: turbid water still reads dry at a greater depth. River floods and surges bring
    turbid water with a level above the model, which gives a negative slope, and so does rain on the flats. Sun
    glint flattens it.
  - Rule: a slope above 0 with its interval above 0 at 3 or 4 truths → detection depends on turbidity (H_w). At most
    1 truth → not detected. Otherwise inconclusive.

**(c) The threshold's sensitivity, without the truth.** L_θ for θ = −0.1, 0, +0.1 and +0.2, on the pixels whose
exposed median is below −0.15 and whose covered median is above +0.25.
- s_c is the slope of the median of L_θ − L_0 against artanh θ (least squares through 0). MAREA's analytic dz/dθ,
  σ / (b φ(Φ⁻¹(−a/b))), is reported beside it; the level's noise widens it, while L_θ − L_0 is not widened.
- Extrapolating from the threshold down to the dry plateau gives an optical depth without the truth,
  δ_c = −s_c · artanh(median NDWI_dry). It overestimates δ when the water is bright in the NIR. Then ε_c = d50 − δ_c.
- Rule (model): s_c within 0.5 to 2 times the physical slope (the same statistic on part f's crossing depths) → the
  threshold dependence has the size of water optics. Outside that range, δ_c is not interpretable and (c) is
  inconclusive.
- Rule (size): |ε_c| ≤ 0.05 m with its interval inside ±0.10 → optical. ε_c ≥ +0.10 with its interval bottom at least
  +0.05 → non-optical (+). ε_c ≤ −0.10 with its interval top at most −0.05 → non-optical (−). Otherwise inconclusive.
- Also reported: the bias of L_θ, and d50, at each θ.

**(d) The Eo's two LiDAR lots.** The same images, tide model and C cover two lots: Asturias (flown 2020-2021) and
Galicia-Este (flown 2016-2017).
- Δ_lot is the Galician lot's coefficient in e = α + Δ_lot · [Galicia] + β · NDWI_dry + γ1 · z + γ2 · z². It is also
  estimated with block fixed effects, on the blocks that hold at least 30 pixels of each lot. Reported per lot: d50
  and the B08 half-drop of (f2).
- A water reading gives Δ_lot ≈ 0. A LiDAR-lot error gives Δ_lot ≠ 0, because the level and C cancel between the lots.
- Rule: |Δ_lot| ≤ 0.05 m with its interval inside ±0.10 → no lot difference. Δ_lot ≤ −0.10 with its interval below
  0 → the Asturias lot reads lower than the Galician one: a truth part at the Asturian sites. Δ_lot ≥ +0.10 with its
  interval above 0 → the reverse. Otherwise inconclusive.
- Caveats: the lots lie on opposite banks, and the Galician lot was flown before the window.

**(e) Villaviciosa against the RTK.** Development points only, through `load_rtk()` with its default arguments. Heights
are in NMMA minus C (0.34053 m) and are aggregated per pixel. The scenes are the 2023-2025 record of MAREA's
production, the epoch of the known numbers, with its delays; the all-scenes window is the robustness check.
- Check: MAREA minus RTK has a median of +0.262 m over 194 points, +0.379 m below 0 and +0.212 m at or above it
  (±0.002 m).
- **(e1) The low-bed excess.** Rule: a split of at most 0.05 m for L_0 while MAREA's is at least 0.10 m → the excess
  comes from MAREA's fit, not from the reading. A split of at least 0.10 m for L_0, with its interval above 0 → the
  excess is in the reading.
- **(e2) Bed optics against an independent truth:** L_0 − RTK regressed on NDWI_dry and the RTK height. Rule: β < 0
  with its interval below 0 → (b1) replicates. An interval that holds 0 → not replicated (about 120 pixels, low
  power; not evidence against). Above 0 → it contradicts (b1).
- **(e3) d50 and the B08 half-drop against the RTK.** This is (f2) with the LiDAR removed as a suspect, so its
  bracket of ε bounds the level, C and the shared geoid.
- **(e4) MAREA's "−0.41 m floor"** (4 pixels). Rule: censoring if no clear look lies below that value minus 0.05 m;
  otherwise the top of an ordinary transition. It was already seen on 2026-11-19 and is reported as a check.

**(f) The physical bound.** The constants are pure-water absorption: 0.063 m⁻¹ for B03, and 3.41-3.54 m⁻¹ for B08
(the band means). A two-way path factor of 2.0-2.4 (nadir view, sun 20-70° from the zenith) gives K8 = 6.8-8.5 m⁻¹.
The sun angle is not used scene by scene.
- **(f1) The predicted crossing.** Per pixel, from its exposed and covered medians: B(d) = B_wet + (B_dry − B_wet) ·
  e^(−K·d), for B03 and for B08. d* is where NDWI(d*) = 0, computed at the deepest and at the shallowest K.
  - Rule: d50 within [median d*_shallow − 0.05, median d*_deep + 0.05] → optical. d50 at least d*_deep + 0.10, with
    its interval bottom at least d*_deep + 0.05 → non-optical (+): turbid-water optics outside the model, or ε. d50 at
    most d*_shallow − 0.10, with its interval top at most d*_shallow − 0.05 → non-optical (−): a wet bed read as
    water, or a truth above the bed. Otherwise inconclusive.
- **(f2) The NIR anchor.** Per look, b = (B08 − B08_wet) / (B08_dry − B08_wet), with the pixel's medians (pixels whose
  contrast is at least 0.02). d_half is where the share of looks with b < 0.5 crosses 0.5. L_B08, found without the
  truth, is the level of that drop per pixel (L_θ's rule applied to b < 0.5).
  - Water absorbs half the bed's NIR within ln 2 / K = 0.08-0.10 m. Sub-pixel relief moves the half point toward 1/K,
    and turbidity moves it shallower, so d_K = 0.05-0.15 m. The truth is the cell mean of the fine DTM (amendment 15
    item 5), so the cell adds no shift. Hence ε lies in [d_half − 0.15, d_half − 0.05].
  - Rule: d_half from 0.05 to 0.15 m, with its interval inside 0 to 0.20 → optical. d_half at least 0.25 m, with its
    interval bottom at least 0.20 → non-optical (+): ε ≥ 0.10 m, or a layer bright in the NIR that stays on the
    surface (floating algae, seagrass), which (b) can tell apart. d_half at most −0.05, with its interval top at
    most 0 → non-optical (−). Otherwise inconclusive, and the bracket is reported.
  - The bracket's upper end assumes that the bed does not darken in the NIR before the water arrives.
- **(f3) A model check without the truth.** The measured lag, d50 − d_half (and the per-pixel L_0 − L_B08), against the
  physical d* − ln 2 / K. Rule: within ±0.05 m → the index behaves against its own NIR band as water optics predict.
  Otherwise (f1) is inconclusive at that truth.

**Reading the results together** (fixed now).
- **Per truth:**
  - "the water reading accounts for the offset" when (c), (f1) and (f2) all give optical and (b1) holds there;
  - "a non-optical part of at least 0.1 m remains" when at least two of (c), (f1) and (f2) give non-optical, with the
    same sign;
  - otherwise "mixed or unresolved", with the brackets.
- **Across truths:** (b2) and (b2′) say whether the site differences follow the optics. (d) says whether the Asturian
  lot carries a truth part. (e3) bounds the level and C at Villaviciosa without the LiDAR.
- **Limits.**
  - Four truths are too few for a regression or ranking across them: a perfect rank of four occurs once in 24 by
    chance. The tests within each truth and the physical tests carry the weight.
  - A site-level ε (level, C) and site-level optics can be told apart only by (f) and by (d).
  - The truths are development data, and the windows follow the old rule.
  - The physics leaves out scattering in turbid water, adjacency, floating plants and bed change.
  - There is no SWIR, no red band and no sun angle per scene.

**Candidate estimators without the truth (question 2), none applied.**
- δ_f1, the median of d*: literature constants, no fit.
- δ_c, from (c): no fit.
- δ_f2 = median(L_0 − L_B08) + d_K: no fit.
- The line on the site median NDWI_dry, only if (b2′) passes; it is fitted on these four truths.

The notebook reports each one's difference from d50 per truth, as development figures only.

**G · What a future pre-correction would need** (question 3; none of this is done now).
1. **Its own amendment, written before any held-out number is seen.** It fixes:
   - the estimator: images only, literature constants, and no coefficient fitted to a truth (or one coefficient fitted
     on these four truths and frozen there);
   - where it applies;
   - its success criteria.
2. **The same shift for every method's elevation,** because the reading is shared. MAREA's own midpoint excess is
   not part of it.
3. **Validation on data never used in v3's development,** chosen by the first author:
   - a new truth, for example a Cantabrian LiDAR flown at low water, or the Dutch Vaklodingen surveys already on the
     server;
   - or the reserved RTK half, opened only by the first author through `experiments/v3_open_reserved.py`
     (`pyintertidal/rtk.py` notes that the current reserved partition was opened on 2026-08-18).

   Leaving one of these four truths out is only an internal check.
4. **Two comparisons:** no correction, and a placebo constant (the mean d50 of the four development truths, subtracted
   everywhere). The correction must beat the placebo.
5. **Scores:** bias and SD (and RMSE), never a mean-removed RMSD; by elevation band and by phase. Every case that gets
   worse is reported.
6. **Default success criteria**, to be confirmed in that amendment. At the held-out data:
   - |bias| falls by half and by at least 0.05 m;
   - SD rises by no more than 0.01 m;
   - the correction beats the placebo on |bias|, with the interval of the difference excluding 0.

Not before the [omitido]. For the paper (25 November), only as a registered design.

**Notebook** `notebooks/validation/v3_water_reading.ipynb`, into the new folder `results/v3_water_reading`.
- Spanish markdown, and provenance: the inputs' sha256 and the commit read from .git, without running git.
- No network; the gauges are read from their cache only.
- Asserts:
  - the checks above;
  - amendment 16 item 2's rule reproduced on `results/v3_nb05_nolimits_nmma_large`;
  - c at the windows of record within 0.001 m of the five-method report;
  - the batched levels equal `T.level`;
  - the NDWI equals (B03 − B08) / (B03 + B08);
  - the extent and the masks on the truth grids;
  - `results/v3_aperturas.jsonl` unchanged.
- Executed on the server with nbconvert, under nohup. Temporary files go in [omitido] and are deleted at
  the end.

## Amendment 26 (2026-11-19, the first author's decision, before any number below was computed): where the excess of the water reading comes from — slope, meadows, season and view

**What the first author asked.** "Antes de probar ningún MAREA debemos entender de dónde viene el sesgo ese" (2026-11-19),
and "Sí" to registering and running the three tests below. Number 25 is left for a correction design, which the first
author has held back until the source of the offset is understood; it is not written.

**Status.** Attribution, not correction. Nothing is corrected in any product, figure, table or the [omitido]. The four
truths are development data (amendment 24, part G).

**Seen before this amendment** (numbers already on record; each limits what the tests below can claim).
- Amendment 24 (results/v3_water_reading/a, b, c, verdicts): every truth "mixed or unresolved". Primary d50 +0.232 /
  +0.351 / +0.159 / +0.053 m (Villaviciosa / Eo Asturian / Foz without flight water / Mundaka 2024 without its floor
  zone); clear-water d* 0.08-0.10 / 0.13-0.16 / 0.10-0.12 / 0.05-0.07 m; delta_c +0.17 / +0.28 / +0.17 / +0.05 m; (b1)
  beta < 0 at three truths; (b2) a site part up to 0.24 m; (b3) not detected.
- Truth-free (results/v3_bias_tide_reference, results/v3_bias_truthfree_looks, 2026-11-19): every tide, level and datum
  mechanism moves the reading by -0.01 to +0.02 m; the SCL screening by at most 3 cm; summer against winter and high
  against low sun move L_0 by -0.025 to +0.010 m (scene null about +-0.04 to +-0.08 m); turbid against clear scenes
  +0.03 to +0.09 m, significant only at the Eo, and the turbidity index follows the orbit at Foz and Mundaka.
- Exploratory, truth-free (the design checks of 2026-11-19, scratchpad bias3): the slow rise of NDWI with the level
  grows with the slope of MAREA's own map, and a footprint relief proportional to that slope (an effective length of
  10 m or more) reproduces the sloping pixels; on flats the green band runs below the clear-water model; at the Eo,
  pixels with NDWI_dry <= -0.5 (26-31 %) are flat, dark green, bright in the NIR, 42-45 % brighter in June-September,
  and their NIR drops 0.22 m above L_0 against 0.13 m predicted.
- The IEO Atlas de las praderas marinas de España (2015) maps Zostera noltei over 19 / 34 / 37 / 10 % of the primary
  domains; inside its polygons NDWI_dry is lower by 0.09 / 0.21 / 0.15 / 0.02.

**Data.** As amendment 24: the windows of record (`results/v3_nb05_nmma`, n = 120, the Eo n = 100) are primary and
the all-scenes window (`results/v3_nb05_nmma_ninf`) is the robustness check; the primary versions of each truth; the
looks, the level h(t - tau) with notebook 05's tau, L_0 (amendment 16 item 2), the exposed and covered medians and
NDWI_dry exactly as amendment 24 defines them. The per-pixel error is e = L_0 - z, with z the truth on the level's zero
(LiDAR NMMA - C), as in amendment 24 (b). Mundaka 2017 is out.

**Covariates, fixed now.**
- **S_M, the slope of MAREA's map** (truth-free): for each scored pixel, the least-squares plane through MAREA's z of the
  same window over its 3 x 3 neighbourhood on the 10 m grid (at least 5 defined values, the centre included); S_M is the
  magnitude of the plane's gradient (m/m). Classes S1 < 0.01, S2 0.01-0.03, S3 0.03-0.05, S4 >= 0.05. Pixels without a
  plane are reported apart. Reported beside, not ruled on: the LiDAR cell's own relief (the within-cell SD of the fine
  DTM, amendment 15 item 5, results/v3_error_budget_checks punto5), a truth-derived covariate.
- **V_img, vegetation-like** (truth-free): NDWI_dry <= -0.50; bare: NDWI_dry > -0.35; between them: intermediate,
  reported. NDWI_dry and L_0 share exposed looks, which couples them; V_map is the check that does not.
- **V_map, mapped meadow:** inside any Zostera noltei polygon of the IEO Atlas (the regional layers downloaded on
  2026-11-19), rasterised on each truth grid by pixel centre, stored in `data_v4/habitat/ieo_atlas/` with the source URL
  and sha256. The Eo's Galician part is unmapped (not used here); at Urdaibai the IEO layer is primary and AZTI 2009
  is reported.
- **Orbit:** each scene's Sentinel-2 relative orbit from the CDSE catalogue metadata (a query, not a download). If the
  catalogue cannot be reached, the overpass time of day is used and that is reported.

**(a) The excess decomposed, with the truth** (per truth, primary version, window of record; 500 m blocks, 2000 draws,
`numpy.random.default_rng(20261119)` started afresh per truth, 1 km blocks as the sensitivity, as amendment 24).
- **(a1) Slope.** Median e per S class, and least squares e = alpha + sum_k beta_k [S_k] (S1 the reference) + gamma1 z +
  gamma2 z^2 + delta NDWI_dry.
  - Rule: beta_S4 >= +0.05 with its interval above 0, and beta_S2 <= beta_S3 + 0.02 <= beta_S4 + 0.04, at 3 or 4 truths
    -> a slope (footprint) part exists. The interval of beta_S4 inside +-0.05 at 3 or 4 truths -> no slope part.
    Otherwise inconclusive.
  - Prediction written now (exploratory footprint model): +0.03 to +0.06 m on sloping pixels at Villaviciosa, Foz and
    Mundaka 2024; up to +0.15 m at the Eo.
  - Reported: each class's share of pixels and its share of the site's mean e.
- **(a2) Meadows.** e = alpha + beta_V [V] + sum_k beta_k [S_k] + gamma1 z + gamma2 z^2 on V and bare pixels only, once
  with V = V_img and once with V = V_map against unmapped pixels.
  - Rule, at each truth where V holds at least 5 % of the primary pixels: beta_V >= +0.05 with its interval above 0
    -> a vegetation part exists; its interval inside +-0.05 -> none; otherwise inconclusive. The Eo is primary; a
    verdict that differs between V_img and V_map is marked "definition-dependent".
  - Prediction written now: at the Eo +0.04 to +0.09 m; elsewhere 0 to +0.03 m.
- **(a3) What remains on flat bare beds.** The pixels in S1 and bare: their median e against the median clear-water d*
  of the same pixels (amendment 24 (f1), deep and shallow K).
  - Rule: median e within [d*_shallow - 0.05, d*_deep + 0.05] -> optics accounts for flat bare beds; median e >=
    d*_deep + 0.10 with its interval bottom >= d*_deep + 0.05 -> a positive remainder of at least 0.1 m on flat bare
    beds (reference error, or optics outside the model); median e <= d*_shallow - 0.10 with its interval top <=
    d*_shallow - 0.05 -> a negative remainder; otherwise inconclusive.
- Reported beside, not ruled on: d50 pooled per S class and per V group; the same on the all-scenes window; RTK
  development points at Villaviciosa per S class (load_rtk() with default arguments; 120 pixels, low power).

**(b) Season inside the meadows, truth-free.** Per pixel, L_0 from summer looks (April-September) and from winter looks
(October-March), each subset with at least 3 looks below and 3 above its own L_0 within +-0.5 m; dL = L_summer -
L_winter. The difference in differences DiD = median dL over V pixels - median dL over bare pixels in the same tercile
of L_0 (averaged over terciles, weighted by V pixels).
- Null: the season label permuted across the window's scenes, 2000 permutations, `default_rng(20261119)`.
- Rule (the Eo primary; Villaviciosa and Foz reported where V holds at least 5 %): DiD >= +0.03 m with p < 0.05 -> a
  seasonal canopy effect; |DiD| < 0.03 m or p >= 0.20 -> none; otherwise inconclusive. With V = V_img and V = V_map.
- Reported: NDWI_dry and B08_dry by season in V and bare pixels.

**(c) View geometry, truth-free.** Per pixel, L_0 from each relative orbit's looks (pixels with at least 15 looks in
that orbit and both plateaus); dL against the orbit with most scenes.
- Null: orbit labels permuted across scenes, 2000 permutations, `default_rng(20261119)`.
- Rule, per truth and orbit: |median dL| >= 0.05 m with p < 0.05 -> the view geometry moves the reading; |median dL|
  < 0.03 m or p >= 0.20 -> it does not; otherwise inconclusive.
- Reported: amendment 24's turbid-against-clear split repeated inside the reference orbit only, with the same null
  (the turbidity test without the orbit confound).

**Reading the results together** (fixed now).
- **"The excess is slope and meadows":** (a1) gives a slope part, (a2) a vegetation part at the Eo, and (a3) optics on
  flat bare beds.
- **"A remainder of at least 0.1 m is not explained by the image side":** (a3) gives a positive remainder at that truth;
  the reference side of 2026-11-19 bounds it to at most +0.04 m, so the remainder points to optics outside the model or
  to the truth.
- (b) says whether the meadow part is seasonal; (c) whether the view geometry contributes and whether the Eo's
  turbidity effect survives inside one orbit.
- **Limits.** Four truths; the windows of record; S_M carries MAREA's own noise (neighbour |dz| 0.08-0.13 m); V_img is
  image-defined and shares looks with L_0; the atlas is from 1993-2012; no red band, no sun angle per scene.

**Not done.** No correction, no candidate correction scored, no download of satellite or LiDAR data, no new truth.

**Notebook** `notebooks/validation/v3_bias_origin.ipynb`, into the new folder `results/v3_bias_origin`.
- Spanish markdown; provenance (the inputs' sha256, this amendment block's sha256 and the commit read from .git, without
  running git).
- Asserts: amendment 24's e, d50 and L_0 reproduced on the primary versions (within 1e-9 m); the atlas rasters on the
  truth grids; `results/v3_aperturas.jsonl` unchanged.
- Executed on the server with nbconvert, under nohup; temporary files in [omitido], deleted at the end.

## Amendment 25 (2026-11-22, the first author's request, before any number below was computed): MAREA's reading corrected in two steps, checked on the development truths

**What the first author asked.** "Vamos a comprobar esto" (2026-11-22), about the proposal put to them that day. Amendment
26 had kept number 25 for a correction design.
1. **Step 1:** read MAREA's elevation where its fitted curve NDWI = a + b·Φ((h − z)/σ) crosses NDWI = 0,
   z0 = z + σ·Φ⁻¹(−a/b), instead of at its midpoint z.
2. **Step 2:** subtract, per pixel, the clear-water optical sheet d* of amendment 24 (f1).

The proposal's prediction: MAREA's median bias falls to about what amendment 24 left unexplained, d50 − d*, and below
NIDEM's. That is Villaviciosa 0.13-0.15 m, the Eo 0.19-0.22 m, Foz 0.04-0.06 m and Mundaka 2024 about 0 m (−0.02 to
0.00 m by the same arithmetic).

**Status.** A development check, not a validation. The four truths are development data (amendment 24, part G). Step
1's scores are already seen (below), and d* comes from amendment 24. A pass makes the correction a candidate for part
G's held-out test and confirms nothing. Nothing changes in any product, figure, table or the [omitido].

**Seen before this amendment.**
- **Notebook 05** at the windows of record, whole versions (results/v3_nb05_nmma/<truth>_scores.csv). Values are given
  for Villaviciosa / the Eo / Foz / Mundaka 2024, in metres.

  | | Median bias | Centred RMSE | RMSE |
  |---|---|---|---|
  | V0 MAREA | +0.372 / +0.432 / +0.234 / +0.046 | 0.353 / 0.616 / 0.366 / 0.514 | 0.534 / 0.699 / 0.387 / 0.486 |
  | MAREA-0 (step 1) | +0.230 / +0.360 / +0.118 / −0.110 | 0.324 / 0.506 / 0.417 / 0.575 | 0.391 / 0.546 / 0.409 / 0.631 |
  | NIDEM | +0.229 / +0.359 / +0.135 / −0.098 | | |
  | DEA | +0.317 / +0.449 / +0.209 / −0.110 | | |

  MAREA-0 is scored only where the curve crosses 0: 89 / 65 / 96 / 90 % coverage.
- **Amendment 24, primary versions:** d50 is +0.232 / +0.351 / +0.159 / +0.053 m. The median d* is 0.08-0.10 /
  0.13-0.16 / 0.10-0.12 / 0.05-0.07 m (shallow to deep K).
- **Amendment 26:** on flat bare beds d* accounts for the reading except at Villaviciosa, which keeps a remainder of
  0.11 m. At the Eo, the pixels without a plane hold half of its error.
- **Not computed before:** any score on the primary versions of MAREA-0, of d* subtracted from any elevation, or of
  the placebo.

**Variants** (per pixel and truth-free, from MAREA's fit in notebook 05 for the same window).
- **V0:** MAREA's z, the reference.
- **V1 (step 1):** z0 where −a/b lies strictly between 0 and 1, so that the fitted curve crosses 0. Elsewhere V1 keeps
  z. Beside it: z0 alone, on its own pixels (notebook 05's MAREA_ndwi0).
- **V2 = V1 − d*_m (the proposal):**
  - d*_m = (d*_deep + d*_shallow) / 2 per pixel.
  - A pixel without its own d* takes the median d*_m of the same window's primary pixels.
  - Beside it: the K bracket, V1 − d*_deep and V1 − d*_shallow, and V2 on the pixels that have their own d*.
- **Beside, to split the steps:** V0 − d*_m (step 2 alone).
- **The placebo (part G item 4):** V1 − D, where D is the mean d50 of the four primary versions (amendment 24, 0.199 m),
  subtracted everywhere.
- **The shared shift (part G item 2):** NIDEM − d*_m and DEA − d*_m, beside NIDEM and DEA.

**Data.**
- **Versions:** the primary versions of amendment 26 (its per-pixel `principal`): Villaviciosa whole, the Eo Asturian,
  Foz without flight water, and Mundaka 2024 without its floor zone.
- **Windows:** the windows of record (results/v3_nb05_nmma, n = 120; the Eo, n = 100) are primary. The all-scenes window
  (results/v3_nb05_nmma_ninf) is the robustness check.
- **Pixels:** the primary pixels where MAREA has a z, so V0, V1, V2 and the placebo share them. NIDEM and DEA are
  compared on the pixels where both they and MAREA have a value.
- **The optical sheet:** d* from amendment 26's per-pixel archives (results/v3_bias_origin/pixeles_<truth>_<window>.npz).
- The whole versions are reported beside, for continuity with the numbers already seen.
- **Error:** estimate minus truth, both on the level's zero, as in notebook 05.

**Scores.**
- **Per variant:** median bias (the headline, as on the [omitido]), mean bias, SD, RMSE, NMAD and notebook 05's centred
  RMSE; coverage.
- **Intervals:** 95 %, from 2000 draws of 500 m blocks, with `numpy.random.default_rng(20261122)` started afresh for each
  truth and window. 1 km blocks are the sensitivity check. Differences are paired: same pixels, same draws.
- **Reported:** the median bias by thirds of the truth.

**Rules** (fixed now). Each applies per truth, on the primary version and the window of record. A verdict of (r2) or
(r3) that changes on the all-scenes window becomes "inconclusive (window)". A verdict that changes with 1 km blocks is
marked.
- **(r1) The prediction.** Read on the window of record only; the all-scenes value is reported. The prediction is met
  when V2's median bias lies within [lo − 0.05, hi + 0.05] m of the range above. Otherwise it is above or below.
- **(r2) Below NIDEM.** On their common pixels, take V2's |median bias| minus NIDEM's.
  - Interval below 0 → below NIDEM.
  - Interval above 0 → above NIDEM.
  - Otherwise tied.

  The same comparison against NIDEM − d*_m is reported.
- **(r3) Part G's default criteria, on development data.** V2 passes at a truth when, against V0, all three hold:
  - its |median bias| falls by half and by at least 0.05 m;
  - its SD rises by no more than 0.01 m;
  - its |median bias| is below the placebo's, with the interval of the difference below 0.
- **Reading.**
  - "The two steps bring MAREA to what the reading leaves" needs (r1) met at 3 or 4 truths.
  - "A candidate for part G's held-out test" needs (r3) to pass at 3 or 4 truths.
  - Every case where RMSE or SD gets worse is reported.

**Not done.** No product, figure, table or [omitido] changes. No download, no new truth, and not part G's held-out test.

**Notebook** `notebooks/validation/v3_bias_correction.ipynb`, writing into the new folder `results/v3_bias_correction`.
- Spanish markdown and provenance: the inputs' sha256, this block's sha256, and the commit read from .git without
  running git. No network.
- **Asserts:**
  - amendment 26's flat, truth and MAREA equal notebook 05's arrays;
  - z0 recomputed from a, b, σ and z equals MAREA_ndwi0 within 1e-9 m;
  - notebook 05's medians of V0, MAREA-0, NIDEM and DEA on the whole versions reproduce its CSV within 1e-9 m;
  - amendment 24's d50 of the primary versions is read from its table, for the placebo;
  - `results/v3_aperturas.jsonl` is unchanged.
- **Beside:** the RTK at Villaviciosa, as in amendment 26 (`load_rtk()` with its default arguments, development points,
  low power): median V − RTK for V0, V1 and V2.
- Executed on the server with nbconvert, under nohup. Temporary files go in [omitido] and are
  deleted at the end.

## Amendment 27 (2026-11-22, the first author's request, before any number below was computed): every method read at the same NDWI threshold, 0

**What the first author asked** (2026-11-22):
- "¿Si todos los métodos cogiesen el mismo umbral (por ejemplo 0), cómo quedarían los resultados?";
- then "Intenta ahora y si se puede, para todos los métodos";
- and "Estudia lo que pasa si todos usan umbral 0 y redacta un informe con eso".

**Status.** A comparison on the four development truths, not a validation. Nothing changes in any product, figure,
table or the [omitido]. The report (reports/umbral_cero_2026-11-22) is written from this amendment's outputs only.

**The methods and their readings.** These are the design's methods (the n-tables' ten, plus MAREA-B and MAREA-BL), as
run in notebook 05 at the windows of record. W = clear & (NDWI > 0) is the common configuration's wet rule.

| Method | Reading as run | Read at NDWI = 0 |
|---|---|---|
| V0 MAREA | the midpoint z of the fit NDWI = a + b·Φ((h − z)/σ) | V1 MAREA-0 (notebook 05's MAREA_ndwi0): z0 = z + σ·Φ⁻¹(−a/b) where the fitted curve crosses 0, no value elsewhere |
| NIDEM | median NDWI composites per tide interval, contoured at 0 | already at 0 |
| DEA | the lowest tide at which the trailing-smoothed rolling median of NDWI exceeds 0.1 (DEA Intertidal 2.5.3) | re-run with its elevation threshold at 0 |
| CXR (E7) | median composites per tide bin; water where the composite exceeds 0.2 | re-run as the registry's variant E7_t0 (composite threshold 0) |
| LT2D (E4), F2T (E5a), Tseng (E5b), SE (E5c), WDB (E12), MAREA-B, MAREA-BL | built on W | already at 0; the stored estimates are used unchanged |

- "Every method at 0" therefore changes three readings: MAREA's, DEA's and CXR's.
- DEA's change touches only the threshold of pixel_dem and pixel_uncertainty. Its candidate wetness (ds_to_flat) is already NDWI > 0.
- Beside: amendment 25's V1, which is z0, or z where the curve does not cross 0.

**Groups**, fixed now from the estimands and not from any score.
- **Switch-level estimators** read the level at which the pixel's own looks switch from dry to wet: NIDEM, DEA, CXR, LT2D, SE, WDB (the bracket midpoint), MAREA-0, MAREA-B and MAREA-BL.
- **Frequency-to-level mappings** go through the window's continuous tide series: F2T and Tseng. Their offset does not come from a threshold.
- **V0 MAREA** reads a curve's midpoint, not a threshold.

**Seen before this amendment.**
- **Notebook 05's CSV**, at the windows of record and on the whole versions. Median bias, Villaviciosa / the Eo / Foz / Mundaka 2024 (m):

  | Method | Median bias |
  |---|---|
  | V0 MAREA | +0.372 / +0.432 / +0.234 / +0.046 |
  | MAREA-0 | +0.230 / +0.360 / +0.118 / −0.110 |
  | NIDEM | +0.229 / +0.359 / +0.135 / −0.098 |
  | DEA | +0.317 / +0.449 / +0.209 / −0.110 |
  | LT2D | +0.256 / +0.405 / +0.156 / −0.043 |
  | F2T | +0.621 / +0.651 / +0.439 / +0.385 |
  | Tseng | +0.817 / +0.713 / +0.555 / +0.525 |
  | SE | +0.248 / +0.420 / +0.157 / −0.098 |
  | CXR | +0.526 / +0.631 / +0.398 / +0.203 |
  | WDB | +0.427 / +0.931 / +0.295 / −0.241 |
  | MAREA-B | +0.246 / +0.430 / +0.152 / −0.159 |
  | MAREA-BL | +0.246 / +0.350 / +0.125 / −0.127 |

  Their RMSEs were seen too. The five-method report's common-pixel scores of MAREA, NIDEM, DEA and CXR were seen.
- **Amendment 25** (primary versions): the scores of V0, V1, V2, NIDEM and DEA, and their paired differences.
- **Amendment 24**: the d50 of the method-free reading L0, +0.232 / +0.351 / +0.159 / +0.053 m with τ.
- **The first author was told** (2026-11-22, from the SDs above, before this block): DEA at 0 would probably tie MAREA at Villaviciosa and Foz, beat it at the Eo and lose at Mundaka 2024.
- **Not computed before:**
  - any estimate or score of DEA or CXR at threshold 0;
  - any score on the primary versions of LT2D, F2T, Tseng, SE, CXR, WDB, MAREA-B or MAREA-BL;
  - any score on pixels common to all methods.

**Re-runs** (truth-free). Notebook notebooks/validation/v3_common_threshold_reruns.ipynb, one execution per truth.
- **Rebuilding the windows.** The windows are rebuilt by executing notebook 05's own cells 2-51 verbatim; its sha256 is recorded.
  - The environment is that of the runs of record: NB_V3, NB_SITE, NB_DATUM = results/v3_datum/datum_nmma.json, the shifted window rule and the methods' own limits.
  - NB_NS = "<n of record>,all". The n of record is 120, or 100 at the Eo.
  - The network is not closed there. Notebook 05's setup reads its cached inputs through the package's loaders, and the gates prove the rebuilt windows are the record's.
- **Gates.** Each must pass before a re-run at 0 is kept; otherwise that truth and window stop and are reported unscored.
  - **(g1)** The window's scored pixels (keep at q = 0.10) and its per-pixel counts of clear and wet looks equal notebook 05's stored arrays (results/v3_nb05_nmma and results/v3_nb05_nmma_ninf).
  - **(g2)** CXR at 0.2 and DEA at 0.1, re-run on the rebuilt windows, reproduce notebook 05's stored estimates: the same NaN pattern, and a maximum |difference| of at most 1e-6 m.
- **DEA at 0.** The same DEA 2.5.3 worker and side interpreter, through a driver outside the repository that sets only the elevation threshold to 0. The worker's recorded "used" threshold is checked: 0.0 for the re-run, 0.1 for the reproduction.
- **CXR at 0.** The variant E7_t0.
- **Outputs.** Per truth and window, the per-pixel DEA_t0, E7_t0 and the two reproductions, in notebook 05's keep order, in results/v3_common_threshold/reruns/.

**Data.** As in amendment 25.
- **Versions:** the primary versions (amendment 26's per-pixel principal). The whole versions are reported beside.
- **Windows:** the windows of record are primary; the all-scenes window is the robustness check.
- **Error:** estimate minus truth, both on the level's zero.

**Pixel sets.**
- **Own:** each method's pixels with a value inside the version, with its coverage.
- **All-common** (the headline): the pixels where every method above has a value, both at its own reading and at 0.
- **Pairwise:** each method and NIDEM on their common pixels, beside.

**Scores.** As in amendment 25.
- Median bias (the headline), mean bias, SD, RMSE, NMAD and notebook 05's centred RMSE.
- Intervals: 2000 draws of 500 m blocks, with numpy.random.default_rng(20261122) started afresh for each truth, window and version. 1 km blocks are the sensitivity check. Differences are paired: same pixels, same draws.
- **The spread:** the maximum minus the minimum of the methods' median biases on the all-common pixels, at their own readings and at 0. It is computed for all methods and for the switch-level group, with intervals from the same draws.

**Rules** (fixed now). Each applies per truth, on the primary version and the window of record. A verdict that changes on the all-scenes window becomes "inconclusive (window)". A verdict that changes with 1 km blocks is marked.
- **(r1) Agreement with NIDEM**, for every method at 0, on the all-common pixels. Take the interval of median bias(method) − median bias(NIDEM).
  - Inside [−0.05, +0.05] m → agrees.
  - Entirely above +0.05 or below −0.05 → reads higher or reads lower.
  - Otherwise inconclusive.
  The same is reported at the own readings.
- **(r2) What the threshold changes**, for MAREA (MAREA-0 against V0), DEA and CXR, paired on the all-common pixels: Δ median bias, Δ SD and Δ RMSE with intervals.
- **(r3) Ranking at the common threshold**, on the all-common pixels: each method at 0 against NIDEM.
  - RMSE difference interval below 0 → better than NIDEM.
  - Above 0 → worse.
  - Otherwise tied.
  The same rule applies to SD.
- **(r4) The spread**: spread at 0 minus spread at the own readings. Interval below 0 → narrower. Above 0 → wider. Otherwise unchanged. Computed for all methods and for the switch-level group.

**Predictions** (registered here, and informed by the numbers seen above).
- (p1) DEA at 0 and CXR at 0 agree with NIDEM (r1) at all four truths.
- (p2) F2T and Tseng read higher than NIDEM by more than 0.10 m at all four truths, at 0 as at their own readings.
- (p3) Moving to 0 changes the SD of DEA and of CXR by no more than 0.02 m at every truth.
- (p4) At 0, the switch-level group's spread is at most 0.10 m at every truth. The all-method spread stays above 0.30 m.
- (p5) At 0 (r3), no method beats NIDEM on RMSE by more than 0.03 m at Villaviciosa, the Eo and Foz. At Mundaka 2024, a MAREA reading has the lowest SD.

**Not done.**
- No product, figure, table or [omitido] changes.
- No download, no new truth, and not part G's held-out test.
- No optical sheet (d*) is subtracted: at a common reading it is the same for every method (amendment 25 reports it).

**Notebooks.**
- **notebooks/validation/v3_common_threshold_reruns.ipynb:** the re-runs above.
- **notebooks/validation/v3_common_threshold.ipynb:** the scores, rules, predictions and figures, written into the new folder results/v3_common_threshold.
- **Provenance:** Spanish markdown; the inputs' sha256, this block's sha256, notebook 05's sha256, and the commit read from .git without running git. Writes are atomic and nothing is overwritten.
- **No network** in the scoring notebook.
- **Asserts:**
  - the gates;
  - amendment 26's flat, truth and MAREA equal notebook 05's arrays;
  - notebook 05's medians of the stored methods are reproduced on the whole versions (within 1e-9 m);
  - results/v3_aperturas.jsonl is unchanged.
- **Execution:** on the server with nbconvert, under nohup. Temporary files go in [omitido] and are deleted at the end.

## Amendment 27 bis (2026-11-22, the first author's correction, before any number below was computed): amendment 27 with only the four methods of the 21-11 report

**Why.**
- The first author's messages (2026-11-22, UTC, verbatim):
  - 15:03: «me gustaría saber si todos los métodos cojiesen el mismo umbral (por ejemplo 0), como quedarían los resultados?»
  - 15:10, in reply to my question «¿Registro una enmienda corta para correr DEA y CXR con umbral 0, en las mismas ventanas y píxeles y sin descargas?»: «Intenta ahora y si se puede, para todos los metodos, descargar los años que quedan para tener la serie historica completa».
  - 15:11: «Estudia lo que pasa si todos usan umbral 0 y redacta un informe con eso».
- Amendment 27 quoted the 15:10 message only in part («Intenta ahora y si se puede, para todos los métodos»). In full it asks for the downloads and answers my question about DEA and CXR. It is not a request for every method.
- Amendment 27 took the eleven methods of the October n-tables: their ten rows, where MAREA and MAREA-0 are one method, plus MAREA-B and MAREA-BL. The question came instead from the 21-11 bias report (reports/sesgo_2026-11-21). That report compares four methods: NIDEM, DEA, CXR and MAREA (its midpoint, V0).
- On 21:34 the first author wrote: «por que añadiste marea b y marea bl si te dije que pusieses los del ultimo informe con umbral 0». Asked at 21:38 «¿Rehago el estudio y el informe de umbral 0 solo con NIDEM, DEA, CXR y MAREA, en los píxeles comunes a esos cuatro?», they answered «si» at 21:40.
- This amendment is that redo. Amendment 27 and its outputs stay as registered: nothing in them is withdrawn or edited.

**The 21-11 report's pixels, corrected.**
- Its Table 1 caption says «píxeles comunes a los cuatro métodos», and my 21:38 question repeated that. It is wrong.
- The table comes from the 17-11 five-method report (reports/cinco_metodos_2026-11-17/datos_servidor/resumen.csv, pixels "comunes"). Those are the pixels where the nine October methods with a value in the window, plus MAREA without delay, all have a value: 17,110 / 18,035 / 21,503 / 18,777 at Villaviciosa / Eo / Foz / Mundaka 2024. They are on the whole versions and at the methods' own readings.
- This amendment does what the first author approved: the four methods, on the pixels common to the four.
- Its headline set differs from that table in three ways:
  - it needs only the four methods;
  - it is on the principal versions, as amendment 27's headline;
  - it needs both readings (own and 0), so that r2 and r4 are paired.
- The whole versions, the ones of that table, go beside and are scored the same way.

**What has been seen before this block.**
- Everything amendment 27 produced, including what its own block lists as seen: results/v3_common_threshold (scores, differences, verdicts, predictions, figures) and its report, reports/umbral_cero_2026-11-22.
- The 21-11 bias report, the 17-11 five-method report, and amendments 24 to 26.
- On the pixels common to the eleven methods, amendment 27 has the four methods' point values and intervals. Those pixels are 17,022 / 10,942 / 15,903 / 7,608 at Villaviciosa / Eo / Foz / Mundaka 2024 (window of record, principal version).
- **The new headline set contains those pixels**, by construction. No score has been computed on it, and its size is not known, but it is bounded.
  - Of the seven methods dropped, only LT2D lacks values in the principal versions, plus MAREA-B and MAREA-BL at 2 pixels of Mundaka.
  - So the new set has at most 18,691 / 13,328 / 15,997 / 7,943 pixels, and amendment 27 already scored at least 91 / 82 / 99.4 / 96 % of it.
- **The rows beside repeat amendment 27's numbers exactly:** each reading on its own pixels, and each method with NIDEM on their common pixels. They use the same pixels and the same resamples.
- **What the first author was told at 21:38:** «con solo los cuatro entrarían más píxeles» and «Probablemente la conclusión se mantiene (con umbral 0, MAREA y DEA a la par de NIDEM y CXR detrás en las rías cortas), pero no lo sé hasta calcularlo».

**Status.** A comparison on the four development truths, not a validation. Nothing changes in any product, figure, table or the [omitido].

**The methods and their readings**, as in amendment 27:
- **MAREA.** Own reading: V0, the midpoint z. At 0: MAREA-0 (MAREA_ndwi0), the crossing with NDWI = 0, with no value where the fitted curve does not cross. Amendment 25's V1 stays in the CSV files only, as in amendment 27; on the common pixels it equals MAREA-0. It is not in the report.
- **NIDEM.** It already reads at 0.
- **DEA.** Own reading 0.1 (stored). At 0: DEA_t0, from amendment 27's reruns.
- **CXR.** Own reading 0.2 (E7, stored). At 0: E7_t0, from amendment 27's reruns.

**Inputs** (read only): the same 44 files as amendment 27, in the same order.
- The notebook checks that their paths, sizes and sha256 equal amendment 27's results/v3_common_threshold/procedencia_entradas.csv.
- It also checks that amendment 27's run copied its registered block: results/v3_common_threshold/amendment27_snapshot.md hashes to d12fe9da7579d0ea82c87f11028b4e318f6cd7650b91dbe0da729401c04f46e4.
- The 44 files are:
  - notebook 05's per-pixel outputs: results/v3_nb05_nmma (window of record) and results/v3_nb05_nmma_ninf (all scenes);
  - amendment 27's reruns, results/v3_common_threshold/reruns, whose gates all passed;
  - amendment 26's per-pixel files, results/v3_bias_origin (the principal version and the truth);
  - the 10 m truths (their grids only).

The windows are the window of record (n = 120; the Eo, 100), which is the principal, and all scenes (n = 305 / 114 / 140 / 197), which is the robustness window. The versions are the principal (the headline) and the whole (beside).

**Pixels.**
- The headline set is the pixels common to the four: where the truth and each of the four methods, with both readings, have a value.
- Beside: each reading on its own pixels, and each method with NIDEM on their common pixels at 0.

**Scores, intervals and spread:** exactly as in amendment 27.
- Amendment 25's functions; 2000 resamples of 500 m blocks, with numpy.random.default_rng(20261122) restarted for each truth, window and version; 1 km blocks as the sensitivity; paired differences.
- The spread is the largest minus the smallest median bias among the four, with the same resamples.

**Rules** (fixed now). They apply on the principal version and the window of record. A verdict that changes on the all-scenes window becomes "inconclusive (window)". A verdict that changes with 1 km blocks is marked.
- **(r1) Agreement with NIDEM**, as in amendment 27, at 0 and at the own readings. The interval of the median-bias difference:
  - inside ±0.05 m → agrees;
  - entirely above +0.05 m or below −0.05 m → reads higher or reads lower;
  - otherwise inconclusive.
- **(r2) What the threshold changes**, for MAREA, DEA and CXR: Δ median bias, Δ SD and Δ RMSE, 0 minus own. For each Δ: interval below 0 → lowers; above 0 → raises; otherwise no clear change. This is the rule amendment 27's notebook applied.
- **(r3) The order**, now for every pair of the four, on the common pixels: MAREA − NIDEM, MAREA − DEA, MAREA − CXR, DEA − NIDEM, CXR − NIDEM and CXR − DEA.
  - The interval of the RMSE difference below 0 → the first is better; above 0 → the first is worse; otherwise tied.
  - The same for the SD.
  - At 0 is the headline. At the own readings goes beside, with the same rule.
- **(r4) The spread** at 0 minus the spread at the own readings, among the four: interval below 0 → narrower; above 0 → wider; otherwise unchanged.

**Predictions** (written now). For a prediction, a verdict counts with or without its 1 km mark; "inconclusive (window)" does not count.
- **They test little.** q1 to q5 restate amendment 27's verdicts and points on a set that is at least 91 / 82 / 99.4 / 96 % the same. At Foz and Mundaka they are effectively known. q6 is the only comparison amendment 27 did not make.
- (q1) r1 at 0: MAREA-0 agrees with NIDEM at Villaviciosa, the Eo and Foz, and CXR (0) reads higher at all four truths.
- (q2) r3 at 0, RMSE: CXR (0) is worse than each of MAREA-0, NIDEM and DEA (0) at Villaviciosa, the Eo and Foz. Among MAREA-0, NIDEM and DEA (0), no pair differs by more than 0.03 m at any truth (point values).
- (q3) r3 at the own readings, RMSE: at Mundaka 2024, MAREA (V0) is better than NIDEM; at Villaviciosa and the Eo it is worse than NIDEM. There is no prediction at Foz, because there amendment 27's own-reading difference changes with the window.
- (q4) r2 gives "lowers" for the median bias of MAREA, DEA and CXR at all four truths.
- (q5) The pixels common to the four are strictly more than amendment 27's common pixels at every truth. The direction is certain by construction; only "strictly more" is open, and at Foz only LT2D's 94 gap pixels can add to it.
- (q6) r3 at 0, RMSE: MAREA-0 − DEA (0) is tied at Villaviciosa, Foz and Mundaka 2024, and MAREA-0 is better at the Eo.

**Notebook and outputs.**
- The notebook is notebooks/validation/v3_common_threshold_4m.ipynb: a copy of amendment 27's scoring notebook (sha256 249e293e02b04f22fd4baf317172f87db0237d6ffa4c8b25e06147a07a3d6680) whose cells are edited directly, with only the changes this block describes.
- It runs on the server with nbconvert, under nohup.
- Temporary files: the notebook's own go in [omitido] and are deleted at its end. The uploaded block copy and the run logs stay in [omitido] until the launcher removes that folder after the registered run.
- The outputs go to results/v3_common_threshold_4m, with atomic writes and nothing overwritten; the folder must be empty at the start. They are copied to the local repository with a DISCLOSURE.txt.
- A test run comes first (NB_BOOT=20, its own output folder under /tmp; only its return code and checks are read; disclosed). Then the registered run (NB_BOOT=2000, NB_SEED=20261122).

**Report.** reports/umbral_cero_4m_<build date>/, in Spanish, for Fer and Pablo.
- Its build.py writes it from this amendment's outputs only, with an assert on every number.
- It replaces the amendment-27 report as the answer to the first author's question.
- It is short: the four methods' RMSE with their own thresholds and at 0, the bias, what the threshold changes, the order between them, and the limits. The whole versions are shown beside, as the ones of the 21-11 table.

**Block convention.**
- This block is appended after exactly one empty line (CRLF).
- Its sha256 covers the bytes from the line that starts with "## Amendment 27 bis" through the CRLF that ends its last line.
- Amendment 27's bytes, from the line that starts with "## Amendment 27 (" through the CRLF that ends its last line, without the empty line (9,774 bytes), still hash to d12fe9da7579d0ea82c87f11028b4e318f6cd7650b91dbe0da729401c04f46e4.

**Not done.** No new rerun of any method, no new truth or window, no d* subtraction, and no change to amendment 27's files.

## Amendment 28 (2026-12-02, the first author's request, before any number below was computed): the long-estuaries benchmark

**What.** MAREA against NIDEM, DEA and CXR at six long estuaries that took no part in MAREA's development: the Elbe, the Westerschelde, the Oosterschelde, the Ems-Dollard, the south of San Francisco Bay and Tauranga Harbour. The headline is the common reading NDWI = 0 (MAREA-0, NIDEM, DEA_t0, CXR_t0), on n = 75 full looks nearest each truth date, with by-site and by-reach rules (Q1: is MAREA best, decisively? Q2: is the gain due to the delay?).

**Where.** The design is registered in its own document, experiments/intl_long_estuaries_benchmark_2026-12-02.md (sha256 ac9364f41030db03a1da4246b2a3dc239538bc3c0d8b48476e884bf93a12a291). That document is the registration; this block only enters it in this log. Copies: [omitido]/intl_code/intl_bench/prereg/ on the server, beside the files it hashes (gauge delays, datum constants, the selection notes and a copy of count_scenes.py).

**What it takes from this log.**
- The windows: amendment 22's rule (the n nearest in the archive, centre never moved, ties to the earlier date, computed only where the stores prove the span), with one new rule, the full look (data over at least 90 % of the transition zone).
- The readings, scores, block bootstrap and paired differences: amendment 27 bis.
- The pipeline: notebook 05 and the production, adapted only as the document lists; gate G1 reproduced amendment 27 bis at Foz 2016 bit for bit (2026-11-29).

**Before registration.** What had been seen is listed in the document ("What has been seen"): the windows as dates only, the scene counts, the truths' footprints, the gauge delays, and the October 2026 validation v2 results at the Ems and the outer Westerschelde (disclosed; the verdicts are also given without them). The six windows were recomputed by an independent check before registration (2026-12-01/02), with no blocking issue.

**Numbering.** An unregistered draft of 2026-11-22 (MAREA-0τ, MAREA-Lτ) used the number 28. It was never registered; if it is, it takes the next free number.

**Block convention.**
- This block is appended after exactly one empty line (CRLF).
- Its sha256 covers the bytes from the line that starts with "## Amendment 28" through the CRLF that ends its last line.
- Amendment 27 bis's bytes, from the line that starts with "## Amendment 27 bis" through the CRLF that ends its last line (11,212 bytes), still hash to 95e6ac20625a8b0331408bcefb3ba55ecdb91bcd7d53a70d292122b965e0c1c4.

**Not done.** No method has been run on any of the six sites, and no truth has been compared with any product.
