# The long-estuaries benchmark: pre-registration (registered 2026-12-02; drafted from 2026-11-29)

No item is left to be filled (2026-12-02). What was computed is listed under "What has been seen" (the windows as dates only, the scene counts, the truths' footprints, the gauge delays) and under gates G1-G2, which ran at Foz 2016, not at these sites. No method has been run on any of these six sites.

## The question
- The first author, 2026-11-23: «haremos un estudio con rías y estuarios internacionales mucho más largos, para ver
  si ahí nuestro método gana por aplicar el retardo».
- 2026-11-27: «rías y estuarios sobre todo realmente largos y donde haya un retardo notable, para que en el
  benchmarking se pueda ver si nuestro método es el mejor de manera contundente».
- 2026-11-29: «comenzando la comparativa».

So there are two questions:
- **Q1.** Is MAREA better than NIDEM, DEA and CXR on long estuaries, and decisively so?
- **Q2.** Is the gain due to the delay? It should be largest where the tide arrives latest.

**Status.** A test on six estuaries that took no part in MAREA's development. No setting is tuned on them. What has
been seen at each one is listed under "What has been seen".

## Sites, boxes and truths
| site | box (W, S, E, N) | sea edge | truth | truth date |
|---|---|---|---|---|
| elbe | 8.62, 53.52, 9.84, 53.97 | west+north | WSV DGM-W 2022, ALS cells only (2-19 Apr 2022); built 2026-11-29 | 2022-04-17 |
| western_scheldt | 3.50, 51.32, 4.29, 51.47 | west | RWS Hoogtebestand Westerschelde 2025, flown 1 Apr 08:16-12:24 and 2 Apr 10:14-11:36 UTC, near spring low water (70 % / 30 % of the region's truth pixels); built 2026-11-30 | 2025-04-01 |
| oosterschelde | 3.65, 51.43, 4.23, 51.70 | west | RWS Hoogtebestand Schelde 2021, basin flown 1 Apr 2021 09:35-13:50 UTC, near mean low water; built 2026-11-30 | 2021-04-01 |
| ems | 6.80, 53.22, 7.30, 53.50 (the light stores' box: its predicted 10 m frame is theirs) | north+west (as notebook 05 runs the Ems) | RWS Hoogtebestand Eemsdollard 2020, flown 24 Mar 2020 15:31-19:51 UTC at spring low water (91.25 % of pixels; NW sheets re-flown 8 May, 8.74 %); the whole Dollard, German part included; built 2026-11-30 | 2020-03-24 |
| sf_bay_south | -122.49, 37.42, -121.95, 37.83 | west | USGS 3DEP CA Santa Clara County 2020, flats flown 14 Apr 2020 20:34-21:54 UTC; built 2026-11-29 | 2020-04-14 |
| tauranga | 175.97, -37.74, 176.24, -37.55 | east | LINZ Bay of Plenty topo-bathymetric 2025 (28 Jan - 26 Mar 2025), open merged 1 m DEM, no class band (departure, see below); built 2026-11-30 | 2025-02-25 (midpoint of the one published window) |

**Truth date rule:** the day flown for most of the region's truth pixels (WS, OS, Ems, SF). Where no day holds a majority, or most pixels are undated, it is the pixel-weighted mean of the dated flight days (the Elbe). Where only one window is published, it is the window's midpoint (Tauranga). Each Dutch truth also has a per-pixel flight day (truth_10m_flight_day.tif).

The truths are built by each site's build_truth.py, using the rule of pyintertidal/pnoa.py:
- the ground cells only;
- water removed by class, by the 200 m2 constant-patch rule and by the flight level where it is known;
- the area-weighted mean per 10 m pixel, with more than 95 % of the area valid and at least 80 % of it ground.

Departures, per site:
- **elbe** ([omitido]/intl_truth/elbe/README.md):
  - Valid cells are those inside the ALS_TAElbe_2022 polygon and inside no other source polygon. The product has no water class and no documented flight level, so there is no class or flight-level step.
  - **The patch rule is not applied in the headline truth.** DGM-W stores heights in whole cm, so neighbouring cells on a flat share one value. Run as written, the rule marks 52 % of the ALS cells on the WSV Watt class as water. The cm histogram there has no water spike: its highest ratio to the neighbouring values is 1.32.
  - The strict run (truth_10m_pnoa_strict.tif) is the sensitivity. A verdict that changes on it is marked "truth-sensitive".
  - The truth date is 2022-04-17. It is the mean of the flight days on the dated 1 km tiles (16.65 Apr), weighted by truth pixels; 33 % of the truth pixels are dated. No flight times or flight tide are published.
  - 6,173,994 truth pixels in the box (617.4 km2, land included), of which 196.4 km2 lie on the Watt class.
- **sf_bay_south** ([omitido]/intl_truth/sf_bay_south/README.md):
  - Santa Clara County 2020 only. The other 3DEP projects in the box have other dates and tides, and are not added.
  - The same point cloud is read from USGS's public EPT on S3, because rockyweb refused the LAZ tiles (HTTP 429). The 160 tiles hold 886,622,297 points against 886,622,336 in the index.
  - The three steps of pnoa.py are adapted to a point cloud:
    - a 2 m lattice aligned with the cube;
    - water class 9 (no class 22; the patch rule found nothing);
    - the flight level, as Redwood City's verified level at each ground point's own GPS time + 0.15 m. Some cells mix a high-water lift (13B) with the low-water lift (14B).
    - pnoa.aggregate_ground is unchanged.
  - The flats were flown 28-108 min after low water at Redwood City (−0.36 m NAVD88). **Flats below about −0.14 m NAVD88 have no truth,** so the low end of the intertidal is not scored at SF. This holds for every method.
  - 475,170 truth pixels in the box (47.5 km2), 17.2 km2 of them on NWI tidal flats. 29 km2 of the box's flats have no 3DEP coverage since 2015.
- **western_scheldt, oosterschelde, ems** ([omitido]/intl_truth/<site>/README.md): RWS LAZ point clouds (RD New, NAP).
  - Water is also removed by the LAZ water class (class 9).
  - The flight level varies in time and place, as at SF: at each cell's GPS time, the inverse-distance average of the RWS 10-min gauges. Where two flights overlap, the dominant day's time is used. It removes 2.3 % (WS), 9.8 % (OS) and 3.9 % (Ems) of the valid cells.
  - RD New is taken to UTM by a Helmert transform, good to about 1 m.
  - The patch rule is applied as written.
  - **The Oosterschelde was flown near mean low water,** not spring low water. Its lowest flats have no truth, so the low end of its intertidal is not scored, for every method (as at SF).
  - Areas, with the part inside the region mask in brackets:

    | site | truth in the box | on flats | flats bounds |
    |---|---|---|---|
    | WS | 133.25 km² (89.01) | 93.14 km² (75.81) | Hansweert mean LW −2.01 to mean HW +2.43 m NAP |
    | OS | 114.60 km² (91.44) | 92.03 km² (82.72) | Stavenisse −1.36 to +1.57 m NAP |
    | Ems | 204.88 km² | 172.43 km² | Delfzijl −1.66 to +1.40 m NAP |

  - **Ems, the German side:** the RWS survey covers the whole Dollard, the German part included. It does not cover the Emden north bank or the Unterems above Emden, which have no truth. The WSV DGM-W 2021 (NHN) would add 42.7 km² there. It is not used, because no published NAP-NHN offset or NHN mean sea level at a gauge was found, and it was flown a year later.
  - The Ems re-flights of 8 May 2020 (8.74 %) and one strip of 3 Feb 2019 (94 pixels) are kept, dated per pixel.
- **tauranga** ([omitido]/intl_truth/tauranga/README.md): the ground class is only in the LINZ Data Service point cloud, which needs an account. On 2026-11-30 the first author decided to use the open merged 1 m DEM as the truth.
  - That DEM merges ground and seabed with no class band, so no ground-class filter is applied. This is a departure from every other site.
  - No public layer marks the bathymetric cells, so none are dropped.
  - There is no water class and no flight level, so there is no class or flight-level step.
  - The patch rule is applied as at the other sites: 0 patches, water_patch_share = 0. The DEM is stored to 1 mm, not in whole cm (2.8 % of neighbouring cells share a value, against 31-91 % at the Elbe), so the rule does not misfire and there is one version.
  - NZTM2000 is reprojected by GDAL average; NZGD2000 is taken as WGS 84 (about 1 m, not modelled).
  - 187.5 km² of truth in the box (land strip and seabed included, as at the Elbe); 78.1 km² on the flats (MLWS −0.955 to MHWS +0.795 m NZVD2016), 58.0 km² of it in the region.
- All six sites are scored.

Every truth's sha256 goes into this document before it is registered.

**Region masks** (built from public layers, never from heights; sha256 in the hash table):
- oosterschelde: the RWS Water Framework Directive water body Oosterschelde (both sides of the barrier), minus TOP10NL non-tidal water and the parts that hold no tidal water. This removes the canal, the lock basins and a non-tidal part east of the Philipsdam (0.9 km²), and leaves out the Westerschelde/Sloe flats in the box. Thin canal-bank strips (0.21 km², 86 truth pixels) stay in; this is a known flaw, kept;
- western_scheldt: the water body Westerschelde, minus TOP10NL non-tidal water and the parts that hold no tidal water, minus Belgium (TOP10NL 'Nederland'), minus the TOP10NL polygon "Verdronken Land van Saeftinghe" (32.55 km²). The Oosterschelde waters in the box (37.86 km²) and the Zeeuwse kust strip west of Vlissingen-Breskens (26.9 km²) are outside the water body, so they are not scored;
- tauranga: the southern basin only, cut at −37.58 (the 4.4-4.8 km throat between the Matahui peninsula and Matakana Island; the NIWA phase lag peaks just north of it, at Matahui Point). The 7.8 km2 confluence band between −37.574 and −37.589 stays in the region and is not treated separately;
- the other sites: the whole box. No flats mask is added: the headline set only holds pixels that every method maps, and each method maps only its own intertidal pixels.

## Windows
- The scenes are those the screening keeps: production's step 3 with clean 5 %, stable 95 %, buffer 10 px and kept ≤ 10 %.
- **A scene counts only if it is a full look:** it has data over at least 90 % of the site's transition zone (count_scenes.py, sha256 in the hash table). A partial-orbit frame is left out of every method's window.
  - This changes v3's rule, for the reason a review gave on 2026-11-28: a frame that does not image the delayed reach adds looks only near the mouth.
- **Headline n = 75:** the 75 full looks of the Sentinel-2 archive nearest the truth date, by v3's amendment-22 rule (`nearest_in_archive`): the centre is never moved, ties go to the earlier date, and a window is computed only when the stores provably hold the whole span it needs.
  - **The archive ends on 2026-11-27**, not on 2026-11-28 as planned. Tauranga's acquisition of 2026-11-28 (S2B orbit 29, sensed 22:25:49 UTC) came after its last part was downloaded. That scene covers 4.5 % of the box, so it could not have been a full look.
- **Beside n = 90**, where the stores hold it.
- Each window is written to a file (dates, sha256) before any method runs.
- **The windows notebook** (intl_bench/windows/intl_windows.ipynb) runs notebook 05's own cells 2, 3, 5, 8-11, 13-15, 17, 18 and 28 with the bench's swaps. It writes `<key>_windows.json` (cell 28's dump, with its sha256) and `<key>_S.json` (the scene set and each scene's full-look share).
  - It reads no truth, no pixels F and no production output.
  - It departs from notebook 05 in two places, both on the reading side: cell 15 stops before comparing the scene set with the production record, and cell 28's rows carry no pixels.
  - It caps each cube at the archive's end. The Westerschelde store holds a scene of 2026-11-28 (cloud-covered, not kept), which lies outside the cover.
- **The records.** Each window is computed over these stores:

  | site | stores | cover the stores prove |
  |---|---|---|
  | elbe | 2019-2024; 2019 holds only the part 2019-11-27..12-31 | 2019-11-27 .. 2024-12-31 |
  | western_scheldt | 2019-2026 | 2019-01-01 .. 2026-11-27 |
  | oosterschelde | 2017-2025 | 2017-01-01 .. 2025-12-31 |
  | ems | 2017-2025 | 2017-01-01 .. 2025-12-30 |
  | sf_bay_south | 2019-2021 | 2019-01-01 .. 2021-12-31 |
  | tauranga | 2023-2026 | 2023-01-01 .. 2026-11-27 |

  - The Elbe part of December 2019 and the Ems years 2017-2018 were downloaded on 2026-12-01, because the first windows were not computable without them: the Elbe's needed 2019-12-02..12-31, the Ems's 2017-01-12..2018-12-31. They cost 19 and 231 credits.
  - Each store was compared, date for date, with the STAC catalogue queried on 2026-12-01 (36 site-years). Every STAC date is in its store, and every store date is in STAC. The one exception is Tauranga's 2026-11-28 scene, which the archive's end leaves out.
  - The Ems stores come from three routes: 2017-2018 from the intl downloader, 2019-2022 from the October Zarr jobs, and 2023-2025 from the October netCDF. The October jobs had recorded their co-registration as unverified.
    - All nine years have the same x and y coordinates.
    - The yearly SCL water-frequency maps (no heights) show no shift between any two consecutive years by phase correlation: 0.00 px in each axis, r ≥ 0.999 (tmp/intl_scenes/ems_registration.py).
- **Window spans** (from the windows files of 2026-12-01; T = the distance of the farthest scene from the truth date):

  | site | scene set S | n = 75 | T (days) | before / on / after | n = 90 |
  |---|---|---|---|---|---|
  | elbe | 80 | 2020-03-05 .. 2024-08-31 | 867 | 41 / 1 / 33 | not reachable (80 scenes) |
  | western_scheldt | 76 | 2019-03-22 .. 2026-11-27 (the archive's end ran out) | 2202 | 59 / 0 / 16 | not reachable (76 scenes) |
  | oosterschelde | 77 | 2017-03-27 .. 2025-05-19 | 1509 | 38 / 0 / 37 | not reachable (77 scenes) |
  | ems | 152 | 2018-03-17 .. 2022-04-20 | 757 | 39 / 0 / 36 | 2017-09-23 .. 2022-09-22, T 913 |
  | sf_bay_south | 93 | 2019-01-25 .. 2021-06-18 | 445 | 33 / 1 / 41 | not reachable (needs 2018-09-07..12-31) |
  | tauranga | 75 | 2023-02-09 .. 2026-10-31 (the archive's end ran out) | 747 | 43 / 0 / 32 | not reachable (75 scenes) |

  - n = 90 is reachable at the Ems only, so it is reported there alone, as a side result; the rules use n = 75.
  - **Independent check (2026-12-01/02).** A separate agent recomputed S and every window from the scene counts with its own code (only `nearest_in_archive` was shared, beside a hand-written nearest-n rule). For the Elbe and the Ems it re-ran count_scenes.py itself. Every site matched date for date, and every sidecar sha256 passed. It also checked the two spans no earlier STAC check covered: Elbe 2019-11-27..12-31 (14/14 dates) and Ems 2017-2018 (271/271).
  - **Two windows depend on the archive's end.** At the Westerschelde and Tauranga, n = 75 ran out on the future side, so the end is fixed at 2026-11-27 and is not moved after registration. The Westerschelde window holds the scene of 2026-11-27 itself. Tauranga has exactly 75 full looks, so its window is the whole of S.
  - The full-look rule makes some windows long: at the Westerschelde and the Oosterschelde, n = 75 spans about eight years. The flats change over such spans. Every method reads the same window, so the comparison stays fair, but each method's error also holds that change. The report gives each window's span beside its scores.

## Methods and readings
**MAREA.** Production as in v3/est10, with only these changes, all fixed now:
- **(a) The tide reference** is EOT20 at one point on the sea edge of each box, with no gauge blending: `PyTMDBoundary("EOT20", lat, lon)` (pyintertidal/boundary.py:163-200), in place of `make_boundary`'s AOI centroid. The same series feeds every method.
  - PyTMDBoundary reads EOT20 with extrapolate=True and cutoff=inf, so every point has a value: that of the nearest wet node of the 1/8° grid.
  - The last column measures how well EOT20 times the sea edge. It is the whole-curve lag of a gauge on or near the edge behind EOT20 at the point (reaches rule 1).

| site | point (lon, lat) | where | nearest wet EOT20 node, distance | gauge at the edge: lag behind EOT20 |
|---|---|---|---|---|
| western_scheldt | 3.50, 51.44 | the west edge, Vlissingen–Breskens line | 3.375, 51.500; 10.9 km | Cadzand −4, Westkapelle +4, Vlissingen +18 min |
| oosterschelde | 3.65, 51.63 | the west edge, off the Roompot | 3.625, 51.625; 1.8 km (inside the model's ocean domain) | Roompot buiten +2 min |
| elbe | 8.62, 53.92 | the west edge, outer channel | 8.625, 54.000; 8.9 km | Zehnerloch −5, Cuxhaven +19 min |
| ems | 6.85, 53.50 | the north edge, Ems channel at Emshörn | 6.875, 53.500; 1.7 km | Emshörn **+50**, Borkum Südstrand +11 min |
| sf_bay_south | −122.49, 37.808 | the west edge, Golden Gate | −122.500, 37.875; 7.5 km | San Francisco (Golden Gate) −1 min |
| tauranga | 176.24, −37.60 | the east edge, off the southern entrance | 176.250, −37.625; 2.9 km (inside the ocean domain) | TAUT (inside the entrance) +17 min |

  - **At the Ems, EOT20 is 50 min early at the box's sea edge.** The edge lies about 25 km inside the Ems mouth (Emshörn is 39 min behind Borkum Südstrand), and EOT20 has one value over the whole Ems (the same node phase at the edge and at the box centroid).
    - This is kept: the same series feeds every method, as it would for a user without gauges.
    - Its consequences: the Ems has no outer band (below); MAREA's band 0, pinned at τ = 0, carries the 50 min, as the rivals do everywhere; at the Ems, the delay's share (R3) includes correcting EOT20's timing as well as the estuary's own delay. The report says so.
- **(b) The delay bank** is widened for every site from −45..180 to −45..300 min, in the bank's 15-min steps. The Elbe's gauges reach 211 min whole-curve (Cranz), and their LW lags reach 274 min.
  - This is done by setting `BANK_TAUS`/`TAU_BOUNDS` at run time (marea.py:186-191; the module is not edited, since experiments/benchmark/lags/marea_family.py:135 checks the frozen bounds) and by widening notebook 05's level tables (`range(-45, 181)`, :763, :816) to the same range.
- **(c) The sections** are 3 km with one delay each (make_bands_fixed, m2a_rasch), as in production.
  - The band at the sea edge is pinned at τ = 0. Its seeds are the sea pixels on the sea edge(s) above; "west+north" is split on "+".
  - Negative delays are clipped to 0, and the per-pixel delay is the smoothed profile, as in production.
- **(d) The window** is the one above. Notebook 05 refits the delays on each window's scenes, as in v3.
- **(e) Nothing else changes:**
  - the extraction is marea.extract over all the store's dates;
  - the class mask is at q = 0.10;
  - min_scenes is 40;
  - F is subsampled to at most 200,000 pixels by notebook 05's own rule and seed (MAX_PX). The seed is SeedSequence([SEED, crc32(site key), 7]) (notebook 05, line 640), so the keys are fixed here: intl_elbe, intl_western_scheldt, intl_oosterschelde, intl_ems, intl_sf_bay_south, intl_tauranga (intl_bench/sites.py). They are not changed after registration.
- **The code adaptations** change no rule:
  - the stores are read through a store-backed cube (count_scenes.py's StoreCube, plus `.grid`);
  - `extract` takes the opened dataset;
  - a manifest stands in for the netCDF path that `reconstruct` hashes;
  - an INTL table replaces experiments/v3/sites.py's entries, with new keys (e.g. intl_ems, because "ems" is taken);
  - the overpass-hour asserts become per site (SF ~18.8 UTC; Tauranga 22.3-22.4 UTC on the label's own UTC day, day offset 0);
  - the windows' cover check reads the stores' temporal_extent and parts (intl_bench/sites.py `ledger_cover`), with three cases added on 2026-12-01:
    - an October Ems store without parts is proved by the one job it records;
    - a first year may start later than 1 January when its parts join from that day to the year's end (the Elbe's 2019, converted with `--allow-gaps`);
    - a last year may end before 31 December (the Ems's 2025, requested to 2025-12-31 exclusive).
  - the Elbe and the Ems entries state their covers (2019-11-27..2024-12-31 and 2017-01-01..2025-12-30), and notebook 05's cell 28 asserts that the stores prove the same;
    - `ledger_cover` caps the cover at the INTL archive's end only when it is given the INTL key; given a store name it caps at v3's end (2026-10-31). Cell 28 passes the key, so no window is affected. This is left as it is, because changing sites.py would change the hashes the windows record;
  - the Ems entry gets its box (6.80, 53.22, 7.30, 53.50), which notebook 05's cell 8 needs;
  - each cube stops at the archive's end;
  - the scoring helpers of amendment 27 bis's notebook are copied unchanged (byte for byte, checked);
  - the full-look rule of count_scenes.py is added where notebook 05 builds its scene set. This is the one new rule; G1 does not exercise it (Foz is checked separately in intl_checks.ipynb).
- **Memory settings** (each checked bit for bit at Foz): marea.T_CHUNK = 8, a stream chunk of 16 dates, DEA with 4 workers. The production and notebook 05 run in separate kernels. At the Elbe, NIDEM needs about 26-29 GB (frames plus its own step), above the 25 GB budget; no setting lowers it, so the Elbe's NIDEM runs alone on the machine.

**Readings.**
- Own: V0, the fitted midpoint.
- Common: MAREA-0, the crossing with NDWI = 0, with no value where the curve does not cross.

**NIDEM, DEA (2.5.3) and CXR (E7)** run as notebook 05 runs them, with the tide series of (a) read at τ = 0 (`LEV[0]` through `make_obs`).
- DEA uses that one series for every pixel, not per-pixel modelled tides, as in v3. This is a limitation: DEA's operational product models the tide per pixel. It is stated in the report.
- CXR also gets the 1-min level series of (a) for its MHWS/MLWS.
- Own readings: NIDEM 0, DEA 0.1, CXR 0.2.
- Common reading 0: NIDEM, DEA_t0 and E7_t0, as amendment 27 ran them.

**Attribution (Q2):** MAREA refitted with τ ≡ 0 at every section (MAREA τ=0), at both readings.

## Reaches (fixed before any method runs, from gauges, never from MAREA's fitted delays)
Computed 2026-11-29 by prereg/reaches/gauge_lags.py (table: gauge_lags.md; sha256 of gauge_lags.json in the hash table). Only gauge records fetched during the selection were used; nothing was downloaded.
1. **Each gauge's delay** is the whole-curve lag behind EOT20 at the site's point (a), measured on the gauge's own record.
   - The record goes onto a 1-min grid, and a 25-h centred running mean is removed (surge and river level).
   - The delay is the whole minute d in −120..+330 that maximises corr(gauge(t), EOT20(t − d)).
   - HW and LW lags from matched extremes are listed beside it. They are not used.
   - The records: RWS 10-min, Oct 2024 (Westerschelde, Oosterschelde); WSV Pegelonline 1-min, 27 Oct - 27 Nov 2026 (Elbe, Ems), plus RWS for Delfzijl and Nieuwe Statenzijl; NOAA 6-min and USGS 15-min, Sep 2023 (SF); GeoNet TAUT 1-min, Oct 2026 (Tauranga).
   - **The gauges are** those with a record inside the box, except:
     - gauges in another water body: the Belgian Scheldt; seaward of the Oosterschelde barrier;
     - a record that equals another up to a constant (RWS breskens.veerhaven = vlissingen + 3 cm);
     - empty records (Hoofdplaat; the three Eemshaven series; Oterdum).
   - **Tauranga** has one harbour record (TAUT). The other harbour sites take NIWA (2019) M2-phase delays against Moturiki, re-anchored on TAUT through Tug Berth, 250 m away: delay = NIWA(site) − NIWA(Tug Berth) + lag(TAUT). The open-coast sites are left out.
2. **Each scored pixel takes the delay of its nearest gauge** by plain distance: a Voronoi split of the region mask into gauge cells. Plain distance is used everywhere. Within each region the gauges lie along one water body, so it equals distance along water except across narrow land.
3. **The bands:**
   - outer, below 45 min;
   - middle, 45 to 90 min;
   - inner, 90 min or more.
   - A band is scored only if it holds at least 20 of the 500 m bootstrap blocks; otherwise it is reported as "too small".

**The gauge delays** (min behind EOT20 at the point):

| site | outer (< 45) | middle (45-90) | inner (≥ 90) |
|---|---|---|---|
| elbe | Zehnerloch −5, Cuxhaven 19 | Otterndorf 47, Osteriff 73 | Brunsbüttel 91, Glückstadt 143, Krautsand 149, Grauerort 172, Stadersand 182, Hetlingen 188, Schulau 201, Cranz 211 |
| ems | none | Emshörn 50, Dukegat 60, Delfzijl 83, Knock 83 | Emden 101, Pogum 115, Nieuwe Statenzijl 129 |
| western_scheldt | Vlissingen 18, Borssele 31, Terneuzen 40 | Ossenisse 55, Hansweert 62, Walsoorden 68, Baalhoek 76, Schaar van den Oord 82, Bath 86 | none |
| oosterschelde | none | Roompot binnen 48, Stavenisse 63, Kats 65, Krammer 65, Yerseke 69, Bergse Diep 71, Marollegat 74 | none |
| sf_bay_south | San Francisco −1, Alameda 29 | Redwood City 59, Dumbarton 65, Coyote Creek 86 | none |
| tauranga | TAUT 17, Sulphur Point 24 | Hairini 51, Oruamatua 51, Waikareao 63, Omokoroa 65-73, Waimapu 69, Wairoa 69, Kotuku 69 | Ngakautuakina 90, Pahoia 96, Wainui 100, Centre Bank 107 |

- So an inner band exists at the Elbe, the Ems and Tauranga only. The Westerschelde, Oosterschelde and SF stop below 90 min.
- **The amplitude also changes inland.** The gauge's standard deviation over EOT20's at the best lag is 0.83-1.04 at the Elbe, 1.15-1.42 at the Ems, 1.08-1.49 in the Scheldt basins and 1.13-1.52 in South SF Bay. No method models it: all get the point's series. It is a common error, reported beside the scores and not corrected.

## Pixels
- **Headline set:** the truth pixels inside the region mask where every method has a value at both readings. The methods are MAREA (with delay), NIDEM, DEA, CXR and MAREA τ=0.
- **Beside:** each method on its own pixels, and each method with NIDEM on their common pixels.

## Datum
- The methods give heights on the zero of EOT20 at the reference point. The truths are in NAP, DHHN2016, NAVD88 or NZVD2016.
- **Each site's constant C** converts the methods' heights to the truth's datum: z_truth-datum = z + C.
  - The gauge is the one nearest the reference point with a published annual mean sea level in the truth's datum.
  - C is the value at the truth year of a straight line fitted to that gauge's annual means for 2006-2025 (the latest published years where 2025 is not out). The window spans several years around the truth date, so the line's value stands for it better than one year's mean.
  - Its uncertainty is the SD of the annual means about the line.
- **The values** (prereg/datum/datum_c.py, one script; output datum_c_output.csv; computed 2026-11-30). OLS on calendar-year annual means; SD with ddof = 1.

| site | gauge, distance from the reference point | datum conversion | years | C (m) | SD (m) | truth-year annual mean (m) |
|---|---|---|---|---|---|---|
| elbe | Cuxhaven 2 (PSMSL 7), 8.7 km | NHN2016 = RLR − 7.013 m (PSMSL NN offset, with the WSV gauge zero's −13 mm move to DHHN2016 in Nov 2019) | 2006-2025 | **+0.193** | 0.044 | +0.192 |
| western_scheldt | Vlissingen (PSMSL 20), 6.7 km | NAP = RLR − 6.930 m | 2006-2025 | **+0.084** | 0.025 | +0.083 |
| oosterschelde | Roompot buiten (PSMSL 1551), 2.5 km | NAP = RLR − 6.994 m | 2006-2024 (2025 not yet out) | **+0.047** | 0.023 | +0.028 |
| ems | Delfzijl (PSMSL 24), 20.1 km | NAP = RLR − 6.823 m | 2006-2025 | **+0.176** | 0.033 | +0.205 |
| sf_bay_south | San Francisco (NOAA 9414290), 2.1 km | served in NAVD88 | 2006-2011, 2013-2023, 2025 (2012 and 2024 incomplete) | **+1.027** | 0.037 | +1.002 |
| tauranga | Moturiki (LINZ annual MSL), 6.0 km | NZVD2016 = CD − 1.1585 m (CD 4.103 m below B309; B309 2.9445 m NZVD2016) | 2006-2025 | **+0.036** | 0.017 | +0.033 |

  - **Nearer gauges with no published annual record,** which are therefore not used:
    - Elbe: Mittelgrund, Zehnerloch.
    - Westerschelde: Breskens.
    - Oosterschelde: Oosterschelde 09.
    - Ems: Eemshaven and Emshörn. Borkum Fischerbalje has a PSMSL record, but in German NN, with no published link to NAP.
  - **Mean water rises inland.** No method models this, so on the inner flats every method's bias moves the same way. It acts on bias and RMSE and leaves the paired ΔSD nearly unchanged.
    - Elbe: HPA gives NHN +0.42 m at Hamburg St. Pauli for 2021-25.
    - Westerschelde: RWS 2011.0 values are Vlissingen +0.01, Terneuzen +0.09, Hansweert +0.13 and Bath +0.16.
    - Ems: Delfzijl sits 20 km up the estuary. Borkum (NN, for information only) gives +0.090 at 2020, so the mouth's C may be about 8 cm lower than the one used.
  - **SF:** C is 5.8 cm above the 1983-2001 datum-sheet value (+0.969), which is the sea-level rise since that epoch.
  - **Tauranga:** the Salisbury Wharf cross-check gives +0.016.
- C moves the bias and the RMSE, not the SD and not any difference in SD. So every rule below is decided on both RMSE and SD, and C's uncertainty is reported.

## Scores and intervals (as amendment 27 bis)
- Median bias, SD and RMSE per site, reading, window and band.
- 2000 resamples of 500 m blocks, with numpy.random.default_rng(20261129) restarted for each site, window, reading and band. Blocks of 1 km are the sensitivity.
- Paired differences on the same pixels and the same resamples.

## Rules (fixed now; on the headline set, n = 75, common reading 0)
- **(R1) Order, per site and per band, MAREA-0 against each of NIDEM, DEA_t0 and CXR_t0.**
  - The 95 % interval of ΔRMSE = RMSE(MAREA-0) − RMSE(rival) below 0 → better; above 0 → worse; otherwise tied.
  - The same for ΔSD.
- **(R2) Decisive:** at a site, MAREA-0 is better than all three rivals on both RMSE and SD, and each ΔRMSE point value is −0.05 m or lower.
- **(R3) The delay's share,** per site and band: ΔRMSE and ΔSD of MAREA-0 − MAREA-0 τ=0, with the R1 wording ("the delay helps", "hurts" or "no clear change").
- **(R4) Own readings beside:** R1 and R3 with V0, NIDEM, DEA 0.1 and CXR 0.2.
- **(R5) The answer to Q1,** stated in the report's first line:
  - "decisively best" if R2 holds at 4 or more of the 6 sites and MAREA-0 is worse than no rival at any site;
  - "best" if R1 gives better-or-tied against all three at every scored site, and better at 4 or more;
  - otherwise "not shown".
- **(R6) The answer to Q2:** "the delay explains the gain" only if both hold at every site with a scored inner band (the Elbe, the Ems and Tauranga):
  - R3 says "helps" in the inner band, on RMSE and on SD;
  - the gain (−ΔRMSE of R3) is larger in the inner band than in the site's lowest scored band (outer at the Elbe and Tauranga, middle at the Ems).
  - Otherwise "not shown". The sites without an inner band are reported by band and do not enter R6.
- **Robustness.**
  - A verdict that changes at n = 90 becomes "inconclusive (window)". This can apply at the Ems only, the one site where n = 90 is reachable; elsewhere the check is reported as "not reachable".
  - A verdict that changes with 1 km blocks is marked.
  - A verdict that flips when C moves by its stated uncertainty is marked "datum-sensitive". This applies to RMSE only.
  - At the Elbe, a verdict that changes on the strict truth is marked "truth-sensitive".
  - Tauranga's truth has no ground class, so R5 and R6 are also given without Tauranga. A verdict that changes without it is marked "truth-sensitive".

## Predictions (written now; the gauge delays were known, no method output was)
- p1. In the inner bands of the Elbe, the Ems and Tauranga, MAREA-0 is better than each rival (R1, RMSE and SD), and R3 says "the delay helps".
- p2. In the outer bands (Elbe, Westerschelde, SF, Tauranga), MAREA-0 ties NIDEM and DEA_t0, as it did at the Cantabrian short rías at 0.
- p3. CXR_t0 is worse than MAREA-0 at 4 or more sites.
- p4. At the Elbe, the delay's gain (−ΔRMSE of R3) is larger in the inner band than in the middle band, and larger in the middle than in the outer.
- p5. The middle bands of the Westerschelde, the Oosterschelde and SF (45-90 min): no direction is predicted.

## What has been seen
- Gauge delays: the selection (prereg/SELECTION.md) and the critics.
- The Ems: notebook R1's inner gauges (October), and the 2023-25 Ems MAREA run's fitted delay of about 115 min in the Dollard. That run used a different cube and box, and its elevations were never scored against LiDAR.
- The scene counts (count_scenes.py, every site) and the truth footprints. No height statistic of any truth was compared with any product.
- The windows of every site (dates only), the stores' dates against STAC, and the Ems stores' SCL water frequency (2026-12-01).
- **The Ems and the outer Westerschelde are not held out.** Validation v2 (October 2026) scored MAREA and the rivals against the Vaklodingen sheets in two places:
  - at "ems" (sheets KB135-136, 2023 cube, products_ems_10m, mouth north+west, held-out gauge Delfzijl);
  - at "escalda", the outer Westerschelde around Vlissingen (box about [3.55, 51.33, 3.85, 51.46], KB113-115, products_escalda_10m).
  - Those results (2026-10-28) were seen, and the variants addendum used them. experiments/validation_v2.py:769-811 and experiments/benchmark/config.py list them.
  - The benchmark's truths (the RWS Hoogtebestand LiDAR of 2020 and 2025), boxes, windows and readings differ.
  - The Ems and the outer reach of the Westerschelde are reported as previously seen. The verdicts R5/R6 are also given without the Ems and without the Westerschelde's outer band, which is the escalda box's reach (Vlissingen, Borssele, Terneuzen). This sensitivity does not change them.
- The gauge delays of reaches rule 1, at all six sites (2026-11-29), and the EOT20 check at each point.
- The Elbe truth's footprint and README (2026-11-29). No height statistic was computed.

## Gates before scoring
- **G1. Code.** Run with v3's settings (centroid boundary plus IOC gauge, v3's window of record, the ±180 bank), the adapted pipeline on the light store cubes_light/foz reproduces amendment 27 bis's per-pixel MAREA, MAREA-0, NIDEM, DEA_t0 and E7_t0 at Foz 2016. The match must be bit for bit, or within 1e-9 m where the order of a sum changes. The light store was verified identical to the netCDF on 2026-11-28.
  - **Passed 2026-11-29** (intl_bench/runs/*_bank180.executed.ipynb): 27,101 scored pixels, window 2015-07-25..2019-07-24, n = 120. MAREA, MAREA-0, NIDEM, DEA_t0 and E7_t0 have max |Δ| = 0.0, and no pixel differs. DEA 0.1, CXR 0.2 and the per-pixel τ also match.
- **G2. Bank.** Widening the bank does not change any v3 per-pixel value where τ ≤ 180, on that same truth.
  - **Passed 2026-11-29** (runs/*_bank300.executed.ipynb): every array is identical. This is weak evidence: at Foz every τ is ≤ 9 min, so it cannot show whether the wider upper bound changes fits near 180 min.
- **G3. Reaches and windows.** The reaches, windows, region masks and C are on disk, hashed and listed here, before any method runs.
  - **Passed 2026-12-02:** all the files below are on disk; the windows were checked by the independent recomputation (Windows section).
  - The production and notebook 05 read the same manifests and the same capped period as the windows notebook. Each asserts that the sha256 of its windows file equals the one listed here, and stops if it differs.

Paths: the truths, region masks and READMEs are under [omitido]/intl_truth/ on the server; intl_code/ and tmp/ are under [omitido]/; prereg/ is the folder registered with this document (server: [omitido]/intl_code/intl_bench/prereg/), which also holds a copy of count_scenes.py.

| file | sha256 |
|---|---|
| elbe/truth_10m.tif | 09043b1b56e88d8f8219bb1536979caf13597427a6136047ea3d92c53d019a32 |
| elbe/truth_10m_pnoa_strict.tif | 779aca8c1819128c3d9e01eac52a36f7f7e14837e37ea8a53f7f0d828b96998f |
| western_scheldt/truth_10m.tif | 0c87777eef9e0afa42d64cc97af2d107538212e382b1a2219fe5046b5e7096b2 |
| western_scheldt/region_mask.tif | fc77894cf8050c43ea6c343f6d96d1278d114e4f89130b55a3061325117e6c1a |
| oosterschelde/truth_10m.tif | ac5bf1fe5d7c55d276b055fbc31f13d5a68faa38835272f8e23de1491c6a90a5 |
| oosterschelde/region_mask.tif | 8b180cedd7d5d48d1c26447cf00370bc569b58bbfa1336bdc09621d9c2ee5855 |
| ems/truth_10m.tif | fc5c32a8c3f63f3f67cf2ed813c24cb78861765d639df43aacc29fad7b2c220d |
| sf_bay_south/truth_10m.tif | ed8dc7bf8350be638af24e220369e515a18ed64a8c8a1d26eac4852dbfcba762 |
| tauranga/truth_10m.tif | d03c3d3475839dfdbb77d64037c47d01b5292ab7f9a362f8b8b81daa987737d1 |
| tauranga/region_mask.tif | 36312ffffa179f919ed197dc25a1128311af6e07867f263025e5c9397870e23f |
| elbe/README.md | a4e373b7f559f79ba12faeb9769e3d12c74a45464080672bb85758d79adbd334 |
| ems/README.md | 84bce3c48e46baa39ca370840d4ce3ea321e5bce850c58952d59116b5764dc57 |
| oosterschelde/README.md | f76760a1dee98d3da771c26a7a2195aca66214f2342e590ea2962fb7eeca6b15 |
| sf_bay_south/README.md | 528997b72b439248ca16b6690bb64d784c7c96d273acb7427011387159498c6e |
| tauranga/README.md | 37d0b209a76707b8b64401f7392c8b8425bfc4ab45a417ecea9e7532167d83c7 |
| western_scheldt/README.md | 633cb2dbde8ea36a24c53e2183e9a7f63d311154fbfc2b03a3f20dea05048e75 |
| prereg/reaches/gauge_lags.json | 1fa20bbbf1379855b77500f8887b97f3c5785ee57aee47972d56f41b33733c9a |
| prereg/datum/datum_c.py | 362908bf7328afb0a7c712fa94b2b3bffdd24574e9bffa696bded71373ea2c8b |
| prereg/datum/datum_c_output.csv | 8e1ede576e7c32e54dacba6e5afde53e49d1e2e95e2cf7128151d61a03dce55f |
| prereg/datum/datum_c_annual.csv | 68265cb6472f81b7f34f699e07249fbdd4c5d48e3f09eee6609595239e7e4a30 |
| intl_code/intl_bench/windows/a22/intl_elbe/intl_elbe_windows.json | e0fe859f7b5ae604b50d58a7bbec1a787c9386c1317e0cf9cc57256d282e9a7a |
| intl_code/intl_bench/windows/a22/intl_western_scheldt/intl_western_scheldt_windows.json | 16f7a0e59c31379fa23a6907241124ad472a86327fa5998f9a3bca777b3ee8b7 |
| intl_code/intl_bench/windows/a22/intl_oosterschelde/intl_oosterschelde_windows.json | a2648345ea74cba247858d59bd2fc07c51dab96d9d74c1fd839d305ee78f4141 |
| intl_code/intl_bench/windows/a22/intl_ems/intl_ems_windows.json | 838e9426fd3fcfb8fef680c64f90b8d4782489a4a1bb2bab6e5c33174dd3668e |
| intl_code/intl_bench/windows/a22/intl_sf_bay_south/intl_sf_bay_south_windows.json | 94064adf98c2eb4c97e12cc16b6e0a22131272c5030277efbe803452dbfe276a |
| intl_code/intl_bench/windows/a22/intl_tauranga/intl_tauranga_windows.json | b57184d29fca9eb740ce9b29bfff6220ba18785a1a10f5ef1863a2e4b800f743 |
| intl_code/intl_bench/windows/intl_windows.ipynb | d6e7ddf3b2b3c3612b2363ee037187559d30cef4d625c7fdc23824061a1d1d4f |
| intl_code/intl_bench/windows/run_windows.sh | e4bbdc3f33057b67d6ae6335d5ccd23765c05d04346bd5a76c8fbe4dc5c6804e |
| intl_code/intl_bench/sites.py | bfcb81c6205b506c5b68a084ff3dfb9f19ef061946688d6c2077b94fbeeaf561 |
| intl_code/experiments/intl_sites.py | 5519846881130ee2bf5a5271051b7773c8f653d01d8b4b935bcf552679400357 |
| tmp/intl_scenes/count_scenes.py | 17b7c4e576055290712e96faeae8d152d7c447b428f694b2fd95dcce9016cf67 |

## Outputs
- results/intl_benchmark/<site>/ holds the per-pixel npz, scores.csv, differences.csv and verdicts.csv.
- A short report in Spanish, reports/benchmark_largos_<date>/:
  - one table, the four methods at 0 per site;
  - one figure, ΔRMSE by band;
  - the R5 and R6 answers in the first lines.
