"""datum.py: the constant C that turns a MAREA elevation into a height above NMMA (Spain only).

MAREA elevations are on the zero of the tide level at the mouth. A height above NMMA
(REDNAP, mean sea level at Alicante; the datum of the PNOA LiDAR) is

    z_NMMA = z_level + C.

At a record scene k the level's zero, in m above NMMA, is

    zero_k = Z0 + 0.5 D_k + 0.5 med   where the gauge of the boundary reads at the scene,
             Z0 + D_k                 where it does not,

Z0 being the gauge's zero (CERO REDMAR) above NMMA, med the median of the gauge's cached
record, and D_k the 25-hour mean of (gauge - EOT20) around the scene: the non-tidal level
(mean sea level, surge and EOT20's seasonal terms). For a level of EOT20 alone (no gauge
at the site) zero_k = 0.288 + (D_k at Ferrol2 - 2.161), the Villaviciosa rule. C is the
mean of zero_k over the record's scenes with a D_k.

Sources (read 2026-11-09):
  Bilbao3 (REDMAR 3114): benchmark MAREOG.2-NEW 4.891 m NMMA and 6.954 m above CERO
      REDMAR (2009), so Z0 = -2.063 m; https://portus.puertos.es/Portus/pdf/datums/3114.pdf
  Ferrol2 (REDMAR 3217): benchmark NGX-804 = REDNAP 4583018, H 3.6793 m; CERO REDMAR
      5.559 m below it, so Z0 = -1.880 m; https://portus.puertos.es/Portus/pdf/datums/3217.pdf
  Mean sea level 2011 above NMMA (0.288 m on this coast: Ferrol2 +0.282, A Coruna +0.287,
      Bilbao3 +0.296):
      https://portus.puertos.es/Portus/pdf/referencias/Descripcion_Referencia_NivelDelMar_es.pdf
  Santander2 (san2): no tie of its CERO REDMAR to NMMA is used; its effective zero is
      Z0_eff = 0.288 - 2.846 = -2.558 m, 2.846 m being Santander2's 2011 mean above its
      CERO REDMAR (the Villaviciosa-type rule of notebooks/validation/est10_datum_cantabria.ipynb,
      2026-11-24; sensitivities: the gauge's own 1998 tie +0.103 m, Bilbao3's 2011 mean
      +0.008 m; 1-sigma 0.055 m by analogy with Villaviciosa).
  PNOA heights: orthometric on REDNAP/NMMA with EGM08-REDNAP (3.8 cm):
      https://datos-geodesia.ign.es/geoide/EGM08-REDNAP_Spain_IGN.pdf
"""

from __future__ import annotations

import numpy as np

#: The gauge zero (CERO REDMAR) above NMMA (m); san2 is an effective zero (see the module docstring).
Z0 = {"bil3": -2.063, "fer2": -1.880, "san2": -2.558}
#: The REDNAP-tied mean sea level of 2011 on this coast (m above NMMA) and Ferrol2's 2011 mean (m above its CERO REDMAR).
MSL2011_NMMA, FER2_MSL2011 = 0.288, 2.161
#: Half of 24 h 50 min, and the step of the 25-hour mean (min).
HALF_MIN, STEP_MIN = 745, 5
#: 1-sigma uncertainty of C (m), from the validation truths: EGM08-REDNAP 3.8 cm, the
#: transfer from the gauge to the estuary, the tie and D.
UNCERTAINTY = {"urdaibai_2017": 0.042, "urdaibai_2024": 0.042, "foz_2016": 0.047, "eo_2020": 0.047,
               "villaviciosa_2020": 0.055}


def zero_of_scenes(D, reads, z0, med):
    """zero_k (m) of each scene: z0 + 0.5 D + 0.5 med where the gauge reads, z0 + D where not.

    D : (scenes,) 25-hour means (m), NaN stays NaN. reads : (scenes,) bool.
    z0 : the gauge zero above NMMA (m). med : the median of the gauge record (m).
    """
    D, reads = np.asarray(D, float), np.asarray(reads, bool)
    return np.where(reads, z0 + 0.5 * D + 0.5 * med, z0 + D)


def villaviciosa_zero(D_mean_fer2):
    """zero (m above NMMA) of an EOT20-alone level: 0.288 + (D at Ferrol2 - 2.161)."""
    return MSL2011_NMMA + (D_mean_fer2 - FER2_MSL2011)


def mean_25h(G, E, grid, times):
    """D_k: the mean of G - E over t_k +- 12 h 25 min in 5-min steps, for each instant.

    G, E : gauge and model levels (m) on ``grid`` (a DatetimeIndex holding every instant
    t_k + offset). Returns (len(times),) means; NaN where fewer than 80 % of the steps
    have both values.
    """
    import pandas as pd

    position = {instant: i for i, instant in enumerate(grid)}
    offsets = pd.to_timedelta(np.arange(-HALF_MIN, HALF_MIN + 1, STEP_MIN), unit="min")
    D = np.full(len(times), np.nan)
    for k, instant in enumerate(times):
        differences = np.asarray([G[position[x]] - E[position[x]] for x in (instant + offsets)], float)
        if np.isfinite(differences).mean() >= 0.8:
            D[k] = np.nanmean(differences)
    return D
