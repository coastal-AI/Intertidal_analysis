"""hypsometry.py: la curva hipsométrica de un mapa MAREA (el área que queda por debajo de cada cota).

Qué hace
    Resume un mapa de cotas en una curva: para cada nivel, cuántos km² del intermareal cartografiado quedan
    por debajo. Con la anchura σ de cada píxel como incertidumbre de su cota, da además una banda (las curvas
    de 30 mapas perturbados) y la integral hipsométrica, un número de 0 a 1 que dice si el estuario tiene más
    área arriba (cerca de 1) o abajo (cerca de 0).

Dónde encaja
    La curva se calcula en la sección 14 del cuaderno 02 («Cota V0 y regla de calidad»; allí salta el
    ValueError si hay menos de 100 cotas), se guarda en la sección 18 (las claves ``hyp_*`` de
    ``marea_map.npz`` y la integral de ``summary.json``) y se dibuja en la 19 (``hypsometry.png``). También la
    usa ``marea.reconstruct``. No cambia ninguna cota.

Contenido
    curve_with_uncertainty   la curva, su banda del 5-95 % y la integral hipsométrica

Valores fijos: 80 niveles, 30 repeticiones, semilla 20260820 (los tres en docs/PARAMETROS.md, sección 11).
"""

from __future__ import annotations   # anotaciones de tipo como texto (compatibilidad)

import numpy as np                   # arrays y percentiles


def curve_with_uncertainty(z_keep, pixel_m=10.0, sigma_z=None, n_bins=80, n_draws=30, seed=20260820):
    """El área por debajo de cada cota, con una banda que sale de la incertidumbre de cada píxel.

    La curva es el área cartografiada (km²) por debajo de cada uno de ``n_bins`` niveles repartidos entre
    los percentiles 0,5 y 99,5 de las cotas (los extremos se recortan para que unos pocos píxeles raros no
    estiren la curva). Con ``sigma_z`` se repite ``n_draws`` veces moviendo cada cota al azar según su propia
    anchura (sorteos normales de ``numpy.random.default_rng(seed)``; un píxel sin anchura toma la mediana de
    las anchuras), y se devuelve la envolvente del 5 al 95 %. Los píxeles sin cota no cuentan.

    Parámetros
    ----------
    z_keep : float (píxeles,), las cotas (m), NaN donde no hay.
    pixel_m : float, el tamaño del píxel (m); el área de un píxel es pixel_m² / 10⁶ km².
    sigma_z : float (píxeles,) o None, la anchura σ de cada píxel (m), en el mismo orden que ``z_keep``.
    n_bins : int, cuántos niveles tiene la curva.
    n_draws : int, cuántos mapas perturbados se hacen para la banda.
    seed : int, la semilla de los sorteos (fija para que la banda sea reproducible).

    Devuelve
    --------
    dict con
        z : (n_bins,) los niveles (m);
        area_km2 : (n_bins,) el área por debajo de cada nivel;
        area_lo, area_hi : (n_bins,) la envolvente del 5 y del 95 % (iguales a area_km2 sin ``sigma_z``);
        integral : la integral hipsométrica, de 0 a 1;
        area_total_km2 : el área de todos los píxeles con cota.

    Lanza ValueError con menos de 100 cotas: con tan pocas la curva no significa nada.
    """
    # las cotas como float y cuáles existen
    z = np.asarray(z_keep, float)
    ok = np.isfinite(z)
    elevations = z[ok]                     # solo los píxeles con cota
    if elevations.size < 100:
        raise ValueError("too few pixels with an elevation (fewer than 100)")
    # el área de un píxel en km² (100 m² = 0,0001 km² para un píxel de 10 m)
    pixel_km2 = (float(pixel_m) ** 2) / 1e6
    # los niveles de la curva, del percentil 0,5 al 99,5 de las cotas
    levels = np.linspace(float(np.percentile(elevations, 0.5)),
                         float(np.percentile(elevations, 99.5)), int(n_bins))

    def area_below(values):
        # cuántos valores quedan por debajo de cada nivel (con los valores ordenados, searchsorted lo da
        # directamente), por el área de un píxel
        return np.searchsorted(np.sort(values), levels) * pixel_km2

    # la curva del mapa tal cual
    area = area_below(elevations)
    if sigma_z is not None:
        # la anchura de los mismos píxeles; donde falta, la mediana de las anchuras
        sigma = np.asarray(sigma_z, float)[ok]
        sigma = np.where(np.isfinite(sigma), sigma, np.nanmedian(sigma))
        # n_draws mapas con cada cota movida por un sorteo normal de desviación su σ: (n_draws, n_bins)
        rng = np.random.default_rng(seed)
        draws = np.stack([area_below(elevations + sigma * rng.standard_normal(elevations.size))
                          for _ in range(int(n_draws))])
        # la envolvente del 5 al 95 % de esas curvas, nivel a nivel
        low = np.percentile(draws, 5, axis=0)
        high = np.percentile(draws, 95, axis=0)
    else:
        # sin anchuras no hay banda: la envolvente es la propia curva
        low = high = area
    # la integral hipsométrica: el área bajo la curva normalizada (fracción de área por encima de cada nivel
    # frente a la altura relativa de 0 a 1); NaN si todas las cotas son iguales
    fraction = area / area[-1] if area[-1] else area
    span = levels[-1] - levels[0]
    integral = float(np.trapezoid(1.0 - fraction, (levels - levels[0]) / span)) if span > 0 else float("nan")
    return {"z": levels, "area_km2": area, "area_lo": low, "area_hi": high,
            "integral": integral, "area_total_km2": float(elevations.size * pixel_km2)}
