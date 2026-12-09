# Ría de San Vicente de la Barquera: salida nativa de la producción (10 m)

Salida por píxel de la producción MAREA de la que salen las capas de `../`.
Licencia: **CC BY-NC 4.0** (ver `../summary.json` y `3_productos/README.md`).

**Cuaderno que la produjo:** `notebooks/validation/est10_production_site.ipynb` del repositorio antiguo (máscara automática con `est10_mask.py`), ejecutado el 23-11-2026; equivalente en `1_codigo/notebooks/02_marea_map.ipynb` (secciones 4 a 18).

`est10_mask_flags.npz` es la máscara automática (claves `keep`, `kept`, `median_kept`). `datum_nmma.json` da la constante C para pasar a NMMA. Se ha retirado `datum_nmma_scenes.csv` (diferencias mareógrafo menos modelo escena a escena: valores del registro del mareógrafo).

## Cómo colocar los arreglos en el mapa

Los `.npz` guardan solo los píxeles intermareales. `keep` da su índice plano
dentro de la rejilla `shape` = (filas, columnas) del cubo de origen:

- CRS: `EPSG:32630`
- forma: [733, 661] (filas, columnas), píxel 10.0 m
- transformación afín (a, b, c, d, e, f): [10.0, 0.0, 383270.0, 0.0, -10.0, 4806800.0]

```python
import numpy as np
d = np.load("marea_eot20_g1/marea.npz")   # arreglos por píxel
z = np.full(d["shape"], np.nan, dtype="float32")                  # rejilla vacía
z.flat[d["keep"]] = d["z"]                                         # cota en m sobre el cero de la marea
```

Las cotas están sobre el cero de la frontera de marea de la producción (ver `vertical_reference` en
`../manifest.json`); en NMMA, cota + C (C en `../summary.json`).

`geotiff/` tiene las mismas cotas ya colocadas en la rejilla nativa (`elevation_10m.tif`, m;
`sigma_10m.tif`, m; `delay_10m.tif`, min; float32, nodata -9999), solo en el dominio de las capas
de `../` (el `.npz` cubre toda la máscara de la producción, que es mayor; los mismos píxeles: 32245 con cota, comprobado contra el manifiesto). Se generaron el
9-12-2026 a partir de `marea.npz` y del dominio, sin recalcular nada.

## Archivos

| archivo | kB |
|---|---|
| `comparison_eot20_g1/marea_effect_by_band.csv` | 0 |
| `comparison_eot20_g1/products.npz` | 245 |
| `datum_nmma.json` | 6 |
| `datum_nmma_cantabria.json` | 3 |
| `est10_checks.json` | 4 |
| `est10_edges.csv` | 0 |
| `est10_mask_flags.npz` | 66 |
| `geotiff/delay_10m.tif` | 43 |
| `geotiff/elevation_10m.tif` | 135 |
| `geotiff/sigma_10m.tif` | 98 |
| `marea_eot20_g1/figure.png` | 149 |
| `marea_eot20_g1/marea.npz` | 193 |
| `marea_eot20_g1/result.json` | 3 |
| `overpass_times.json` | 18 |
| `provenance.json` | 4 |
| `quicklook_san_vicente.png` | 264 |
| `v3_production.json` | 3 |
