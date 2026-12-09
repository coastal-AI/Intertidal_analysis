# Ría de Mundaka (Urdaibai): salida nativa de la producción (10 m)

Salida por píxel de la producción MAREA de la que salen las capas de `../`.
Licencia: **CC BY-NC 4.0** (ver `../summary.json` y `3_productos/README.md`).

**Cuaderno que la produjo:** `notebooks/validation/v3_production_site.ipynb` del repositorio antiguo (producción v3 del Cantábrico, ventana 2022-2026); equivalente en `1_codigo/notebooks/02_marea_map.ipynb` (secciones 4 a 18).

Faltan aquí `comparison_eot20_g1/` y `overpass_times.json`: solo existen en la copia completa de los datos.

## Cómo colocar los arreglos en el mapa

Los `.npz` guardan solo los píxeles intermareales. `keep` da su índice plano
dentro de la rejilla `shape` = (filas, columnas) del cubo de origen:

- CRS: `EPSG:32630`
- forma: [1504, 898] (filas, columnas), píxel 10.0 m
- transformación afín (a, b, c, d, e, f): [10.0, 0.0, 521440.0, 0.0, -10.0, 4809200.0]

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
de `../` (el `.npz` cubre toda la máscara de la producción, que es mayor; los mismos píxeles: 34038 con cota, comprobado contra el manifiesto). Se generaron el
9-12-2026 a partir de `marea.npz` y del dominio, sin recalcular nada.

## Archivos

| archivo | kB |
|---|---|
| `geotiff/delay_10m.tif` | 65 |
| `geotiff/elevation_10m.tif` | 156 |
| `geotiff/sigma_10m.tif` | 107 |
| `marea_eot20_g1/figure.png` | 109 |
| `marea_eot20_g1/marea.npz` | 227 |
| `marea_eot20_g1/result.json` | 4 |
| `v3_production.json` | 2 |
