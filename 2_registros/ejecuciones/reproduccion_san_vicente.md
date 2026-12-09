# Reproducción de San Vicente con el código del traspaso

Fecha: 2026-12-09. Objetivo: comprobar que `1_codigo` (la biblioteca podada y el cuaderno `notebooks/02_marea_map.ipynb`, que lee almacenes Zarr) da **los mismos números, bit a bit**, que la producción est10 del 2026-11-23 (commit 8defd3e del repositorio anterior, cuaderno `notebooks/validation/est10_production_site.ipynb`, que leía un netCDF).

## Estado

- **Comprobación completa en la máquina con los datos: PENDIENTE.** El 2026-12-09 no se pudo conectar con ella desde fuera de su red. Los pasos y las órdenes exactas están en los apartados 2 y 6, listos para lanzar; lo que debe salir, en el apartado 4.
- **Hecho en local, con datos reales (apartado 3): todo igual bit a bit.**
  - San Vicente, lo que no necesita el cubo: el rango de niveles del registro, C - Z0 y la máscara tras la mediana.
  - Un cubo real que sí está en local (bahía de Santander, 2023-2025), leído por el código viejo desde su netCDF y por el nuevo desde almacenes Zarr hechos con ese mismo netCDF: extracción, cribado de escenas, retardos, cotas, hipsometría y limpieza de la máscara (29 de 29).
  - El camino con retardos distintos de cero, que en Santander no se usó (7 de 7).

## 1. Entradas (las de la producción)

| Entrada | Ruta en el repositorio anterior | sha256 |
|---|---|---|
| Cubo (484 fechas, 733 x 661 px, EPSG:32630) | `results/est10/ndwi_cube_san_vicente_2021-2026_10m.nc` (612.347.420 B) | 4987cb3f7a282401d569d2555bef23e4ed51f9985afa9634cfb6fa1dccccdb6e |
| Horas de paso | `results/est10/products_san_vicente_10m/overpass_times.json` | 1839c3ebcaef0da16a9d960e981a326fa846b4ebadc505f9b73b2da3053f2b95 |
| Mareógrafo san2 (un único trozo; se lee en su sitio, no se copia) | `data_v4/gauges/ioc_san2_2023-01-01_2025-12-31.json` | 3ee87293dddd7d1849d146deb5e365b674c5a16f9f2a96fff4154bd4f1fbb381 |
| Lista de estaciones IOC | `data_v4/gauges/ioc_stations.json` | a4b53a0908e5f36219fc0e454c21af453a5e6ab3499c08d12f1d093bbe6cb4b0 |
| EOT20 (17 ficheros, se leen en su sitio) | `tide_models/EOT20/ocean_tides/*.nc` | los de A1, apartado 10a (iguales en local y en la máquina) |
| Ajustes del retardo | `1_codigo/configs/m2.yaml` (solo las claves que se leen; valores sin cambios) | origen `configs/m2.yaml` fe468f1e… |
| Correcciones de horas de paso | `1_codigo/configs/overpass_corrections.json` | e8002b125af55752606646bbd7cab1c055360d22c0f5e386434097ab50a33611 (idéntico al original) |
| Regla de limpieza de la máscara | origen `results/est10/mask_rule/est10_mask.py`, ahora `1_codigo/pyintertidal/masks.py` | origen 75c0b36e5bf71f7c503aa312b48a7afa1fd9bfce9f81d0bef5e40e1eab555838 (comprobado) |

Caja: oeste -4,440, sur 43,340, este -4,360, norte 43,405; mar en el borde norte; mareógrafo san2.

## 2. Pasos (rutas relativas a la carpeta del traspaso; `<repo>` es el repositorio anterior, `<trabajo>` una carpeta con permiso de escritura)

1. **Almacenes Zarr a partir del mismo cubo.** El cubo combinado se parte por años y cada año se escribe con el escritor del traspaso, `pyintertidal.download.to_zarr.convert_year`, que lee de vuelta cada bloque y lo compara con el netCDF antes de dar el almacén por terminado. Las entradas son así idénticas por construcción. Resultado: `<trabajo>/stores/san_vicente/<año>.zarr`, más `overpass_times.json` copiado al lado.
2. **Cuaderno 02** con los parámetros que pondría `run_campaign.py` (nbclient; papermill no hace falta), `OMP_NUM_THREADS=3` y `nice`:

   ```
   nice -n 10 env OMP_NUM_THREADS=3 python -X utf8 1_codigo/scripts/run_campaign.py --stage map \
     --site san_vicente --box -4.440 43.340 -4.360 43.405 \
     --stores-root <trabajo>/stores --maps-root <trabajo>/maps --out <trabajo>/campaign --parallel 1 \
     --set mouth_side=north --set gauge=san2 --set datum_rule=spain \
     --set tide_model_dir=<repo>/tide_models --set gauges_dir=<repo>/data_v4/gauges
   ```

3. **Comparación de matrices**: `sha256(np.ascontiguousarray(a).tobytes())` de cada matriz vieja contra la nueva, con el mismo tipo (`z` de `marea.npz` era float32, `z_marea` de `products.npz` float64). Además se extrae otra vez el cubo desde los almacenes y se compara con `marea_extract.npz` (Y, C, keep, dates, sea, inter).

El código de los pasos 1 y 3 está en el apartado 6.

## 3. Resultados en local (2026-12-09)

### 3a. San Vicente sin cubo (código nuevo, entradas de la producción)

| Comprobación | Producción | Nuevo | ¿Igual? |
|---|---|---|---|
| `products.npz` level_range (hash) | f8589aac | f8589aac | sí |
| level_range (m) | [-2.250446440696716, 1.208003272342682] | el mismo | sí |
| C - Z0 (m) | 2.931736783416315 | 2.931736783416315 | sí |
| C (m sobre NMMA, con Z0_eff = -2,558 de san2) | 0,3737 | 0,3737 | sí |
| Escenas con D | 51 | 51 | sí |
| `est10_mask_flags.npz` median_kept | f42de62c | f42de62c | sí |

### 3b. Viejo contra nuevo en un cubo real local (Santander 2023-2025, 247 fechas, 818 x 787 px)

Cubo `ndwi_cube_santander_2023_2025.nc` del repositorio anterior. Se partió por años y se escribió en Zarr con `to_zarr.convert_year` (los tres años, «identical»). El código viejo (8defd3e) leyó el netCDF; el nuevo, los almacenes. Frontera: EOT20 sola en el centro aritmético de la caja (la misma para los dos), mar al norte, 4 remuestreos de bootstrap para abreviar, `OMP_NUM_THREADS=3`.

| Matriz | Viejo (sha256, 16 primeros) | Nuevo | ¿Igual? |
|---|---|---|---|
| extract Y, C, keep, dates, sea, inter | 8b59c0ba…, 19fed2e6…, 3ad869a8…, 1765cfb7…, 27693ed2…, 109fa6d8… | los mismos | sí (6 de 6) |
| extract crs_wkt y caja en grados | | los mismos | sí |
| cribado: mapa de referencia y % de nubes de cada escena | 59656db0… | los mismos | sí |
| `marea.npz` z, sigma, s_km, band, tau_px_min (en sus tipos) | 10199ae8…, 4fa130b3…, 504e0d98…, 9eb441ef…, b68d2b7a… | los mismos | sí |
| tau_min, tau_usado_min, tau_lo_min, tau_hi_min, tau_boot_min | 66687aad… (todos 0), 38723a2e… | los mismos | sí |
| hyp_z, hyp_area, hyp_lo, hyp_hi | aa16078b…, 15099204…, 8acbea66…, 5866450d… | los mismos | sí |
| level_range, record_dates (53 escenas) | ecaaf601…, 33d2ef15… | los mismos | sí |
| z sin retardo y z con retardos del cuaderno (float64) | ac48be73… | los mismos | sí |
| máscara limpia y máscara tras la mediana | 8571abf8…, d0fd789d… | las mismas | sí |

**29 de 29 iguales.** Tiempos en este portátil (12 núcleos, dos trabajos a la vez): almacenes 132 s; extracción vieja 35 s, nueva 16 s; `reconstruct` viejo 213 s, nuevo 227 s.

El cuaderno 02 entero, lanzado con `run_campaign.py --stage map` sobre esos almacenes (con el mareógrafo san2, que cubre 2023-2025), terminó sin errores en 6,4 min: 53 escenas, 83.278 px de máscara, 69.122 con cota V0 y 66.868 con MAREA-0, retardos 0, C = 0,3683 m. Escribió `marea_map.npz`, los GeoTIFF `z_v0`, `z_marea0`, `sigma`, `tau_min`, `mask` y `z_nmma` (EPSG:32630, la malla del cubo, float32, sin dato NaN), `summary.json`, `quicklook.png`, `hypsometry.png` y `provenance.json`. En Windows no hay módulo `resource`, así que la memoria máxima quedó sin anotar (en Linux sí se anota). Una segunda ejecución del cuaderno (5,7 min) dio un `marea_map.npz` idéntico (25 de 25 matrices).

### 3c. Retardos distintos de cero

En Santander los retardos salieron 0, así que el camino con retardo se comprobó aparte, viejo contra nuevo, con las mismas entradas para los dos:

| Comprobación | Viejo (sha256, 16 primeros) | Nuevo | ¿Igual? |
|---|---|---|---|
| Ajuste del retardo por tramos (`m2a_rasch`) en un registro de prueba con retardos 0, 20, 45 y 45 min | 708c34af… (sale 0; 20,008; 44,936; 44,936 min) | el mismo | sí |
| Verosimilitud de ese ajuste | e3ba4b73… | la misma | sí |
| Bootstrap de los retardos (6 remuestreos, semilla 3) | daf9665a… | el mismo | sí |
| Distancia a la boca, Santander real, mar al norte | f5535357… | la misma | sí |
| Retardo de cada píxel con retardos impuestos 0-40 min por tramo (31 valores distintos) | 158a102b… | el mismo | sí |
| z con esos retardos (float64), Santander real | 408b268e… | la misma | sí |
| sigma con esos retardos | 5837a0fa… | la misma | sí |

**7 de 7 iguales.** El aviso de NumPy «invalid value encountered in cast» al partir en tramos sale igual en los dos (píxeles sin distancia a la boca; la línea es la misma).

## 4. Objetivo de la comprobación completa (A1, apartado 10d)

| Matriz | Producción (sha256) | Nuevo | ¿Igual? |
|---|---|---|---|
| `marea.npz` z | 425b3e468414a5875c5cfeb2f25255f4450ebf50e6639a16aa0cbe71ba36d39a | pendiente | pendiente |
| `marea.npz` sigma | d14e13c64fe976d3194c3b239cc76bc0596eac637f26bfed111a1d36aaaa1863 | pendiente | pendiente |
| `marea.npz` s_km | 58e90f0450d67d7293f989d5bbc9295cc09bde5b067f39bc2bfffe6955300788 | pendiente | pendiente |
| `marea.npz` keep | 06fb20cf9c33027a81ddc4a67903b8494af6df146088671f12a5800bb5664b4b | pendiente | pendiente |
| `marea.npz` tau_px_min | 17c4ec8c575a7fe11d8711197d8fdf6bfcc060f5c116f0a0908ed0783008848e | pendiente | pendiente |
| `marea.npz` band, tau_min, tau_lo, tau_hi, tau_boot_min | 893dc956, 437a5ae3, dd1aa304, 144135fa, b413deb3 | pendiente | pendiente |
| `marea.npz` hyp_z, hyp_area, hyp_lo, hyp_hi | 0079a1d3, 97a46223, 9a316269, 39f3875e | pendiente | pendiente |
| `products.npz` z_plain | f9edf91136140b1c5d9cec83061b445b64f7edc0945f43724863cbeb2f92c5c0 | pendiente | pendiente |
| `products.npz` z_marea | e08a6b5d4b145a5fcd31587f0d7b19d1108577f9791601eb2f6b33780580ffe7 | pendiente | pendiente |
| `products.npz` s_km, band, record_dates | 9aef3919, 0b052b1a, e1ba0d5a | pendiente | pendiente |
| `products.npz` level_range | f8589aac | f8589aac (en local) | sí |
| `est10_mask_flags.npz` kept | 38d87f9b52acdc2f29a5ff64f410b601e05f19e58749a04841ab0fdb94754590 | pendiente | pendiente |
| `est10_mask_flags.npz` median_kept | f42de62c | f42de62c (en local) | sí |
| `marea_extract.npz` Y / C / keep / dates / sea / inter | 80a50d72 / 3cd6b6e6 / 06fb20cf / 54e36fa3 / 491fb24d / 8eb0b797 | pendiente | pendiente |
| Escenas, píxeles, retardos | 117; 39.764; 0, 0, 24,530653964621234 | pendiente | pendiente |
| C - Z0 | 2,9317 | 2,9317 (en local) | sí |

Tiempo y memoria de la producción: 7,8 min la ejecución entera; la extracción, 1.149 MB de memoria residente máxima. Los del cuaderno 02 se anotarán aquí (el cuaderno los guarda en `provenance.json`: `minutes` y `peak_memory_mb`).

## 5. Nombres viejos y nuevos de las salidas

`marea_map.npz` (cuaderno 02) guarda: `z_v0` (antes `z`; float64, como `z_marea` de `products.npz`), `sigma`, `a`, `b`, `z_marea0`, `z_no_delay` (antes `z_plain`), `s_km`, `section` (antes `band`), `tau_px_min`, `tau_fit_min` (antes `tau_min`), `tau_used_min` (antes `tau_usado_min`), `tau_lo_min`, `tau_hi_min`, `tau_boot_min`, `centres_km` (antes `centros_km`), `level_range` (antes `rango_marea_m`), `record_dates`, `mask_clean` (antes `kept`), `mask_median` (antes `median_kept`), `hyp_z`, `hyp_area_km2` (antes `hyp_area`), `hyp_area_lo`, `hyp_area_hi`, `keep`, `shape`. `summary.json` usa `n_scenes` (antes `n_escenas`) y `n_px_z` (antes `n_px_cota`).

## 6. Código de los pasos 1 y 3

Paso 1, desde `1_codigo` (lee el cubo y escribe en `<trabajo>`):

```python
import os, shutil, numpy as np, pandas as pd, xarray as xr
from pyintertidal import zarr_cube
from pyintertidal.download import to_zarr
cube_nc = '<repo>/results/est10/ndwi_cube_san_vicente_2021-2026_10m.nc'
stores = '<trabajo>/stores'
with xr.open_dataset(cube_nc) as ds:
    years = pd.DatetimeIndex(ds['t'].values).year
    for year in sorted(set(years)):
        part = f'<trabajo>/parts/{year}.nc'                      # the year, as its own netCDF
        os.makedirs(os.path.dirname(part), exist_ok=True)
        ds.isel(t=np.flatnonzero(years == year)).to_netcdf(part)
        store = zarr_cube.store_path('san_vicente', int(year), stores)
        os.makedirs(os.path.dirname(str(store)), exist_ok=True)
        print(year, to_zarr.convert_year([part], store, {'site': 'san_vicente', 'year': int(year)},
                                         f'<trabajo>/verify_{year}.json'))   # 'identical' or not
shutil.copyfile('<repo>/results/est10/products_san_vicente_10m/overpass_times.json',
                zarr_cube.overpass_path('san_vicente', stores))
```

Paso 3 (`P` = `<repo>/results/est10/products_san_vicente_10m`, `N` = `<trabajo>/maps/san_vicente/marea_map.npz`):

```python
import hashlib, numpy as np
from pyintertidal import marea, zarr_cube
sha = lambda a: hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
new, m = np.load(N), np.load(P + '/marea_eot20_g1/marea.npz')
p, f = np.load(P + '/comparison_eot20_g1/products.npz'), np.load(P + '/est10_mask_flags.npz')
pairs = [(m['z'], new['z_v0'].astype(np.float32)), (m['sigma'], new['sigma'].astype(np.float32)),
         (m['s_km'], new['s_km']), (m['keep'], new['keep']), (m['tau_px_min'], new['tau_px_min']),
         (m['band'], new['section']), (m['tau_min'], new['tau_fit_min']), (m['tau_usado_min'], new['tau_used_min']),
         (m['tau_lo_min'], new['tau_lo_min']), (m['tau_hi_min'], new['tau_hi_min']),
         (m['tau_boot_min'], new['tau_boot_min']), (m['hyp_z'], new['hyp_z']), (m['hyp_area'], new['hyp_area_km2']),
         (m['hyp_lo'], new['hyp_area_lo']), (m['hyp_hi'], new['hyp_area_hi']), (p['z_plain'], new['z_no_delay']),
         (p['z_marea'], new['z_v0']), (p['s_km'], new['s_km'].astype(float)), (p['band'], new['section'].astype(np.int64)),
         (p['record_dates'], new['record_dates']), (p['level_range'], new['level_range']),
         (f['kept'], new['mask_clean']), (f['median_kept'], new['mask_median'])]
e, ex = np.load(P + '/marea_extract.npz', allow_pickle=True), marea.extract(zarr_cube.ZarrCube('san_vicente', '<trabajo>/stores'))
pairs += [(e[k], ex[k]) for k in ('Y', 'C', 'keep', 'dates', 'sea', 'inter')]
print([a.dtype == b.dtype and sha(a) == sha(b) for a, b in pairs])   # every one must be True
```
