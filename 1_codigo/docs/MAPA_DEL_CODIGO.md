# Mapa del código

Este documento sirve para orientarse dentro del código. Dice qué fichero hace cada cosa, qué datos pasan de un paso
al siguiente (con su forma y sus unidades) y dónde tocar para cambiar o ampliar algo. Para entender el porqué de cada
paso está [`METODO.md`](METODO.md); para los valores fijos, [`PARAMETROS.md`](PARAMETROS.md); para las palabras,
[`GLOSARIO.md`](GLOSARIO.md).

Todas las rutas son relativas a `1_codigo/`.

---

## 1. La cadena completa en una figura

```mermaid
flowchart TD
    subgraph D["Cuaderno 01: descarga"]
        P["plan.plan_years<br/>catálogo STAC y créditos"] --> KR["credits.reserve<br/>reserva en credits.tsv"]
        KR --> J["jobs.fetch_part<br/>trabajo openEO → netCDF"]
        J --> KS["credits.settle<br/>coste real en credits.tsv"]
        KS --> O["jobs.update_overpass<br/>overpass_times.json"]
        O --> Z["to_zarr.convert_year<br/>netCDF → almacén Zarr, verificado (complete = 1)"]
    end
    subgraph S["data/stores/&lt;site&gt;/"]
        ST[("2017.zarr … 2025.zarr<br/>overpass_times.json")]
    end
    subgraph M["Cuaderno 02: mapa"]
        C["zarr_cube.ZarrCube<br/>(4) el cubo"] --> CR["stability.reference_and_clouds<br/>stability.filter_dates<br/>(5-6) cribado"]
        C --> EX["marea.extract<br/>(7) máscara y NDWI"]
        B["boundary.PyTMDBoundary (+ GaugeBoundary)<br/>(8) marea en la bocana"] --> T
        CR --> T["overpass.load_overpass + tide.levels<br/>(9) nivel de cada escena"]
        EX --> R["marea.record_arrays<br/>(10) registro mojado/seco"]
        T --> R
        R --> DI["marea.mouth_distance<br/>(11) distancia por el agua y tramos"]
        DI --> DL["marea.delay_bank + fit_section_delays<br/>(12) retardo de cada tramo"]
        DL --> PX["marea.pixel_delays<br/>(13) retardo de cada píxel"]
        PX --> V0["marea.invert_with_delays<br/>(14) cota V0, σ, a, b"]
        V0 --> M0["marea.reading_at_ndwi_zero<br/>(15) MAREA-0"]
        V0 --> MK["masks.clean_production<br/>(16) máscara limpia"]
        V0 --> NM["datum.*<br/>(17) constante C (España)"]
        M0 --> PR["(18-20) GeoTIFF, npz, summary.json, procedencia"]
        MK --> PR
        NM --> PR
    end
    O --> ST
    Z --> ST
    ST --> C
    PR --> OUT[("data/maps/&lt;site&gt;/")]
    RC["scripts/run_campaign.py<br/>lista de estuarios, N a la vez"] -.-> D
    RC -.-> M
```

Los números entre paréntesis son las secciones del cuaderno `notebooks/02_marea_map.ipynb`.

---

## 2. El mapa de un estuario, sección a sección

| Sección del cuaderno 02 | Qué hace | Función | Fichero |
|---|---|---|---|
| 1 Parámetros | El estuario, su caja, las carpetas y las opciones | celda con la etiqueta `parameters` | el cuaderno |
| 2 Preparación | Hilos de cálculo, carpeta del código, importaciones | – | el cuaderno |
| 3 Zona de estudio | Centro de la caja (donde se lee EOT20) y mareógrafos cercanos | `box_centre`, `nearest_gauges` | [`pyintertidal/boundary.py`](../pyintertidal/boundary.py) |
| 4 El cubo de datos | Junta los almacenes anuales terminados | `ZarrCube` | [`pyintertidal/zarr_cube.py`](../pyintertidal/zarr_cube.py) |
| 5 Umbral de agua | NDWI > 0 es agua; Otsu solo como control | `calibrate_threshold` | [`pyintertidal/water.py`](../pyintertidal/water.py) |
| 6 Cribado de escenas | Mapa de referencia, zona de transición y nubosidad de cada escena | `reference_and_clouds`, `filter_dates` | [`pyintertidal/stability.py`](../pyintertidal/stability.py) |
| 7 Frecuencia de agua y píxeles intermareales | Máscara intermareal, mar permanente y NDWI de cada píxel | `extract` | [`pyintertidal/marea.py`](../pyintertidal/marea.py) |
| 8 Marea en la bocana | EOT20, o consenso de EOT20 y mareógrafo | `PyTMDBoundary`, `GaugeBoundary`, `InterpolatedGauges`, `EnsembleBoundary`; `load_cached_ioc`, `despike` | [`boundary.py`](../pyintertidal/boundary.py), [`gauges.py`](../pyintertidal/gauges.py) |
| 9 Hora de paso y marea de cada escena | Instante real de cada escena y su nivel | `load_overpass`; `tide.levels` | [`pyintertidal/overpass.py`](../pyintertidal/overpass.py) |
| 10 Registro de miradas mojadas y secas | Las escenas con nivel, como matrices | `record_arrays` | [`marea.py`](../pyintertidal/marea.py) |
| 11 Bocana, distancia y tramos | Bocana, distancia de cada píxel por el agua, tramos de 3 km | `mouth_distance` (→ `geometry.mouth_seeds`, `geometry.along_distance`), `make_bands_fixed` | [`marea.py`](../pyintertidal/marea.py), [`geometry.py`](../pyintertidal/geometry.py), [`tide_estimators.py`](../pyintertidal/tide_estimators.py) |
| 12 Retardo de cada tramo | Banco de mareas desplazadas y verosimilitud de Bernoulli perfilada, con bootstrap | `delay_taus`, `delay_bank`, `fit_section_delays` (→ `ShiftBank`, `m2a_rasch`, `_band_nll`, `bootstrap_lags`) | [`marea.py`](../pyintertidal/marea.py), [`tide_estimators.py`](../pyintertidal/tide_estimators.py) |
| 13 Retardo de cada píxel | Perfil suavizado (gaussiano de 3 km) y creciente tierra adentro | `pixel_delays` (→ `smooth_lag_profile`) | [`marea.py`](../pyintertidal/marea.py), [`tide_estimators.py`](../pyintertidal/tide_estimators.py) |
| 14 Cota V0 y regla de calidad | Ajuste de NDWI = a + bΦ((h − z)/σ) en cada píxel; guardas; regla de calidad; curva hipsométrica | `invert_with_delays` (→ `invert_series` → `elevation._fit_block`); `curve_with_uncertainty` (se guarda en la 18 y se dibuja en la 19) | [`marea.py`](../pyintertidal/marea.py), [`elevation.py`](../pyintertidal/elevation.py), [`hypsometry.py`](../pyintertidal/hypsometry.py) |
| 15 Lectura en NDWI = 0 (MAREA-0) | h0 = z + σ Φ⁻¹(−a/b) | `reading_at_ndwi_zero` | [`marea.py`](../pyintertidal/marea.py) |
| 16 Limpieza de la máscara | Mediana 3 × 3 y conexión con la ría | `clean_production` (→ `median_clean`, `connect_clean`, `ria_parts`, `open_sea`) | [`pyintertidal/masks.py`](../pyintertidal/masks.py) |
| 17 Alturas sobre el NMMA | Constante C por sitio (solo España) | `mean_25h`, `zero_of_scenes`, `villaviciosa_zero`, `Z0`, `UNCERTAINTY` | [`pyintertidal/datum.py`](../pyintertidal/datum.py) |
| 18 Productos | `marea_map.npz`, un GeoTIFF por capa, `summary.json` | `save_json` | [`marea.py`](../pyintertidal/marea.py) |
| 19 Vistas rápidas | `quicklook.png`, `hypsometry.png` | – | el cuaderno |
| 20 Procedencia | Huellas de almacenes, código y salidas | `cube_fingerprint`, `code_fingerprint`, `file_sha256`, `library_versions` | [`pyintertidal/provenance.py`](../pyintertidal/provenance.py) |

`marea.reconstruct` hace las secciones 10 a 15 (y la curva hipsométrica) en una sola llamada y devuelve un
diccionario, sin escribir nada. Sirve para usar MAREA desde otro script sin el cuaderno (lo usan las pruebas de
`tests/test_reconstruct.py`). Tres diferencias con el cuaderno: necesita una extracción ya limitada a las escenas del
registro (el cribado de la sección 6, la marea de la sección 9 y el recorte de la 10); su `min_scenes` vale 80 por
defecto (el cuaderno usa 40); y rechaza las máscaras de menos de 3.000 píxeles (el cuaderno no lo comprueba).

---

## 3. Lo que pasa de un paso al siguiente

Estas son las estructuras que viajan por el cuaderno 02. Los nombres son los del código; «píxeles» quiere decir los
píxeles de la máscara intermareal, en el orden de `keep`.

### 3.1 El cubo (`zarr_cube.ZarrCube`)

| Atributo | Qué es |
|---|---|
| `dates` | Fechas de las escenas, `'AAAA-MM-DD'`, de todos los años juntos y en orden |
| `shape` | `(filas, columnas)` de la rejilla de 10 m |
| `grid` | `(transform, crs)`: transformación afín de las esquinas de los píxeles y sistema de coordenadas (UTM) |
| `crs_wkt` | El sistema de coordenadas como texto WKT |
| `stream(chunk)` | Generador de `(rodaja de fechas, {'B03', 'B08', 'SCL': float32 (fechas, filas, columnas)})`, con NaN donde no hay dato |

Las bandas llegan como reflectancia × 10 000 (B03, B08) y como código de clase (SCL).

### 3.2 La extracción (`marea.extract(cube)` → `extraction`)

| Clave | Tipo y forma | Qué es |
|---|---|---|
| `Y` | float32 (fechas, píxeles) | NDWI = (B03 − B08)/(B03 + B08); NaN si falta una banda |
| `C` | bool (fechas, píxeles) | `True` si la mirada es despejada (SCL 4, 5, 6 o 7) |
| `keep` | int64 (píxeles,) | Índice plano de cada píxel de la máscara: `fila * columnas + columna` |
| `dates` | str (fechas,) | Fecha de cada fila de `Y` y `C` |
| `shape` | `(filas, columnas)` | Tamaño de la rejilla |
| `sea`, `inter` | bool (filas, columnas) | Mar permanente y máscara intermareal |
| `bbox` | dict | Extensión de la rejilla en grados (`west`, `south`, `east`, `north`, `crs`) |
| `crs_wkt` | str | Sistema de coordenadas |

Para poner un vector por píxel sobre el mapa: `frame = np.full(filas * columnas, np.nan); frame[keep] = valores;
frame.reshape(filas, columnas)`. El cuaderno lo hace así en todas sus figuras.

### 3.3 La marea en la bocana (`tide`)

Cualquier objeto con un atributo `name` y un método `levels(instantes)` que devuelve el nivel en metros (un array
float, NaN donde no hay dato) para un `pandas.DatetimeIndex` en UTC sin zona horaria. Hay cuatro:

| Clase | Qué da |
|---|---|
| `PyTMDBoundary('EOT20', lat, lon, directory)` | La marea astronómica de EOT20 en un punto (vía eo-tides). Los instantes deben ir en orden. |
| `GaugeBoundary(instantes, niveles, name)` | Un registro medido, interpolado linealmente; NaN fuera del registro o a más de 1 h de la medida más cercana (dentro de un hueco largo, la primera y la última hora se interpolan) |
| `InterpolatedGauges([mareógrafos], [distancias_km])` | Varios mareógrafos mezclados por inverso del cuadrado de la distancia (con uno, su nivel) |
| `EnsembleBoundary([miembros])` | La media de los miembros que tienen dato en cada instante (el consenso EOT20 + mareógrafo) |

### 3.4 El registro (`marea.record_arrays(...)` → `record`)

| Clave | Tipo y forma | Qué es |
|---|---|---|
| `have` | bool (fechas de la extracción,) | Qué escenas tienen hora de paso |
| `t_real` | `DatetimeIndex` (escenas,) | Instante real de cada escena (UTC, sin zona) |
| `Y` | float64 (escenas, píxeles) | NDWI, con NaN puesto a 0 |
| `C` | float64 (escenas, píxeles) | 1 si la mirada es despejada, 0 si no |
| `wet` | bool (escenas, píxeles) | Mirada despejada y NDWI > 0 |

Devuelve `None` si hay menos de `min_scenes` escenas con hora de paso; el cuaderno se para ahí.

### 3.5 El banco de mareas (`marea.delay_bank(tide, t_real, taus)` → `bank`)

Un `tide_estimators.ShiftBank`: el nivel en la bocana leído τ minutos antes, para cada τ de `taus` (−45 a 180 min
cada 15, o hasta 300). `bank.at(tau)` devuelve el nivel de cada escena (m) para cualquier τ entre medias, por
interpolación entre los dos desplazamientos vecinos. `bank.at(0.0)` es la marea en el instante de paso.

### 3.6 Los retardos (`marea.fit_section_delays(...)` → `delays`)

| Clave | Forma | Qué es |
|---|---|---|
| `centres_km` | (tramos,) | Centro de cada tramo (mediana de las distancias de sus píxeles) |
| `section` | int (píxeles,) | Tramo de cada píxel |
| `tau_fit_min` | (tramos,) | Retardo ajustado (min) |
| `tau_used_min` | (tramos,) | El que se usa: el ajustado con los negativos puestos a 0 |
| `tau_lo_min`, `tau_hi_min` | (tramos,) | Intervalo del 95 % del bootstrap |
| `tau_boot_min` | (remuestreos, tramos) o `None` | Los retardos de cada remuestreo |
| `clipped` | bool | Si algún retardo ajustado era negativo |

Si 5.000 píxeles o menos tienen distancia a la bocana, hay un solo tramo con retardo 0.

### 3.7 La cota (`marea.invert_with_delays(...)` → `z_v0, sigma, fit_a, fit_b`)

Cuatro vectores (píxeles,): cota V0 (m), anchura σ (m), nivel seco `a` y salto `b` de la curva (unidades de NDWI).
`z_v0` y `sigma` son NaN donde el ajuste no pasa las guardas o la regla de calidad. `reading_at_ndwi_zero` usa los
cuatro para dar MAREA-0.

### 3.8 Los productos

Todo va a `data/maps/<site>/` (o a `<maps_root>/<site>/`).

| Fichero | Contenido |
|---|---|
| `marea_map.npz` | `keep`, `shape`, `s_km`, `section`, `tau_px_min`, `z_v0`, `sigma`, `a`, `b`, `z_marea0`, `z_no_delay`, `mask_clean`, `mask_median`, `record_dates`, `level_range`, `centres_km`, `tau_fit_min`, `tau_used_min`, `tau_lo_min`, `tau_hi_min`, `tau_boot_min` (solo si hubo tramos y bootstrap), `hyp_z`, `hyp_area_km2`, `hyp_area_lo`, `hyp_area_hi` |
| `z_v0.tif`, `z_marea0.tif`, `sigma.tif`, `tau_min.tif`, `mask.tif` (+ `z_nmma.tif`) | Una capa float32 por fichero, en la rejilla del cubo, NaN fuera de la máscara |
| `summary.json` | Escenas, píxeles, retardos por tramo e intervalo, rango de marea, integral hipsométrica, C |
| `provenance.json` | Huellas sha256 de almacenes, código y salidas; versiones; minutos y memoria |
| `quicklook.png`, `hypsometry.png` | Vistas rápidas |

Para leer un mapa ya hecho sin volver a calcular nada:

```python
import numpy as np
mapa = np.load('data/maps/san_vicente/marea_map.npz')
filas, columnas = mapa['shape']
cota = np.full(filas * columnas, np.nan)
cota[mapa['keep']] = mapa['z_v0']
cota = cota.reshape(filas, columnas)        # la cota V0 sobre la rejilla, NaN fuera de la máscara
```

---

## 4. La descarga de un estuario (cuaderno 01)

| Sección del cuaderno 01 | Qué hace | Función | Fichero |
|---|---|---|---|
| Plan | Fechas con imagen por año, marco UTM, megapíxeles, partes y créditos estimados | `plan_years` (→ `image_dates`, `predict_grid`, `megapixels`, `split_year`, `estimate_credits`) | [`pyintertidal/download/plan.py`](../pyintertidal/download/plan.py) |
| Libro de créditos | Estado, reserva antes de cada trabajo y cierre con el coste real | `state`, `reserve`, `settle` | [`pyintertidal/download/credits.py`](../pyintertidal/download/credits.py) |
| Conexión | Sesión de openEO guardada y comprobación de la cuenta | `connect`, `check_account` | [`pyintertidal/download/jobs.py`](../pyintertidal/download/jobs.py) |
| Una parte | Recupera o crea el trabajo, lo espera y baja el netCDF | `fetch_part` (→ `find_by_title`, `create_job`, `start_job`, `wait_job`, `download`) | [`jobs.py`](../pyintertidal/download/jobs.py) |
| Un año | netCDF → almacén Zarr, releído bloque a bloque, comparado entero con el netCDF y marcado como terminado | `convert_year` (→ `read_netcdf`, `interpret_netcdf`, `combine_parts`, `write_store`, `compare_with_netcdf`, `mark_complete`) | [`pyintertidal/download/to_zarr.py`](../pyintertidal/download/to_zarr.py) |
| Horas de paso | Añade la hora UTC de cada escena nueva a `overpass_times.json` | `update_overpass` (→ `overpass.get_overpass_times`) | [`jobs.py`](../pyintertidal/download/jobs.py), [`overpass.py`](../pyintertidal/overpass.py) |
| Escenas útiles | Cuenta las escenas que pasan el cribado de producción | `ZarrCube`, `reference_and_clouds`, `filter_dates` | [`zarr_cube.py`](../pyintertidal/zarr_cube.py), [`stability.py`](../pyintertidal/stability.py) |

Lo que queda en disco, por estuario:

```
data/stores/
├── credits.tsv                 el libro de créditos de toda la campaña
└── <site>/
    ├── 2025.zarr/              un almacén por año: B03, B08, SCL en int16, sin dato = −32768
    ├── 2025.job.json           el trabajo de openEO de la parte y su coste (<parte>.job.json:
    │                           2025_H1.job.json, 2025_H2.job.json... si el año se parte)
    ├── 2025.verify.json        la comparación del almacén con el netCDF
    ├── 2024.zarr/ ...
    └── overpass_times.json     la hora UTC de cada escena, por fecha
```

Un almacén solo cuenta cuando su atributo `complete` vale 1 (`zarr_cube.is_complete`); los demás se ignoran.

---

## 5. La campaña (`scripts/run_campaign.py`)

1. `read_estuaries` lee la lista (JSON como `estuaries/example.json`, CSV, o `--site` con `--box`).
2. `plan_runs` comprueba cada estuario y calcula los valores de cada cuaderno (`stage_values`); una clave que no sea
   parámetro de ningún cuaderno se rechaza antes de empezar.
3. `main` reparte los estuarios entre `--parallel` procesos; cada uno ejecuta `run_estuary`, que corre sus etapas en
   orden y se para en el primer fallo.
4. `execute` ejecuta un cuaderno con papermill o, si no está instalado, con nbclient, tras añadir la misma celda
   `injected-parameters` que añadiría papermill (`inject_parameters`).
5. Cada suceso se anota con `note` en `<out>/STATUS`; los cuadernos ejecutados quedan en `<out>/<site>/notebooks/`.

---

## 6. Módulo a módulo

| Módulo | Para qué sirve | Lo usa |
|---|---|---|
| [`marea.py`](../pyintertidal/marea.py) | El método completo: extracción, registro, distancia, retardos, inversión, MAREA-0, `reconstruct` | cuaderno 02 |
| [`elevation.py`](../pyintertidal/elevation.py) | El ajuste por barrido de la curva NDWI de un bloque de píxeles (`_fit_block`) | `marea.invert_series` |
| [`tide_estimators.py`](../pyintertidal/tide_estimators.py) | Banco de mareas, tramos, verosimilitud de Bernoulli, bootstrap y perfil suavizado del retardo | `marea` |
| [`geometry.py`](../pyintertidal/geometry.py) | La bocana y la distancia por el agua | `marea.mouth_distance` |
| [`boundary.py`](../pyintertidal/boundary.py) | La marea en la bocana: EOT20, mareógrafos, consenso | cuaderno 02 |
| [`gauges.py`](../pyintertidal/gauges.py) | Lectura y limpieza de los registros IOC en caché | cuaderno 02 |
| [`overpass.py`](../pyintertidal/overpass.py) | Hora real de paso de cada escena (catálogo STAC) y sus correcciones | cuadernos 01 y 02 |
| [`water.py`](../pyintertidal/water.py) | NDWI, clases SCL, máscaras de agua y umbral de Otsu de control | `stability`, cuaderno 02 |
| [`stability.py`](../pyintertidal/stability.py) | Mapa de referencia, zona de transición y cribado de escenas | cuadernos 01 y 02 |
| [`masks.py`](../pyintertidal/masks.py) | Limpieza automática de la máscara intermareal | cuaderno 02 |
| [`datum.py`](../pyintertidal/datum.py) | La constante C para pasar las cotas al NMMA | cuaderno 02 |
| [`hypsometry.py`](../pyintertidal/hypsometry.py) | La curva hipsométrica con su banda de incertidumbre | cuaderno 02, `reconstruct` |
| [`provenance.py`](../pyintertidal/provenance.py) | Huellas sha256 de almacenes, código y ficheros; versiones | cuaderno 02 |
| [`zarr_cube.py`](../pyintertidal/zarr_cube.py) | Rutas, formato y lectura de los almacenes; `ZarrCube` | cuadernos 01 y 02, `download` |
| [`download/plan.py`](../pyintertidal/download/plan.py) | Plan de la descarga y modelo de coste | cuaderno 01 |
| [`download/jobs.py`](../pyintertidal/download/jobs.py) | Trabajos de openEO, de la creación a la descarga | cuaderno 01 |
| [`download/credits.py`](../pyintertidal/download/credits.py) | Libro de créditos con cerrojo, reserva y tope | cuaderno 01 |
| [`download/to_zarr.py`](../pyintertidal/download/to_zarr.py) | Conversión netCDF → Zarr y su verificación | cuaderno 01 |
| [`net.py`](../pyintertidal/net.py) | Certificados TLS del sistema para las llamadas de red | `download`, `overpass` |

Cada módulo empieza con una cabecera que repite esto con más detalle, y cada función dice qué recibe y qué devuelve.

---

## 7. Cómo ampliar o cambiar algo

**Antes de cambiar un valor del método** (un umbral, la longitud de los tramos, el banco de retardos...): los mapas
de producción y las validaciones se hicieron con los valores de [`PARAMETROS.md`](PARAMETROS.md). Cambiar uno da otro
método. La costumbre del proyecto es escribir primero qué se cambia, por qué y qué se espera, como una enmienda del
protocolo ([`../../2_registros/protocolos/`](../../2_registros/protocolos/)), y después calcular.

| Quiero... | Dónde | Cómo |
|---|---|---|
| Usar otra fuente de marea (otro modelo, una predicción local) | `boundary.py` | Una clase con `name` y `levels(instantes)` que devuelva metros; se pasa como `tide` en la sección 8. Para otro modelo de pyTMD/eo-tides basta `PyTMDBoundary('<modelo>', ...)` con sus ficheros en `tide_model_dir`. |
| Usar varios mareógrafos | sección 8 del cuaderno 02 | `InterpolatedGauges([g1, g2], [d1_km, d2_km])` dentro de `EnsembleBoundary([eot20, mezcla])`. Ojo: la sección 17 supone un solo mareógrafo (`gauge_member`, `gauge_median`) y con varios se rompe; hay que adaptarla o saltarla (`datum_rule = ''`). |
| Otra lectura de la cota | `marea.reading_at_ndwi_zero` como modelo | La curva completa (`a`, `b`, `z_v0`, `sigma`) está en `marea_map.npz`: una lectura nueva se calcula sin volver a ajustar. |
| Cambiar los umbrales del mapa intermareal (10-90 %, 30 miradas) | `marea.extract` | Están escritos en el código de la primera pasada; véase `PARAMETROS.md`, sección 2. |
| Cambiar las guardas o la regla de calidad | `marea.invert_series` (argumentos) y `QUALITY_MIN_BRACKET` | Se pasan como argumentos; el cuaderno usa `marea.QUALITY_MIN_BRACKET`. |
| Cambiar el ajuste del retardo (semilla, σ₀, rejilla de cotas, píxeles por tramo) | [`configs/m2.yaml`](../configs/m2.yaml) | `marea.load_delay_settings` lo lee. |
| Estuarios muy largos | parámetro `max_delay_min` | 300 en vez de 180 (`marea.delay_taus`). |
| Alturas sobre el NMMA con otro mareógrafo español | `datum.Z0` | Añadir su cero sobre el NMMA (m); sin él, C queda sin calcular. |
| Alturas sobre el datum de otro país | `datum.py` y sección 17 | Otra regla equivalente a `datum_rule = 'spain'`: hace falta el cero del mareógrafo en ese datum. |
| Otra banda o índice | `download/jobs.py` (`BANDS`), `zarr_cube.py` (`BANDS`), `marea.extract`, `water.index_block` | Pedir la banda, guardarla en el almacén y cambiar la fórmula en los dos sitios donde se calcula el NDWI. |
| Más estuarios | `estuaries/*.json` | Una entrada por estuario con `site`, `west`, `south`, `east`, `north` y, si hace falta, cualquier parámetro de los cuadernos (por ejemplo `mouth_side`). |
| Ir más rápido o usar menos memoria | parámetro `threads`; `marea.T_CHUNK`; `chunk` de `invert_series` | Más hilos por mapa, o más mapas a la vez con `--parallel`. |

---

## 8. Las pruebas

`python -m pytest -q tests` (desde `1_codigo/`, unos 40 s, sin red).

| Fichero | Qué comprueba |
|---|---|
| `test_marea.py`, `test_reconstruct.py` | Extracción, registro, retardos e inversión sobre un cubo pequeño sintético; `reconstruct` de principio a fin |
| `test_tide_estimators.py` | Tramos, banco de mareas y perfil del retardo |
| `test_boundary.py`, `test_overpass.py` | Marea en la bocana y horas de paso |
| `test_masks.py`, `test_datum.py` | Limpieza de la máscara y constante C |
| `test_zarr_cube.py`, `test_download.py` | Formato de los almacenes, conversión netCDF → Zarr, libro de créditos y trabajos (con openEO simulado) |
| `test_provenance.py` | Huellas |
| `test_notebook_01.py`, `test_notebook_02.py` | Celda de parámetros, títulos de las secciones y que ningún parámetro se reasigne |
| `test_run_campaign.py` | Lectura de listas, valores de cada cuaderno e inyección de parámetros |

Las pruebas usan cubos sintéticos pequeños para comprobar el código. Las figuras y los productos de la documentación
usan solo datos reales.
