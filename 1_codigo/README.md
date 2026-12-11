# 1_codigo: el código fundamental de MAREA

Aquí está solo lo necesario para hacer mapas MAREA:

1. bajar las imágenes de un estuario;
2. hacer su mapa;
3. hacerlo para muchos estuarios a la vez.

Si es la primera vez que entras, empieza por [`docs/EMPIEZA_AQUI.md`](docs/EMPIEZA_AQUI.md). El método se explica en
[`docs/METODO.md`](docs/METODO.md); el recorrido del código, función por función, en
[`docs/MAPA_DEL_CODIGO.md`](docs/MAPA_DEL_CODIGO.md); las palabras, en [`docs/GLOSARIO.md`](docs/GLOSARIO.md). Los
registros que justifican cada decisión están en [`../2_registros/`](../2_registros/README.md) y los mapas ya hechos en
[`../3_productos/`](../3_productos/README.md).

Los módulos y las funciones conservan los nombres de la librería original (en inglés). Las claves de salida se
renombraron al inglés; las equivalencias con los nombres antiguos están en la sección 18 del cuaderno 02 y en la tabla
de «De dónde viene cada pieza». Los comentarios, las docstrings, los cuadernos y la documentación están en español.

## Qué hay

```
1_codigo/
├── notebooks/
│   ├── 01_download_site.ipynb   descarga un estuario a almacenes Zarr anuales hasta tener N escenas utilizables
│   ├── 02_marea_map.ipynb       el mapa MAREA de un estuario a partir de sus almacenes (20 secciones)
│   └── ejemplo/                 el cuaderno 02 ya ejecutado sobre la Bahía de Santander (2023-2025), para leerlo
├── scripts/run_campaign.py      lanza 01 y/o 02 para una lista de estuarios, varios a la vez (papermill o nbclient)
├── estuaries/
│   ├── example.json             tres estuarios gallegos de ejemplo
│   ├── europe.json              estuarios, rías, bahías mareales y lagunas de Europa (cajas e información)
│   ├── europe_map.html          los polígonos de europe.json sobre OpenStreetMap
│   └── europe_sources.md        fuentes y licencias de esa lista
├── pyintertidal/                la librería (nombres de módulos y funciones del proyecto original)
│   ├── download/                plan.py, jobs.py, credits.py, to_zarr.py: openEO → netCDF → Zarr, con tope de créditos
│   ├── zarr_cube.py             los almacenes anuales y el cubo que lee el método (ZarrCube)
│   ├── water.py, stability.py   el NDWI, las clases SCL y el cribado de escenas
│   ├── overpass.py              la hora real de paso de cada escena (catálogo STAC)
│   ├── boundary.py, gauges.py   la marea en la bocana: EOT20 y mareógrafo IOC
│   ├── geometry.py              la bocana y la distancia de cada píxel por el agua
│   ├── tide_estimators.py       el retardo de la marea por tramos
│   ├── elevation.py             el ajuste de la curva NDWI de cada píxel
│   ├── marea.py                 el método completo: extracción, retardos, inversión, MAREA-0
│   ├── masks.py                 la limpieza automática de la máscara intermareal
│   ├── datum.py                 la constante C de las alturas sobre el NMMA (solo España)
│   ├── hypsometry.py            la curva hipsométrica
│   ├── provenance.py            huellas de los almacenes y del código
│   └── net.py                   certificados TLS para las llamadas de red
├── configs/                     m2.yaml (ajuste del retardo) y overpass_corrections.json
├── docs/                        EMPIEZA_AQUI.md, METODO.md, MAPA_DEL_CODIGO.md, GLOSARIO.md, GUIA.md,
│                                CAMPANA.md, PARAMETROS.md, figuras/ y ARQUITECTURA.md (la guía visual:
│                                el código y el método en diagramas sencillos)
├── tests/                       pruebas rápidas sin red (pytest)
└── requirements.txt
```

Los datos de trabajo van a `data/` (almacenes, mapas, ejecuciones), que no se sube al repositorio.

## Instalación

```bash
python -m venv .venv
source .venv/bin/activate           # en Windows: .venv\Scripts\activate
pip install -r requirements.txt
python -m pytest -q tests           # unos 40 s; no usa la red
```

Además hacen falta:

* **El modelo de marea EOT20.** Se descarga de SEANOE ([doi:10.17882/79489](https://doi.org/10.17882/79489)) y se
  deja en `data/tide_models/EOT20/ocean_tides/` (17 ficheros `.nc`), o en otra carpeta que se pasa con el parámetro
  `tide_model_dir`.
* **Una cuenta del Copernicus Data Space Ecosystem** para descargar con openEO. La primera vez se abre sesión en el
  navegador; openEO guarda el token fuera del repositorio. Los pasos están en [`docs/CAMPANA.md`](docs/CAMPANA.md).
* **Opcional: registros de mareógrafos IOC** en `data/gauges/`, si se quiere usar un mareógrafo en la bocana o
  calcular alturas sobre el NMMA. Sin ellos el mapa usa solo EOT20.

## Los tres pasos

| Paso | Qué hace | Cómo | Documento |
|---|---|---|---|
| 1. Descargar | Baja B03, B08 y SCL a 10 m, año a año hacia atrás, hasta tener `target_scenes` escenas utilizables; cada año queda en un almacén Zarr verificado bit a bit | `notebooks/01_download_site.ipynb` | [`docs/CAMPANA.md`](docs/CAMPANA.md) |
| 2. Mapa | Cribado de escenas, marea en la bocana, retardo por tramos, cota V0 y MAREA-0 de cada píxel, máscara limpia, GeoTIFF | `notebooks/02_marea_map.ipynb` | [`docs/GUIA.md`](docs/GUIA.md), [`docs/METODO.md`](docs/METODO.md) |
| 3. Campaña | Los dos cuadernos para una lista de estuarios, varios en paralelo, con un único libro de créditos | `python scripts/run_campaign.py --sites estuaries/example.json --stage both --parallel 2` | [`docs/CAMPANA.md`](docs/CAMPANA.md) |

Todos los parámetros de cada cuaderno están en su primera celda y se describen en
[`docs/PARAMETROS.md`](docs/PARAMETROS.md#parámetros-de-los-cuadernos).

## Dónde está cada paso del método

La tabla completa, con las estructuras de datos que pasan de un paso a otro, está en
[`docs/MAPA_DEL_CODIGO.md`](docs/MAPA_DEL_CODIGO.md#2-el-mapa-de-un-estuario-sección-a-sección). En resumen:

| Sección del cuaderno 02 | Función |
|---|---|
| 4 El cubo de datos | `zarr_cube.ZarrCube` |
| 5-6 Umbral de agua y cribado de escenas | `water.calibrate_threshold`, `stability.reference_and_clouds`, `stability.filter_dates` |
| 7 Frecuencia de agua y píxeles intermareales | `marea.extract` |
| 8-9 Marea en la bocana; hora de paso y marea de cada escena | `boundary.PyTMDBoundary`, `boundary.GaugeBoundary`, `boundary.EnsembleBoundary`, `overpass.load_overpass` |
| 10 Registro de miradas mojadas y secas | `marea.record_arrays` |
| 11 Bocana, distancia y tramos | `marea.mouth_distance` (`geometry.mouth_seeds`, `geometry.along_distance`), `tide_estimators.make_bands_fixed` |
| 12 Retardo de cada tramo | `marea.fit_section_delays` (`tide_estimators.m2a_rasch`, `bootstrap_lags`) |
| 13 Retardo de cada píxel | `marea.pixel_delays` (`tide_estimators.smooth_lag_profile`) |
| 14 Cota V0 y regla de calidad | `marea.invert_with_delays`, `marea.invert_series` (`elevation._fit_block`); `hypsometry.curve_with_uncertainty` (la curva hipsométrica: se guarda en la 18 y se dibuja en la 19) |
| 15 Lectura en NDWI = 0 (MAREA-0) | `marea.reading_at_ndwi_zero` |
| 16 Limpieza de la máscara | `masks.clean_production` |
| 17 Alturas sobre el NMMA | `datum.mean_25h`, `datum.zero_of_scenes`, `datum.villaviciosa_zero` |
| 18-20 Productos, vistas rápidas y procedencia | `marea.save_json`, `provenance.cube_fingerprint` |

## De dónde viene cada pieza

El código procede del repositorio de trabajo `Intertidal_analysis` (commit `8defd3e`, el de la producción del
2026-11-23). Los nombres de módulos y funciones se mantienen para que los registros sigan apuntando al código correcto.

| Aquí | Antes |
|---|---|
| `pyintertidal/marea.py`, `tide_estimators.py`, `elevation.py`, `geometry.py`, `boundary.py`, `gauges.py`, `stability.py`, `water.py`, `overpass.py`, `net.py`, `hypsometry.py` | los mismos módulos de `pyintertidal/`, podados a lo que se ejecuta. Ahora `marea.extract` lee el cubo Zarr en vez de un netCDF, y `marea.reconstruct` devuelve los resultados en lugar de escribir ficheros. |
| `pyintertidal/datum.py` | `experiments/v3/datum_nmma.py` |
| `pyintertidal/masks.py` | `est10_mask.py`, la regla de máscara de la producción est10 |
| `pyintertidal/provenance.py` | sustituye a `seal._sha256`, que no servía para almacenes Zarr |
| `pyintertidal/zarr_cube.py` | `experiments/zarr_cubes.py` y `experiments/campaign/scenes.py` |
| `pyintertidal/download/` | `experiments/download_cube_v3.py`, `download_cube_zarr.py`, `campaign/credits.py` y el planificador de los estuarios internacionales |
| `notebooks/01_download_site.ipynb` | `notebooks/campaign/download_site.ipynb` |
| `notebooks/02_marea_map.ipynb` | `notebooks/validation/est10_production_site.ipynb` |
| `scripts/run_campaign.py` | `experiments/campaign/run_campaign.py` |

Las claves de salida pasan al inglés. Son las mismas cifras con otro nombre: `z` → `z_v0`, `z_plain` → `z_no_delay`,
`band` → `section`, `tau_usado_min` → `tau_used_min`, `centros_km` → `centres_km`, `rango_marea_m` → `level_range`,
`kept` → `mask_clean`. La lista completa está en la sección 18 del cuaderno 02.

## Comprobación

* Las pruebas de `tests/` cubren la descarga sin red, el formato de los almacenes, el lanzador, la limpieza de la
  máscara, el datum, el retardo y los parámetros de los dos cuadernos.
* Además, el código nuevo leyendo almacenes Zarr se comparó con el código de producción leyendo netCDF en Santander
  2023-2025: las 29 matrices comparadas son idénticas.
* La reproducción completa de San Vicente se describe en
  [`../2_registros/ejecuciones/reproduccion_san_vicente.md`](../2_registros/ejecuciones/reproduccion_san_vicente.md).
* Los comentarios y docstrings en español se añadieron después de esas comprobaciones, sin cambiar la lógica: el
  árbol sintáctico de cada fichero de la librería (sin docstrings) es idéntico al anterior. Fuera de comentarios y
  docstrings solo cambiaron textos: en los dos cuadernos se tradujeron los mensajes que se imprimen y los de las aserciones, y
  `tests/test_notebook_02.py` cambió los títulos de sección que espera. Pero la procedencia de cada
  mapa (`provenance.json`) guarda el sha256 de los ficheros de código, que sí cambió; por eso los mapas hechos antes
  no coinciden byte a byte en esa huella, aunque la lógica sea la misma.
