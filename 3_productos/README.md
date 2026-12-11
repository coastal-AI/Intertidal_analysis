# 3_productos: catálogo de productos

Productos finales de MAREA: mapas de cota intermareal de 14 estuarios, la salida nativa de cada
producción, las máscaras depuradas a mano, las tablas de validación, seis informes y figuras clave.
Todo son datos reales. Las licencias se resumen al final de este catálogo y en
[`../LICENSE-docs.md`](../LICENSE-docs.md).

| carpeta | qué hay | tamaño |
|---|---|---|
| [`mapas/`](mapas/) | 14 estuarios: capas GeoTIFF (COG), imágenes de valores, líneas de marea, manifiesto y resumen; dentro, `nativo/` con la salida de la producción | 54 MB |
| [`mascaras/`](mascaras/README.md) | las cuatro máscaras depuradas a mano y el ámbito asturiano del Eo | 4,5 MB |
| [`tablas/`](tablas/) | tablas agregadas de las validaciones y de las producciones (CSV, JSON) | 4,0 MB |
| [`informes/`](informes/) | seis informes en PDF (ver «Informes») | 8,5 MB |
| [`figuras/`](figuras/README.md) | 13 figuras clave con su pie | 1,7 MB |

Los registros (decisiones, protocolos registrados y sus enmiendas, ejecuciones) están en
[`../2_registros/README.md`](../2_registros/README.md): [`decisiones.md`](../2_registros/decisiones.md),
[`protocolos/`](../2_registros/protocolos/) y
[`ejecuciones/producciones.md`](../2_registros/ejecuciones/producciones.md).

## 1. Mapas: `mapas/<sitio>/`

Una carpeta por estuario. Cada una tiene cinco capas Cloud-Optimized GeoTIFF en **EPSG:3857**
(píxel web de unos 6,9 m, que remuestrea x2 el píxel de 10 m de la producción; float32, nodata
-9999; DEFLATE; vistas reducidas 2-16):

| capa | qué es | unidad |
|---|---|---|
| `elevation.tif` | cota MAREA z de cada píxel: el nivel de marea al que el píxel pasa de seco a mojado, con la marea tomada en el píxel (su retardo tras la bocana) | m sobre el cero de la frontera de marea de la producción |
| `sigma.tif` | anchura σ de la transición seco-mojado ajustada: la incertidumbre de la cota (ocho clases: 0,03 a 0,65 m) | m |
| `emersion.tif` | fracción del tiempo que el píxel está fuera del agua en el periodo de la producción | % |
| `delay.tif` | retardo de la marea respecto a la bocana (un retardo por tramo de 3 km, suavizado, redondeado al minuto) | min |
| `mask.tif` | dominio de todas las capas del sitio | uint8: 1 dentro, 0 fuera, 255 sin dato |

Junto a cada capa, `<capa>_values.png` guarda los mismos valores sin pérdida (código de 16 bits
en R y G; receta en la clave `values_png_howto` del manifiesto). `tide_lines.geojson` (EPSG:4326)
son las curvas de nivel de la cota en los niveles de marea del sitio (`tide_levels.json`);
Mundaka tiene además `cotidal.geojson`. `manifest.json` da la procedencia completa: producción
usada, escenas, frontera de marea, dominio, rejilla web y rejilla nativa (`source_grid`),
estadísticas y huellas sha256 de las entradas. `summary.json` es un resumen del manifiesto
(licencia, escenas, rejillas, constante C). En la raíz, `index.json` lista los sitios y
`heights.json` da la constante C de cada uno.

**Alturas.** Las capas están sobre el cero de la frontera de marea de cada producción (el nivel
medio de EOT20, o la media de EOT20 y del mareógrafo sin su mediana). Altura sobre el NMMA
(nivel medio en Alicante) = valor de la capa + C (`heights.json`, `summary.json`).

**Código que las hace.** En esta rama: [`1_codigo/notebooks/02_marea_map.ipynb`](../1_codigo/notebooks/02_marea_map.ipynb),
sección 18 (Productos). Estas capas concretas salieron de los cuadernos antiguos
`notebooks/validation/est10_layers.ipynb` (diez sitios, 24-11-2026) y del cuaderno de capas con
máscaras depuradas a mano (cuatro sitios, 23-11-2026; en los manifiestos,
`map_layers_hand_masks.ipynb`). El cuaderno 02 da las mismas cotas, anchuras, retardos y máscara en la rejilla nativa de 10 m (sección 18); la reproyección web y la capa de emersión eran pasos de esos cuadernos de capas y no están en `1_codigo/`.

**Registro.** Aprobación de los diez estuarios automáticos (23-11-2026) y regla de dibujar los
cuatro sitios validados dentro de las máscaras depuradas a mano (23-11-2026):
[`decisiones.md`](../2_registros/decisiones.md); producciones en
[`ejecuciones/producciones.md`](../2_registros/ejecuciones/producciones.md); Eo, Foz y Mundaka
siguen el protocolo [`validation_v3_cantabrian_2026-10-29.md`](../2_registros/protocolos/validation_v3_cantabrian_2026-10-29.md).

| sitio | producción (escenas, periodo) | frontera de marea | dominio | estado | licencia |
|---|---|---|---|---|---|
| betanzos | 189, 2022-01-12 a 2026-11-06 | EOT20 | automático | preliminar | CC BY 4.0 |
| corme | 131, 2021-01-02 a 2026-10-13 | EOT20 | automático | preliminar | CC BY 4.0 |
| noia | 143, 2021-01-02 a 2026-11-02 | EOT20 | automático | preliminar | CC BY 4.0 |
| villaviciosa | 97, 2023-01-06 a 2025-12-28 | EOT20 | depurado a mano | candidato | CC BY 4.0 |
| ferrol | 171, 2022-01-14 a 2026-09-28 | EOT20 + IOC fer2 | automático | preliminar | CC BY-NC 4.0 |
| ortigueira | 130, 2022-01-12 a 2026-11-06 | EOT20 + IOC fer2 | automático | preliminar | CC BY-NC 4.0 |
| santander | 99, 2021-03-02 a 2026-10-14 | EOT20 + IOC san2 | automático | preliminar | CC BY-NC 4.0 |
| santona | 176, 2022-01-06 a 2026-10-31 | EOT20 + IOC san2 | automático | preliminar | CC BY-NC 4.0 |
| mogro | 111, 2021-01-16 a 2026-10-14 | EOT20 + IOC san2 | automático | preliminar | CC BY-NC 4.0 |
| san_vicente | 117, 2021-01-06 a 2026-11-06 | EOT20 + IOC san2 | automático | preliminar | CC BY-NC 4.0 |
| tina_menor | 123, 2021-01-06 a 2026-11-06 | EOT20 + IOC san2 | automático | preliminar | CC BY-NC 4.0 |
| eo | 114, 2017-01-25 a 2023-12-30 | EOT20 + IOC fer2 | depurado a mano | candidato | CC BY-NC 4.0 |
| foz | 140, 2015-07-25 a 2019-12-31 | EOT20 + IOC fer2 | depurado a mano | candidato | CC BY-NC 4.0 |
| mundaka | 197, 2022-01-01 a 2026-10-31 | EOT20 + IOC bil3 | depurado a mano | candidato | CC BY-NC 4.0 |

«Preliminar»: máscara hecha por una regla y no revisada a mano, sin evaluación de exactitud en
ese sitio. «Candidato»: dibujado en la máscara depurada a mano, pendiente de la revisión de los
autores. En el Eo faltan píxeles en los bajos oscuros (escenas con B08 negativo); la decisión
sobre ese método está pendiente.

## 2. Salida nativa de cada producción: `mapas/<sitio>/nativo/`

La salida por píxel a 10 m de la que salen las capas, en la rejilla del cubo de origen (UTM
EPSG:32629 o EPSG:32630). Cada carpeta tiene su `README.md` con el cuaderno que la produjo y la
rejilla (CRS, forma y transformación afín) para colocar los arreglos.

| archivo | qué es |
|---|---|
| `marea_eot20_g{0,1}/marea.npz` | por píxel intermareal: cota `z` (m), `sigma` (m), distancia a la bocana `s_km` (km), tramo `band`, retardo `tau_px_min` (min), `keep` (índice plano en `shape`); por tramo, retardos ajustados y aplicados y su intervalo bootstrap; hipsometría `hyp_*` |
| `marea_eot20_g{0,1}/result.json` | la ejecución en cifras (claves en español): escenas, fechas, píxeles, tramos, retardos |
| `marea_eot20_g{0,1}/figure.png` | cota, retardo por tramo e hipsometría |
| `comparison_eot20_g{0,1}/products.npz` | cota sin retardo `z_plain`, con retardo `z_marea` y `z_marea_fit`, fechas del registro |
| `est10_mask_flags.npz` | máscara automática (`keep`, `kept`, `median_kept`) (diez sitios automáticos) |
| `datum_nmma*.json`, `est10_checks.json`, `est10_edges.csv`, `overpass_times.json`, `provenance.json`, `v3_production.json`, `quicklook_<sitio>.png` | constante C, comprobaciones, bordes de la caja, horas de paso del satélite (catálogo STAC), procedencia y figura de control |
| `geotiff/{elevation,sigma,delay}_10m.tif` | cota (m), σ (m) y retardo (min) en la rejilla nativa UTM, float32, nodata -9999, solo en el dominio de las capas; hechos el 9-12-2026 desde `marea.npz` sin recalcular (mismo número de píxeles y mismas estadísticas que el manifiesto, comprobado en los 12 sitios) |

`g0` = frontera de marea solo EOT20; `g1` = EOT20 + mareógrafo IOC. La rejilla está en
`summary.json` (`native_grid`) y en `manifest.json` (`source_grid`). El `.npz` cubre toda la
máscara de la producción; el dominio de las capas (y de `geotiff/`) es más pequeño.

**Código.** Cuadernos antiguos `notebooks/validation/est10_production_site.ipynb` (diez sitios),
`notebooks/validation/v3_production_site.ipynb` (Eo, Foz, Mundaka) y la producción de octubre de
Villaviciosa; equivalente en [`1_codigo/notebooks/02_marea_map.ipynb`](../1_codigo/notebooks/02_marea_map.ipynb),
secciones 4 a 18. **Registro:** [`ejecuciones/producciones.md`](../2_registros/ejecuciones/producciones.md).
**Licencia:** la del sitio (tabla de la sección 1).

**Pendiente de copiar** (solo están en la copia completa de los datos, no accesible al montar
esta carpeta): la salida nativa del Eo (0,7 MB) y de Foz (0,5 MB), `comparison_eot20_g1/` de
Mundaka, y la salida nativa de los seis estuarios largos internacionales (Elba, Ems,
Oosterschelde, bahía de San Francisco sur, Tauranga, Westerschelde; 87 MB, el archivo mayor
13,9 MB; licencia CC BY 4.0, frontera solo EOT20) en `mapas/<sitio>/nativo/`.

## 3. Máscaras: `mascaras/`

Las cuatro máscaras depuradas a mano (Villaviciosa 2020, Eo 2020, Foz 2016, Mundaka 2024;
GeoTIFF uint8 a 10 m, EPSG:32630 o EPSG:32629; 1 = intermareal, 0 = no, 255 = sin vista clara)
y el ámbito asturiano del Eo, con `SHA256SUMS`. Detalle en [`mascaras/README.md`](mascaras/README.md).
**Código:** cuadernos antiguos `notebooks/validation/v3_mask_export.ipynb` (exportación) y
el cuaderno antiguo de control de calidad de las máscaras; la depuración es manual. **Registro:** enmiendas 19, 22 y 23
de [`v3_index_transition_and_coverage_2026-11-10.md`](../2_registros/protocolos/v3_index_transition_and_coverage_2026-11-10.md).
**Licencia:** CC BY 4.0 (el polígono del IGN, CC BY 4.0 con atribución).

## 4. Tablas: `tablas/<informe>/`

Las tablas agregadas que leyeron los últimos informes, en CSV (y JSON de procedencia). Ninguna
guarda valores del LiDAR píxel a píxel ni nada derivado de RTK.

| carpeta | informe y enmienda | contenido |
|---|---|---|
| `cinco_metodos_2026-11-17/` | cinco métodos, enmienda 20 | resumen por verdad, n y método; curvas de error frente a n; error por cota, distancia y vistas claras; parte común del sesgo |
| `sesgo_2026-11-21/` | origen del sesgo, enmiendas 24 y 26 | `v3_water_reading/` (profundidad de detección, óptica del lecho, umbral) y `v3_bias_origin/` (pendiente, praderas, estación, órbitas, veredictos) |
| `umbral_cero_2026-11-22/` | umbral común NDWI = 0, enmienda 27 | puntuaciones, diferencias con intervalo, dispersión, predicciones y veredictos |
| `umbral_cero_4m_2026-11-23/` | cuatro métodos en NDWI = 0, enmienda 27 bis | lo mismo para MAREA, NIDEM, DEA y CXR |
| `benchmark_largos_2026-12-04/` | estuarios largos, enmienda 28 (también lo lee `publicable_2026-12-06`) | puntuaciones, veredictos y diferencias por sitio; reglas R2, R5 y R6; predicciones; análisis post hoc en `posthoc_*` (marcados así) |
| `est10/` | producción de los diez estuarios automáticos | tabla de producción, avisos, huecos, cobertura de marea, constante C en Cantabria |

**Código:** cuadernos antiguos de cada enmienda (`v3_cinco_metodos`, `v3_water_reading_*`,
`v3_bias_origin`, `v3_common_threshold`, `v3_common_threshold_4m`, los del benchmark
internacional y `est10_production_summary`); la validación no forma parte de `1_codigo/` (el
cálculo de la cota, sí: `02_marea_map.ipynb`). **Registro:**
[`protocolos/`](../2_registros/protocolos/) (enmiendas 20, 24, 26, 27, 27 bis y 28) y
[`decisiones.md`](../2_registros/decisiones.md). **Licencia:** CC BY 4.0.

## 5. Informes: `informes/`

| archivo | qué es | enmienda |
|---|---|---|
| [`cinco_metodos_2026-11-17.pdf`](informes/cinco_metodos_2026-11-17.pdf) | MAREA frente a CXR, DEA, NIDEM y MAREA sin retardo en las cuatro verdades del Cantábrico, con n = 20, 40, 80 y 120 (56 páginas) | 20 |
| [`sesgo_2026-11-21.pdf`](informes/sesgo_2026-11-21.pdf) | por qué los métodos NDWI leen el fondo más alto que el LiDAR (5 páginas) | 24 y 26 |
| [`umbral_cero_2026-11-22.pdf`](informes/umbral_cero_2026-11-22.pdf) | todos los métodos leyendo el NDWI con el mismo umbral, 0 (7 páginas) | 27 |
| [`umbral_cero_4m_2026-11-23.pdf`](informes/umbral_cero_4m_2026-11-23.pdf) | NIDEM, DEA, CXR y MAREA con el umbral 0 (4 páginas) | 27 bis |
| [`benchmark_largos_2026-12-04.pdf`](informes/benchmark_largos_2026-12-04.pdf) | los seis estuarios largos de fuera de España (3 páginas) | 28 |
| [`publicable_2026-12-06.pdf`](informes/publicable_2026-12-06.pdf) | ¿es publicable el benchmark de los seis estuarios largos? (2 páginas) | 28 |

Los cinco primeros se recompilaron para esta rama desde sus fuentes, con las mismas tablas: solo se quitaron la línea
de destinatarios, el nombre de la máquina de cálculo y las rutas de los ficheros. Las cifras no cambian.

**Licencia:** CC BY 4.0.

## 6. Figuras: `figuras/`

Trece figuras de datos reales de los informes y de las producciones, con un pie de una línea en
[`figuras/README.md`](figuras/README.md). **Licencia:** CC BY 4.0, salvo las que dibujan
productos con mareógrafo IOC (CC BY-NC 4.0, indicado allí).

## 7. Licencias

- **CC BY 4.0**: todo lo de esta carpeta, salvo lo siguiente.
- **CC BY-NC 4.0**: los mapas y salidas nativas de eo, foz, mundaka, ferrol, ortigueira,
  santander, santona, mogro, san_vicente y tina_menor, porque su frontera de marea usa registros
  del mareógrafo IOC (Sea Level Station Monitoring Facility, VLIZ/IOC-UNESCO, CC BY-NC 4.0).
- Atribuciones: contiene datos Copernicus Sentinel-2 modificados (Copernicus Data Space
  Ecosystem); marea EOT20 (Hart-Davis et al., 2021, CC BY 4.0); LiDAR PNOA del CNIG (CC BY 4.0)
  en las validaciones; ámbito asturiano del IGN (CC BY 4.0).

## 8. Fuera de esta rama

Se quedan en la copia completa de los datos (no se publican aquí por tamaño o por licencia):

| qué | tamaño aproximado | por qué |
|---|---|---|
| Cubos Sentinel-2 (almacenes Zarr y netCDF de todos los sitios) | 0,9 TB | tamaño; se regeneran con `1_codigo/notebooks/01_download_site.ipynb` |
| Extracciones por píxel `marea_extract.npz` | 1,6 GB (diez estuarios) + 0,6 GB (Cantábrico v3) + 0,14 GB (Villaviciosa) + 23 GB (estuarios largos) | tamaño; permiten repetir MAREA sin los cubos |
| Tablas por píxel de las validaciones (incluyen la cota del LiDAR en cada píxel) y mapas de error | 0,3-0,6 GB (Cantábrico) + 68 MB (estuarios largos) + 0,12 GB (mapas de error) | contienen la verdad píxel a píxel |
| LiDAR y batimetrías de referencia | 4,8 GB (PNOA, España) + 52 GB (estuarios largos) + 2,2 GB (Vaklodingen) | datos de terceros; se descargan de sus fuentes |
| Registros de mareógrafos IOC | 3,3 GB | licencia CC BY-NC, no se redistribuyen en bruto; tampoco las diferencias mareógrafo menos modelo escena a escena (`datum_nmma_scenes.csv`) |
| Modelo de marea EOT20 | 2,2 GB | se descarga de su fuente (doi:10.17882/79489) |
| Datos de campo RTK/GNSS y todo lo derivado de ellos | pequeño | no publicables |
| Polígonos de praderas del atlas del IEO | pequeño | sin licencia de redistribución |
| Cuadernos ejecutados de las producciones y validaciones | ~0,12 GB | son registros, no productos |
