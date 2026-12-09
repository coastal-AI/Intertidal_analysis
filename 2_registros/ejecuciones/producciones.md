# Producciones de mapas

Resumen de las tres producciones de mapas MAREA: qué código las hizo, cuándo, cuánto tardaron y dónde están hoy sus productos. Los cuadernos y scripts citados con ruta son del repositorio anterior (`Intertidal_analysis`); las funciones de la biblioteca conservan sus nombres en [../../1_codigo/pyintertidal/](../../1_codigo/pyintertidal/). Horas en UTC.

Todas usan la misma cadena: extracción del cubo (`marea.extract`), criba de escenas (`stability.reference_and_clouds`, `filter_dates(0.10)`), retardo por secciones de 3 km (`tide_estimators`), inversión por píxel (`elevation._fit_block`) y lectura V0 (punto medio de la curva). La cadena está explicada en [../../1_codigo/docs/METODO.md](../../1_codigo/docs/METODO.md). Su sustituto en el traspaso es [../../1_codigo/notebooks/02_marea_map.ipynb](../../1_codigo/notebooks/02_marea_map.ipynb), que lee los almacenes Zarr y escribe V0 y MAREA-0; su reproducción de San Vicente está en [reproduccion_san_vicente.md](reproduccion_san_vicente.md).

## Rías cantábricas de la validación v3 (3-5 de noviembre)

- **Código.** `notebooks/validation/v3_production_site.ipynb`, un núcleo por verdad, sobre el cubo netCDF fusionado de cada ría. Marea: EOT20 con el mareógrafo de Bilbao para Mundaka y el de Ferrol para Foz y el Eo; Villaviciosa conserva su producción de octubre (solo EOT20). Alturas en NMMA en todos los mapas desde el 19 de noviembre.
- **Gobierno.** [../protocolos/validation_v3_cantabrian_2026-10-29.md](../protocolos/validation_v3_cantabrian_2026-10-29.md), con sus enmiendas fechadas del 30 de octubre, 3 y 9 de noviembre, y la regla de ventana del 18 de noviembre.
- **Tiempos.** No constan en los registros resumidos.

| Producción | Escenas del registro | Periodo | Productos en el traspaso |
|---|---|---|---|
| Eo 2020 | 114 | 2017-01-25 a 2023-12-30 | [mapas/eo/](../../3_productos/mapas/eo/) |
| Foz 2016 | 140 | 2015-07-25 a 2019-12-31 | [mapas/foz/](../../3_productos/mapas/foz/) |
| Mundaka 2024 | 197 | 2022-01-01 a 2026-10-31 | [mapas/mundaka/](../../3_productos/mapas/mundaka/) |
| Villaviciosa (producción de octubre) | 97 | 2023-2025 | [mapas/villaviciosa/](../../3_productos/mapas/villaviciosa/) |
| Mundaka 2017 | 139 | 2015-08-21 a 2019-12-30 | ninguno: verdad retirada por la enmienda 22 |
| Santander y Santoña (solo mapas) | 51 y 116 | 2023-2025 | ninguno: los sustituye est10 |

Las máscaras limpiadas a mano de las cuatro verdades están en [../../3_productos/mascaras/](../../3_productos/mascaras/); las tablas de los informes de validación, en [../../3_productos/tablas/](../../3_productos/tablas/).

## Diez estuarios, est10 (23 de noviembre)

- **Código.** `notebooks/validation/est10_production_site.ipynb` (34 celdas, 18 de código), ejecutado con nbclient una vez por estuario, cuatro a la vez, con la biblioteca en el commit 8defd3e. Después: `est10_production_summary.ipynb`, `est10_datum_cantabria.ipynb` (C en NMMA de los sitios cántabros), `est10_tide_coverage.ipynb` y la máscara automática `results/est10/mask_rule/est10_mask.py`.
- **Ejecución.** Una prueba con Tina Menor (21:42-21:46) y luego los diez de 22:07 a 23:19: 72 minutos de reloj. Ninguna celda con error; las 130 salidas registradas con sha256 siguen coincidiendo.
- **Gobierno.** La aprobación del 23 de noviembre ([../decisiones.md](../decisiones.md), «Producción de mapas»). No hay protocolo escrito: son mapas preliminares sin LiDAR.

| Estuario | Escenas del registro | Marea en la bocana | Minutos | Productos |
|---|---|---|---|---|
| Ortigueira | 130 | EOT20 + mareógrafo de Ferrol | 28,6 | [mapas/ortigueira/](../../3_productos/mapas/ortigueira/) |
| Ferrol | 171 | EOT20 + mareógrafo de Ferrol | 48,0 | [mapas/ferrol/](../../3_productos/mapas/ferrol/) |
| Betanzos | 189 | solo EOT20 | 43,1 | [mapas/betanzos/](../../3_productos/mapas/betanzos/) |
| Corme e Laxe | 131 | solo EOT20 | 25,7 | [mapas/corme/](../../3_productos/mapas/corme/) |
| Noia | 143 | solo EOT20 | 21,4 | [mapas/noia/](../../3_productos/mapas/noia/) |
| Tina Menor | 123 | EOT20 + mareógrafo de Santander | 3,4 | [mapas/tina_menor/](../../3_productos/mapas/tina_menor/) |
| San Vicente | 117 | EOT20 + mareógrafo de Santander | 7,8 | [mapas/san_vicente/](../../3_productos/mapas/san_vicente/) |
| Santander | 99 | EOT20 + mareógrafo de Santander | 34,7 | [mapas/santander/](../../3_productos/mapas/santander/) |
| Mogro | 111 | EOT20 + mareógrafo de Santander | 18,0 | [mapas/mogro/](../../3_productos/mapas/mogro/) |
| Santoña (caja ancha) | 176 | EOT20 + mareógrafo de Santander | 37,9 | [mapas/santona/](../../3_productos/mapas/santona/) |

Las tablas de la producción (cobertura, avisos, huecos, datum) están en [../../3_productos/tablas/est10/](../../3_productos/tablas/est10/).

## Estudio internacional de estuarios largos (3-7 de diciembre)

- **Código.** El cuaderno `intl_site.ipynb` del paquete `intl_bench` (fuera del repositorio anterior), lanzado sitio a sitio con sus etapas de comprobación, producción y comparación; solo EOT20, leído en un punto del borde marino, y banco de retardos de −45 a 300 min. Los cubos se leen de los almacenes Zarr.
- **Ejecución.** Producción del 3 al 4 de diciembre; puntuación registrada (`intl_scores.ipynb`) una sola vez el 4 de diciembre a las 10:41; análisis post hoc del 4 al 7 de diciembre.
- **Gobierno.** [../protocolos/intl_long_estuaries_benchmark_2026-12-02.md](../protocolos/intl_long_estuaries_benchmark_2026-12-02.md) (enmienda 28 del protocolo v3).

| Estuario | Escenas del registro | Periodo | Minutos de la etapa de producción |
|---|---|---|---|
| Elba | 80 | 2020-03-05 a 2024-11-29 | 461 |
| Ems | 152 | 2017-01-16 a 2025-12-30 | 339 |
| Oosterschelde | 77 | 2017-03-27 a 2025-12-25 | 166 |
| Westerschelde | 76 | 2019-02-15 a 2026-11-27 | 134 |
| Sur de la bahía de San Francisco | 93 | 2019-01-25 a 2021-12-30 | 101 |
| Tauranga | 75 | 2023-02-09 a 2026-10-31 | 46 |

Los minutos son la suma de las celdas registradas en la procedencia de cada producción. Estos sitios no tienen capas de mapa; sus resultados están en el informe [../../3_productos/informes/benchmark_largos_2026-12-04.pdf](../../3_productos/informes/benchmark_largos_2026-12-04.pdf), en [../../3_productos/tablas/benchmark_largos_2026-12-04/](../../3_productos/tablas/benchmark_largos_2026-12-04/) y en [../../3_productos/figuras/](../../3_productos/figuras/). La valoración interna que siguió es [../../3_productos/informes/publicable_2026-12-06.pdf](../../3_productos/informes/publicable_2026-12-06.pdf).
