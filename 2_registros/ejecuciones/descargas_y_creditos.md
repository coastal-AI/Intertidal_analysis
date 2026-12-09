# Descargas y créditos

Resumen de las campañas de descarga de Sentinel-2 por openEO en CDSE: qué se pidió, cuánto se estimó y cuánto costó. Las cifras salen de los registros de créditos (`credits.tsv`) y de los ficheros `STATUS` de cada campaña, que no están en este traspaso (ver [../README.md](../README.md)). Horas en UTC. Un *año-sitio* es un año de un estuario; una *parte*, un trabajo de openEO (un año o un trozo de año).

Las reglas que gobiernan todas las descargas están en [../decisiones.md](../decisiones.md) (sección «Datos y descarga»): solo openEO, tope de créditos aprobado antes por el primer autor, registro con guarda y trabajos partidos. El código actual que las aplica es [../../1_codigo/pyintertidal/download/](../../1_codigo/pyintertidal/download/), con la guía [../../1_codigo/docs/CAMPANA.md](../../1_codigo/docs/CAMPANA.md).

## Totales

| Campaña | Fechas (2026) | Tope | Estimado antes | Real |
|---|---|---|---|---|
| Cubos v3 (netCDF, 3 bandas) | 1 nov | — | — | 305 |
| Zarr v3 de 9 bandas, etapas 1 y 2 | 22 nov | 1 000 | 750-1 000 (aprobado el 20 nov); ~1 060 tras la etapa 1 | 714 |
| Zarr v3 de 9 bandas, etapa 3 | 22 nov | 800 | — | 463 |
| Diez estuarios (est10) | 23 nov | 1 000 | 700-950 al proponerlo; 890 en la cola (1 112 en la estimación alta) | 796 |
| Conversión de netCDF a Zarr | 27-28 nov | — | 0 | 0 |
| Estudio internacional | 28 nov - 1 dic | 3 150 → 4 000 → 4 300 | 2 239,1 en la selección (57 trabajos) | 4 162,3 |
| Prueba sin conexión de la campaña europea | 7 dic | — | 0 | 0 |
| **Suma de lo gastado** | | | | **6 440,3** |

La descarga de octubre para la validación v2 (28 oct) tiene su propio registro, sin totalizar en los resúmenes revisados; no entra en la suma.

## Zarr v3 de 9 bandas (20-22 de noviembre)

- **Qué.** Almacenes Zarr anuales de 9 bandas (B02, B03, B04, B08, B8A, B11, B12, SCL, CLD) para las cuatro rías de validación: primero los 25 años-sitio de las ventanas (Villaviciosa 2016-2022, Foz 2015-2019, Eo 2017-2024, Mundaka 2022-2026), después los 20 que faltaban hasta tener 2015-2026 completo.
- **Ruta.** Entrega netCDF de openEO, convertida al formato Zarr del proyecto y comparada con el cubo de referencia. La entrega Zarr directa se midió antes: unos 5 500 créditos (4 000-6 500) frente a unos 650 (510-1 290) por la ruta netCDF.
- **Etapa 1** (22 nov, 08:49-08:53): Foz 2015, 4 créditos; idéntica a la referencia. Con ella se proyectaron ~1 060 créditos para los otros 24 (la fórmula antigua de netCDF daba ~640).
- **Etapa 2** (22 nov, 08:57-12:59): los 24 años-sitio restantes en dos carriles; etapas 1 y 2 suman 714 créditos (25 filas en el registro).
  - Completos: Foz 2015-2019, Mundaka 2022-2026 y Eo 2024.
  - Escritos pero rechazados por la verificación, con los créditos gastados: Eo 2017-2023 (esquina noreste, 4 340 píxeles por fecha con datos que la referencia no tiene) y Villaviciosa 2016-2022 (franja oeste de unas 31 columnas, otro mosaico). Ningún píxel puntuado cae en esas zonas. Aceptarlos es una decisión abierta.
- **Etapa 3** (22 nov, 15:30-17:50): Mundaka 2015-2021, Foz 2020-2026, Eo 2015, 2016, 2025 y 2026, Villaviciosa 2015 y 2026; tope 800, real 463. No hay cubo de referencia para esos años, así que quedan «sin verificar», no rechazados. Un error 429 (demasiadas conexiones) se reintentó.
- **Total de las tres etapas:** 1 177 créditos; las cuatro rías tienen 2015-2026.

## Diez estuarios, est10 (23 de noviembre)

- **Qué.** B03, B08 y SCL en netCDF por años, 2021-2026 (2022-2026 en Betanzos, Ferrol, Ortigueira y Santoña, cuyas cajas tocan dos órbitas): Santander, Santoña (caja ancha), Ortigueira, Noia, Betanzos, Tina Menor, San Vicente, Mogro, Ferrol y Corme e Laxe. Santander 2023-2025 se reutilizó de una descarga anterior.
- **Aprobación:** 23 nov, tope de 1 000 créditos.
- **Estimación.** 700-950 créditos al proponerlo; la cola final de 53 partes proyectaba 890 (1 112 en la estimación alta) con la fórmula 3,3 + 9,2·Mpx·imágenes/100.
- **Real:** 53 partes y 796 créditos, terminada a las 19:20. Un recuento solo de las partes terminadas da 52 y 779. Cada parte costó entre 0,41 y 1,53 veces su estimación (percentiles 5-95: 0,63-1,46). Esta campaña es la base del modelo de coste de [../../1_codigo/docs/CAMPANA.md](../../1_codigo/docs/CAMPANA.md).

## Conversión de netCDF a Zarr (27-28 de noviembre)

Todos los cubos de 3 bandas que solo existían en netCDF se pasaron a almacenes Zarr anuales: 103 filas, 102 convertidas y comprobadas bit a bit, 1 omitida por estar ya completa, unos 49 GB. Sin créditos.

## Estudio internacional (28 de noviembre - 1 de diciembre)

- **Sitios y años en los almacenes:** Elba (2019-2024), Westerschelde (2019-2026), Oosterschelde (2017-2025), Ems (2017-2025), sur de la bahía de San Francisco (2019-2021) y Tauranga (2023-2026). B03, B08 y SCL, en partes de menos de un año para las cajas grandes.
- **Plan.** La selección estimó 2 239,1 créditos en 57 trabajos con la fórmula 4,6 + 0,071·Mpx·fechas (la primera parte de cada sitio, ×1,8). Al contar escenas se vio que la meta de 75 vistas completas pedía más años.
- **Topes:** 3 150 (28 nov), 4 000 para añadir el Elba (28 nov) y 4 300 para cerrar n = 75 (29 nov), cada uno aprobado por el primer autor.
- **Etapas:**
  - etapa 1 (desde el 28 nov, 09:24): cuatro sitios, 28 partes, 1 064 créditos modelados; 714 gastados con San Francisco;
  - etapa 2b (28-29 nov): 64 partes, 2 563 modelados; 2 646 gastados en total al acabar;
  - etapa 2c y relanzamiento final con tope 4 300 (29 nov - 1 dic): los años siguientes más cercanos al vuelo; fin el 1 dic a las 11:53.
- **Real:** 4 162,3 créditos (registro de 145 filas: partes hechas, fallidas y una reserva caducada de 54,1). Por sitio:

  | Sitio | Créditos |
  |---|---|
  | Elba | 1 891,0 |
  | Oosterschelde | 979,3 |
  | Westerschelde | 634,0 |
  | San Francisco | 304,0 |
  | Ems | 231,0 |
  | Tauranga | 123,0 |

- **Incidencias.** Una parte del Elba 2020 falló en CDSE por falta de espacio en su lado y se cobró igualmente (4 créditos); se repitió. Una descarga de San Francisco se cortó después de cobrarse el trabajo; al reanudar se reenganchó al mismo trabajo sin nuevo cobro. La razón real/modelo por parte fue de 0,49 a 1,80.

## Prueba sin conexión de la campaña europea (7 de diciembre)

- **Qué.** El cuaderno de descarga y el lanzador en paralelo, con openEO sustituido por un simulador que no puede crear trabajos y con los netCDF de Noia de est10 como descargas ya hechas.
- **Resultado.** Retrocedió de 2026 a 2021 con 55, 76, 103, 123 y 143 escenas utilizables acumuladas y paró en 2021 al pasar la meta de 130; 143 es la misma cifra que la producción est10 de Noia. Un plan solo con el catálogo STAC (sin coste) dio 73, 71, 101 y 94 imágenes por año en Noia. Cero créditos.
- **Hoy.** Esa campaña es [../../1_codigo/notebooks/01_download_site.ipynb](../../1_codigo/notebooks/01_download_site.ipynb) con [../../1_codigo/scripts/run_campaign.py](../../1_codigo/scripts/run_campaign.py). Ninguna descarga europea real se ha lanzado; necesita tope y lista de estuarios ([../decisiones.md](../decisiones.md), «Decisiones abiertas»).
