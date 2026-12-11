# Glosario

Las palabras del proyecto, en el español que usan los documentos y los comentarios, con el nombre que tienen en el
código y dónde están. Los símbolos de las fórmulas están en [`METODO.md`, sección 12](METODO.md#12-glosario-de-símbolos-y-términos).

## Datos

| Término | En el código | Qué es |
|---|---|---|
| **Sentinel-2 L2A** | `SENTINEL2_L2A` | Imágenes de Sentinel-2 corregidas a reflectancia en superficie. Se bajan del Copernicus Data Space con openEO. |
| **B03, B08** | `'B03'`, `'B08'` | Bandas verde e infrarroja cercana, a 10 m, como reflectancia × 10 000. |
| **SCL** | `'SCL'` | Clasificación de escena de Sen2Cor (20 m, remuestreada a 10 m), clases 0 a 11: 3 sombra de nube, 4 vegetación, 5 suelo sin vegetación, 6 agua, 7 sin clasificar, 8 y 9 nube, 10 cirro fino, 11 nieve. Qué clases cuentan para qué: [`METODO.md`, sección 2.3](METODO.md#23-qué-clases-scl-cuentan). |
| **NDWI** | `ndwi`, `Y` | Índice de agua (B03 − B08)/(B03 + B08). Mayor que 0: agua. |
| **Escena** | `dates` | Una fecha de Sentinel-2 sobre el estuario. |
| **Almacén Zarr** | store, `<año>.zarr` | Un año de escenas de un estuario en disco: B03, B08 y SCL en int16, sin dato = −32768. Solo vale si `complete = 1`. |
| **Cubo** | `ZarrCube` | Los almacenes de un estuario leídos juntos, por bloques de fechas. |
| **openEO, CDSE** | `download/jobs.py` | El servicio que recorta y entrega las imágenes (Copernicus Data Space Ecosystem). Cobra en créditos. |
| **Créditos** | `credits.tsv` | Lo que cuesta cada trabajo de openEO. El libro de créditos los reserva antes y los anota después. |
| **Hora de paso** | `overpass_times.json`, `t_real` | Instante real (UTC) de cada escena, leído del nombre del producto en el catálogo STAC. |
| **EOT20** | `PyTMDBoundary('EOT20', ...)` | Modelo global de marea a partir de altimetría. Da la marea astronómica en la bocana. |
| **Mareógrafo IOC** | `gauge`, `GaugeBoundary` | Registro medido de nivel del mar (red IOC). Se lee de la caché local; el cuaderno 02 no descarga nada. |

## Del estuario al registro

| Término | En el código | Qué es |
|---|---|---|
| **Caja** | `west`, `south`, `east`, `north` | El rectángulo en grados que contiene el estuario entero, de la bocana a la cabecera. |
| **Lado del mar** | `mouth_side` | Los bordes de la caja que dan al mar; ahí se busca la bocana. |
| **Mirada** | look | Un píxel en una escena. |
| **Mirada despejada** | `C`, `CLEAR = (4, 5, 6, 7)` | Mirada con clase SCL 4, 5, 6 o 7: se puede decir si está mojada o seca. |
| **Mojada / seca** | `wet` | Mirada despejada con NDWI > 0 / con NDWI ≤ 0. |
| **Mapa de referencia** | `reference` | Agua estable, tierra estable y transición, según los votos de las escenas limpias. |
| **Zona de transición** | – | Lo que no es agua ni tierra estable, ensanchado 10 píxeles. Es donde están las llanuras. |
| **Cribado** | `reference_and_clouds`, `filter_dates` | Quedarse con las escenas cuyo marco entero tiene como mucho un 5 % de píxeles malos (nube, sombra, cirro), o, si tiene más, como mucho un 10 % dentro de la zona de transición. |
| **Escena útil** | `usable_dates` | Escena que pasa el cribado. El cuaderno 01 descarga hasta tener `target_scenes`. |
| **Máscara intermareal** | `inter`, `keep` | Píxeles con más de 30 miradas despejadas y mojados en más del 10 % y menos del 90 % de ellas. `keep` son sus índices. |
| **Mar permanente** | `sea` | Píxeles con más de 30 miradas despejadas y mojados en el 90 % o más. |
| **Registro** | `record` | Las escenas cribadas con hora de paso y nivel de marea; son las que entran en los ajustes. |

## La marea y el retardo

| Término | En el código | Qué es |
|---|---|---|
| **Bocana** | `geometry.mouth_seeds` | Los píxeles de mar permanente que tocan el lado del mar de la caja. |
| **Marea en la bocana** | `tide`, boundary | El nivel en la bocana en cada instante: EOT20, o el consenso de EOT20 y un mareógrafo. |
| **Consenso** | `EnsembleBoundary` | Media de EOT20 y del mareógrafo (sin su mediana) donde el mareógrafo tiene dato a menos de 1 h; EOT20 solo donde no. |
| **Distancia por el agua** | `s_km` | Distancia de cada píxel a la bocana sin salir de lo que puede estar mojado (km). NaN si no hay camino. |
| **Tramo** | section, band | Trozo de 3 km de distancia a la bocana con al menos 500 píxeles. Cada tramo tiene un retardo. |
| **Retardo** | `tau`, `tau_px`, delay, lag | Cuántos minutos después que en la bocana llega la marea a un tramo o a un píxel. |
| **Banco de mareas desplazadas** | `ShiftBank`, `bank` | La marea en la bocana calculada con retardos de −45 a 180 min (o 300) cada 15 min. |
| **Verosimilitud de Bernoulli perfilada** | `m2a_rasch`, `_band_nll` | La puntuación de un retardo: lo creíbles que hace las miradas mojadas y secas de un tramo, dejando que cada píxel tome antes su mejor cota y anchura. |
| **Bootstrap** | `bootstrap_lags` | Repetir el ajuste del retardo sobre 30 remuestreos de las escenas para dar un intervalo del 95 %. |
| **Retardo de cada píxel** | `pixel_delays` | Perfil suavizado de los retardos de los tramos (gaussiano de 3 km), creciente tierra adentro, redondeado al minuto. |
| **Teorema afín** | – | Con miradas mojadas y secas no se distingue una marea α·h + c de h: la ganancia y el cero dentro del estuario no son medibles; el retardo sí. |

## La cota

| Término | En el código | Qué es |
|---|---|---|
| **Curva de inundación** | `_fit_block` | NDWI = a + b·Φ((h − z)/σ): el NDWI de un píxel frente al nivel h que le llega. |
| **Cota** | `z`, `z_v0` | La altura del fondo del píxel (m sobre el cero de la marea en la bocana). |
| **Anchura** | `sigma` | Lo gradual que es el paso de seco a mojado (m). Mezcla el relieve dentro del píxel con los errores de la marea, del retardo o de la hora; no es el relieve ni una barra de error. |
| **a, b** | `fit_a`, `fit_b` | Nivel de NDWI en seco y salto de seco a mojado de la curva. |
| **Guardas** | `min_obs`, `min_b`, `max_b`, `max_a` | Mínimos de un ajuste aceptable: 8 miradas, 0,15 < b < 2,5 y abs(a) < 2,5. |
| **Regla de calidad** | `QUALITY_MIN_BRACKET = 3` | Al menos 3 miradas despejadas con el nivel por debajo de la cota y 3 por encima. |
| **V0** | `z_v0` | La cota leída en el punto medio de la curva. Es la de los mapas de producción. |
| **MAREA-0** | `z_marea0` | La cota leída donde la curva cruza NDWI = 0: h0 = z + σ·Φ⁻¹(−a/b). Es la de las validaciones desde el 22-11-2026. |
| **Cota sin retardo** | `z_no_delay` | La misma inversión con la marea de la bocana sin retrasar, para ver qué cambia el retardo. |
| **Limpieza de la máscara** | `masks.clean_production`, `mask_clean` | Mediana 3 × 3 y conexión con la ría: el trozo que toca el mar abierto, que es el mar ancho que llega a cualquier borde del marco (no usa `mouth_side`). Solo quita píxeles; no cambia ninguna cota. |
| **Curva hipsométrica** | `hypsometry.curve_with_uncertainty` | El área por debajo de cada cota, con una banda que sale de la anchura de cada píxel. |

## Alturas y validación

| Término | En el código | Qué es |
|---|---|---|
| **NMMA** | `datum_rule = 'spain'` | Nivel medio del mar en Alicante, el cero de las altitudes en España y del LiDAR del PNOA. |
| **Constante C** | `C_m`, `datum.py` | La altura sobre el NMMA del cero de la marea del mapa: z_NMMA = z + C. |
| **Z0** | `datum.Z0` | La altura sobre el NMMA del cero de un mareógrafo. |
| **D_k** | `D`, `datum.mean_25h` | El nivel no mareal de la escena k: media de 25 h de mareógrafo menos EOT20. |
| **Verdad** | – | Un LiDAR independiente con el que se compara el mapa. |
| **Protocolo y enmienda** | `2_registros/protocolos/` | El plan de una validación escrito antes de calcular, y cada cambio fechado de ese plan. |
| **Post hoc** | – | Lo calculado después de ver los resultados: sirve para explorar, no como prueba. |
| **Procedencia** | `provenance.json` | Las huellas sha256 de los almacenes, el código y las salidas de un mapa, para saber con qué se hizo. |
