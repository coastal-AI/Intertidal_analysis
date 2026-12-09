# Parámetros de MAREA

Este documento recoge **todos los valores fijos del método**: los que no cambian de un
estuario a otro y que definen qué es MAREA. Para cada uno: su nombre en el código, su
valor, su unidad, dónde se fija, qué controla y qué pasa si se cambia. La explicación de
cada paso está en [`METODO.md`](METODO.md).

Convenciones:

* los valores van como en el código, con punto decimal;
* «dónde» da `archivo:línea` del repositorio original del proyecto (rama `validacion-10m`); los módulos y funciones conservan su nombre en `1_codigo/pyintertidal/`, aunque las líneas pueden haberse movido;
* cambiar cualquiera de estos valores cambia los resultados: los mapas hechos antes dejan de ser comparables, y en una validación registrada hay que registrar el cambio antes de calcular.

---

## 1. Datos y cribado de escenas

| parámetro | valor | unidad | dónde | qué controla | si cambia |
|---|---|---|---|---|---|
| bandas | B03, B08, SCL | – | descarga (`pyintertidal/download/`) | verde, infrarrojo cercano y clasificación de escena, a 10 m | otras bandas exigen otro índice de agua y otro método |
| umbral de agua | `0.0` | NDWI | `stability.py:34` (`threshold`); `marea.py:74` (`> 0`) | mojado = NDWI > 0, en el cribado y en las miradas | todo el método cambia de lectura; las validaciones comparan todos los métodos en 0 |
| denominador mínimo del NDWI para mojado/seco | `1` | reflectancia del producto | `marea.py:74` (`np.maximum(g + n, 1)`) | evita dividir por 0; un píxel sin señal cuenta como seco | ninguno práctico |
| clases de mirada despejada | `(4, 5, 6, 7)` | clase SCL | `marea.py:37` (`CLEAR`) | qué píxeles cuentan como mirada en la frecuencia de agua, el retardo y la cota | más clases meten miradas con nubes o sombras; menos, menos miradas |
| clases malas | `(3, 8, 9, 10)` | clase SCL | `water.py:55` (`BAD_CLASSES`) | qué cuenta como nube o sombra en el cribado | cambia qué escenas entran |
| clases que votan en el mapa de referencia | `(4, 5, 6, 12)` | clase SCL | `water.py:57` (`CLEAR_CLASSES`) | qué píxeles votan agua/tierra estable; la 7 no vota y la 12 no existe en el SCL estándar | cambia la zona de transición |
| nubosidad máxima de una escena limpia | `0.05` | fracción del marco | `stability.py:37` (`clean_scene_max_bad`) | qué escenas votan en el mapa de referencia, y cuáles se aceptan por el marco entero | más alto: votan escenas con nubes; más bajo: menos votos |
| acuerdo para agua o tierra estable | `0.95` | fracción de votos | `stability.py:38` (`stable_threshold`) | dónde empieza la zona de transición | más bajo: zona de transición más estrecha |
| ensanche de la zona de transición | `10` | píxeles | `stability.py:39` (`transition_buffer_px`) | margen alrededor de la zona de transición | más ancho: el cribado mira más terreno alrededor de la ría |
| nubosidad máxima en la zona de transición | `0.10` | fracción | `stability.py:120` (`filter_dates`) | escenas aceptadas aunque el marco tenga nubes | más alto: más escenas y más miradas dudosas |
| hora de cada escena | inicio de la toma en el nombre del producto, UTC; la primera del día | – | `overpass.py:98` (`get_overpass_times`) | el instante en que se lee la marea | una hora equivocada da un nivel equivocado (hasta 1.3 cm por minuto) |

## 2. Píxeles intermareales y registro

| parámetro | valor | unidad | dónde | qué controla | si cambia |
|---|---|---|---|---|---|
| miradas mínimas para la frecuencia de agua | `> 30` | miradas despejadas | `marea.py:77` | qué píxeles tienen frecuencia de agua | más bajo: más píxeles con frecuencias ruidosas |
| intervalo intermareal | `0.10 < frecuencia < 0.90` | fracción | `marea.py:78` | qué píxeles reciben cota | más ancho: entran bordes de mar y de tierra |
| mar permanente | `frecuencia >= 0.90` | fracción | `marea.py:79` | la bocana y el camino del agua | cambia la bocana y las distancias |
| escenas para la frecuencia | todas las del cubo, antes del cribado | – | `marea.py:55-107` (`extract`) | el recuento de miradas y la máscara | con solo las cribadas cambia la máscara |
| píxeles intermareales mínimos | `3000` | píxeles | `marea.py:259` | rechaza estuarios demasiado pequeños | – |
| escenas mínimas del registro | `80` por defecto; `40` en todas las producciones | escenas | `marea.py:198` (`min_scenes`); `est10_production_site.ipynb` celda 20 | rechaza registros cortos | más bajo: retardos y cotas con menos miradas |
| periodo de búsqueda de horas sin caché | `2016-01-01` a `2025-12-31` | fechas | `marea.py:279` | solo si no se dan las horas; escenas fuera del periodo quedan sin hora | conviene dar siempre las horas de paso |

## 3. Marea en la bocana

| parámetro | valor | unidad | dónde | qué controla | si cambia |
|---|---|---|---|---|---|
| modelo de marea | `EOT20` | – | `marea.py:195` (`model`); `boundary.py:501` (`make_boundary`) | la marea de la bocana | otro modelo da otra marea y otro cero |
| punto del modelo | centro de la caja del estuario | – | `marea.py:293-294`; `boundary.py:517` | dónde se lee la marea | un punto más hacia el mar o más hacia dentro cambia la fase del tramo 0 |
| extrapolación del modelo | `extrapolate=True`, `cutoff=inf` | – | `marea.py:173`; `boundary.py:197` | si el punto cae en tierra, se toma el mar más próximo sin límite | con límite, un punto en tierra no tendría marea |
| hueco máximo de un mareógrafo | `1h` | horas | `boundary.py:232` (`max_gap`) | fuera de 1 h de una medida el mareógrafo no cuenta (consenso = EOT20 solo) | más largo: interpola sobre huecos |
| medidas mínimas de un mareógrafo | `1000` | medidas | `boundary.py:528` | un mareógrafo con menos no entra | – |
| cero del mareógrafo | su mediana en el periodo | m | `boundary.py:536` (`lev - np.nanmedian(lev)`) | pone el mareógrafo en el mismo cero que EOT20 | cambia el cero de las cotas |
| consenso | media de EOT20 y del mareógrafo donde hay dato | – | `boundary.py:289-291` (`EnsembleBoundary.levels`) | la marea de la bocana con mareógrafo | – |
| ganancia de la marea | `1` (no se ajusta) | – | `tide_estimators.py:504` (`fit_alpha=False`) | solo se estima la fase (teorema afín) | ajustarla no tiene sentido: no es medible con estas imágenes |

## 4. Bocana, distancia y tramos

| parámetro | valor | unidad | dónde | qué controla | si cambia |
|---|---|---|---|---|---|
| lados de la bocana | `"any"` | – | `marea.py:197` (`mouth_side`); `geometry.py:34` | qué bordes del marco son mar abierto | hay que limitarlo cuando el estuario sale del marco por otro lado |
| vecindad del camino del agua | 8 vecinos, diagonal √2 | – | `geometry.py:75` (`fully_connected=True`) | la distancia por el agua | con 4 vecinos las distancias crecen |
| tamaño del píxel | `10.0` | m | `marea.py:194` (`pixel_m`) | pasa píxeles a metros | debe ser el de los datos |
| píxeles con distancia mínimos para estimar retardo | `> 5000` | píxeles | `marea.py:308` | si hay menos, un solo tramo con retardo 0 | – |
| longitud del tramo | `3.0` | km | `marea.py:198` (`band_km`); `tide_estimators.py:409` | cuántos retardos se estiman | más corto: más tramos, cada uno con menos píxeles y menos decidido |
| píxeles mínimos por tramo | `500` | píxeles | `marea.py:198` (`min_px_band`); `tide_estimators.py:409` | cuándo un tramo se une al siguiente | – |
| tramo 0 | retardo `0` | min | `tide_estimators.py:552` (`unpack`) | el ancla en la bocana | – |

## 5. Retardo por tramo

| parámetro | valor | unidad | dónde | qué controla | si cambia |
|---|---|---|---|---|---|
| banco de retardos | `-45` a `180` cada `15` (16 series) | min | `marea.py:186-187` (`BANK_TAUS`) | los retardos que se pueden representar; fuera se queda en el extremo sin avisar | para estuarios muy largos hay que ampliarlo (el test de estuarios largos usó `300`) |
| límites del retardo | `(-45, 180)` | min | `marea.py:191` (`TAU_BOUNDS`) | cada incremento entre tramos va de 0 a 180 min | – |
| retardos monótonos | `monotone=True` | – | `tide_estimators.py:505` | el retardo no baja tierra adentro | sin monotonía, tramos ruidosos dan retardos que suben y bajan |
| umbral de detección | `0.0` | min | `marea.py:39` (`TAU_DETECT_MIN`) | se aplica todo retardo ajustado | con un umbral, retardos pequeños se pondrían a 0 |
| anchuras perfiladas | `[0.06, 0.1, 0.15, 0.22, 0.32, 0.45]` | m | `configs/m2.yaml:33` (`sigma_perfil_m`) | la mejor anchura de cada píxel en cada retardo candidato | con una sola anchura, el desajuste de escala se cuela en el retardo |
| cotas perfiladas | `60` niveles, de la marea mínima − 0.3 a la máxima + 0.3 | m | `configs/m2.yaml:35` (`z_puntos`); `tide_estimators.py:543` | la mejor cota de cada píxel en cada retardo candidato | menos niveles: pasos de cota más gruesos |
| anchura de reserva | `0.20` | m | `configs/m2.yaml:32` (`sigma0_m`) | solo si no se perfila la anchura; en MAREA no se usa | – |
| píxeles por tramo en el ajuste | `1200` | píxeles | `configs/m2.yaml:42` (`max_px_banda.m2a`) | tamaño de la muestra $Q_k$ | más: más lento y algo más estable |
| miradas mínimas de un píxel en la verosimilitud | `6` | miradas | `tide_estimators.py:360, 505` (`min_looks`) | qué píxeles puntúan | – |
| píxeles mínimos de un tramo en la puntuación | `50` | píxeles | `tide_estimators.py:561` | tramos casi vacíos no puntúan | – |
| recorte de la probabilidad | `[1e-4, 1 - 1e-4]` | – | `tide_estimators.py:378` | ninguna mirada cuesta infinito | más cerca de 0 y 1: las miradas contradictorias pesan más |
| optimizador | L-BFGS-B desde 0, `maxiter=60`, `eps=1e-3` | iteraciones; h | `tide_estimators.py:573-582` | la búsqueda de los incrementos (en horas) | – |
| remuestreos bootstrap | `30` | remuestreos | `marea.py:198` (`n_boot`) | el intervalo del 95 % de cada retardo | más: intervalo más estable y más tiempo |
| píxeles por tramo en el bootstrap | `600` | píxeles | `marea.py:329` | la muestra de cada remuestreo | – |
| percentiles del intervalo | `2.5` y `97.5` | % | `marea.py:330-331` | el intervalo del 95 % | – |

## 6. Retardo de cada píxel

| parámetro | valor | unidad | dónde | qué controla | si cambia |
|---|---|---|---|---|---|
| desviación del suavizado | `3.0` (= longitud del tramo) | km | `marea.py:365`; `tide_estimators.py:447` (`bandwidth_km`) | cuánto se mezclan los retardos de tramos vecinos | más ancho: rebaja más el tramo interior |
| ancla | `(0 km, 0 min)` | – | `tide_estimators.py:454-455` | el retardo vale 0 en la bocana | – |
| redondeo | al minuto | min | `marea.py:368` | los niveles de cada píxel se leen en minutos enteros | – |
| píxeles sin camino de agua | retardo `0` | min | `marea.py:368` | píxeles aislados usan la marea de la bocana | – |

## 7. Inversión de la cota (V0)

| parámetro | valor | unidad | dónde | qué controla | si cambia |
|---|---|---|---|---|---|
| rejilla de cotas | `50` niveles entre la marea mínima y máxima **sin retardo** del registro | m | `marea.py:110` (`mu_points`), `:373` (`lo`, `hi`) | la resolución de $z$ y su intervalo posible | más niveles: pasos más finos; un intervalo distinto cambia qué cotas son posibles |
| rejilla de anchuras | `(0.03, 0.06, 0.1, 0.15, 0.22, 0.32, 0.45, 0.65)` | m | `marea.py:36` (`SG_GRID`) | los 8 valores posibles de $\sigma$ | cambia la anchura y algo la cota |
| miradas mínimas | `8` | miradas despejadas | `marea.py:111` (`min_obs`) | píxeles con pocas miradas quedan sin cota | más bajo: más píxeles y más ruido |
| salto mínimo | `0.15` (estricto) | NDWI | `marea.py:111` (`min_b`) | rechaza curvas casi planas | más bajo: entran píxeles sin paso claro de seco a mojado |
| salto máximo | `2.5` (estricto) | NDWI | `marea.py:111` (`max_b`) | rechaza saltos imposibles | – |
| nivel seco máximo | `2.5` en valor absoluto (estricto) | NDWI | `marea.py:111` (`max_a`) | rechaza niveles secos imposibles | – |
| determinante mínimo | `1e-9` | – | `elevation.py:253` | evita pares $(z, \sigma)$ sin solución | – |
| regla de calidad | `3` en producción (`QUALITY_MIN_BRACKET`); `0` por defecto en `invert_series` y en las validaciones | miradas | `marea.py:52`, `:111`, `:199`, `:391`; `_build_05_attribution.py:141` (`MAREA_MIN_BRACKET = 0`) | miradas mínimas por debajo y por encima de la cota | 0: más píxeles, algunos con la cota clavada en un borde |
| bloque de píxeles | `4000` | píxeles | `marea.py:110` (`chunk`) | solo memoria; no cambia resultados | – |
| NDWI no definido en una mirada despejada | entra como `0` | NDWI | `marea.py:290` (`np.nan_to_num(..., nan=0.0)`) | cómo cuentan esas miradas en el retardo (secas) y en la cota | – |

## 8. Lectura MAREA-0

| parámetro | valor | unidad | dónde | qué controla | si cambia |
|---|---|---|---|---|---|
| nivel de lectura | NDWI = `0` | NDWI | `_build_05_attribution.py:936-938` (`marea_fit`) | $z_0 = z + \sigma \Phi^{-1}(-a/b)$ | otro nivel da otra cota |
| condición de existencia | `a < 0 < a + b`, y las guardas de V0 | – | `_build_05_attribution.py:936` | sin cruce, sin valor | – |

## 9. Limpieza de la máscara

| parámetro | valor | unidad | dónde | qué controla | si cambia |
|---|---|---|---|---|---|
| ventana de la mediana | `3` | píxeles de lado | `results/est10/mask_rule/est10_mask.py:56` (`K`) | qué grumos se quitan | más grande: quita también canales estrechos |
| pasadas | `1` | – | `est10_mask.py:57` (`PASSES`) | – | – |
| borde | `reflect` | – | `est10_mask.py:58` (`EDGE`) | fuera del marco, la imagen reflejada | – |
| mar abierto | apertura con disco de radio `10` | píxeles | `est10_mask.py:65` (`RIA`, `family='opening'`, `param=10`) | qué agua es mar y cuál es la ría | – |
| base de conexión | máscara original (`M`) | – | `est10_mask.py:65` (`base='M'`) | qué píxeles pueden unir trozos | – |
| unión de trozos cercanos | `3` | píxeles | `est10_mask.py:65` (`gap`) | trozos cortados por un puente siguen en la ría | – |
| la ría toca el mar | `True` | – | `est10_mask.py:65` (`mouth`) | la ría elegida debe tocar el mar abierto | – |

## 10. Alturas en NMMA

| parámetro | valor | unidad | dónde | qué controla | si cambia |
|---|---|---|---|---|---|
| cero de los mareógrafos en NMMA | Bilbao 3 `-2.063`; Ferrol 2 `-1.880` | m | `experiments/v3/datum_nmma.py:57` (`Z0`) | el enlace con NMMA | viene de las fichas de datum de Puertos del Estado |
| nivel medio de 2011 en NMMA; media de 2011 de Ferrol 2 | `0.288`; `2.161` | m | `datum_nmma.py:59` | $C$ donde la marea es EOT20 solo | – |
| media de 25 horas | ±`745` min, cada `5` min | min | `datum_nmma.py:61` | el nivel no mareal $D_k$ | – |
| datos mínimos de la media | `0.8` | fracción | `datum_nmma.py:93` | escenas sin datos suficientes no cuentan | – |
| incertidumbre de $C$ (1σ) | `0.042` a `0.055` | m | `datum_nmma.py:63` (`UNCERTAINTY`) | el error de la conversión | – |

## 11. Semillas

| parámetro | valor | dónde | qué controla |
|---|---|---|---|
| semilla base | `20260819` | `configs/m2.yaml:15` (`seed`) | todo lo aleatorio del retardo |
| muestra de píxeles del ajuste | semilla base `+ 31` | `marea.py:323` | $Q_k$ |
| remuestreos de escenas del bootstrap | semilla base | `marea.py:328`; `tide_estimators.py:478-480` | qué escenas entran en cada remuestreo |
| muestra de píxeles de cada remuestreo $b$ | semilla base `+ 100 + b` | `tide_estimators.py:486` | $Q_k$ de cada remuestreo |

Con las mismas semillas y los mismos datos, los retardos salen idénticos.

## 12. Claves de `configs/m2.yaml`

El método lee solo cinco claves de `configs/m2.yaml`: `seed` (l. 15), `sigma0_m` (l. 32),
`sigma_perfil_m` (l. 33), `z_puntos` (l. 35) y `max_px_banda.m2a` (l. 42). Las demás son
restos del desarrollo y **no se usan**:

| clave | línea | qué era |
|---|---|---|
| `epoca_min` | 5 | primer año con hora de paso verificada |
| `n_bandas` | 8 | tramos por cuantiles de distancia (hoy son de 3 km) |
| `sd_nivel_m` | 12 | error de nivel por escena medido en agosto de 2026 |
| `taus_banco_min` | 21 | banco antiguo de −30 a 120 min (el real es `marea.BANK_TAUS`) |
| `tau_malla_min` | 26 | rejilla de estimadores de fase descartados |
| `alpha_limites` | 37 | límites de la ganancia (no se ajusta) |
| `tau_limites_min` | 38 | límites antiguos de −30 a 120 min (los reales son `marea.TAU_BOUNDS`) |
| `max_px_banda.m2b`, `max_px_banda.m2d` | 42 | muestras de estimadores descartados |
| `m2c_min_cobertura` | 43 | estimador descartado |
| `plantado` | 47 | prueba de identificabilidad con datos simulados |
| `puerta` | 53 | criterios de adopción del desarrollo |
| `datos` | 68 | rutas antiguas |

---

## Parámetros de los cuadernos

Son los de la primera celda de cada cuaderno (etiqueta `parameters`). `scripts/run_campaign.py` los cambia para cada
estuario: el nombre y la caja salen de la lista de estuarios, y el resto se fija con `--set nombre=valor`. Ninguna celda
posterior los reasigna. Las rutas relativas se leen desde `1_codigo/`.

### `notebooks/01_download_site.ipynb`: descarga

| Parámetro | Valor por defecto | Qué controla |
|---|---|---|
| `site` | `'noia'` | Nombre corto del estuario: su carpeta de almacenes y el título de sus trabajos de openEO (minúsculas, dígitos y `_`). |
| `west`, `south`, `east`, `north` | caja de Noia | Caja en grados (lon/lat). Debe contener todo el estuario, desde la bocana hasta donde deja de llegar la marea. |
| `target_scenes` | `130` | Escenas utilizables que se buscan: menos del 10 % de nubes en la zona de transición (regla de producción). |
| `oldest_year` | `2017` | Año más antiguo al que se llega bajando año a año desde el actual. |
| `stores_root` | `'data/stores'` | Carpeta de los almacenes: `<stores_root>/<site>/<año>.zarr`. |
| `plan_only` | `True` | `True`: solo consulta el catálogo y estima créditos, no descarga nada. |
| `credit_cap` | `0.0` | Tope de créditos de toda la campaña (todos los estuarios bajo `stores_root` comparten un libro). |
| `account` | `''` | Cuenta de openEO que debe estar abierta; `''` toma `$MAREA_OPENEO_ACCOUNT`. |
| `max_wait_h` | `6.0` | Horas de espera máxima por un trabajo de openEO. |
| `keep_netcdf` | `False` | Guarda o borra el netCDF que envía openEO una vez verificado su almacén. |

### `notebooks/02_marea_map.ipynb`: mapa

| Parámetro | Valor por defecto | Qué controla |
|---|---|---|
| `site` | `'san_vicente'` | Nombre corto: la carpeta de sus almacenes y la de su mapa. |
| `west`, `south`, `east`, `north` | caja de San Vicente | Caja en grados (lon/lat); el modelo de marea se lee en su centro. |
| `mouth_side` | `'any'` | Bordes de la caja que dan al mar (`'north'`, `'south'`, `'west'`, `'east'`, unidos con `+`, o `'any'`). Fija dónde se busca la bocana. |
| `stores_root` | `'data/stores'` | Carpeta de los almacenes Zarr (y de `<site>/overpass_times.json`). |
| `maps_root` | `'data/maps'` | Los productos van a `<maps_root>/<site>/`. |
| `tide_model_dir` | `'data/tide_models'` | Carpeta que contiene `EOT20/`. |
| `gauges_dir` | `'data/gauges'` | Copia local de los registros IOC (`ioc_<código>_<inicio>_<fin>.json` e `ioc_stations.json`). Nunca se descarga nada desde el cuaderno. |
| `gauge` | `''` | Código IOC del mareógrafo de la bocana (por ejemplo `'san2'`); `''` usa solo EOT20. |
| `min_scenes` | `40` | Mínimo de escenas utilizables con nivel de marea para seguir. |
| `max_delay_min` | `180` | Retardo máximo del banco de mareas (min); 300 en estuarios muy largos. |
| `threads` | `3` | Hilos de las librerías numéricas. Con 3 se reproducen bit a bit los mapas de producción. |
| `datum_rule` | `''` | `''` se salta la sección 17; `'spain'` calcula la constante C de las alturas sobre el NMMA (solo estuarios españoles; necesita el registro del mareógrafo en `gauges_dir`). |
| `datum_proxy_gauge` | `'fer2'` | Mareógrafo cuyo nivel no mareal se usa para C cuando `gauge` es `''` (regla de Villaviciosa). |
