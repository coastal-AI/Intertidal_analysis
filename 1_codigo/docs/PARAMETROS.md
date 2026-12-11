# Parámetros de MAREA

Este documento recoge **todos los valores fijos del método**: los que no cambian de un estuario a otro y que definen
qué es MAREA. Para cada uno: su valor, su unidad, dónde se fija en el código de esta carpeta, qué controla y qué pasa si
se cambia. La explicación de cada paso está en [`METODO.md`](METODO.md), y el recorrido del código en
[`MAPA_DEL_CODIGO.md`](MAPA_DEL_CODIGO.md).

Convenciones:

* los valores van como en el código, con punto decimal;
* «dónde» da el fichero de `1_codigo/` y la función, la constante o la clave donde se fija (sin números de línea, que
  cambian al editar). «Cuaderno 02, §6» quiere decir la sección 6 de `notebooks/02_marea_map.ipynb`;
* cambiar cualquiera de estos valores cambia los resultados: los mapas hechos antes dejan de ser comparables, y en una
  validación registrada hay que registrar el cambio antes de calcular.

---

## 1. Datos y cribado de escenas

| parámetro | valor | unidad | dónde | qué controla | si cambia |
|---|---|---|---|---|---|
| bandas | B03, B08, SCL | – | `pyintertidal/download/jobs.py` (`BANDS`); `pyintertidal/zarr_cube.py` (`BANDS`) | verde, infrarrojo cercano y clasificación de escena, a 10 m | otras bandas exigen otro índice de agua y otro método |
| umbral de agua | `0.0` | NDWI | cuaderno 02, §5 (`ndwi_threshold`), que lo pasa a `stability.reference_and_clouds`; `marea.extract` (`> 0`) | mojado = NDWI > 0, en el cribado y en las miradas | todo el método cambia de lectura; las validaciones comparan todos los métodos en 0 |
| denominador mínimo del NDWI para mojado/seco | `1` | reflectancia × 10 000 | `marea.extract`, primera pasada (`np.maximum(green + nir, 1)`) | evita dividir por 0; una mirada muy oscura solo es mojada si B03 > B08 | ninguno práctico |
| clases de mirada despejada | `(4, 5, 6, 7)` | clase SCL | `marea.py` (`CLEAR`) | qué píxeles cuentan como mirada en la frecuencia de agua, el retardo y la cota | más clases meten miradas con nubes o sombras; menos, menos miradas |
| clases malas | `(3, 8, 9, 10)` | clase SCL | `water.py` (`BAD_CLASSES`) | qué cuenta como nube o sombra en el cribado | cambia qué escenas entran |
| clases que votan en el mapa de referencia | `(4, 5, 6, 12)` | clase SCL | `water.py` (`CLEAR_CLASSES`) | qué píxeles votan agua o tierra estable; la 7 no vota y la 12 no existe en el SCL estándar | cambia la zona de transición |
| nubosidad máxima de una escena limpia | `0.05` | fracción del marco | `stability.reference_and_clouds` (`clean_scene_max_bad`), pasado en el cuaderno 02, §6 | qué escenas votan en el mapa de referencia, y cuáles se aceptan por el marco entero | más alto: votan escenas con nubes; más bajo: menos votos |
| acuerdo para agua o tierra estable | `0.95` | fracción de votos | `stability.reference_and_clouds` (`stable_threshold`) | dónde empieza la zona de transición | más bajo: zona de transición más estrecha |
| ensanche de la zona de transición | `10` | píxeles | `stability.reference_and_clouds` (`transition_buffer_px`) | margen alrededor de la zona de transición | más ancho: el cribado mira más terreno alrededor de la ría |
| nubosidad máxima en la zona de transición | `0.10` | fracción | `stability.filter_dates` (`cloud_threshold`), pasado en el cuaderno 02, §6 | escenas aceptadas aunque el marco tenga nubes | más alto: más escenas y más miradas dudosas |
| hora de cada escena | inicio de la toma en el nombre del producto, UTC; si un día tiene varios productos, la del primero que devuelve el catálogo | – | `overpass.get_overpass_times` (la llama la descarga, `download/jobs.update_overpass`); `overpass.load_overpass` la lee en el cuaderno 02, §9 | el instante en que se lee la marea | una hora equivocada da un nivel equivocado (hasta 1.3 cm por minuto) |
| correcciones de horas conocidas | las de `configs/overpass_corrections.json` | – | `overpass.load_overpass` (`CORRECTIONS`) | escenas con la hora mal en el catálogo | – |

## 2. Píxeles intermareales y registro

| parámetro | valor | unidad | dónde | qué controla | si cambia |
|---|---|---|---|---|---|
| miradas mínimas para la frecuencia de agua | `> 30` | miradas despejadas | `marea.extract` | qué píxeles tienen frecuencia de agua | más bajo: más píxeles con frecuencias ruidosas |
| intervalo intermareal | `0.10 < frecuencia < 0.90` | fracción | `marea.extract` | qué píxeles reciben cota | más ancho: entran bordes de mar y de tierra |
| mar permanente | `frecuencia >= 0.90` | fracción | `marea.extract` | la bocana y el camino del agua | cambia la bocana y las distancias |
| escenas para la frecuencia | todas las del cubo, antes del cribado | – | `marea.extract` | el recuento de miradas y la máscara | con solo las cribadas cambia la máscara |
| píxeles intermareales mínimos | `3000` | píxeles | `marea.reconstruct` (el cuaderno 02 no lo comprueba) | rechaza estuarios demasiado pequeños | – |
| escenas mínimas del registro | `40` en el cuaderno y en todas las producciones; `80` por defecto en las funciones | escenas | parámetro `min_scenes` del cuaderno 02; `marea.record_arrays`, `marea.reconstruct` | rechaza registros cortos | más bajo: retardos y cotas con menos miradas |

## 3. Marea en la bocana

| parámetro | valor | unidad | dónde | qué controla | si cambia |
|---|---|---|---|---|---|
| modelo de marea | `EOT20` | – | cuaderno 02, §8 (`boundary.PyTMDBoundary('EOT20', ...)`) | la marea de la bocana | otro modelo da otra marea y otro cero |
| punto del modelo | centro de la caja del estuario | – | `boundary.box_centre`, cuaderno 02, §3 | dónde se lee la marea | un punto más hacia el mar o más hacia dentro cambia la fase del tramo 0 |
| extrapolación del modelo | `extrapolate=True`, `cutoff=inf` | – | `boundary.PyTMDBoundary.levels` | si el punto cae en tierra, se toma el mar más próximo sin límite | con límite, un punto en tierra no tendría marea |
| hueco máximo de un mareógrafo | `1h` | horas | `boundary.GaugeBoundary` (`max_gap`) | fuera de 1 h de una medida el mareógrafo no cuenta (consenso = EOT20 solo) | más largo: interpola sobre huecos |
| medidas mínimas de un mareógrafo | `1000` | medidas | cuaderno 02, §8 | un mareógrafo con menos no entra | – |
| cero del mareógrafo | su mediana en el periodo | m | cuaderno 02, §8 (`gauge_level - gauge_median`) | pone el mareógrafo en el mismo cero que EOT20 | cambia el cero de las cotas |
| consenso | media de EOT20 y del mareógrafo donde hay dato | – | `boundary.EnsembleBoundary.levels` | la marea de la bocana con mareógrafo | – |
| ganancia de la marea | `1` (no se ajusta) | – | `tide_estimators.m2a_rasch` (solo ajusta retardos) | solo se estima la fase (teorema afín) | ajustarla no tiene sentido: no es medible con estas imágenes |

## 4. Bocana, distancia y tramos

| parámetro | valor | unidad | dónde | qué controla | si cambia |
|---|---|---|---|---|---|
| lados de la bocana | `'any'` por defecto | – | parámetro `mouth_side` del cuaderno 02; `geometry.mouth_seeds` | qué bordes del marco son mar abierto | hay que limitarlo cuando el estuario sale del marco por otro lado |
| vecindad del camino del agua | 8 vecinos, diagonal √2 | – | `geometry.along_distance` (`fully_connected=True`) | la distancia por el agua | con 4 vecinos las distancias crecen |
| tamaño del píxel | `10.0` | m | cuaderno 02, §4 (`pixel_m`, leído de la rejilla del cubo) | pasa píxeles a metros | debe ser el de los datos |
| píxeles con distancia mínimos para estimar retardo | `> 5000` | píxeles | `marea.fit_section_delays` | si hay menos, un solo tramo con retardo 0 | – |
| longitud del tramo | `3.0` | km | `band_km` en el cuaderno 02, §12-13; `tide_estimators.make_bands_fixed` (`length_km`) | cuántos retardos se estiman | más corto: más tramos, cada uno con menos píxeles y menos decidido |
| píxeles mínimos por tramo | `500` | píxeles | `min_px_band` en el cuaderno 02, §12; `tide_estimators.make_bands_fixed` (`min_px`) | cuándo un tramo se une al siguiente | – |
| tramo 0 | retardo `0` | min | `tide_estimators.m2a_rasch` (`unpack`) | el ancla en la bocana | – |

## 5. Retardo por tramo

| parámetro | valor | unidad | dónde | qué controla | si cambia |
|---|---|---|---|---|---|
| banco de retardos | `-45` a `180` cada `15` (16 series) | min | `marea.BANK_TAUS`; `marea.delay_taus(max_delay_min)` | los retardos que se pueden representar; fuera se queda en el extremo sin avisar | para estuarios muy largos hay que ampliarlo: parámetro `max_delay_min = 300` (lo usó el test de estuarios largos) |
| límites del retardo | `(-45, 180)` | min | `marea.TAU_BOUNDS`; el cuaderno 02, §12 pasa los extremos del banco | cada incremento entre tramos va de 0 al límite superior | – |
| retardos monótonos | incrementos ≥ 0 | – | `tide_estimators.m2a_rasch` (límites del optimizador) | el retardo no baja tierra adentro | sin monotonía, tramos ruidosos dan retardos que suben y bajan |
| retardos negativos | se ponen a `0`, tramo a tramo | min | `marea.fit_section_delays` (`tau_used_min`) | causalidad: la marea no llega antes que a la bocana | – |
| anchuras perfiladas | `[0.06, 0.1, 0.15, 0.22, 0.32, 0.45]` | m | `configs/m2.yaml` (`sigma_perfil_m`) | la mejor anchura de cada píxel en cada retardo candidato | con una sola anchura, el desajuste de escala se cuela en el retardo |
| cotas perfiladas | `60` niveles, de la marea mínima − 0.3 a la máxima + 0.3 | m | `configs/m2.yaml` (`z_puntos`); `tide_estimators.m2a_rasch` (`z_grid`) | la mejor cota de cada píxel en cada retardo candidato | menos niveles: pasos de cota más gruesos |
| anchura de reserva | `0.20` | m | `configs/m2.yaml` (`sigma0_m`) | solo si no se perfila la anchura; en MAREA no se usa | – |
| píxeles por tramo en el ajuste | `1200` | píxeles | `configs/m2.yaml` (`max_px_banda.m2a`) | tamaño de la muestra $Q_k$ | más: más lento y algo más estable |
| miradas mínimas de un píxel en la verosimilitud | `6` | miradas | `tide_estimators._band_nll`, `m2a_rasch` (`min_looks`) | qué píxeles puntúan | – |
| píxeles mínimos de un tramo en la puntuación | `50` | píxeles | `tide_estimators.m2a_rasch` (`objective`) | tramos casi vacíos no puntúan | – |
| recorte de la probabilidad | `[1e-4, 1 - 1e-4]` | – | `tide_estimators._band_nll` | ninguna mirada cuesta infinito | más cerca de 0 y 1: las miradas contradictorias pesan más |
| optimizador | L-BFGS-B desde 0, `maxiter=60`, `eps=1e-3` | iteraciones; h | `tide_estimators.m2a_rasch` | la búsqueda de los incrementos (en horas) | – |
| remuestreos bootstrap | `30` | remuestreos | `n_boot` en el cuaderno 02, §12; `marea.fit_section_delays` | el intervalo del 95 % de cada retardo | más: intervalo más estable y más tiempo |
| píxeles por tramo en el bootstrap | `600` | píxeles | `marea.fit_section_delays` | la muestra de cada remuestreo | – |
| percentiles del intervalo | `2.5` y `97.5` | % | `marea.fit_section_delays` | el intervalo del 95 % | – |

## 6. Retardo de cada píxel

| parámetro | valor | unidad | dónde | qué controla | si cambia |
|---|---|---|---|---|---|
| desviación del suavizado | `3.0` (= longitud del tramo) | km | `marea.pixel_delays` (`band_km`); `tide_estimators.smooth_lag_profile` (`bandwidth_km`) | cuánto se mezclan los retardos de tramos vecinos | más ancho: rebaja más el tramo interior |
| ancla | `(0 km, 0 min)` | – | `tide_estimators.smooth_lag_profile` | el retardo vale 0 en la bocana | – |
| redondeo | al minuto | min | `marea.pixel_delays` | los niveles de cada píxel se leen en minutos enteros | – |
| píxeles sin camino de agua | retardo `0` | min | `marea.pixel_delays` | píxeles aislados usan la marea de la bocana | – |

## 7. Inversión de la cota (V0)

| parámetro | valor | unidad | dónde | qué controla | si cambia |
|---|---|---|---|---|---|
| rejilla de cotas | `50` niveles entre la marea mínima y máxima **sin retardo** del registro | m | `marea.invert_series` (`mu_points`); `lo`, `hi` en el cuaderno 02, §12 (`level_low`, `level_high`) | la resolución de $z$ y su intervalo posible | más niveles: pasos más finos; un intervalo distinto cambia qué cotas son posibles |
| rejilla de anchuras | `(0.03, 0.06, 0.1, 0.15, 0.22, 0.32, 0.45, 0.65)` | m | `marea.SG_GRID` | los 8 valores posibles de $\sigma$ | cambia la anchura y algo la cota |
| miradas mínimas | `8` | miradas despejadas | `marea.invert_series` (`min_obs`) | píxeles con pocas miradas quedan sin cota | más bajo: más píxeles y más ruido |
| salto mínimo | `0.15` (estricto) | NDWI | `marea.invert_series` (`min_b`) | rechaza curvas casi planas | más bajo: entran píxeles sin paso claro de seco a mojado |
| salto máximo | `2.5` (estricto) | NDWI | `marea.invert_series` (`max_b`) | rechaza saltos imposibles | – |
| nivel seco máximo | `2.5` en valor absoluto (estricto) | NDWI | `marea.invert_series` (`max_a`) | rechaza niveles secos imposibles | – |
| determinante mínimo | `1e-9` | – | `elevation._fit_block` | evita pares $(z, \sigma)$ sin solución | – |
| regla de calidad | `3` en producción (`marea.QUALITY_MIN_BRACKET`, la que pasa el cuaderno 02, §14); `0` por defecto en `invert_series` y en las validaciones | miradas | `marea.invert_series` (`min_bracket`), `marea.invert_with_delays` | miradas mínimas por debajo y por encima de la cota | 0: más píxeles, algunos con la cota clavada en un borde |
| bloque de píxeles | `4000` | píxeles | `marea.invert_series` (`chunk`) | solo memoria; no cambia resultados | – |
| NDWI no definido en una mirada despejada | entra como `0` | NDWI | `marea.record_arrays` | cómo cuentan esas miradas en el retardo (secas) y en la cota | – |

## 8. Lectura MAREA-0

| parámetro | valor | unidad | dónde | qué controla | si cambia |
|---|---|---|---|---|---|
| nivel de lectura | NDWI = `0` | NDWI | `marea.reading_at_ndwi_zero` | $z_0 = z + \sigma \Phi^{-1}(-a/b)$ | otro nivel da otra cota |
| condición de existencia | `0 < -a/b < 1` (la curva cruza 0), y las guardas de V0 | – | `marea.reading_at_ndwi_zero` | sin cruce, sin valor | – |

## 9. Limpieza de la máscara

| parámetro | valor | unidad | dónde | qué controla | si cambia |
|---|---|---|---|---|---|
| ventana de la mediana | `3` | píxeles de lado | `masks.py` (`K`) | qué grumos se quitan | más grande: quita también canales estrechos |
| pasadas | `1` | – | `masks.py` (`PASSES`) | – | – |
| borde | `reflect` | – | `masks.py` (`EDGE`) | fuera del marco, la imagen reflejada | – |
| mar abierto | apertura con disco de radio `10` | píxeles | `masks.RIA` (`family='opening'`, `param=10`) | qué agua es mar y cuál es la ría | – |
| base de conexión | máscara original (`M`) | – | `masks.RIA` (`base='M'`) | qué píxeles pueden unir trozos | – |
| unión de trozos cercanos | `3` | píxeles | `masks.RIA` (`gap`) | trozos cortados por un puente siguen en la ría | – |
| la ría toca el mar | `True` | – | `masks.RIA` (`mouth`) | la ría elegida debe tocar el mar abierto | – |
| vecindad | 8 vecinos | – | `masks.CONN8` | qué píxeles forman un trozo | – |

## 10. Alturas en NMMA

| parámetro | valor | unidad | dónde | qué controla | si cambia |
|---|---|---|---|---|---|
| cero de los mareógrafos en NMMA | Bilbao 3 `-2.063`; Ferrol 2 `-1.880`; Santander 2 `-2.558` (cero efectivo) | m | `datum.Z0` | el enlace con NMMA; las fuentes están en la cabecera de `datum.py` | – |
| nivel medio de 2011 en NMMA; media de 2011 de Ferrol 2 | `0.288`; `2.161` | m | `datum.py` (`MSL2011_NMMA`, `FER2_MSL2011`); `datum.villaviciosa_zero` | $C$ donde la marea es EOT20 solo | – |
| media de 25 horas | ±`745` min, cada `5` min | min | `datum.py` (`HALF_MIN`, `STEP_MIN`); `datum.mean_25h` | el nivel no mareal $D_k$ | – |
| datos mínimos de la media | `0.8` | fracción | `datum.mean_25h` | escenas sin datos suficientes no cuentan | – |
| incertidumbre de $C$ (1σ) | `0.042` a `0.055` | m | `datum.UNCERTAINTY` | el error de la conversión, tomado por analogía con una verdad | – |
| bootstrap del intervalo de $C$ | `20000` remuestreos, semilla `20261123` | – | cuaderno 02, §17 | el intervalo del 95 % de $C$ | – |

## 11. Semillas

| parámetro | valor | dónde | qué controla |
|---|---|---|---|
| semilla base | `20260819` | `configs/m2.yaml` (`seed`) | todo lo aleatorio del retardo |
| muestra de píxeles del ajuste | semilla base `+ 31` | `marea.fit_section_delays` | $Q_k$ |
| remuestreos de escenas del bootstrap | semilla base | `marea.fit_section_delays`; `tide_estimators.bootstrap_lags` | qué escenas entran en cada remuestreo |
| muestra de píxeles de cada remuestreo $b$ | semilla base `+ 100 + b` | `tide_estimators.bootstrap_lags` | $Q_k$ de cada remuestreo |
| curva hipsométrica | `20260820` (`seed` por defecto de `hypsometry.curve_with_uncertainty`) | `pyintertidal/hypsometry.py` | la banda de incertidumbre del área; la misma función fija `80` niveles (`n_bins`) y `30` mapas perturbados (`n_draws`) |

Con las mismas semillas y los mismos datos, los retardos salen idénticos.

## 12. `configs/m2.yaml`

El fichero tiene solo las cinco claves que lee el código (con `marea.load_delay_settings`): `seed`, `sigma0_m`,
`sigma_perfil_m`, `z_puntos` y `max_px_banda.m2a`. Los nombres son los originales, para que los registros antiguos
sigan coincidiendo. El fichero del repositorio de trabajo tenía además claves del desarrollo que ya no se usaban
(`epoca_min`, `n_bandas`, `sd_nivel_m`, `taus_banco_min`, `tau_malla_min`, `alpha_limites`, `tau_limites_min`,
`m2c_min_cobertura`, `plantado`, `puerta`, `datos` y las muestras `m2b` y `m2d`); si aparecen en un registro antiguo,
no afectan a ningún mapa.

---

## Parámetros de los cuadernos

Son los de la primera celda de cada cuaderno (etiqueta `parameters`). `scripts/run_campaign.py` los cambia para cada
estuario: el nombre y la caja salen de la lista de estuarios, y el resto se fija con `--set nombre=valor`. Ninguna celda
posterior los reasigna. Las rutas relativas se leen desde `1_codigo/`.

Con `run_campaign.py`, `stores_root`, `maps_root`, `plan_only` y `credit_cap` salen de sus opciones (`--stores-root`,
`--maps-root`, `--download`, `--cap`) y pisan lo que diga la lista de estuarios; `account` llega siempre como `''`
(la cuenta va en `$MAREA_OPENEO_ACCOUNT`). Solo `--set` pisa esas opciones (véase `CAMPANA.md`, §4).

### `notebooks/01_download_site.ipynb`: descarga

| Parámetro | Valor por defecto | Qué controla |
|---|---|---|
| `site` | `'noia'` | Nombre corto del estuario: su carpeta de almacenes y el título de sus trabajos de openEO (minúsculas, dígitos y `_`). |
| `west`, `south`, `east`, `north` | caja de Noia | Caja en grados (lon/lat). Debe contener todo el estuario, desde la bocana hasta donde deja de llegar la marea. |
| `target_scenes` | `130` | Escenas útiles que se buscan (las que pasan el cribado de producción de la sección 1). La función `count_usable` del cuaderno repite a mano los valores del cribado (0.05, 0.95, 10 píxeles, 10 %): si cambian en el cuaderno 02, hay que cambiarlos también aquí. |
| `oldest_year` | `2017` | Año más antiguo al que se llega bajando año a año desde el actual. |
| `stores_root` | `'data/stores'` | Carpeta de los almacenes: `<stores_root>/<site>/<año>.zarr`. |
| `plan_only` | `True` | `True`: solo consulta el catálogo y estima créditos, no descarga nada. |
| `credit_cap` | `0.0` | Tope de créditos de toda la campaña (todos los estuarios bajo `stores_root` comparten un libro). |
| `account` | `''` | Cuenta de openEO que debe estar abierta; `''` toma `$MAREA_OPENEO_ACCOUNT`. Con `run_campaign.py` es siempre `''`. |
| `max_wait_h` | `6.0` | Horas de espera máxima por un trabajo de openEO. Los reintentos de arranque y la espera del trabajo llevan cada uno su reloj, así que en el peor caso un trabajo puede ocupar hasta 2 × `max_wait_h`. |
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
| `min_scenes` | `40` | Mínimo de escenas útiles con nivel de marea para seguir. |
| `max_delay_min` | `180` | Retardo máximo del banco de mareas (min); 300 en estuarios muy largos. |
| `threads` | `3` | Hilos de las librerías numéricas. Con 3 se reproducen bit a bit los mapas de producción. |
| `datum_rule` | `''` | `''` se salta la sección 17; `'spain'` calcula la constante C de las alturas sobre el NMMA (solo estuarios españoles; necesita el registro del mareógrafo en `gauges_dir`). |
| `datum_proxy_gauge` | `'fer2'` | Mareógrafo cuyo nivel no mareal se usa para C cuando `gauge` es `''` (regla de Villaviciosa). |
