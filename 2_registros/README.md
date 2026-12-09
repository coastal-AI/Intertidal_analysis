# 2_registros: los registros del proyecto MAREA

Esta carpeta guarda lo que se decidió, se registró antes de calcular y se ejecutó, para que cada mapa y cada cifra se puedan rastrear. El código está en [../1_codigo/](../1_codigo/) y los productos en [../3_productos/](../3_productos/).

| Fichero o carpeta | Qué contiene |
|---|---|
| [decisiones.md](decisiones.md) | Registro de decisiones, con las decisiones abiertas y las tareas pendientes al cierre |
| [protocolos/](protocolos/) | Copias literales de los preregistros y sus enmiendas (en inglés, como se escribieron) |
| [historia/](historia/) | El mapa de las líneas de investigación y el diario de agosto (en inglés) |
| [ejecuciones/descargas_y_creditos.md](ejecuciones/descargas_y_creditos.md) | Cada campaña de descarga: sitios, años, créditos estimados y reales |
| [ejecuciones/producciones.md](ejecuciones/producciones.md) | Cada producción de mapas: código, fechas, tiempos y dónde están sus productos |
| [ejecuciones/reproduccion_san_vicente.md](ejecuciones/reproduccion_san_vicente.md) | La reproducción de un mapa de producción con el código del traspaso |

Rutas como `notebooks/...`, `results/...` o `reports/...` dentro de los registros son del repositorio anterior (`Intertidal_analysis`). Los módulos de [../1_codigo/pyintertidal/](../1_codigo/pyintertidal/) conservan los nombres antiguos (`marea.py`, `tide_estimators.py`, `elevation.py`, `stability.py`, `overpass.py`, ...), así que una función citada en un registro se encuentra con el mismo nombre.

## Cronología

Cada fila enlaza el registro, el código que lo aplica hoy y sus productos. «—» indica que no hay código o producto en el traspaso (por ejemplo, el código de validación, que se incorporará más adelante).

| Fecha (2026) | Hecho | Registro | Código en 1_codigo | Productos en 3_productos |
|---|---|---|---|---|
| 18 ago | Se adopta el plan v4; registro de la partición reservada; sellos 1-8; puertas M0 y M1 | [historia/PHASE_LOG.md](historia/PHASE_LOG.md) | [pyintertidal/marea.py](../1_codigo/pyintertidal/marea.py), [elevation.py](../1_codigo/pyintertidal/elevation.py) | — |
| 19-20 ago | Veredictos M2-M4, B5-B7, P4-P6; sello 9 | [historia/PHASE_LOG.md](historia/PHASE_LOG.md) | — | — |
| 21 ago | Los puntos reservados se abren una vez y queda anotado | [historia/PHASE_LOG.md](historia/PHASE_LOG.md) | — | — |
| 26-28 ago | Veredictos P9-P13 | [historia/PHASE_LOG.md](historia/PHASE_LOG.md) | — | — |
| 9 sep | Mapa de las líneas de investigación | [historia/INVESTIGATION_MAP.md](historia/INVESTIGATION_MAP.md) | — | — |
| 7-8 oct | Regla de criba de escenas («transition»); comparación controlada | [decisiones.md](decisiones.md) | [pyintertidal/stability.py](../1_codigo/pyintertidal/stability.py) | — |
| 9-15 oct | Especificación de la validación v2 | [decisiones.md](decisiones.md) | — | — |
| 27-29 oct | Variantes de MAREA preregistradas y su adenda | [protocolos/variants_preregistered_2026-10-27.md](protocolos/variants_preregistered_2026-10-27.md), [protocolos/variants_addendum_2026-10-28.md](protocolos/variants_addendum_2026-10-28.md) | — (variantes no adoptadas) | — |
| 29 oct | Diseño de la validación v3 en rías cantábricas | [protocolos/validation_v3_cantabrian_2026-10-29.md](protocolos/validation_v3_cantabrian_2026-10-29.md) | — | [mascaras/](../3_productos/mascaras/) |
| 1 nov | Cubos v3 descargados (305 créditos) | [ejecuciones/descargas_y_creditos.md](ejecuciones/descargas_y_creditos.md) | [pyintertidal/download/](../1_codigo/pyintertidal/download/) | — |
| 3-5 nov | Producción v3 de Eo, Foz y Mundaka | [ejecuciones/producciones.md](ejecuciones/producciones.md) | [notebooks/02_marea_map.ipynb](../1_codigo/notebooks/02_marea_map.ipynb) | [mapas/eo/](../3_productos/mapas/eo/), [mapas/foz/](../3_productos/mapas/foz/), [mapas/mundaka/](../3_productos/mapas/mundaka/), [mapas/villaviciosa/](../3_productos/mapas/villaviciosa/) |
| 9 nov | Corrección de las horas de paso; datum NMMA; preregistro del piloto Sentinel-1 | [protocolos/validation_v3_cantabrian_2026-10-29.md](protocolos/validation_v3_cantabrian_2026-10-29.md), [protocolos/s1_pilot_mundaka_2026-11-09.md](protocolos/s1_pilot_mundaka_2026-11-09.md) | [pyintertidal/overpass.py](../1_codigo/pyintertidal/overpass.py); alturas NMMA en el cuaderno 02 | — |
| 10-13 nov | Enmiendas 1-18; el piloto Sentinel-1 se rechaza (11 nov) | [protocolos/v3_index_transition_and_coverage_2026-11-10.md](protocolos/v3_index_transition_and_coverage_2026-11-10.md), [protocolos/s1_pilot_mundaka_2026-11-09.md](protocolos/s1_pilot_mundaka_2026-11-09.md) | — | — |
| 16 nov | Enmiendas 19-21 (dominio de validación, cinco métodos, datum) | [protocolos/v3_index_transition_and_coverage_2026-11-10.md](protocolos/v3_index_transition_and_coverage_2026-11-10.md) | — | [mascaras/](../3_productos/mascaras/) |
| 17 nov | Informe de cinco métodos | [decisiones.md](decisiones.md) | — | [informes/cinco_metodos_2026-11-17.pdf](../3_productos/informes/cinco_metodos_2026-11-17.pdf), [tablas/cinco_metodos_2026-11-17/](../3_productos/tablas/cinco_metodos_2026-11-17/) |
| 18-19 nov | Enmienda 22 (ventana centrada en el vuelo); 23 (plan de Fer, sin ejecución final); 24 (lectura del agua); 26 registrada | [protocolos/v3_index_transition_and_coverage_2026-11-10.md](protocolos/v3_index_transition_and_coverage_2026-11-10.md) | — | — |
| 20-21 nov | Enmienda 26 ejecutada: origen del sesgo | [protocolos/v3_index_transition_and_coverage_2026-11-10.md](protocolos/v3_index_transition_and_coverage_2026-11-10.md) | — | [informes/sesgo_2026-11-21.pdf](../3_productos/informes/sesgo_2026-11-21.pdf), [tablas/sesgo_2026-11-21/](../3_productos/tablas/sesgo_2026-11-21/) |
| 22 nov | Zarr de 9 bandas de las cuatro rías (714 + 463 créditos); enmiendas 25, 27 y 27 bis | [ejecuciones/descargas_y_creditos.md](ejecuciones/descargas_y_creditos.md), [protocolos/v3_index_transition_and_coverage_2026-11-10.md](protocolos/v3_index_transition_and_coverage_2026-11-10.md) | [pyintertidal/zarr_cube.py](../1_codigo/pyintertidal/zarr_cube.py), [pyintertidal/download/to_zarr.py](../1_codigo/pyintertidal/download/to_zarr.py) | [informes/umbral_cero_2026-11-22.pdf](../3_productos/informes/umbral_cero_2026-11-22.pdf), [informes/umbral_cero_4m_2026-11-23.pdf](../3_productos/informes/umbral_cero_4m_2026-11-23.pdf), [tablas/umbral_cero_2026-11-22/](../3_productos/tablas/umbral_cero_2026-11-22/), [tablas/umbral_cero_4m_2026-11-23/](../3_productos/tablas/umbral_cero_4m_2026-11-23/) |
| 23-24 nov | Diez estuarios más: descarga (796 créditos) y producción; huecos del Eo | [ejecuciones/descargas_y_creditos.md](ejecuciones/descargas_y_creditos.md), [ejecuciones/producciones.md](ejecuciones/producciones.md) | [notebooks/02_marea_map.ipynb](../1_codigo/notebooks/02_marea_map.ipynb), [scripts/run_campaign.py](../1_codigo/scripts/run_campaign.py) | [mapas/](../3_productos/mapas/) (diez estuarios), [tablas/est10/](../3_productos/tablas/est10/) |
| 27-28 nov | Conversión de netCDF a Zarr; selección de los sitios internacionales | [ejecuciones/descargas_y_creditos.md](ejecuciones/descargas_y_creditos.md) | [pyintertidal/download/to_zarr.py](../1_codigo/pyintertidal/download/to_zarr.py) | — |
| 28 nov - 1 dic | Descargas internacionales (4 162,3 créditos) | [ejecuciones/descargas_y_creditos.md](ejecuciones/descargas_y_creditos.md) | [pyintertidal/download/plan.py](../1_codigo/pyintertidal/download/plan.py), [jobs.py](../1_codigo/pyintertidal/download/jobs.py), [credits.py](../1_codigo/pyintertidal/download/credits.py) | — |
| 29 nov - 1 dic | Puertas G1 y G2 en Foz 2016; ventanas internacionales con la regla de la enmienda 22 | [protocolos/intl_long_estuaries_benchmark_2026-12-02.md](protocolos/intl_long_estuaries_benchmark_2026-12-02.md) | — | — |
| 2 dic | Estudio internacional registrado; enmienda 28 apunta a él | [protocolos/intl_long_estuaries_benchmark_2026-12-02.md](protocolos/intl_long_estuaries_benchmark_2026-12-02.md), [protocolos/v3_index_transition_and_coverage_2026-11-10.md](protocolos/v3_index_transition_and_coverage_2026-11-10.md) | — | — |
| 3-7 dic | Producción, puntuación y post hoc internacionales; informe (4-5 dic) y valoración «¿Es publicable?» (6 dic) | [ejecuciones/producciones.md](ejecuciones/producciones.md), [decisiones.md](decisiones.md) | [docs/METODO.md](../1_codigo/docs/METODO.md) | [informes/benchmark_largos_2026-12-04.pdf](../3_productos/informes/benchmark_largos_2026-12-04.pdf), [informes/publicable_2026-12-06.pdf](../3_productos/informes/publicable_2026-12-06.pdf), [tablas/benchmark_largos_2026-12-04/](../3_productos/tablas/benchmark_largos_2026-12-04/), [figuras/](../3_productos/figuras/) |
| 7 dic | Campaña europea probada sin conexión (Noia, 143 escenas, 0 créditos) | [ejecuciones/descargas_y_creditos.md](ejecuciones/descargas_y_creditos.md) | [notebooks/01_download_site.ipynb](../1_codigo/notebooks/01_download_site.ipynb), [scripts/run_campaign.py](../1_codigo/scripts/run_campaign.py), [docs/CAMPANA.md](../1_codigo/docs/CAMPANA.md) | — |
| 9 dic | Rama `traspaso`: código, registros y productos | [decisiones.md](decisiones.md), [ejecuciones/reproduccion_san_vicente.md](ejecuciones/reproduccion_san_vicente.md) | [docs/METODO.md](../1_codigo/docs/METODO.md) | [mapas/san_vicente/](../3_productos/mapas/san_vicente/) |

## Copias literales y redacciones

Los ficheros de [protocolos/](protocolos/) e [historia/](historia/) son copias byte a byte de la copia canónica de cada registro, con sus finales de línea originales (el fichero [.gitattributes](.gitattributes) impide que git los cambie). Lo único cambiado son las redacciones de la lista de abajo: cada una sustituye el texto por `[omitido]`.

| Copia | Origen (repositorio anterior) | sha256 del origen | sha256 de la copia | Redacciones |
|---|---|---|---|---|
| protocolos/validation_v3_cantabrian_2026-10-29.md | commit 8defd3e | 8a9f9b076745… | 8a9f9b076745… (idéntica) | 0 |
| protocolos/v3_index_transition_and_coverage_2026-11-10.md | copia de trabajo sin commit (enmiendas 1-28; CRLF) | ed6af9be3536… | e039efeec5f2… | 21 |
| protocolos/intl_long_estuaries_benchmark_2026-12-02.md | copia de trabajo sin commit | ac9364f41030… | fc4bf79c453f… | 7 |
| protocolos/variants_preregistered_2026-10-27.md | commit 8defd3e | 556243cfcbdd… | idéntica | 0 |
| protocolos/variants_addendum_2026-10-28.md | commit 8defd3e | dcfa2b4b7bd6… | idéntica | 0 |
| protocolos/s1_pilot_mundaka_2026-11-09.md | commit 8defd3e | b7662e8e42d8… | idéntica | 0 |
| historia/INVESTIGATION_MAP.md | rama `main` pública (`origin/main`) | b3931c89142a… | idéntica | 0 |
| historia/PHASE_LOG.md | commit 8defd3e | 068f5f893de1… | 578390f86bef… | 1 |

**Huellas.** Las huellas sha256 que citan los registros (las de los bloques de las enmiendas 22 a 28 y la del documento internacional, ac9364f4…) se calcularon sobre los originales. Todas esas enmiendas tienen alguna redacción, así que sus huellas no se reproducen sobre estas copias; para verificarlas hay que usar el original del repositorio anterior. Los bloques sin redacciones (§1-§2, enmiendas 1-8 y 18-21) conservan sus bytes.

**Lista de redacciones.** Tipos: ruta absoluta de la máquina con los datos (incluye el nombre de usuario), ruta temporal de esa máquina (incluye el nombre de usuario), nombre de máquina, mención de un evento de difusión.

| Copia | Línea | Tipo |
|---|---|---|
| protocolos/v3_index_transition_and_coverage_2026-11-10.md | 289 | ruta absoluta |
| protocolos/v3_index_transition_and_coverage_2026-11-10.md | 675 | ruta temporal |
| protocolos/v3_index_transition_and_coverage_2026-11-10.md | 967 | nombre de máquina |
| protocolos/v3_index_transition_and_coverage_2026-11-10.md | 1072 | nombre de máquina |
| protocolos/v3_index_transition_and_coverage_2026-11-10.md | 1223 | nombre de máquina |
| protocolos/v3_index_transition_and_coverage_2026-11-10.md | 1252 | mención de un evento de difusión (con sus fechas) |
| protocolos/v3_index_transition_and_coverage_2026-11-10.md | 1480 | mención de un evento de difusión |
| protocolos/v3_index_transition_and_coverage_2026-11-10.md | 1493 | ruta temporal |
| protocolos/v3_index_transition_and_coverage_2026-11-10.md | 1502 | mención de un evento de difusión |
| protocolos/v3_index_transition_and_coverage_2026-11-10.md | 1603 | ruta temporal |
| protocolos/v3_index_transition_and_coverage_2026-11-10.md | 1619 | mención de un evento de difusión |
| protocolos/v3_index_transition_and_coverage_2026-11-10.md | 1665 | mención de un evento de difusión |
| protocolos/v3_index_transition_and_coverage_2026-11-10.md | 1691 | mención de un evento de difusión |
| protocolos/v3_index_transition_and_coverage_2026-11-10.md | 1704 | ruta temporal |
| protocolos/v3_index_transition_and_coverage_2026-11-10.md | 1715 | mención de un evento de difusión |
| protocolos/v3_index_transition_and_coverage_2026-11-10.md | 1813 | mención de un evento de difusión |
| protocolos/v3_index_transition_and_coverage_2026-11-10.md | 1827 | ruta temporal |
| protocolos/v3_index_transition_and_coverage_2026-11-10.md | 1861 | mención de un evento de difusión |
| protocolos/v3_index_transition_and_coverage_2026-11-10.md | 1912 | ruta temporal (dos veces) |
| protocolos/v3_index_transition_and_coverage_2026-11-10.md | 1932 | ruta absoluta |
| protocolos/intl_long_estuaries_benchmark_2026-12-02.md | 37 | ruta absoluta |
| protocolos/intl_long_estuaries_benchmark_2026-12-02.md | 43 | ruta absoluta |
| protocolos/intl_long_estuaries_benchmark_2026-12-02.md | 53 | ruta absoluta |
| protocolos/intl_long_estuaries_benchmark_2026-12-02.md | 69 | ruta absoluta |
| protocolos/intl_long_estuaries_benchmark_2026-12-02.md | 313 | ruta absoluta (tres veces) |
| historia/PHASE_LOG.md | 73 | mención de un evento de difusión |

En las rutas absolutas solo se sustituye la raíz; la parte relativa que sigue (por ejemplo `[omitido]/intl_truth/elbe/README.md`) se conserva. No se encontraron direcciones de correo, direcciones IP, claves ni tokens en ninguna de las copias.

**Lo que se deja sin cambiar.** Las copias conservan las frases que dicen dónde se ejecutó cada cuaderno; citan estadísticos resumidos frente a los puntos RTK de Villaviciosa (medianas y pendientes, nunca valores de puntos); `PHASE_LOG.md` cita métricas sobre los puntos reservados y, en la línea 49, un fragmento truncado de un identificador de trabajo de openEO, que no es una credencial.

**Lo que no se copia.** Los registros de créditos, los `STATUS` de cada campaña, los scripts de lanzamiento, las procedencias de cada ejecución y los cuadernos ejecutados contienen datos de cuentas, rutas y nombres de máquina en casi cada línea; no se copian aquí, y sus cifras están resumidas en [ejecuciones/](ejecuciones/). Siguen en el repositorio anterior y en la máquina con los datos.
