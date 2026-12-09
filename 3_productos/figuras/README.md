# Figuras clave (datos reales)

Copias de figuras de los informes y de las producciones. Todas dibujan datos reales; ninguna
contiene datos RTK. Las cotas de validación se comparan con el LiDAR PNOA del CNIG (CC BY 4.0).

| archivo | qué muestra | de dónde sale |
|---|---|---|
| `01_umbral_cero_orden_metodos.png` | RMSE y SD de los once métodos leídos todos en NDWI = 0, en los píxeles comunes, en las cuatro verdades del Cantábrico. | enmienda 27; tablas `../tablas/umbral_cero_2026-11-22/` |
| `02_umbral_cero_sesgo_por_metodo.png` | Sesgo mediano de cada método con su lectura propia (hueco) y en NDWI = 0 (lleno). | enmienda 27 |
| `03_cuatro_metodos_orden.png` | Lo mismo que la 01 para los cuatro métodos MAREA, NIDEM, DEA y CXR en sus píxeles comunes. | enmienda 27 bis; `../tablas/umbral_cero_4m_2026-11-23/` |
| `04_cuatro_metodos_sesgo.png` | Lo mismo que la 02 para los cuatro métodos. | enmienda 27 bis |
| `05_sesgo_metodos_frente_lidar.pdf` | Sesgo mediano frente al LiDAR de NIDEM, DEA, MAREA y CXR en cada verdad. | informe `sesgo_2026-11-21`; `../tablas/sesgo_2026-11-21/` |
| `06_sesgo_profundidad_deteccion.pdf` | Profundidad de agua a la que el satélite ve el fondo mojado, por verdad. | informe `sesgo_2026-11-21` (enmienda 24) |
| `07_lectura_agua_profundidad.png` | Curvas de detección del agua frente a la profundidad según el LiDAR (d50 por fase de marea). | enmienda 24, parte a |
| `08_estuarios_largos_delta_rmse.png` | Diferencia de RMSE de MAREA-0 frente a NIDEM, DEA, CXR y MAREA-0 sin retardo, por tramo, en los seis estuarios largos. | enmienda 28; `../tablas/benchmark_largos_2026-12-04/` |
| `09_produccion_mundaka.png` | Producción de Mundaka 2022-2026: cota MAREA, retardo por tramo e hipsometría. | `../mapas/mundaka/nativo/` |
| `10_produccion_villaviciosa.png` | Producción de Villaviciosa 2023-2025: cota, retardo por tramo e hipsometría. | `../mapas/villaviciosa/nativo/` |
| `11_control_santona.png` | Control de la producción de Santoña: cota, máscara depurada, retardo, distancia, agua y retardo por tramo. | `../mapas/santona/nativo/` |
| `12_control_ortigueira.png` | Control de la producción de Ortigueira (mismos paneles). | `../mapas/ortigueira/nativo/` |
| `13_control_santander.png` | Control de la producción de Santander (mismos paneles). | `../mapas/santander/nativo/` |

Licencia: CC BY 4.0, salvo las figuras 09, 11, 12 y 13, que dibujan productos con frontera de
marea del mareógrafo IOC (CC BY-NC 4.0).
