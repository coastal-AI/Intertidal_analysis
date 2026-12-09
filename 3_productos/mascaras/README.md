# Máscaras depuradas a mano

Las cuatro máscaras intermareales depuradas a mano que definen el dominio de validación Q de
la validación v3 del Cantábrico, y el ámbito asturiano del Eo. Son el dominio de las capas de
`../mapas/` en Eo, Foz, Mundaka y Villaviciosa.

| archivo | sitio y ventana | CRS | filas x columnas | píxeles Q (valor 1) |
|---|---|---|---|---|
| `villaviciosa_2020_n120_mascara_denoised.tif` | Villaviciosa 2020, n = 120 imágenes | EPSG:32630 | 915 x 915 | 29 613 |
| `eo_2020_n110_mascara_denoised.tif` | Eo 2020, n = 110 (120 no era alcanzable) | EPSG:32629 | 1576 x 927 | 62 041 |
| `foz_2016_n120_mascara_denoised.tif` | Foz 2016, n = 120 | EPSG:32629 | 848 x 705 | 31 417 |
| `urdaibai_2024_n120_mascara_denoised.tif` | Mundaka 2024 (clave `urdaibai_2024`), n = 120 | EPSG:32630 | 1504 x 898 | 38 823 |
| `eo_2020_asturias_extent.tif` | ámbito asturiano del Eo (enmienda 22): 1 dentro, 0 fuera | EPSG:32629 | 1576 x 927 | - |
| `Ambito_Asturias.zip` | polígono oficial del IGN del que sale ese ámbito, sin cambios | EPSG:4258 | - | - |
| `SHA256SUMS` | huellas sha256 de los seis ficheros (`sha256sum -c SHA256SUMS`) | | | |

## Qué son

- Cada máscara parte de la máscara intermareal de la ventana mayor (regla A: 0,10 <= f <= 0,90
  sobre toda la caja, con f = vistas mojadas / vistas claras) y se depuró a mano quitando el
  ruido de la frecuencia de agua. Se depuraron el 17 y el 18-11-2026 y se copiaron sin cambios.
- Valores (GeoTIFF uint8, píxel de 10 m, misma malla que el cubo de cada ventana y que el LiDAR a 10 m):
  `1` = intermareal (Q); `0` = no intermareal, incluido lo quitado a mano; `255` = ninguna vista
  clara en la ventana (nodata).
- Solo contienen la máscara: ningún valor de cota ni del LiDAR (comprobado: valores {0, 1, 255}).
- Lo quitado a mano respecto a la máscara exportada: Villaviciosa 186 px (0,62 %), Eo 1 233 px
  (1,95 %), Foz 963 px (2,97 %), Mundaka 2024 1 625 px (4,02 %; además 744 px sin vista clara
  pasaron a 0).
- Ámbito asturiano: el centro del píxel dentro del polígono `Ambito/3_Asturias_1_2020` del IGN
  (lote asturiano de la segunda cobertura PNOA-LiDAR), reproyectado a EPSG:32629. Q del Eo dentro
  del ámbito: 43 774 de 62 041 px (70,56 %); el resto es la orilla gallega.

## Código y registro

- Exportación de las máscaras sin depurar: cuaderno antiguo `notebooks/validation/v3_mask_export.ipynb`.
- Control de calidad y ámbito asturiano: el cuaderno antiguo de control de calidad de las máscaras
  (sus etiquetas GeoTIFF guardan la fuente, la regla, el cuaderno y el commit).
- Equivalente en `1_codigo/`: la sección 7 de `1_codigo/notebooks/02_marea_map.ipynb` (frecuencia de
  agua y píxeles intermareales) produce la máscara automática; la depuración a mano no es código.
- Registro: enmiendas 19, 22 y 23 de la validación v3 (ver `2_registros/README.md` y
  `2_registros/decisiones.md`).

## Licencia

Las máscaras: CC BY 4.0. `Ambito_Asturias.zip` es del Instituto Geográfico Nacional (PNOA-LiDAR,
CC BY 4.0; atribución: «© Instituto Geográfico Nacional de España»).
