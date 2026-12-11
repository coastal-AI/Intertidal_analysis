# Ejemplo ejecutado: la Bahía de Santander, 2023-2025

[`02_marea_map_santander_2023-2025.ipynb`](02_marea_map_santander_2023-2025.ipynb) es el cuaderno
[`02_marea_map.ipynb`](../02_marea_map.ipynb) tal cual, ya ejecutado sobre datos reales, con todas sus salidas y
figuras. Sirve para **leerlo**: se ve qué imprime y qué dibuja cada una de las 20 secciones sin instalar nada ni tener
los datos. GitHub y VS Code lo muestran con las figuras.

## Con qué se hizo

| | |
|---|---|
| Estuario | Bahía de Santander, caja −3.8500, 43.3993, −3.7500, 43.4707 (787 × 818 píxeles de 10 m) |
| Imágenes | Sentinel-2 L2A de 2023, 2024 y 2025: 247 escenas en tres almacenes Zarr, descargados con openEO y verificados contra el netCDF |
| Marea en la bocana | EOT20 solo (`gauge = ''`), en el centro de la caja |
| NMMA | sin la sección 17 (`datum_rule = ''`) |
| Resto de parámetros | los de la celda de parámetros: `mouth_side = 'north'`, `min_scenes = 40`, `max_delay_min = 180`, `threads = 3` |
| Orden | `python scripts/run_campaign.py --stage map --site santander --box -3.8500 43.3993 -3.7500 43.4707 --set mouth_side=north --set gauge= --set datum_rule=` |
| Tiempo | 5.9 min en un portátil con Windows |

Las rutas de las carpetas de datos se han cambiado por las de por defecto (`data/stores`, `data/maps`,
`data/tide_models`) para no dejar rutas de un ordenador concreto; nada más se ha tocado. Las líneas «Modelling tides
with EOT20» son avisos de la librería eo-tides cada vez que calcula la marea.

## Qué sale, en una tabla

| Sección | Resultado |
|---|---|
| 6 Cribado de escenas | 53 escenas útiles de 247 |
| 7 Píxeles intermareales | 83 278 píxeles intermareales y 143 189 de mar permanente |
| 9 Hora de paso | las escenas pasan entre las 11.10 y las 11.27 h UTC; las 53 tienen hora y nivel |
| 11 Distancia y tramos | hasta 9.7 km de la bocana; 4 tramos de 3 km; el 15 % de la máscara no tiene camino de agua hasta la bocana y recibe retardo 0 |
| 12 Retardo de cada tramo | 0 min en los cuatro tramos, con intervalos del 95 % de 0 a 0.3 min |
| 14 Cota V0 | 69 015 píxeles con cota; la cota sin retardo es la misma, porque el retardo es 0 |
| 15 MAREA-0 | 66 660 píxeles; MAREA-0 queda una mediana de 4.6 cm por debajo de V0 |
| 16 Limpieza de la máscara | quedan 72 195 de 83 278 píxeles |
| 18 Productos | `z_v0.tif`, `z_marea0.tif`, `sigma.tif`, `tau_min.tif`, `mask.tif`, `marea_map.npz`, `summary.json` |

## Cómo leerlo

* **El retardo sale 0, y es lo esperado.** La bahía tiene unos 10 km de la bocana al fondo y la marea llega casi a la
  vez a todas partes. En un estuario largo (el Elba, el Ems, Urdaibai...) la tabla de la sección 12 crecería de la
  bocana hacia dentro y la sección 13 mostraría un mapa de retardos con colores. La misma ejecución con el mareógrafo
  de Santander en la bocana también da retardo 0.
* **MAREA-0 queda por debajo de V0**, como en las validaciones: el punto medio de la curva suele estar por encima del
  cruce con NDWI = 0 ([`docs/METODO.md`, sección 7](../../docs/METODO.md#7-las-lecturas-de-la-cota-v0-y-marea-0)).
* **Las cotas van de unos −2.2 a +0.9 m**, el rango de marea que vieron las 53 imágenes, sobre el cero de EOT20. No
  están sobre el NMMA porque la sección 17 está apagada.
* Para leer las salidas en Python, véase [`docs/MAPA_DEL_CODIGO.md`, sección 3.8](../../docs/MAPA_DEL_CODIGO.md#38-los-productos).

Este ejemplo enseña el código y sus salidas; no es un mapa validado. Los mapas de producción están en
[`3_productos/mapas/`](../../../3_productos/mapas/).

## Cómo rehacerlo

Hacen falta los tres almacenes de Santander en `data/stores/santander/` (con su `overpass_times.json`) y EOT20 en
`data/tide_models/EOT20/`. Con eso, la orden de la tabla de arriba, lanzada desde `1_codigo/`, da el mismo cuaderno.
Sin los almacenes, se pueden bajar con el cuaderno 01 (gasta créditos de openEO; con `plan_only = True` antes se ve
cuántos).
