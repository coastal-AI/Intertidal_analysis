# Guía: el mapa MAREA de un estuario nuevo

Esta guía sigue un estuario de principio a fin. Para entender qué hace cada paso, véase [`METODO.md`](METODO.md);
para lanzar muchos estuarios a la vez, [`CAMPANA.md`](CAMPANA.md). Todas las órdenes se ejecutan desde `1_codigo/`.

## 1. Preparar el entorno

1. Instala las dependencias y comprueba que pasan las pruebas ([`../README.md`](../README.md#instalación)).
2. Deja el modelo EOT20 en `data/tide_models/EOT20/ocean_tides/`.
3. Abre sesión en openEO una vez (Copernicus Data Space Ecosystem). Los pasos están en
   [`CAMPANA.md`](CAMPANA.md#3-descargar-un-estuario).

## 2. Elegir la caja y el lado del mar

* **La caja** (`west`, `south`, `east`, `north`, en grados) debe contener el estuario entero: desde la bocana hasta
  donde deja de notarse la marea, más un margen pequeño. Si falta el interior, falta el retardo. Si la caja es
  demasiado grande, se pagan créditos de más.
* **`mouth_side`** dice qué bordes de la caja dan al mar (`'north'`, `'west+north'`…). La bocana se busca en el agua
  permanente que toca esos bordes. Con `'any'` vale cualquier borde, lo que puede confundir un río que salga por un
  lado con el mar.
* **`site`** es un nombre corto en minúsculas (`'ria_de_noia'`). Da nombre a la carpeta de los almacenes y a la del
  mapa.

Para Europa, [`../estuaries/europe.json`](../estuaries/europe.json) ya trae 2894 cajas: estuarios, rías, lagunas,
llanuras intermareales y marismas de toda la costa europea, islas incluidas (Atlántico, mar del Norte, Ártico, Báltico,
Mediterráneo y mar Negro). Se pueden ver sobre el mapa abriendo
[`../estuaries/europe_map.html`](../estuaries/europe_map.html) en el navegador. De dónde sale cada caja, las reglas y lo
que falta están en [`../estuaries/europe_sources.md`](../estuaries/europe_sources.md). Los micromareales (Báltico,
Mediterráneo, mar Negro) tienen poco rango de marea y el método apenas tiene con qué trabajar. El campo
`info.tidal_regime` los marca. La lista entera costaría de 30 000 a 49 000 créditos por año descargado: conviene elegir
antes un subconjunto.

## 3. Planificar y descargar

Abre `notebooks/01_download_site.ipynb` y cambia la primera celda: `site`, la caja y, si hace falta, `target_scenes`
(130 por defecto) y `oldest_year`.

1. **Plan, sin gastar.** Con `plan_only = True`, el cuaderno consulta el catálogo y estima los créditos por año.
2. **Descarga.** Con `plan_only = False` y un `credit_cap`, baja año a año hacia atrás desde el actual hasta tener
   `target_scenes` escenas utilizables o llegar a `oldest_year`. Cada año queda en
   `data/stores/<site>/<año>.zarr`, comprobado bit a bit contra el netCDF que envió openEO.

Lo mismo desde la línea de órdenes:

```bash
python scripts/run_campaign.py --site ria_de_noia --box -8.990 42.735 -8.850 42.850              # solo el plan
python scripts/run_campaign.py --site ria_de_noia --box -8.990 42.735 -8.850 42.850 --download --cap 200
```

## 4. Hacer el mapa

Abre `notebooks/02_marea_map.ipynb` y pon en la primera celda `site`, la caja y `mouth_side`. Para la marea en la
bocana:

* **Sin mareógrafo:** deja `gauge = ''`. La marea sale solo de EOT20.
* **Con mareógrafo IOC:** pon su código (`'san2'`, `'fer2'`…) y deja su registro en `gauges_dir`. El cuaderno no
  descarga nada. La marea es entonces la media de EOT20 y del mareógrafo cuando este tiene dato a menos de 1 h de la
  escena, y solo EOT20 cuando no.

Otros parámetros:

* **Estuarios muy largos** (más de unos 30 km de bocana a cabecera): `max_delay_min = 300`.
* **Estuarios españoles:** `datum_rule = 'spain'` añade la capa `z_nmma` (alturas sobre el NMMA). Necesita el
  registro del mareógrafo, o el de Ferrol2 (`fer2`) si no hay mareógrafo.

O, con los mismos valores, desde la línea de órdenes:

```bash
python scripts/run_campaign.py --stage map --site ria_de_noia --box -8.990 42.735 -8.850 42.850 \
    --set mouth_side=west --set gauge=
```

Un mapa tarda de 4 a 50 min según el tamaño del estuario. Con `threads = 3`, el cuaderno ocupa de 1 a 5 GB de memoria.

## 5. Qué sale

En `data/maps/<site>/`:

| Fichero | Qué es |
|---|---|
| `z_v0.tif` | Cota de cada píxel (m sobre el cero de la marea en la bocana): el punto medio de su curva de inundación. Es la lectura de los mapas de producción. |
| `z_marea0.tif` | Cota leída donde la curva cruza NDWI = 0 (MAREA-0). Es la lectura de las validaciones desde el 2026-11-22. |
| `sigma.tif` | Anchura de la curva (m): cuánto relieve o ruido hay dentro del píxel. |
| `tau_min.tif` | Retardo de la marea en cada píxel (min). |
| `mask.tif` | 1 donde el píxel sobrevive a la limpieza de la máscara, 0 donde se quita. |
| `z_nmma.tif` | `z_v0 + C`, sobre el NMMA. Solo con `datum_rule = 'spain'` y C conocida. |
| `marea_map.npz` | Todas las matrices por píxel (incluidas `a`, `b` y la cota sin retardo) en el orden de `keep`. |
| `summary.json` | Escenas, píxeles, retardos por tramo con su intervalo, rango de marea visto, integral hipsométrica, C. |
| `provenance.json` | Huellas de los almacenes y del código, versiones y tiempo de ejecución. |

Los GeoTIFF están en la rejilla del cubo: UTM, 10 m, float32, sin dato = NaN.

## 6. Cómo leer el mapa con cuidado

* **Solo se cartografía lo que el satélite vio mojarse y secarse.** Las cotas caen dentro del rango de marea que
  cubren las imágenes, normalmente entre dos tercios y tres cuartos del rango real. Las partes más altas y más bajas quedan sin cota.
* **La cota está sobre el cero de la marea en la bocana**, no sobre un datum nacional. En España, `z_nmma` lo pasa al
  NMMA con una incertidumbre de unos 5 cm.
* **Todos los métodos basados en NDWI leen el fondo algo más alto que el LiDAR.** El origen de ese sesgo está en el
  informe [`sesgo_2026-11-21.pdf`](../../3_productos/informes/sesgo_2026-11-21.pdf).
* La lista completa de límites conocidos está en [`METODO.md`, sección 10](METODO.md#10-límites-conocidos).

## 7. Si algo falla

| Síntoma | Causa probable | Qué hacer |
|---|---|---|
| «menos de 40 escenas con hora de paso: no hay mapa» | Pocos años descargados o un estuario muy nuboso | Sube `target_scenes` o baja `oldest_year` en el cuaderno 01 y descarga más años. |
| `FileNotFoundError` del mareógrafo | Falta su registro en `gauges_dir` | Deja `gauge = ''` (solo EOT20) o copia el registro a `gauges_dir`. |
| Error con EOT20 | Falta el modelo o la carpeta está mal | Comprueba `tide_model_dir/EOT20/ocean_tides/*.nc`. |
| La bocana sale en un río | `mouth_side = 'any'` con un río que sale por un borde | Indica el borde del mar en `mouth_side`. |
| Retardo pegado al máximo del banco | Estuario muy largo | `max_delay_min = 300`. |
| El trabajo de openEO falla o tarda | Cola de CDSE, error 429 | [`CAMPANA.md`, sección 8](CAMPANA.md#8-reanudar-tras-un-fallo): se reanuda sin repetir lo ya pagado. |
