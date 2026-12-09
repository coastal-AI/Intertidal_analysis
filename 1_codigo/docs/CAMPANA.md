# Descargar estuarios y lanzar campañas

Esta guía explica cómo bajar las imágenes Sentinel-2 de uno o varios estuarios y guardarlas como almacenes Zarr anuales, y cómo encadenar después el mapa MAREA. Todos los comandos se escriben desde la carpeta `1_codigo/`.

## 1. Qué se descarga y dónde queda

- **Bandas.** B03 (verde) y B08 (infrarrojo cercano) para el índice de agua NDWI, y SCL (clasificación de escena de Sen2Cor) para las nubes. Todo a 10 m; SCL, que es de 20 m, se remuestrea por vecino más próximo.
- **Un almacén por año:** `<stores_root>/<site>/<año>.zarr` (por defecto `stores_root = data/stores`). Los valores son los enteros que entrega openEO, sin cambiar ninguno (int16; −32768 = sin dato).
- **Junto a cada almacén:** `<año>.job.json` (el trabajo de openEO y su coste; de la cuenta solo se guarda un resumen sha256 de 12 caracteres, nunca el correo), `<año>.verify.json` (la comparación del almacén con el netCDF) y `overpass_times.json` (la hora UTC de cada escena).
- **Libro de créditos de la campaña:** `<stores_root>/credits.tsv`, uno para todos los estuarios que comparten `stores_root`.
- **Cuadernos ejecutados y registros:** `<out>/<site>/notebooks/` (por defecto `out = data/campaign`), y una línea por suceso en `<out>/STATUS`.

La carpeta `data/` no se versiona. Cualquier ruta puede ser absoluta para usar otro disco.

## 2. Planificar sin gastar

Por defecto nada se descarga: el cuaderno solo consulta el catálogo (gratis) y estima los créditos.

```bash
python scripts/run_campaign.py --site noia --box -8.99 42.735 -8.85 42.85
```

El cuaderno ejecutado (`data/campaign/noia/notebooks/noia_01_download_site.ipynb`) muestra, año a año desde el actual hacia atrás, cuántas imágenes hay, cuántos trabajos harían falta y su coste estimado, y cuántos años se necesitarían si un 17 % o un 30 % de las imágenes fueran útiles (los extremos de los diez estuarios de noviembre de 2026).

## 3. Descargar un estuario

```bash
export MAREA_OPENEO_ACCOUNT=la-cuenta-de-openeo
python scripts/run_campaign.py --site noia --box -8.99 42.735 -8.85 42.85 --download --cap 200
```

- `--cap` es el límite de créditos de toda la campaña; `--download` sin `--cap` ni cuenta se rechaza.
- La cuenta viaja en la variable de entorno `MAREA_OPENEO_ACCOUNT` (o `--account`), nunca en la lista ni en `--set`: así ninguna copia ejecutada del cuaderno ni ningún registro la contiene.
- Antes de crear un trabajo se comprueba que la sesión de openEO guardada en la máquina es la de esa cuenta. Si no hay sesión guardada, hay que iniciarla una vez a mano en Python: `import openeo; openeo.connect("openeo.dataspace.copernicus.eu").authenticate_oidc()`.
- El cuaderno empieza por el año actual y retrocede un año cada vez. Tras cada año cuenta las escenas útiles con la regla de producción (menos de un 10 % de nube en la zona de transición; véase `METODO.md`) y se para al llegar a `target_scenes` (130 por defecto) o a `oldest_year` (2017).
- Cada año se escribe en Zarr bloque a bloque, se relee cada bloque, se compara el almacén entero con el netCDF y solo entonces se marca como terminado (`complete = 1`). El netCDF se borra después, salvo con `--set keep_netcdf=True`.

## 4. Lanzar una lista en paralelo

La lista es un JSON como `estuaries/example.json` (o un CSV con las columnas `site,west,south,east,north`):

```bash
python scripts/run_campaign.py --sites estuaries/example.json --parallel 4 --download --cap 500
```

- Cada estuario corre en su propio proceso y núcleo de Jupyter; `--parallel` fija cuántos a la vez.
- `info` (nombre, país, fuente) es solo para personas y no se pasa a los cuadernos. Cualquier otra clave debe ser un parámetro de alguno de los dos cuadernos (por ejemplo `target_scenes`) y vale solo para ese estuario; una clave desconocida se rechaza antes de empezar.
- `--set nombre=valor` fija un parámetro para todos, por ejemplo `--set oldest_year=2019`.
- `--dry-run` imprime los valores que recibiría cada cuaderno y no ejecuta nada.

## 5. Las dos etapas

| `--stage` | Cuaderno | Qué hace |
|---|---|---|
| `download` (por defecto) | `notebooks/01_download_site.ipynb` | imágenes → almacenes Zarr |
| `map` | `notebooks/02_marea_map.ipynb` | almacenes Zarr → mapa MAREA en `--maps-root` (por defecto `data/maps`) |
| `both` | los dos | cada estuario empieza su mapa en cuanto termina su descarga |

Ambos cuadernos reciben `site`, la caja y `stores_root`; el del mapa recibe además `maps_root`. Si la descarga de un estuario falla, su mapa no se hace.

## 6. Cómo se ejecutan los cuadernos

Con **papermill** si está instalado; si no, con **nbclient**, al que se le añade la misma celda que añadiría papermill: una celda con la etiqueta `injected-parameters` justo después de la celda `parameters`, con los valores del estuario. El resultado es el mismo con los dos. `--kernel` elige el núcleo de Jupyter (`python3` por defecto).

## 7. Créditos: estimación, libro y tope

**Estimación.** Un trabajo cuesta aproximadamente

credits = 3,3 + 9,2 × Mpx × imágenes / 100

donde Mpx son los millones de píxeles de 10 m del marco UTM que openEO construye con la caja (se calcula exactamente antes de pagar) e imágenes son las fechas con imagen en la ventana del trabajo. Ajustada sobre 53 trabajos anuales de noviembre de 2026: dio 890 créditos para 796 reales, pero cada trabajo suelto costó entre 0,4 y 1,5 veces la fórmula.

**Cajas grandes.** Un año con más de 600 Mpx × imágenes se parte en semestres, trimestres o meses (el reparto más grueso que cumpla), cada parte su propio trabajo (`2024_H1.nc`, `2024_Q3.nc`...). Las partes se juntan en un único almacén anual.

**Libro y tope.** Antes de cada trabajo se reserva en `credits.tsv` la estimación × 1,25 (o × 1,1 × la razón real/fórmula de lo ya medido, si es mayor). Si gastado + reservado + esta reserva supera `--cap`, el trabajo no se lanza y el estuario se para. Al terminar, la reserva pasa a lo que openEO dice que costaron **todos** los trabajos de esa parte, también los fallidos; cada trabajo se cuenta una sola vez aunque una ejecución posterior lo vuelva a encontrar. Un cerrojo de fichero hace que varios estuarios en paralelo compartan el libro sin pisarse.

## 8. Reanudar tras un fallo

Basta con volver a lanzar el mismo comando:

- un año con almacén terminado no se vuelve a pedir;
- un netCDF ya descargado se convierte sin pedir nada a openEO;
- un trabajo que sigue en marcha se recupera (por su identificador en `<año>.job.json`, o por su título si la ejecución anterior se cortó antes de anotarlo) en lugar de pagarlo dos veces;
- un trabajo que terminó en error no se vuelve a pagar automáticamente: hay que borrar su `<año>.job.json` para pedirlo de nuevo;
- una reserva que quedó abierta en `credits.tsv` se reutiliza.

Si un almacén no coincide con su netCDF, queda sin terminar (`complete = 0`), su `<año>.verify.json` dice qué difiere y el estuario se para.

## 9. Trampas conocidas de openEO (Copernicus Data Space)

- **No se usa la entrega directa en Zarr.** En 2026-10 llegaba desplazada un número entero de píxeles y rellenada (por ejemplo 1152 × 1152 para un marco de 915 × 915), con coordenadas que no lo delataban, y costaba más. Por eso se pide netCDF y se convierte aquí.
- **La ventana temporal excluye su último día.** Un año se pide como `[AAAA-01-01, AAAA+1-01-01)`.
- **Una conexión cada vez.** Varios trabajos arrancados a la vez provocan errores 429 (demasiadas peticiones); el código espera 10 minutos y reintenta.
- **Los trabajos fallidos también se cobran** (un trabajo fallido de nueve bandas costó 4819 créditos). Por eso el libro anota el coste de todos los trabajos y un trabajo fallido no se repite solo.
- **Sin créditos:** openEO responde 402 o un mensaje de pago; el estuario se para.
- **Catálogo STAC:** la consulta se pagina y se corta a los 5000 productos; por eso se hace año a año (un estuario tiene unos pocos cientos por año).
- **Memoria del trabajo:** 4 GB más 4 GB de margen; no subir de 8 GB en total.
- **`max_cloud_cover = 100`:** se piden todas las escenas; las nubes se criban después con SCL.
- **Reprocesados:** Copernicus reprocesa productos, así que un año descargado otra vez puede diferir ligeramente del anterior. Un almacén terminado no se sobrescribe; si se vuelve a escribir, el anterior se aparta como `<año>.zarr.superseded-<fecha>`.
