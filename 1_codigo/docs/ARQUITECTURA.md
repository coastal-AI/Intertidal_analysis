# Cómo funciona MAREA: el código y el método, paso a paso

Esta guía explica con dibujos sencillos cómo está hecho el código y qué hace el método, desde la imagen de satélite
hasta el mapa de cotas. Cada paso dice qué hace y dónde está en el código.

Para ir más a fondo: el porqué y las fórmulas, en [`METODO.md`](METODO.md); cada función y lo que devuelve, en
[`MAPA_DEL_CODIGO.md`](MAPA_DEL_CODIGO.md); los valores fijos, en [`PARAMETROS.md`](PARAMETROS.md); las palabras,
en [`GLOSARIO.md`](GLOSARIO.md).

Los diagramas son de Mermaid: GitHub los dibuja solos, y VS Code con una extensión de vista previa de Mermaid. Las
figuras son de Villaviciosa (2023-2025), con datos reales. Las rutas son relativas a `1_codigo/`.

---

## 1. La idea

La marea sube y baja sobre la llanura. Cada vez que pasa el satélite, cada píxel está mojado o seco, y sabemos a qué
altura estaba la marea en ese momento. Si un píxel está seco cuando la marea está baja y mojado cuando está alta, su
cota es el nivel en el que cambia de seco a mojado.

Dentro de un estuario la marea llega tarde. MAREA calcula ese **retardo** con las propias imágenes y lo tiene en cuenta
antes de calcular la cota.

```mermaid
flowchart LR
    A["Imágenes<br/>¿mojado o seco?"] --> C["Retardo<br/>de la marea"]
    B["Marea<br/>en la bocana"] --> C
    C --> D["Cota de<br/>cada píxel"]
```

![Cuatro paneles de Villaviciosa: imágenes de bajamar a pleamar, las mismas como agua o no agua, las miradas de un píxel con su curva ajustada y el mapa de cotas.](figuras/flujo_villaviciosa.png)

*(a) Imágenes de bajamar a pleamar; (b) agua o no agua; (c) un píxel y su curva; (d) el mapa de cotas.*

---

## 2. Las piezas

### 2.1 Las carpetas

```
1_codigo/
├── notebooks/        01 descarga, 02 mapa (y ejemplo/ ya ejecutado)
├── pyintertidal/     la biblioteca: aquí están todos los cálculos
├── scripts/          run_campaign.py, para muchos estuarios a la vez
├── estuaries/        listas de estuarios con su caja
├── configs/          m2.yaml, ajustes del retardo
├── tests/            pruebas, sin red
└── docs/             estas guías
```

Los **cuadernos** cuentan la historia y enseñan los resultados. La **biblioteca** hace las cuentas. Para cambiar un
cálculo, se toca la biblioteca; para cambiar qué se enseña, el cuaderno.

### 2.2 Las capas

```mermaid
flowchart TB
    A["Quién ejecuta<br/>run_campaign.py y los cuadernos"]
    B["Descarga<br/>download/"]
    C["Método<br/>marea.py y sus ayudantes"]
    D["Productos<br/>máscara, NMMA, huellas"]
    E["Base común<br/>almacenes, horas, marea, cribado"]
    F[("De fuera<br/>openEO, catálogo, EOT20, mareógrafos")]
    A --> B & C & D
    B & C & D --> E
    E --> F
```

| Capa | Módulos de `pyintertidal/` |
|---|---|
| Descarga | `download/plan.py` (qué pedir y cuánto cuesta), `download/jobs.py` (trabajos de openEO), `download/credits.py` (libro de créditos), `download/to_zarr.py` (netCDF a Zarr) |
| Método | `marea.py` (los pasos), `tide_estimators.py` (retardo), `geometry.py` (bocana y distancia), `elevation.py` (curva de cada píxel) |
| Productos | `masks.py` (máscara limpia), `datum.py` (alturas en NMMA), `hypsometry.py` (curva hipsométrica), `provenance.py` (huellas) |
| Base común | `zarr_cube.py` (almacenes), `overpass.py` (hora de paso), `boundary.py` y `gauges.py` (marea), `water.py` y `stability.py` (agua y nubes), `net.py` (certificados) |

Tres cosas que conviene saber:

* La descarga y el método no se conocen. Comparten los almacenes Zarr, el fichero de horas de paso y la regla del
  cribado, que el cuaderno 01 repite a mano para contar escenas útiles (`count_usable`): si cambia en el 02, hay que
  cambiarla también allí.
* `marea.py` es el centro del método: las secciones 7 y 10 a 15 del cuaderno 02 llaman a sus funciones.
* La marea entra como un objeto con un nombre (`name`) y un método `levels(instantes)` que devuelve metros. Para usar
  otra marea se cambia ese objeto, no el método.

### 2.3 Cada `.py`: en qué paso se usa

```mermaid
flowchart TB
    D["Descarga (cuaderno 01)<br/>plan · jobs · credits · to_zarr"] --> A
    A["A · Preparar (secciones 1-7)<br/>zarr_cube · water · stability · marea"] --> B
    B["B · Marea (8-9)<br/>boundary · gauges · overpass"] --> C
    C["C · Retardo (10-13)<br/>marea · geometry · tide_estimators"] --> E
    E["D · Cota (14-15)<br/>marea · elevation · hypsometry"] --> P
    P["E · Productos (16-20)<br/>masks · datum · provenance"]
```

| `.py` | Paso | Para qué se usa |
|---|---|---|
| `download/plan.py` | Descarga | Mira en el catálogo qué imágenes hay cada año y calcula cuántos créditos costarían |
| `download/credits.py` | Descarga | Lleva el libro de créditos: aparta el coste previsto y apunta el real; para si no cabe en el tope |
| `download/jobs.py` | Descarga | Crea, espera y recupera los trabajos de openEO y baja el netCDF de cada parte |
| `download/to_zarr.py` | Descarga | Pasa el netCDF a un almacén Zarr por año y comprueba que es idéntico |
| `zarr_cube.py` | Descarga y A | Sabe dónde están y cómo son los almacenes; `ZarrCube` los junta en un cubo y lo lee a trozos |
| `water.py` | A | El NDWI, las clases SCL que cuentan como despejadas o como nube, y el umbral de Otsu de control |
| `stability.py` | A | El cribado: mapa de referencia, zona de transición y nubosidad de cada imagen |
| `marea.py` | A, C, D | Los pasos del método: píxeles intermareales, registro, retardo, cota, MAREA-0; `reconstruct` los hace todos |
| `boundary.py` | B | La marea en la bocana: EOT20, un mareógrafo, varios, o la media de EOT20 y mareógrafo |
| `gauges.py` | B | Lee los registros guardados de los mareógrafos IOC y les quita los picos |
| `overpass.py` | Descarga y B | La hora real de paso de cada imagen: la pide al catálogo (cuaderno 01) y la lee del fichero (cuaderno 02) |
| `net.py` | Descarga | Usa los certificados del sistema para conectarse a internet (openEO y catálogo) |
| `geometry.py` | C | Encuentra la bocana y mide la distancia de cada píxel a ella por el agua |
| `tide_estimators.py` | C | El banco de mareas desplazadas, los tramos, la puntuación del retardo, el bootstrap y el suavizado |
| `elevation.py` | D | Prueba las 400 curvas en S de cada píxel y se queda con la mejor |
| `hypsometry.py` | D | La curva hipsométrica (área por debajo de cada cota) con su banda de incertidumbre |
| `masks.py` | E | Limpia la máscara intermareal |
| `datum.py` | E | La constante C que pasa las cotas a NMMA |
| `provenance.py` | E | Las huellas sha256 de los datos, del código y de las salidas, para saber con qué se hizo cada mapa |

### 2.4 Las clases

Casi todo el código son funciones. Hay pocas clases, y la única familia es la de la marea. Las cuatro clases de marea
no heredan de ninguna: basta con que tengan `name` y `levels(instantes)`. «Marea» es esa costumbre, no una clase del
código.

```mermaid
classDiagram
    class Marea {
        <<costumbre>>
        name
        levels(instantes) metros
    }
    Marea <|.. PyTMDBoundary : EOT20
    Marea <|.. GaugeBoundary : un mareógrafo
    Marea <|.. InterpolatedGauges : varios mareógrafos
    Marea <|.. EnsembleBoundary : media de varias
    InterpolatedGauges o-- GaugeBoundary : mezcla por distancia
    EnsembleBoundary o-- Marea : sus miembros
```

Las demás clases:

| Clase | Dónde | Qué es |
|---|---|---|
| `ZarrCube` | `zarr_cube.py` | Los almacenes anuales de un estuario vistos como un solo cubo: `dates`, `shape`, `grid` y `stream(trozo)` para leerlo a trozos |
| `ShiftBank` | `tide_estimators.py` | La marea de la bocana ya calculada para cada retardo de la rejilla; `at(retardo)` da el nivel de cada imagen para cualquier retardo |
| `CreditsExhausted`, `AccountMismatch` | `download/jobs.py` | Errores: openEO dice que no quedan créditos; la sesión abierta no es la de la cuenta pedida |
| `FormatError` | `download/to_zarr.py` | Error: el netCDF tiene una estructura que el código no sabe leer sin dudas |

---

## 3. Los datos de principio a fin

```mermaid
flowchart TB
    A["openEO<br/>imágenes Sentinel-2"] --> B["Almacenes Zarr<br/>uno por año"]
    B --> C["Cubo<br/>todas las imágenes juntas"]
    C --> D["Miradas de cada píxel<br/>NDWI en cada imagen"]
    D --> E["Registro<br/>imágenes limpias con hora y marea"]
    E --> F["Retardo<br/>de cada píxel"]
    F --> G["Cota<br/>de cada píxel"]
    G --> H[("Mapa<br/>GeoTIFF, npz, resumen")]
```

Los almacenes quedan en `data/stores/<sitio>/` y el mapa en `data/maps/<sitio>/`.

---

## 4. La descarga (cuaderno 01)

Empieza en el año actual y va hacia atrás, año a año, hasta tener bastantes escenas útiles (130) o llegar a 2017. Si un
año no se puede terminar (no cabe en el tope de créditos, el trabajo falla, el almacén no coincide o faltan horas de
paso), el estuario se para ahí.

```mermaid
flowchart TB
    A["Plan<br/>imágenes y créditos (gratis)"] --> B["Descargar un año<br/>trabajo de openEO"]
    B --> C["Guardar en Zarr<br/>y comprobar"]
    C --> D{"¿Bastantes<br/>escenas útiles?"}
    D -->|"no"| E["Año anterior"] --> B
    D -->|"sí"| F(["Fin"])
    B -.->|"falla"| X(["El estuario<br/>se para"])
    C -.->|"falla"| X
```

* **Créditos.** Antes de cada trabajo se aparta su coste previsto en un libro (`credits.tsv`). Si no cabe en el tope,
  no se lanza. Al terminar, se apunta lo que costó de verdad.
* **Comprobación.** Cada año se escribe en Zarr, se relee y se compara con lo descargado. Solo entonces se marca como
  terminado (`complete = 1`).
* **Si se corta, se vuelve a lanzar igual.** No se paga dos veces lo ya pagado:

| Al volver a lanzar, si el año... | Qué hace |
|---|---|
| ya está terminado en Zarr | lo salta |
| está descargado pero sin convertir | lo convierte, sin pedir nada |
| tiene un trabajo en marcha o terminado | lo recupera, sin pagarlo otra vez |
| tiene un trabajo que falló | no lo repite solo (también se cobró); para repetirlo hay que borrar su `.job.json` |

En el código: `download/plan.py`, `download/jobs.py`, `download/credits.py` y `download/to_zarr.py`. Los detalles,
en [`CAMPANA.md`](CAMPANA.md).

---

## 5. La campaña (`run_campaign.py`)

Ejecuta los cuadernos para una lista de estuarios, varios a la vez.

```mermaid
flowchart LR
    A["Lista de<br/>estuarios"] --> B["Comprobar<br/>los valores"]
    B --> C["Varios a la vez<br/>--parallel"]
    C --> D["Cada uno:<br/>cuaderno 01<br/>(y el 02 con --stage both)"]
```

Por defecto solo se descarga (`--stage download`). Con `--stage both`, el mapa se hace solo si la descarga termina sin
error, y el cuaderno 01 da error si no llega a las 130 escenas útiles aunque basten 40 para el mapa. En ese caso, lanza
el mapa aparte con `--stage map`.

Cada cuaderno recibe sus valores de cuatro sitios. Si un valor está en varios, gana el último:

1. el valor por defecto del cuaderno;
2. lo que diga la lista para ese estuario;
3. las opciones de la orden (`--stores-root`, `--maps-root`, `--download`, `--cap`);
4. `--set nombre=valor`, que gana siempre. Por eso, para descargar, usa siempre `--download --cap` y nunca
   `--set plan_only=False`.

---

## 6. El método paso a paso (cuaderno 02)

El cuaderno tiene 20 secciones, en cinco fases:

```mermaid
flowchart LR
    A["A · Preparar<br/>secciones 1-7"] --> B["B · Marea<br/>8-9"]
    B --> C["C · Retardo<br/>10-13"]
    C --> D["D · Cota<br/>14-15"]
    D --> E["E · Productos<br/>16-20"]
```

### Fase A · Preparar los datos (secciones 1 a 7)

**Parámetros, cubo y umbral (1 a 5).** Se elige el estuario y su caja, y se juntan sus almacenes anuales en un solo
cubo. Un píxel está **mojado** si su NDWI es mayor que 0.

**Cribado de escenas (6).** Una imagen con nubes sobre la ría da miradas falsas, así que se quita:

```mermaid
flowchart TB
    A["Una imagen"] --> B{"¿Limpia en todo el marco?<br/>(≤ 5 % de nube)"}
    B -->|"sí"| OK(["Entra"])
    B -->|"no"| C{"¿Limpia en la zona<br/>de transición? (≤ 10 % de nube)"}
    C -->|"sí"| OK
    C -->|"no"| NO(["Fuera"])
```

La zona de transición sale de las imágenes más limpias: los píxeles que no son agua ni tierra en al menos el 95 % de
ellas, con unos 100 m de margen. No es la máscara intermareal de la sección 7, aunque se le parece.

**Píxeles intermareales (7).** Para cada píxel se cuenta en qué parte de sus imágenes despejadas está mojado. Hacen
falta más de 30 imágenes despejadas.

```mermaid
flowchart LR
    A["Mojado en<br/>el 10 % o menos"] --> T(["Tierra:<br/>sin cota"])
    B["Mojado entre<br/>el 10 % y el 90 %"] --> I(["Intermareal:<br/>recibe cota"])
    C["Mojado en<br/>el 90 % o más"] --> M(["Mar: sirve para<br/>hallar la bocana"])
```

En el código: `zarr_cube.ZarrCube`, `stability.reference_and_clouds`, `stability.filter_dates`, `marea.extract`.

### Fase B · La marea (secciones 8 y 9)

**Marea en la bocana (8).** Sale del modelo EOT20, o de la media de EOT20 y un mareógrafo cercano si se indica uno
(parámetro `gauge`). Las cotas quedan sobre el cero de esa marea, que no es el NMMA; eso se corrige en la sección 17.

**Hora y nivel de cada imagen (9).** La marea puede cambiar más de un centímetro por minuto, así que hace falta la
hora exacta de cada imagen, no solo el día. El cuaderno 01 la guardó en `overpass_times.json` (la sacó del catálogo de
Copernicus); aquí solo se lee ese fichero, con las correcciones de `configs/overpass_corrections.json`, y se calcula el
nivel de la marea en cada instante.

![La marea en la bocana a lo largo de tres años y los niveles que vio el satélite en sus pasos.](figuras/marea_y_niveles_vistos.png)

*La marea en la bocana (gris) y el nivel en cada paso del satélite (puntos).*

En el código: `boundary.py`, `gauges.py`, `overpass.load_overpass`.

### Fase C · El retardo (secciones 10 a 13)

**Registro (10).** Se juntan las imágenes que pasaron el cribado y tienen hora. Para cada píxel y cada imagen queda
apuntado si estaba mojado o seco. Hacen falta al menos 40 imágenes.

![El NDWI de cada mirada despejada de un píxel real de Villaviciosa a lo largo de los años: azul, mojadas; marrón, secas.](figuras/miradas_de_un_pixel.png)

*Las miradas de un píxel: azul, mojado; marrón, seco.*

**Bocana y tramos (11).** La bocana es el mar que toca el borde de la caja. Para cada píxel se mide la distancia a la
bocana yendo por el agua, y el estuario se corta en tramos de 3 km. El tramo de la bocana tiene retardo 0.

![Villaviciosa con sus píxeles intermareales coloreados por tramo de 3 km, y el retardo de cada tramo.](figuras/tramos_y_retardos.png)

**Retardo de cada tramo (12).** Es la parte central del método. La idea: si el retardo está mal, un píxel parece
cambiar de seco a mojado a una altura cuando sube la marea y a otra distinta cuando baja. Con el retardo bueno, las dos
coinciden. Así que se prueban retardos y se queda el que mejor encaja con lo que se ve:

```mermaid
flowchart TB
    A["Probar un retardo<br/>para cada tramo"] --> B["Cada píxel busca<br/>su mejor cota"]
    B --> C["Contar cuánto encajan<br/>las miradas"]
    C -->|"probar otro"| A
    C --> D(["El retardo que<br/>mejor encaja"])
```

El retardo nunca baja al alejarse de la bocana. Después se repite el ajuste 30 veces, sorteando de nuevo las imágenes
(con repetición), para saber cuánto fiarse de él. Ese intervalo se guarda, pero el mapa usa el retardo ajustado.

![La puntuación de cada tramo de Villaviciosa frente al retardo probado, con el mejor marcado.](figuras/puntuacion_del_retardo_por_tramo.png)

*Para cada tramo, lo bien que encajan las miradas con cada retardo probado (más bajo es mejor).*

**Retardo de cada píxel (13).** Cada píxel recibe una media suave de los retardos de los tramos cercanos, redondeada
al minuto, que nunca baja hacia el interior.

![El retardo frente a la distancia a la bocana en Villaviciosa: el de cada tramo y el que recibe cada píxel.](figuras/retardo_por_tramo_y_por_pixel.png)

En el código: `marea.record_arrays`, `marea.mouth_distance`, `marea.fit_section_delays`, `marea.pixel_delays`.

### Fase D · La cota (secciones 14 y 15)

**Cota V0 (14).** Cada píxel recibe en cada imagen el nivel de la marea con su retardo. Con eso se ajusta una curva
en S: el NDWI bajo cuando el agua no llega y alto cuando lo cubre. El centro de la curva es la cota.

```mermaid
flowchart TB
    A["Nivel de cada imagen<br/>con el retardo del píxel"] --> B["Probar 400 curvas<br/>50 cotas × 8 anchuras"]
    B --> C["Quedarse con la<br/>que mejor encaja"]
    C --> D{"¿Pasa los<br/>controles?"}
    D -->|"sí"| E(["Cota del píxel"])
    D -->|"no"| F(["Sin cota"])
```

Los controles piden, entre otras cosas, al menos 3 imágenes con la marea por debajo de la cota y 3 por encima. Así la
cota está dentro de lo que vio el satélite.

![Nueve píxeles de Villaviciosa: sus miradas frente a la marea que les llega y su curva en S ajustada.](figuras/galeria_de_pixeles.png)

*Nueve píxeles reales: cada punto es una imagen, y la línea es la curva ajustada.*

**MAREA-0 (15).** La misma curva, leída en otro punto: donde el NDWI vale exactamente 0. V0 es la lectura de los mapas
de producción; MAREA-0, la de las validaciones. El cuaderno guarda las dos. Por qué hay dos y cuánto difieren:
[`METODO.md`, sección 7](METODO.md#7-las-lecturas-de-la-cota-v0-y-marea-0).

![La cota y la anchura de cada píxel intermareal de Villaviciosa.](figuras/cota_y_anchura.png)

En el código: `marea.invert_with_delays`, `elevation._fit_block`, `marea.reading_at_ndwi_zero`.

### Fase E · Productos (secciones 16 a 20)

| Sección | Qué hace |
|---|---|
| 16 | Limpia la máscara: marca en la capa `mask` qué píxeles se quedan (fuera los sueltos y los que no conectan con el mar); las capas de cota los llevan todos |
| 17 | Pasa las cotas a NMMA sumando una constante por sitio (solo con `datum_rule = 'spain'`). Aun en NMMA queda un sesgo positivo común ([`METODO.md`](METODO.md), sección 10) |
| 18 | Guarda `marea_map.npz`, un GeoTIFF por capa y `summary.json` |
| 19 | Dibuja `quicklook.png` y `hypsometry.png` |
| 20 | Guarda `provenance.json`: huellas de los datos, del código y de las salidas |

Lo que cambia el retardo en el mapa, comparado con usar la marea de la bocana en todas partes:

![Tres mapas de Villaviciosa: la cota sin retardo, con retardo y su diferencia, que crece hacia el interior.](figuras/efecto_del_retardo.png)

*La diferencia crece hacia el interior. La figura enseña cuánto cambia la cota, no cuál se acerca más al terreno.*

Para usar el método sin el cuaderno, `marea.reconstruct` hace las secciones 10 a 15 en una sola llamada
(`tests/test_reconstruct.py` es el ejemplo). Tres diferencias con el cuaderno: hay que pasarle la extracción ya
recortada a las escenas que pasaron el cribado y tienen marea; pide 80 escenas por defecto, no 40; y no hace el mapa
con menos de 3.000 píxeles intermareales.

---

## 7. Si algo sale mal

| Lo que pasa | Dónde mirar |
|---|---|
| `--download` se rechaza al empezar | Falta `--cap` o la cuenta (`MAREA_OPENEO_ACCOUNT`) |
| Un almacén queda sin terminar (`complete = 0`) | Su `<año>.verify.json` dice qué no coincide |
| Muy pocos píxeles intermareales (sección 7) | La caja tiene poca llanura, o hay pocas imágenes despejadas |
| El cuaderno se para en la sección 10 | Menos de 40 imágenes con hora y marea: faltan años o el cribado quitó muchas |
| Todos los retardos salen 0 | Normal en rías cortas. Si no lo es, mira el mapa de distancias de la sección 11: puede que no haya bocana (revisa la caja y `mouth_side`) o que solo 5.000 píxeles o menos tengan distancia; en los dos casos todo es un solo tramo |
| Muchos píxeles sin cota | Pocas imágenes despejadas, o cotas en el borde de lo que vio el satélite |
| Las cotas están desplazadas en bloque | Falta pasar al NMMA (sección 17, solo en España); aun así queda un sesgo positivo común conocido |

Antes de cambiar algo del método, la costumbre del proyecto es escribir primero qué se cambia, por qué y qué se espera
([`../../2_registros/protocolos/`](../../2_registros/protocolos/)), y calcular después.
