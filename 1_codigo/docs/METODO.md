# MAREA: cómo se calcula la cota del intermareal con Sentinel-2 y el retardo de la marea

Este documento explica el método completo, paso a paso, con sus fórmulas, sus valores y lo
que se sabe de su calidad. Está escrito para quien va a seguir usándolo: no hace falta saber
programar para leerlo, pero cada paso dice al final en qué función del código está
([sección 11](#11-dónde-está-cada-paso-en-el-código)). Los valores fijos del método, con el
archivo y la línea donde se fijan, están en [`PARAMETROS.md`](PARAMETROS.md).

Convenciones. Las alturas van en metros y los tiempos en minutos, salvo que se diga otra
cosa. Los términos del código van entre paréntesis y en `letra de código` la primera vez.
Todas las figuras muestran datos reales; casi todas son de la Ría de Villaviciosa
(Asturias), donde se construyó el método, con las 97 imágenes de 2023-2025 que pasaron el
cribado. Cuando el código y un documento antiguo no coinciden, manda el código: lo que se
describe aquí es lo que el código hace hoy.

---

## 0. Resumen en diez líneas

1. MAREA da, para cada píxel de 10 m de una llanura intermareal, su **cota** $z$ (m), la
   **anchura** $\sigma$ de su paso de seco a mojado (m) y el **retardo** $\tau$ con que le llega la marea (min).
2. Los datos son las imágenes Sentinel-2 de muchos años (bandas B03, B08 y SCL) y la marea en la bocana del estuario.
3. Cada imagen despejada es una **mirada**: el índice de agua NDWI dice si el píxel estaba mojado (NDWI > 0) o seco.
4. Cada mirada recibe el nivel de la marea en el instante real de la imagen, leído en la bocana (EOT20, solo o con un mareógrafo).
5. Dentro del estuario la marea llega tarde: MAREA estima un retardo por tramo de 3 km a lo largo del agua, solo a partir de las imágenes.
6. El retardo se elige como el que hace más creíbles las miradas mojadas y secas de todos los píxeles (verosimilitud de Bernoulli perfilada).
7. Con su marea retrasada, cada píxel ajusta una curva en S: $\mathrm{NDWI} = a + b \Phi((h - z)/\sigma)$.
8. Hay dos lecturas de la curva: **V0**, el punto medio $z$ (la de los mapas de producción), y **MAREA-0**, el cruce con NDWI = 0 (la de las validaciones desde el 22-11-2026).
9. Las alturas están sobre el cero de la marea usada; en España se pasan a NMMA sumando una constante $C$ por sitio.
10. Demostrado en un test registrado en seis estuarios largos: el retardo reduce el error aguas arriba. No demostrado: que MAREA sea el mejor método en cualquier estuario.

---

## 1. La idea: la marea como instrumento

La marea sube y baja sobre la llanura intermareal dos veces al día. Cada vez que el satélite
pasa, la orilla del agua está a una altura conocida: la altura de la marea en ese instante.
Un punto del fondo está bajo el agua cuando la marea está por encima de su cota, y fuera del
agua cuando está por debajo. Si se mira el mismo punto en muchas imágenes, tomadas con la
marea a alturas distintas, el nivel al que pasa de seco a mojado es su cota. La marea hace
de mira de nivelación; el satélite solo tiene que decir «agua» o «no agua».

Esa idea es la de los métodos que combinan un índice de agua con la marea, como DEA
Intertidal y NIDEM (Bishop-Taylor et al., 2019). MAREA la aplica píxel a píxel y añade una
corrección: dentro de un estuario la marea no llega a la vez a todas partes. Si a un píxel
del fondo de la ría se le da la marea de la bocana, sus miradas reciben un nivel equivocado,
y su cota sale mal. MAREA estima ese retardo con las mismas imágenes y se lo aplica a cada
píxel antes de calcular su cota.

![Cuatro paneles de Villaviciosa: imágenes de bajamar a pleamar, las mismas como agua o no agua, las 97 miradas de un píxel con su curva ajustada y el mapa de cotas.](figuras/flujo_villaviciosa.png)

*De las imágenes al mapa en Villaviciosa (2023-2025): (a) imágenes de bajamar a pleamar; (b) agua o no; (c) un píxel y su curva; (d) el mismo ajuste en cada píxel.*

El resultado de MAREA para cada píxel:

* la **cota** $z$ (m), en sus dos lecturas V0 y MAREA-0 ([sección 7](#7-las-lecturas-de-la-cota-v0-y-marea-0));
* la **anchura** $\sigma$ (m): lo gradual que es el paso de seco a mojado; los mapas la usan como incertidumbre de la cota;
* el **retardo** $\tau$ (min) con que le llega la marea, y la distancia a la bocana por el agua $s$ (km).

Con la cota y el retardo se calcula además el **tiempo de emersión**, la fracción del tiempo
que el fondo pasa fuera del agua ([sección 6](#6-la-inversión-la-cota-de-cada-píxel)). Cota y
emersión son la capa base del hábitat potencial de *Nanozostera noltei*.

---

## 2. Los datos

### 2.1 Sentinel-2: B03, B08 y SCL

MAREA usa el producto Sentinel-2 de nivel 2A (reflectancia en superficie), descargado con
openEO del Copernicus Data Space Ecosystem, a 10 m, con tres bandas:

* **B03**, el verde;
* **B08**, el infrarrojo cercano;
* **SCL**, la clasificación de escena que acompaña al producto: una clase por píxel (vegetación, suelo, agua, nube, sombra...).

Las imágenes de cada estuario se guardan en almacenes Zarr, uno por año
(`pyintertidal/zarr_cube.py`, clase `ZarrCube`). La descarga va hacia atrás año a año
desde el año en curso hasta reunir 130 escenas útiles, nunca antes de 2017; cómo se hace y
cuánto cuesta lo explica el documento de la campaña de descarga (`CAMPANA.md`, en esta
misma carpeta).

### 2.2 El NDWI y el umbral 0

El índice de agua de diferencia normalizada (McFeeters, 1996) es

$$
\mathrm{NDWI} = \frac{B03 - B08}{B03 + B08}.
$$

El agua absorbe casi todo el infrarrojo cercano, así que sobre agua B08 es pequeño y el
NDWI es positivo; sobre arena, fango o vegetación B08 es mayor que B03 y el NDWI es
negativo. MAREA llama **mojada** a una mirada con NDWI > 0 y **seca** a una con NDWI ≤ 0.

El umbral 0 es el convencional del índice, y es el que usan los métodos con los que se
compara MAREA (NIDEM ya lee en 0; DEA y CXR se compararon también en 0). Dos detalles del
código:

* para decidir mojado o seco, el denominador se toma como $\max(B03 + B08, 1)$, de modo que un píxel sin señal en las dos bandas cuenta como seco;
* para la curva de la [sección 4](#4-el-modelo-del-píxel), el NDWI de un píxel con $B03 + B08 = 0$ no está definido; si la mirada es despejada, entra en el ajuste con valor 0 y cuenta como seca.

### 2.3 Qué clases SCL cuentan

| uso | clases SCL | dónde |
|---|---|---|
| **mirada despejada** de un píxel (entra en la frecuencia de agua, en el retardo y en la cota) | 4 vegetación, 5 suelo sin vegetación, 6 agua, 7 sin clasificar | `marea.CLEAR` |
| **mala** (cuenta como nube para el cribado de escenas) | 3 sombra de nube, 8 nube de probabilidad media, 9 nube de probabilidad alta, 10 cirro fino | `water.BAD_CLASSES` |
| **vota** en el mapa de referencia del cribado | 4, 5, 6 y 12 | `water.CLEAR_CLASSES` |

Las demás clases (0 sin datos, 1 saturado o defectuoso, 2 zona oscura, 11 nieve) no son ni
miradas ni malas. Dos diferencias que conviene conocer: la clase 7 cuenta como mirada pero
no vota en el mapa de referencia, y la lista de votos incluye una clase 12 que no existe en
la clasificación SCL estándar (que va de 0 a 11), así que en la práctica votan 4, 5 y 6.

### 2.4 El cribado de escenas

Una escena con nubes sobre la ría da miradas falsas. El cribado decide qué escenas entran en
el ajuste (`stability.reference_and_clouds` y `stability.filter_dates`), en dos pasadas:

1. **Mapa de referencia.** Para cada escena se calcula la fracción de píxeles malos en todo
   el marco. Las escenas con un 5 % o menos votan: cada píxel con clase de voto dice
   mojado (NDWI > 0) o seco. Un píxel es **agua estable** si al menos el 95 % de sus votos
   son mojados, **tierra estable** si al menos el 95 % son secos; el resto es la **zona de
   transición**, que se ensancha 10 píxeles con la cruz de 4 vecinos: 100 m a lo largo de
   filas y columnas y unos 70 m en diagonal. La zona de transición es donde están las
   llanuras.
2. **Nubosidad de cada escena.** Si la escena tiene un 5 % o menos de píxeles malos en
   todo el marco, esa es su nubosidad. Si tiene más, su nubosidad es la fracción de píxeles
   malos dentro de la zona de transición.

Se queda la escena si su nubosidad es del 10 % o menos. Dicho de otro modo: una escena
entra si el marco entero está despejado al 95 %, o si, aunque haya nubes tierra adentro, la
zona de transición está despejada al 90 %.

### 2.5 Píxeles intermareales y mar permanente

Antes del cribado, con **todas** las escenas del cubo, se cuenta para cada píxel cuántas
miradas despejadas tiene y en cuántas está mojado (`marea.extract`). Su frecuencia de agua
es el cociente. Un píxel es:

* **intermareal** si tiene más de 30 miradas despejadas y su frecuencia de agua está entre 0,10 y 0,90 (sin incluir los extremos);
* **mar permanente** si tiene más de 30 miradas despejadas y su frecuencia es 0,90 o más.

Solo los píxeles intermareales reciben cota. El mar permanente sirve para encontrar la
bocana ([sección 5](#5-el-retardo)). Solo `marea.reconstruct` rechaza un estuario con menos
de 3.000 píxeles intermareales; el cuaderno 02 no lo comprueba.

### 2.6 El registro y las horas reales de paso

El **registro** son las escenas que entran en los ajustes: las que pasaron el cribado y
tienen hora de adquisición y nivel de marea. En las producciones se exigen al menos 40
escenas (el valor por defecto de la biblioteca es 80; [`PARAMETROS.md`](PARAMETROS.md)).

La marea cambia hasta 1,3 cm por minuto ([sección 5](#5-el-retardo)), así que la fecha no
basta: hace falta la hora. MAREA la lee del catálogo STAC de Copernicus
(`overpass.get_overpass_times`): la hora UTC de inicio de la toma que figura en el nombre del
producto (por ejemplo `S2A_MSIL2A_20240104T110421_...` es el 4 de enero de 2024 a las
11:04:21 UTC), no el campo de fecha del catálogo, que a veces viene redondeado a las 00:00.
Si un día tiene varios productos, se queda la hora del primero que devuelve el catálogo,
que no es necesariamente el más temprano. Una escena sin hora queda fuera del
registro. En la costa cantábrica las pasadas son hacia las 11 UTC.

![NDWI de cada mirada despejada de un píxel real de Villaviciosa a lo largo de los años, en azul las mojadas y en marrón las secas.](figuras/miradas_de_un_pixel.png)

*Las miradas despejadas de un píxel real de Villaviciosa: NDWI por fecha; azul, mojadas (NDWI > 0); marrón, secas.*

---

## 3. La marea en la bocana

### 3.1 EOT20, el mareógrafo y el consenso

La marea en la bocana, $h_B(t)$ (la «frontera», `boundary`), es el nivel del agua en el
instante $t$ a la entrada del estuario. MAREA la toma de una de estas fuentes
(`pyintertidal/boundary.py`):

* **EOT20** (Hart-Davis et al., 2021), un modelo global de marea a partir de altimetría, evaluado con pyTMD en el centro de la caja del estuario. Si ese punto cae en tierra, el modelo extrapola desde el mar más próximo, sin límite de distancia.
* **Un mareógrafo** de la red IOC: su registro limpio de picos y con su mediana restada, que solo se usa a menos de 1 h de una medida.
* **El consenso**: la media de EOT20 y del mareógrafo donde el mareógrafo tiene dato, y EOT20 solo donde no lo tiene.

En el código son cuatro clases de `boundary.py`: `PyTMDBoundary` (EOT20), `GaugeBoundary`
(un mareógrafo), `InterpolatedGauges` (la mezcla de mareógrafos por distancia; con uno solo
da su nivel) y `EnsembleBoundary` (el consenso); la sección 8 del cuaderno 02 las monta
según el parámetro `gauge`. En las producciones de las rías españolas se usó el consenso con
el mareógrafo más cercano cuando tenía al menos 1.000 medidas en el periodo, y EOT20 solo en
los demás casos. En el test de los estuarios largos se usó EOT20 solo, en un punto del
borde del mar. Los registros de los mareógrafos no se redistribuyen (su licencia no lo
permite).

### 3.2 Qué altura es

Las cotas de MAREA están sobre **el cero de la marea usada**: el nivel medio de EOT20 donde
la marea es EOT20 solo, y la media de ese nivel y de la mediana del mareógrafo donde es el
consenso. Ese cero está cerca del nivel medio del mar local durante el periodo del mapa, pero
**no es un datum nacional**. Para leer las cotas en NMMA hay que sumar una constante por
sitio ([sección 8](#8-alturas-en-nmma)).

### 3.3 Lo que las imágenes no pueden medir: ganancia y cero (teorema afín)

Dentro de un estuario la marea no solo llega tarde: también puede crecer o encogerse (una
**ganancia** $\alpha$ distinta de 1) y su nivel medio puede estar desplazado (un
**desplazamiento** $c$). Supongamos que el nivel real sobre un píxel es
$\alpha h_B(t - \tau) + c$. Como el píxel está mojado cuando ese nivel supera su cota $z$,

$$
\Phi\left(\frac{\alpha h_B(t-\tau) + c - z}{\sigma}\right)
= \Phi\left(\frac{h_B(t-\tau) - z'}{\sigma'}\right),
\qquad z' = \frac{z - c}{\alpha}, \quad \sigma' = \frac{\sigma}{\alpha}.
$$

La misma serie de miradas mojadas y secas se explica igual de bien con la marea de la
bocana sin tocar y otra cota $z'$ y otra anchura $\sigma'$. Como cada píxel tiene su propia
cota y su propia anchura, cualquier ganancia y cualquier desplazamiento quedan absorbidos
píxel a píxel, y las imágenes no los distinguen. Esto es lo que se llama el **teorema afín**
(una transformación afín del nivel, $\alpha h + c$, no se ve). Lo mismo vale para la curva
continua de la [sección 4](#4-el-modelo-del-píxel), porque $a$ y $b$ son libres en cada píxel.

El **retardo**, en cambio, sí se ve. Retrasar la marea cambia el orden de los niveles entre
escenas: dos imágenes con el mismo nivel en la bocana, una en llenante y otra en vaciante,
tienen niveles distintos dentro de la ría. Ninguna cota fija puede arreglar un orden
equivocado. Por eso MAREA solo estima la fase (el retardo), con la ganancia fija en 1 por
construcción: `tide_estimators.m2a_rasch` solo tiene retardos como parámetros libres, sin
ninguna ganancia que ajustar. Consecuencia práctica: el tamaño de la
marea y su cero vienen siempre de la marea de la bocana, y un error en ellos pasa a las
cotas sin que las imágenes puedan avisar.

---

## 4. El modelo del píxel

### 4.1 Mezcla lineal y fracción inundada

Un píxel de 10 m no está entero mojado o entero seco: el sensor promedia lo que hay dentro.
Si una fracción $f$ del píxel está bajo el agua, MAREA supone que su NDWI es la mezcla lineal
del NDWI seco y del NDWI inundado:

$$
\mathrm{NDWI} \approx (1 - f) \mathrm{NDWI}_{\mathrm{seco}} + f \mathrm{NDWI}_{\mathrm{inundado}}.
$$

Es una aproximación: la mezcla es lineal en las reflectancias, y el NDWI es un cociente de
reflectancias.

El fondo dentro del píxel tampoco es plano. Cuando el agua sube hasta el nivel $h$, está
inundada la parte del píxel que está por debajo de $h$. Esa fracción es la **función de
distribución** de las cotas dentro del píxel evaluada en $h$: $f(h) = P(\text{cota} < h)$.

### 4.2 La hipótesis gaussiana

Si las cotas dentro del píxel se reparten como una campana de Gauss de media $z$ y
desviación $\sigma$, la fracción inundada es

$$
f(h) = \Phi\left(\frac{h - z}{\sigma}\right),
$$

donde $\Phi$ es la función de distribución normal estándar (la curva en S que va de 0 a 1).
Esta forma es una **hipótesis que nunca se ha contrastado formalmente**: no se ha hecho
ninguna prueba de bondad de ajuste. Lo que sí se probó es que cambiar $\Phi$ por una curva
logística o por una curva de forma libre movía la cota milímetros, así que $z$ no depende
mucho de ella.

### 4.3 La curva de inundación

Juntando las dos piezas, el NDWI de la mirada del píxel $p$ en la escena $t$ es

$$
\mathrm{NDWI}_{pt} = a_p + b_p \Phi\left(\frac{h_p(t) - z_p}{\sigma_p}\right),
$$

donde

* $a_p$ es el **nivel seco**: el NDWI del píxel totalmente seco;
* $b_p$ es el **salto** de seco a mojado, de modo que $a_p + b_p$ es el NDWI del píxel totalmente inundado;
* $z_p$ es la **cota** (m): el nivel del agua al que la curva está a medio camino, la mitad del píxel bajo el agua; con la hipótesis gaussiana, la cota media del píxel;
* $\sigma_p$ es la **anchura** (m): cuánto nivel hace falta para pasar de seco a mojado;
* $h_p(t)$ es el nivel del agua sobre el píxel en el instante $t$ (m), que se obtiene de la marea en la bocana y del retardo ([sección 5](#5-el-retardo)).

Como $a_p$ y $b_p$ son de cada píxel, se ajustan igual un fango oscuro y una arena clara.
La anchura $\sigma_p$ no se puede leer como el relieve dentro del píxel: cualquier error en
el nivel que recibe cada mirada (en la marea, en el retardo o en la hora) emborrona el paso
de seco a mojado de la misma manera, y $\sigma_p$ lo absorbe.

![Nueve paneles, tres por tramo de la ría: el NDWI de las miradas de un píxel frente a la marea que le llega, con la curva en S ajustada y su cota.](figuras/galeria_de_pixeles.png)

*Nueve píxeles de Villaviciosa, tres por tramo, elegidos al azar con una semilla fija: sus miradas frente a la marea que les llega y su curva.*

---

## 5. El retardo

### 5.1 La marea llega tarde

La marea entra en el estuario como una onda y tarda en remontarlo. En llenante, el agua
dentro está todavía más baja que en la bocana; en vaciante, todavía más alta. MAREA modela
el nivel sobre el píxel $p$ como la marea de la bocana leída un poco antes:

$$
h_p(t) = h_B\big(t - \tau(s_p)\big),
$$

donde $s_p$ es la distancia del píxel a la bocana medida por el agua (km) y $\tau$ es el
retardo (min), positivo cuando el agua de dentro va por detrás de la de la bocana.

Cuánto importa un retardo es aritmética sencilla. En una marea semidiurna de carrera $R$ y
periodo $T$, el nivel cambia como mucho $\pi R / T$ por unidad de tiempo. Con $R$ = 3 m y
$T$ = 12,42 h (745 min) son unos 1,3 cm por minuto: un retardo de 20 min mueve el nivel de
una mirada hasta unos 0,25 m.

### 5.2 La bocana, la distancia por el agua y los tramos de 3 km

* **La bocana** son los píxeles de mar permanente que tocan el borde del marco
  (`geometry.mouth_seeds`). Por defecto vale cualquier borde; se puede limitar a uno o
  varios lados (`mouth_side`) cuando el estuario sale del marco por otro sitio. Si el mar
  permanente no toca el borde, no hay bocana desde la que medir y no se puede estimar el
  retardo.
* **La distancia** $s_p$ es el camino más corto desde la bocana pasando solo por mar
  permanente y por píxeles intermareales, con vecinos en 8 direcciones (la diagonal cuenta
  $\sqrt{2}$ píxeles), multiplicado por 10 m (`geometry.along_distance`). Un píxel al que el
  agua no llega no tiene distancia: queda sin tramo y con retardo 0.
* **Los tramos** (`band`, `tide_estimators.make_bands_fixed`) cortan la distancia en trozos
  de 3 km: el tramo $k$ va de $3k$ a $3k + 3$ km. Un tramo con menos de 500 píxeles se une
  al siguiente; si el último queda con menos de 500, se une al anterior. El centro de cada
  tramo es la mediana de las distancias de sus píxeles.
* **El tramo 0**, el de la bocana, es el ancla: su retardo es 0 por construcción, porque ahí
  se confía en la marea de la bocana.

El número de tramos lo pone la longitud del estuario, no se elige. Si menos de 5.000 píxeles
tienen distancia, no se estima retardo: todo el estuario es un solo tramo con retardo 0.

![Villaviciosa sobre fondo Sentinel-2 en grises, con los píxeles intermareales coloreados por tramo de 3 km y una leyenda con la distancia, el retardo y el intervalo de cada tramo.](figuras/tramos_y_retardos.png)

*Los tramos de 3 km de Villaviciosa y el retardo de cada uno.*

### 5.3 La verosimilitud de Bernoulli perfilada

El retardo no sale de ningún modelo hidrodinámico: se lee en las mismas miradas. Para el
retardo, cada mirada se reduce a mojada o seca, así que $a_p$ y $b_p$ no intervienen.

**Por qué se puede leer.** Con un retardo equivocado, un píxel de dentro aparece seco en
llenante a niveles de la bocana a los que ya debería estar mojado, y mojado en vaciante a
niveles a los que ya debería estar seco. Sus miradas de llenante y de vaciante ponen el paso
de seco a mojado a dos niveles distintos, y ninguna cota explica las dos. Con el retardo
correcto, coinciden. (Granadeiro et al., 2021, usaron esta contradicción para medir retardos
con Sentinel-2.)

**La fórmula.** Sea $w_{pt} = 1$ si la mirada del píxel $p$ en la escena $t$ es despejada y
mojada, $d_{pt} = 1$ si es despejada y seca, y 0 en otro caso. Para un retardo $\tau_k$ del
tramo $k$ al que pertenece el píxel, la probabilidad de verlo mojado es

$$
\pi_{pt} = \Phi\left(\frac{h_B(t - \tau_k) - z}{\sigma}\right),
$$

recortada al intervalo $[10^{-4},\ 1 - 10^{-4}]$ para que una sola mirada no pese infinito.
La puntuación del tramo $k$ es

$$
\ell_k(\tau_k) = -\frac{1}{N_k} \sum_{p \in Q_k} \max_{z,\ \sigma} \sum_t \Big[ w_{pt} \log \pi_{pt} + d_{pt} \log\left(1 - \pi_{pt}\right) \Big],
$$

y la del estuario, la media de los tramos pesada por su número de píxeles:

$$
J(\tau_1, \dots, \tau_{K-1}) = \frac{\sum_k P_k \ell_k(\tau_k)}{\sum_k P_k}, \qquad 0 = \tau_0 \le \tau_1 \le \dots \le \tau_{K-1}.
$$

Los retardos elegidos son los que hacen $J$ mínima. Aquí:

* $K$ es el número de tramos;
* $Q_k$ es una muestra de como mucho 1.200 píxeles del tramo $k$, sacada con una semilla fija; en la suma solo entran los que tienen al menos 6 miradas despejadas;
* $P_k$ es el número de esos píxeles y $N_k$ la suma de sus miradas despejadas;
* el máximo se toma sobre 60 cotas $z$ repartidas entre el nivel más bajo y el más alto de la bocana en el registro, con 0,3 m de margen por cada lado, y sobre 6 anchuras $\sigma$: 0,06, 0,10, 0,15, 0,22, 0,32 y 0,45 m;
* un tramo con menos de 50 píxeles en su muestra no entra en la suma.

**Lectura física.** Cada mirada es una pregunta de sí o no: ¿estaba el agua por encima del
fondo? $\pi_{pt}$ es la probabilidad de «sí» que da el modelo. Una mirada que el modelo
esperaba (mojada con $\pi$ cerca de 1) cuesta casi nada; una contradicción (seca con
$\pi$ cerca de 1) cuesta mucho. $\ell_k$ es el coste medio por mirada. Lo importante es el
máximo interior: **para cada retardo candidato, cada píxel toma primero su mejor cota y su
mejor anchura** (eso es «perfilar»), y solo después se comparan los retardos. Así un error
de nivel constante lo absorbe la cota del píxel (teorema afín), y lo único que puede
mejorar la puntuación es poner las miradas en el orden correcto: el retardo.

![Tres paneles, uno por tramo de Villaviciosa: la puntuación por mirada frente al retardo candidato, con el mínimo marcado y el intervalo de 30 ajustes.](figuras/puntuacion_del_retardo_por_tramo.png)

*Puntuación de cada tramo de Villaviciosa frente al retardo candidato (menor es mejor); el tramo 0 está fijo en 0 min.*

### 5.4 Retardos que solo crecen tierra adentro

Un retardo de propagación se acumula: no puede bajar río arriba. Por eso los parámetros
libres no son los retardos sino sus **incrementos** de un tramo al siguiente, cada uno
entre 0 y 3 h:

$$
\tau_k = \sum_{j=1}^{k} \delta_j, \qquad 0 \le \delta_j \le 180\ \text{min}.
$$

La búsqueda es numérica (L-BFGS-B, un método cuasi-Newton con límites), empieza con todos
los retardos en 0, hace como mucho 60 iteraciones y deriva por diferencias finitas con un
paso de 0,001 h (3,6 s). No hay umbral de detección: se aplica el retardo ajustado de cada
tramo, por pequeño que sea. Un retardo negativo se pondría a 0, pero con incrementos no
negativos no puede salir.

### 5.5 El banco de mareas desplazadas

Para no recalcular la marea en cada paso de la búsqueda, se calcula una vez en una rejilla
de retardos (`tide_estimators.ShiftBank`, `marea.BANK_TAUS`): de −45 a 180 min cada 15 min
(16 series). Entre dos retardos de la rejilla se interpola linealmente. **Fuera de la
rejilla el nivel se queda en el extremo sin avisar**: con el banco de producción ningún
retardo puede pasar de 180 min, aunque la suma de incrementos lo permita. En el test de los
estuarios largos el banco se amplió a −45..300 min al ejecutarlo, porque en el Elba hacía
falta.

### 5.6 El intervalo de cada retardo (bootstrap)

Un estimador siempre devuelve un número, también donde el retardo real es 0. Para saber
cuánto se puede fiar uno de él, MAREA repite el ajuste 30 veces sobre remuestreos de las
escenas con reemplazo (cada repetición con como mucho 600 píxeles por tramo;
`tide_estimators.bootstrap_lags`) y da como **intervalo del 95 %** los percentiles 2,5 y
97,5 de esos 30 retardos. El intervalo se guarda (`tau_lo_min`, `tau_hi_min`) pero no se usa
para el mapa.

En Villaviciosa los tres tramos reciben 0, 5,0 y 20,7 min, con intervalos de 0 a 0, de 0 a
17,9 y de 13,1 a 28,7 min. El intervalo del tramo central es más ancho que su retardo: las
imágenes lo deciden solo a medias. En la Ría de Mundaka los cuatro tramos reciben 0, 9,6,
23,4 y 96,7 min. En las rías cortas el retardo sale 0 o casi 0 en todos los tramos (el Eo,
Tina Menor, Santander, Santoña; en Ferrol, menos de medio minuto).

### 5.7 Del tramo a cada píxel

El tramo es la unidad de estimación; el píxel, la de aplicación
(`tide_estimators.smooth_lag_profile`). Cada píxel recibe una media de los retardos de los
tramos y de un punto ancla de 0 min a 0 km, pesada con una campana de Gauss de 3 km de
desviación a lo largo de la distancia:

$$
\tau(s) = \frac{\sum_j K(s - c_j) \tau_j}{\sum_j K(s - c_j)}, \qquad K(d) = \exp\left(-\frac{d^2}{2 \cdot (3\ \mathrm{km})^2}\right),
$$

donde $c_j$ es el centro del tramo $j$ (y $c = 0$, $\tau = 0$ para el ancla). Después se
obliga a que no baje nunca al alejarse de la bocana, a que no sea negativo y se redondea al
minuto. Consecuencias:

* cerca de la bocana los píxeles ya reciben algún minuto (en Villaviciosa, de 1 a 4 min en el tramo 0);
* en el último tramo, que no tiene vecino más adentro, la media tira hacia abajo: en Villaviciosa sus píxeles reciben de 10 a 16 min frente a los 20,7 del tramo; en Mundaka los píxeles llegan a unos 80 min frente a los 96,7 del último tramo.

El mapa aplica, por tanto, menos retardo en el tramo interior del que encontró el ajuste.
Si el suavizado ayuda o perjudica no se ha evaluado nunca.

![El retardo frente a la distancia a la bocana en Villaviciosa: el de cada tramo con su intervalo y sus 30 ajustes bootstrap, y el escalonado que recibe cada píxel.](figuras/retardo_por_tramo_y_por_pixel.png)

*El retardo de cada tramo, con su intervalo y sus ajustes bootstrap, y el que recibe cada píxel.*

---

## 6. La inversión: la cota de cada píxel

Con su retardo $\tau_p$ (minutos enteros), cada píxel recibe en cada mirada el nivel
$h_p(t) = h_B(t - \tau_p)$ y se le ajusta la curva de la
[sección 4](#4-el-modelo-del-píxel) con el **NDWI de cada mirada**, no solo mojado o seco
(`marea.invert_series`, que llama a `elevation._fit_block`).

**Rejillas.** La cota se busca entre 50 niveles repartidos por igual entre el nivel más bajo
y el más alto de la marea de la bocana **sin retardo** en las escenas del registro; la
anchura, entre 8 valores: 0,03, 0,06, 0,10, 0,15, 0,22, 0,32, 0,45 y 0,65 m
(`marea.SG_GRID`).

**Ajuste.** Para cada par $(z, \sigma)$ de la rejilla, $\phi_t = \Phi((h_p(t) - z)/\sigma)$
es conocido y el modelo es lineal en $a$ y $b$. Con las sumas sobre las miradas
despejadas $N = \sum 1$, $S_y = \sum y_t$, $S_\phi = \sum \phi_t$,
$S_{\phi\phi} = \sum \phi_t^2$, $S_{y\phi} = \sum y_t \phi_t$ y $S_{yy} = \sum y_t^2$
(con $y_t$ el NDWI), los mínimos cuadrados dan

$$
b = \frac{N S_{y\phi} - S_\phi S_y}{N S_{\phi\phi} - S_\phi^2}, \qquad a = \frac{S_y - b S_\phi}{N},
$$

$$
L(z, \sigma) = S_{yy} - 2 a S_y - 2 b S_{y\phi} + a^2 N + 2 a b S_\phi + b^2 S_{\phi\phi}.
$$

El par con la menor suma de cuadrados $L$ da $z$ y $\sigma$ (los pares con denominador
casi nulo, menor que $10^{-9}$, no cuentan). No hay optimizador iterativo: es un barrido de
400 pares, lo que permite millones de píxeles.

**Guardas.** El píxel queda sin cota si no cumple todas:

* al menos 8 miradas despejadas;
* un salto plausible: $0{,}15 < b < 2{,}5$;
* un nivel seco plausible: $|a| < 2{,}5$.

**Regla de calidad** (`quality_min_bracket`, desde el 6-10-2026). Además, al menos 3 miradas
despejadas con el nivel $h_p(t)$ por debajo de $z$ y al menos 3 por encima. Así la cota se
lee en el propio registro del píxel y no queda clavada en un borde de los niveles que vio el
satélite. Es el valor por defecto de la producción (3). Las validaciones desde octubre
usaron 0 (sin regla), y el producto publicado de Villaviciosa se hizo antes de que existiera
la regla.

**Límite de la rejilla.** La cota no puede salir fuera del intervalo de niveles de la bocana
en el registro: MAREA no da cotas más bajas que la marea más baja vista ni más altas que la
más alta.

**Qué se guarda.** Para cada píxel intermareal: la cota (en sus dos lecturas, sección
siguiente), la anchura $\sigma$, el tramo, la distancia $s$ y el retardo aplicado; para
cada tramo: su retardo, su intervalo y los 30 retardos bootstrap. El cuaderno 02 lo guarda
en `marea_map.npz`, con un `summary.json` de resumen; la lista de claves está en
[`MAPA_DEL_CODIGO.md`](MAPA_DEL_CODIGO.md#38-los-productos). La biblioteca
original usaba otros nombres (`z`, `band`, `tau_usado_min`...), que se citan en los registros
antiguos; la equivalencia está en el [`README.md`](../README.md#de-dónde-viene-cada-pieza).

**Tiempo de emersión.** Es la fracción del tiempo en que la marea retrasada del píxel está
en su cota o por debajo, $h_B(t - \tau_p) \le z_p$, calculada sobre una serie continua de
marea del periodo (cada 10 min o cada minuto), no en los instantes de las imágenes, que
muestrean la marea de forma desigual. Un valor de 0,5 son 12 horas al día fuera del agua.
El código de esta carpeta no lo calcula: sale de `z_v0`, `tau_px_min` (de `marea_map.npz`) y
una serie continua de la misma marea en la bocana (`tide.levels`).

![Dos mapas de Villaviciosa: la cota z y la anchura sigma de cada píxel intermareal.](figuras/cota_y_anchura.png)

*Cota $z$ (V0) y anchura $\sigma$ del producto de Villaviciosa (2023-2025, hecho sin la regla de calidad).*

![Tres mapas de Villaviciosa: la cota con la marea de la bocana en todas partes, la cota de MAREA y su diferencia, que crece hacia el interior.](figuras/efecto_del_retardo.png)

*(a) Cota con la marea de la bocana en todas partes; (b) con el retardo de MAREA; (c) la diferencia. Muestra lo que cambia la corrección, no cuál se acerca más al terreno.*

---

## 7. Las lecturas de la cota: V0 y MAREA-0

La curva ajustada de un píxel tiene varios puntos que se pueden llamar «la cota». Hoy se
calculan dos.

**V0, el punto medio.** $z$, el nivel al que la curva está a medio camino entre su nivel
seco $a$ y su nivel inundado $a + b$. Es la lectura de **todos los mapas de producción**
hechos hasta hoy.

**MAREA-0, el cruce con NDWI = 0.** El nivel $z_0$ al que la curva ajustada vale
exactamente el umbral de agua:

$$
a + b \Phi\left(\frac{z_0 - z}{\sigma}\right) = 0
\quad\Longrightarrow\quad
z_0 = z + \sigma \Phi^{-1}\left(-\frac{a}{b}\right).
$$

Solo existe si 0 está estrictamente entre el nivel seco y el inundado, $a < 0 < a + b$; si
no, el píxel queda sin valor. Usa el mismo ajuste, las mismas guardas y la misma regla de
calidad que V0 (en los informes se llama $h_0$). Por ejemplo, con $a = -0{,}4$ y $b = 1{,}0$:
$-a/b = 0{,}4$, $\Phi^{-1}(0{,}4) \approx -0{,}25$ y $z_0 \approx z - 0{,}25 \sigma$. Es la
fórmula de las validaciones; en el código, `marea.reading_at_ndwi_zero`.

**Por qué se calculan las dos.** El punto medio está donde el NDWI vale $a + b/2$. Como el
agua suele estar más lejos de 0 por arriba que el fondo seco por abajo, $a + b/2$ suele ser
positivo, y entonces el punto medio queda **por encima** del cruce con 0. En las verdades
del Cantábrico, la mediana de V0 − MAREA-0 fue de +0,06 a +0,19 m, con el punto
medio por encima del cruce en el 69-99 % de los píxeles (los intervalos recorren las rías y los tamaños de ventana)
([informe del 17-11](../../3_productos/informes/cinco_metodos_2026-11-17.pdf)). Todos los
métodos con los que se compara MAREA leen en NDWI = 0, así que desde el 22-11-2026 las
validaciones leen MAREA en el mismo umbral, MAREA-0, para comparar lo mismo. El cuaderno
`02_marea_map.ipynb` escribe las dos capas.

**Cuánto difieren en error.** Con los cuatro métodos en las cuatro verdades del Cantábrico
([informe del 23-11](../../3_productos/informes/umbral_cero_4m_2026-11-23.pdf)):

| | Villaviciosa | Eo | Foz | Mundaka 2024 |
|---|---|---|---|---|
| RMSE de V0 → MAREA-0 (m) | 0,48 → 0,34 | 0,51 → 0,40 | 0,36 → 0,30 | 0,33 → 0,39 |
| sesgo mediano de V0 → MAREA-0 (m) | +0,37 → +0,22 | +0,43 → +0,35 | +0,29 → +0,16 | +0,13 → +0,02 |
| RMSE de NIDEM (m), como referencia | 0,35 | 0,40 | 0,29 | 0,40 |

* Leer en 0 quita a MAREA su exceso propio, el del punto medio, y la deja con el sesgo de NIDEM: MAREA-0 y NIDEM quedan a menos de 1,5 cm de RMSE.
* Leer en el cruce **añade dispersión** donde el 0 cae cerca de uno de los dos niveles de la curva, porque el cruce depende de $a$, $b$ y $\sigma$, no solo del centro: la desviación típica sube 3,0 cm en Foz y 4,5 cm en Mundaka 2024, y en Mundaka 2024 la RMSE sube ([informe del 23-11](../../3_productos/informes/umbral_cero_4m_2026-11-23.pdf)).
* En los seis estuarios largos, V0 tuvo más error que MAREA-0 en los seis (análisis hecho después de ver los resultados; [informe del 4-12](../../3_productos/informes/benchmark_largos_2026-12-04.pdf)).

**Decisión pendiente.** Nadie ha decidido todavía si el mapa de MAREA debe pasar a ser
MAREA-0. La evidencia favorece a MAREA-0 salvo en Mundaka 2024. Una idea sin probar:
bajar el punto medio con una constante calculada sin la verdad, que no añadiría dispersión;
habría que registrarla y probarla antes de usarla.

---

## 8. Alturas en NMMA

Las cotas de MAREA están sobre el cero de la marea usada ([sección 3.2](#32-qué-altura-es)).
En España, la referencia de las altitudes es el **NMMA**, el nivel medio del mar en
Alicante, cero de la red de nivelación (REDNAP). El paso es una suma:

$$
z_{\mathrm{NMMA}} = z + C,
$$

donde $C$ es la altura en NMMA del cero de la marea del mapa, una constante por sitio. Se
calcula con un mareógrafo de Puertos del Estado cuyo cero está enlazado con NMMA:

* para cada escena $k$, $D_k$ es la media de 25 horas (±12 h 25 min, cada 5 min) de la diferencia entre el mareógrafo y EOT20 alrededor de la escena: el nivel no mareal (nivel medio, temporales y lo estacional que EOT20 no lleva); hace falta el 80 % de los datos de la ventana;
* el cero de la escena en NMMA es $Z_0 + \tfrac{1}{2} D_k + \tfrac{1}{2} \mathrm{med}$ si el mareógrafo entra en la marea (consenso) y $Z_0 + D_k$ si no, con $Z_0$ la altura en NMMA del cero del mareógrafo (de su ficha de datum) y med la mediana de su registro;
* $C$ es la media de esos ceros sobre las escenas del mapa con dato (en las validaciones, la mediana sobre las ventanas);
* donde la marea es EOT20 solo y no hay un mareógrafo enlazado cerca, $C$ = 0,288 m (el nivel medio de 2011 de esta costa en NMMA) más el nivel no mareal de Ferrol 2 alrededor de las escenas contado desde su media de 2011 (2,161 m sobre su cero).

Las funciones están en `pyintertidal/datum.py`. Su incertidumbre (1σ) suma el enlace del
mareógrafo, el modelo de geoide (EGM08-REDNAP, 3,8 cm), el paso del mareógrafo al estuario
y la dispersión entre escenas.

| sitio | C (m) | 1σ (m) | mareógrafo del enlace |
|---|---|---|---|
| Ría de Foz | 0,3151 | 0,047 | Ferrol 2 |
| Ría del Eo | 0,3240 | 0,047 | Ferrol 2 |
| Ría de Villaviciosa | 0,3778 | 0,055 | Ferrol 2 (91 de las 97 imágenes) |
| Ría de Mundaka (Urdaibai) | 0,3742 | 0,042 | Bilbao 3 |
| Corme e Laxe (preliminar) | 0,3205 | 0,055 | Ferrol 2 |
| Noia, parte interior (preliminar) | 0,3112 | 0,055 | Ferrol 2 |
| Betanzos (preliminar) | 0,3258 | 0,055 | Ferrol 2 |
| Ferrol (preliminar) | 0,3359 | 0,047 | Ferrol 2 |
| Ortigueira (preliminar) | 0,3436 | 0,047 | Ferrol 2 |
| Tina Menor (preliminar) | 0,3739 | 0,055 | Santander 2 |
| San Vicente de la Barquera (preliminar) | 0,3737 | 0,055 | Santander 2 |
| Mogro (preliminar) | 0,3771 | 0,055 | Santander 2 |
| Bahía de Santander (preliminar) | 0,3689 | 0,055 | Santander 2 |
| Marismas de Santoña (preliminar) | 0,3750 | 0,055 | Santander 2 |

En los sitios preliminares la 1σ no se midió: se tomó la de Foz y el Eo o la de
Villaviciosa. Santander 2 solo tiene un enlace con NMMA de 1998; su cero se enlazó a través
del nivel medio de 2011 de la costa, y con el enlace de 1998 $C$ saldría unos 0,10 m más
alto. **Fuera de España este paso no existe**: las cotas se quedan sobre el cero de la
marea, y habría que buscar el equivalente del datum de cada país.

---

## 9. Qué dicen las validaciones

Una validación compara el mapa con una **verdad** independiente (un LiDAR de 10 m) en los
mismos píxeles. Las cifras son la RMSE (raíz del error cuadrático medio; RMSE² = sesgo² +
desviación típica²) y el sesgo mediano (positivo: el mapa da cotas más altas que el LiDAR).
«Mejor», «empate» o «peor» salen del intervalo del 95 % de la diferencia de RMSE, calculado
remuestreando 2.000 veces bloques de 500 m: si queda entero por debajo de 0, mejor; si
incluye el 0, empate. Las hipótesis y reglas se **registraron** por escrito antes de
calcular (las enmiendas del registro); lo que se calculó después de ver los resultados se
marca como *post hoc*.

### 9.1 Cuatro verdades del Cantábrico (LiDAR PNOA)

Villaviciosa 2020, la parte asturiana del Eo 2020, Foz 2016 y Mundaka 2024. En cada una se
usan las $n$ escenas despejadas del archivo más cercanas a la fecha del vuelo (120; 100 en
el Eo), se vuelven a ajustar los retardos en esa ventana, sin regla de calidad, y se puntúa
dentro de la máscara limpiada a mano por Fer.

* **Cinco métodos, 17-11** ([informe](../../3_productos/informes/cinco_metodos_2026-11-17.pdf)). NIDEM es el mejor en Villaviciosa, el Eo y Foz; MAREA gana solo en Mundaka 2024, por su tramo interior y su retardo. La diferencia está en el sesgo, no en la dispersión.
* **Origen del sesgo, 21-11** ([informe](../../3_productos/informes/sesgo_2026-11-21.pdf)). Todos los métodos leen por encima del LiDAR. La referencia de marea (modelo, mareógrafos, datum, elección de escenas) aporta como mucho +0,06 m. La mayor parte es la **lámina de agua** que necesita el satélite para ver mojado el píxel: +0,23 m en Villaviciosa, +0,35 en el Eo, +0,16 en Foz y +0,05 en Mundaka. La óptica del agua clara explica Foz y Mundaka; la pendiente y los fondos oscuros (praderas) explican parte del resto.

![Cuánta agua cubre ya el fondo, según el LiDAR, cuando el satélite ve el píxel mojado, en las cuatro rías, frente a lo que pide la física del agua clara.](figuras/lamina_de_agua_al_verse_mojado.png)

*Agua que ya cubre el fondo cuando el satélite ve el píxel como agua (punto, con su intervalo del 95 %) frente a lo que pide la física del agua clara (caja gris).*

* **Umbral común, 22-11, enmienda 27** ([informe](../../3_productos/informes/umbral_cero_2026-11-22.pdf)). Con todos los métodos leídos en NDWI = 0, MAREA-0 coincide con NIDEM en Villaviciosa, el Eo y Foz (todo el intervalo de la diferencia de sesgo dentro de ±0,05 m); en Mundaka no se resuelve. Cuatro métodos (CXR, F2T, Tseng, WDB) quedan aparte: los separa cómo convierten mojado/seco en cota, no el umbral. Una variante diagnóstica de MAREA que ajusta mojado/seco en vez del NDWI y admite miradas erróneas (MAREA-BL) dio la RMSE más baja en las cuatro rías, por 1-2 cm, sin prueba directa frente a MAREA-0. Las predicciones registradas se cumplieron solo en parte; el informe las detalla una a una.
* **Cuatro métodos, 23-11, enmienda 27 bis** ([informe](../../3_productos/informes/umbral_cero_4m_2026-11-23.pdf)): la tabla de la [sección 7](#7-las-lecturas-de-la-cota-v0-y-marea-0). En 0, MAREA-0 y NIDEM quedan a menos de 1,5 cm de RMSE; DEA y NIDEM, a menos de 1,3 cm. Píxeles puntuados: 17.063, 11.059, 15.916 y 7.623.

### 9.2 Seis estuarios largos (enmienda 28, test registrado)

**Diseño**, registrado el 2-12-2026 antes de calcular nada: el Elba, el Ems, el
Westerschelde, el Oosterschelde, el sur de la Bahía de San Francisco y Tauranga (Nueva
Zelanda), ninguno usado para desarrollar MAREA (salvo el Ems y la parte exterior del
Westerschelde, vistos en una validación anterior); LiDAR a 10 m; las 75 escenas más cercanas
a la fecha del LiDAR con datos en al menos el 90 % de la zona de transición; la misma marea para todos (EOT20 en un punto del borde
del mar); los cuatro métodos leídos en NDWI = 0 ([informe](../../3_productos/informes/benchmark_largos_2026-12-04.pdf)).

| RMSE del estuario entero (m) | Elba | Ems | Westerschelde | Oosterschelde | San Francisco (sur) | Tauranga |
|---|---|---|---|---|---|---|
| MAREA (MAREA-0) | **0,30** | **0,39** | 0,44 | 0,23 | **0,24** | **0,13** |
| NIDEM | 0,41 | 0,52 | 0,45 | 0,23 | 0,31 | 0,29 |
| DEA | 0,47 | 0,57 | **0,42** | **0,17** | 0,34 | 0,26 |
| CXR | 0,60 | 0,58 | 0,54 | 0,28 | 0,41 | 0,33 |

En el estuario entero, MAREA tiene el menor error en 4 de los 6; en los dos de la Escalda
(Westerschelde y Oosterschelde) gana DEA.

**Respuestas registradas:**

* Pregunta 1, ¿es MAREA claramente el mejor?: **«No demostrado»**. La regla pedía ganar de forma contundente en 4 de los 6; MAREA lo consigue en 2 (San Francisco sur y Tauranga).
* Pregunta 2, ¿se debe la ganancia al retardo?: **«El retardo explica la ganancia»**. En las zonas interiores de puntuación del Elba, el Ems y Tauranga (donde la marea llega 90 min o más después que a la bocana), quitar el retardo sube el error de MAREA 21,4, 11,1 y 23,3 cm.

**Post hoc** (calculado después de ver los resultados; no cambia las respuestas): en la
parte interior MAREA tiene el menor error en 5 de los 6 (empata con DEA en el Westerschelde
y con CXR en el Elba; pierde en el Oosterschelde, donde el retardo empeora: en el estuario
entero, 0,23 m con él y 0,20 sin él); entre 12 métodos, MAREA tiene el menor error medio (0,29 m; el siguiente,
F2T, 0,35); V0 es peor que MAREA-0 en los seis; los cuatro métodos leen por encima del
LiDAR en los seis.

![Diferencia de RMSE de MAREA-0 frente a NIDEM, DEA, CXR y MAREA-0 sin retardo, por tramo exterior, medio e interior, en los seis estuarios, con intervalos del 95 %.](figuras/delta_rmse_estuarios_largos.png)

*Diferencia de RMSE de MAREA-0 con cada método y con MAREA-0 sin retardo, por zona de puntuación (exterior, medio, interior; no son los tramos de 3 km), en los seis estuarios; por debajo de 0, MAREA-0 tiene menos error.*

**Lo que se puede publicar** ([informe del 6-12](../../3_productos/informes/publicable_2026-12-06.pdf)):
que la corrección del retardo reduce el error de las cotas intermareales aguas arriba en
estuarios largos, con un test registrado en seis estuarios no usados en el desarrollo
(título de trabajo: «Tidal-lag correction improves satellite intertidal elevations in long
estuaries: a pre-registered test in six estuaries»). Antes de enviar conviene repetir DEA
con su marea por píxel. Cualquier mejora elegida mirando estos seis estuarios (retardo solo
donde ayuda, amplitud) tiene que registrarse y probarse en estuarios nuevos.

### 9.3 Lo que no está demostrado

* Que MAREA sea el mejor método en cualquier estuario: en las rías cortas empata con NIDEM o pierde, y en la Escalda gana DEA.
* Que el retardo ayude siempre: en el Oosterschelde (y casi en el Westerschelde) MAREA sin retardo tiene menos error, y no hay todavía una regla sin verdad que diga dónde aplicarlo.
* Que $\sigma$ sea un error de la cota: no se ha calibrado contra levantamientos.
* Que la forma $\Phi$ sea la correcta ([sección 4.2](#42-la-hipótesis-gaussiana)).
* Que el sesgo común (la lámina de agua) se pueda corregir: el intento de la enmienda 25 no cumplió sus criterios.

---

## 10. Límites conocidos

1. **Las imágenes miden cuándo llega la marea, no cuánto sube ni su cero.** La ganancia y el cero vienen de la marea de la bocana ([sección 3.3](#33-lo-que-las-imágenes-no-pueden-medir-ganancia-y-cero-teorema-afín)). En los mareógrafos del Westerschelde la marea es de 1,22 a 1,49 veces la de EOT20, y MAREA no lo corrige.
2. **Un sesgo positivo común a todos los métodos.** El satélite ve mojado el píxel cuando ya hay una lámina de agua encima (+0,05 a +0,35 m en las verdades del Cantábrico). Los fondos oscuros (praderas) y las pendientes piden más agua. Nadie lo corrige todavía.
3. **El punto medio lee alto** (+0,06 a +0,19 m sobre el cruce con 0); el cruce añade dispersión donde el 0 cae cerca de un extremo de la curva y no da valor donde la curva no cruza el 0 ([sección 7](#7-las-lecturas-de-la-cota-v0-y-marea-0)).
4. **El satélite pasa siempre a la misma hora solar.** Ve siempre la misma fase de la componente solar de la marea y rara vez los extremos. En Villaviciosa, las imágenes de 2023-2025 van de −2,17 a +1,15 m en una marea de −2,40 a +2,41 m: el 69 % de la carrera. No hay cotas fuera de los niveles vistos.

   ![La marea EOT20 en la bocana de Villaviciosa en 2023-2025 como banda de rangos diarios, los niveles de las 97 imágenes como puntos y las líneas de la marea más alta y más baja y de la mirada más alta y más baja.](figuras/marea_y_niveles_vistos.png)

   *La marea en la bocana de Villaviciosa (2023-2025) y los niveles que vieron las 97 imágenes.*

5. **La forma en S es una hipótesis** sin prueba formal; cambiarla por otras movía la cota milímetros. $\sigma$ no es el relieve dentro del píxel.
6. **$\sigma$ no es una barra de error.** Toma solo 8 valores; en Villaviciosa el 14 % de los píxeles está en 0,03 m y el 12 % en 0,65 m, los extremos de la rejilla. No está calibrada contra levantamientos.
7. **Retardos de como mucho 180 min** con el banco de producción; más allá el nivel se queda en el extremo sin avisar. El Elba necesitó 300.
8. **Un solo eje.** Los tramos se cortan solo por distancia: los brazos de un estuario, o dos estuarios en el mismo marco, comparten tramos y promedian sus retardos. Hay que dibujar la caja para que haya un solo eje.
9. **El suavizado rebaja el tramo interior** (Mundaka: 96,7 min en el tramo, unos 80 en los píxeles). No se ha evaluado si conviene.
10. **El punto de la marea en la bocana.** La producción lee EOT20 en el centro de la caja. En el Ems EOT20 va 50 min adelantado en el borde del mar, y el tramo 0, fijo en 0, carga con ese error.
11. **Dónde el retardo no ayuda** (el Oosterschelde, casi el Westerschelde) no se sabe decir sin la verdad.
12. **Cobertura.** Los píxeles que se pueden puntuar son solo una parte del intermareal real, con cualquier número de escenas; una RMSE baja con pocas escenas no es habilidad.
13. **Escenas oscuras.** Algunas escenas con B08 negativo rompen la guarda de $b$ y dejan huecos en el Eo; la propuesta de enmascararlas está sin decidir ni registrar.
14. **Límites de las comparaciones.** DEA se corrió con una sola serie de marea para todos los píxeles, no con su marea por píxel; las partes interiores de los estuarios largos se eligieron después de ver los resultados; el Ems y el Westerschelde exterior se habían visto antes; la parte interior del Elba es pequeña (4.807 píxeles).
15. **Las alturas en NMMA** dependen de una constante por sitio con 1σ de 0,04 a 0,06 m, tomada prestada (no medida) en los sitios preliminares; el enlace de Santander 2 tiene una incertidumbre de unos 0,10 m.

---

## 11. Dónde está cada paso en el código

Los módulos y funciones conservan los nombres de la biblioteca original (`pyintertidal`),
para que los registros antiguos sigan apuntando al código correcto. La última columna es la
sección del cuaderno `notebooks/02_marea_map.ipynb` donde se ejecuta el paso.

| paso | módulo y función | sección del cuaderno 02 |
|---|---|---|
| Parámetros del estuario (caja, carpetas, opciones) | celda con la etiqueta `parameters` | 1 Parámetros |
| Hilos de cálculo, carpeta del código e importaciones | – | 2 Preparación |
| Centro de la caja (donde se lee EOT20) y mareógrafos cercanos | `boundary.py`: `box_centre`, `nearest_gauges` | 3 Zona de estudio |
| Leer los almacenes Zarr de cada año | `zarr_cube.py`: `ZarrCube` | 4 El cubo de datos |
| Umbral 0 del NDWI (Otsu solo como control) | `water.py`: `calibrate_threshold` | 5 Umbral de agua |
| Cribado de escenas | `stability.py`: `reference_and_clouds`, `filter_dates` | 6 Cribado de escenas |
| Frecuencia de agua, píxeles intermareales y mar permanente | `marea.py`: `extract` | 7 Frecuencia de agua y píxeles intermareales |
| Marea en la bocana (EOT20, mareógrafo, consenso) | `boundary.py`: `PyTMDBoundary`, `GaugeBoundary`, `InterpolatedGauges`, `EnsembleBoundary`; `gauges.py`: `load_cached_ioc`, `despike` | 8 Marea en la bocana |
| Hora real de cada escena y nivel de marea por escena | `overpass.py`: `load_overpass` (las horas las guarda la descarga con `get_overpass_times`) | 9 Hora de paso y marea de cada escena |
| Registro de miradas mojadas y secas | `marea.py`: `record_arrays` (mojado = despejado y NDWI > 0) | 10 Registro de miradas mojadas y secas |
| Bocana, distancia por el agua y tramos de 3 km | `marea.py`: `mouth_distance` (con `geometry.py`: `mouth_seeds`, `along_distance`); `tide_estimators.py`: `make_bands_fixed` | 11 Bocana, distancia y tramos |
| Banco de mareas desplazadas, retardo por tramo e intervalo bootstrap | `marea.py`: `delay_taus`, `delay_bank`, `fit_section_delays` (con `tide_estimators.py`: `ShiftBank`, `m2a_rasch`, `_band_nll`, `bootstrap_lags`) | 12 Retardo de cada tramo |
| Retardo de cada píxel | `marea.py`: `pixel_delays` (con `tide_estimators.py`: `smooth_lag_profile`) | 13 Retardo de cada píxel |
| Cota V0, anchura, guardas, regla de calidad y curva hipsométrica (se guarda en la 18 y se dibuja en la 19) | `marea.py`: `invert_with_delays`, `invert_series`; `elevation.py`: `_fit_block`; `hypsometry.py`: `curve_with_uncertainty` | 14 Cota V0 y regla de calidad |
| Cota MAREA-0 (cruce con NDWI = 0) | `marea.py`: `reading_at_ndwi_zero`, la fórmula de la [sección 7](#7-las-lecturas-de-la-cota-v0-y-marea-0) sobre $a$, $b$, $z$, $\sigma$ del mismo ajuste | 15 Lectura en NDWI = 0 (MAREA-0) |
| Limpieza del ruido de la máscara (mediana 3 × 3 y conexión con la ría) | `masks.py`: `clean_production` (con `median_clean`, `connect_clean`, `ria_parts`, `open_sea`) | 16 Limpieza de la máscara |
| Alturas en NMMA | `datum.py`: `mean_25h`, `zero_of_scenes`, `villaviciosa_zero`, `Z0`, `UNCERTAINTY` | 17 Alturas sobre el NMMA |
| Productos (capas, matrices y resumen, con la curva hipsométrica de la sección 14) | `marea.py`: `save_json` | 18 Productos |
| Vistas rápidas | – | 19 Vistas rápidas |
| Huellas de los almacenes Zarr, del código y de las salidas | `provenance.py`: `cube_fingerprint`, `code_fingerprint`, `file_sha256`, `library_versions` | 20 Procedencia |

Las secciones 10 a 15 también se pueden ejecutar de una vez con `marea.reconstruct`. Qué datos pasan de un paso al
siguiente, con su forma y sus unidades, está en [`MAPA_DEL_CODIGO.md`](MAPA_DEL_CODIGO.md).

**La limpieza de la máscara** (sección 16 del cuaderno) no cambia ningún valor de MAREA: solo
quita píxeles de la máscara intermareal. Tiene dos etapas:

1. **Mediana.** Un filtro de mediana de 3 × 3 píxeles, una pasada, sobre la máscara binaria
   (para una imagen de 0 y 1 es la mayoría de la ventana), y el resultado se interseca con la
   máscara: solo puede quitar píxeles.
2. **Conexión con la ría.** El mar abierto es el mar permanente que queda tras quitarle lo
   más estrecho que unos 20 píxeles (una apertura con un disco de radio 10) y que toca el
   borde del marco; el agua del estuario es el resto del mar permanente. Con la máscara y el
   agua del estuario se forman trozos conectados (8 vecinos); los trozos separados por pocos
   píxeles se unen (cada trozo se ensancha 3 píxeles, nunca hacia el mar abierto). La ría es
   el trozo que toca el mar abierto y contiene más píxeles de la etapa 1; se quita todo lo
   que queda fuera de ella.

Es la regla automática que se fijó el 23-11-2026 comparándola con las cuatro máscaras
limpiadas a mano por Fer.

---

## 12. Glosario de símbolos y términos

**Símbolos**

| símbolo | significado | unidad |
|---|---|---|
| B03, B08 | reflectancia en verde y en infrarrojo cercano de Sentinel-2 | – |
| SCL | clasificación de escena de Sentinel-2 L2A | clase |
| NDWI | índice de agua, $(B03 - B08)/(B03 + B08)$ | – |
| $h_B(t)$ | marea en la bocana en el instante $t$ | m |
| $h_p(t)$ | nivel del agua sobre el píxel $p$, $h_B(t - \tau_p)$ | m |
| $s_p$ | distancia del píxel a la bocana por el agua | km |
| $\tau$, $\tau_k$, $\tau_p$ | retardo; del tramo $k$; del píxel $p$ | min |
| $\delta_j$ | incremento del retardo del tramo $j-1$ al $j$ | min |
| $z$ | cota, punto medio de la curva (lectura V0) | m |
| $z_0$ | cota leída en el cruce con NDWI = 0 (MAREA-0; $h_0$ en los informes) | m |
| $\sigma$ | anchura de la curva | m |
| $a$, $b$ | nivel seco y salto de seco a mojado de la curva | – |
| $\Phi$, $\Phi^{-1}$ | función de distribución normal estándar y su inversa | – |
| $f$ | fracción inundada del píxel | – |
| $\alpha$, $c$ | ganancia y desplazamiento de la marea dentro del estuario (no medibles) | –, m |
| $w_{pt}$, $d_{pt}$ | 1 si la mirada es despejada y mojada (o seca); 0 si no | – |
| $\pi_{pt}$ | probabilidad de ver mojado el píxel según el modelo | – |
| $Q_k$, $P_k$, $N_k$ | muestra de píxeles del tramo $k$, sus píxeles válidos y sus miradas | – |
| $\ell_k$, $J$ | puntuación (coste por mirada) del tramo y del estuario | – |
| $K(d)$ | peso gaussiano del suavizado, 3 km de desviación | – |
| $c_j$ | centro del tramo $j$ (mediana de las distancias) | km |
| $R$, $T$ | carrera y periodo de la marea | m, min |
| $C$ | altura en NMMA del cero de la marea del mapa | m |
| $D_k$ | nivel no mareal en la escena $k$ (media de 25 h de mareógrafo menos EOT20) | m |

**Términos**

* **Mirada** (*look*): un píxel en una escena con clase SCL 4, 5, 6 o 7.
* **Mojada / seca**: mirada con NDWI > 0 / con NDWI ≤ 0.
* **Cribado**: la selección de escenas por nubosidad del marco (≤ 5 %) o de la zona de transición (≤ 10 %).
* **Mapa de referencia y zona de transición**: agua estable, tierra estable y lo demás (ensanchado 10 píxeles), según los votos de las escenas limpias.
* **Píxel intermareal**: más de 30 miradas y mojado en más del 10 % y menos del 90 %.
* **Mar permanente**: más de 30 miradas y mojado en el 90 % o más.
* **Registro**: las escenas cribadas con hora y nivel de marea que entran en los ajustes.
* **Bocana**: los píxeles de mar permanente que tocan el borde del marco.
* **Tramo** (*band*): trozo de 3 km de distancia a la bocana; tiene un retardo.
* **Banco** (`ShiftBank`): la marea de la bocana calculada con retardos de −45 a 180 min cada 15 min.
* **Verosimilitud perfilada**: puntuación de un retardo en la que cada píxel toma antes su mejor cota y anchura.
* **Bootstrap**: repetir el ajuste sobre remuestreos de las escenas para obtener un intervalo.
* **Guardas**: los mínimos que debe cumplir un ajuste (8 miradas, $0{,}15 < b < 2{,}5$, $|a| < 2{,}5$).
* **Regla de calidad**: al menos 3 miradas por debajo y 3 por encima de la cota.
* **V0 / MAREA-0**: la cota leída en el punto medio / en el cruce con NDWI = 0.
* **Teorema afín**: con miradas mojadas y secas no se distingue una marea $\alpha h + c$ de $h$; solo la fase (el retardo) es medible.
* **EOT20**: modelo global de marea a partir de altimetría.
* **NMMA**: nivel medio del mar en Alicante, cero de las altitudes en España.
* **Tiempo de emersión**: fracción del tiempo con el fondo fuera del agua.
* **Verdad**: un LiDAR independiente con el que se compara el mapa.
* **RMSE, sesgo mediano**: raíz del error cuadrático medio; mediana de mapa menos verdad.
* **Enmienda**: una entrada fechada del registro de una validación, escrita antes de calcular.
* **Post hoc**: lo calculado después de ver los resultados; vale como exploración, no como prueba.

---

## Referencias

1. Bishop-Taylor, R. et al. (2019). Between the tides: modelling the elevation of Australia's exposed intertidal zone at continental scale. *Estuarine, Coastal and Shelf Science* 223, 115-128.
2. Granadeiro, J. P. et al. (2021). Using Sentinel-2 images to estimate topography, tidal-stage lags and exposure periods over large intertidal areas. *Remote Sensing* 13(2), 320.
3. Hart-Davis, M. G. et al. (2021). EOT20: a global ocean tide model from multi-mission satellite altimetry. *Earth System Science Data* 13, 3869-3884.
4. McFeeters, S. K. (1996). The use of the Normalized Difference Water Index (NDWI) in the delineation of open water features. *International Journal of Remote Sensing* 17(7), 1425-1432.
