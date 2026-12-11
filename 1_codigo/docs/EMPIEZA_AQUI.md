# Empieza aquí

Esta página es para quien hereda MAREA y abre esta rama por primera vez. Dice en qué orden leer, dónde está cada
cosa y responde a las preguntas que salen primero. No hace falta leerlo todo el primer día: con los pasos 1 a 3 del
plan de lectura ya se entiende el método y se sabe moverse por el código.

---

## 1. MAREA en un minuto

* **Qué da:** para cada píxel de 10 m de una llanura intermareal, su **cota** (m), la **anchura** de su paso de seco a
  mojado (m) y el **retardo** con que le llega la marea (min).
* **Con qué:** cientos de imágenes Sentinel-2 de varios años (bandas B03, B08 y SCL) y la marea en la bocana del
  estuario (el modelo EOT20, solo o con un mareógrafo).
* **Cómo:** cada imagen dice si un píxel estaba mojado (NDWI > 0) o seco; la marea dice a qué altura estaba el agua en
  ese instante. El nivel al que el píxel pasa de seco a mojado es su cota.
* **Lo propio de MAREA:** dentro de un estuario largo la marea llega tarde. MAREA mide ese retardo tramo a tramo con las
  mismas imágenes y se lo aplica a cada píxel antes de calcular su cota.
* **Dos lecturas de la cota:** V0 (el punto medio de la curva, la de los mapas de producción) y MAREA-0 (el cruce con
  NDWI = 0, la de las validaciones desde el 22-11-2026).

![De las imágenes al mapa en Villaviciosa](figuras/flujo_villaviciosa.png)

---

## 2. Qué hay y qué no hay en esta rama

| Carpeta | Qué contiene |
|---|---|
| [`1_codigo/`](../README.md) | El código: la descarga (cuaderno 01), el mapa (cuaderno 02), el lanzador de campañas, la librería `pyintertidal/`, la documentación (esta carpeta) y las pruebas. |
| [`2_registros/`](../../2_registros/README.md) | Por qué se hizo cada cosa: decisiones, protocolos de validación con sus enmiendas, historia del proyecto, descargas y producciones. |
| [`3_productos/`](../../3_productos/README.md) | Lo que ya está hecho: mapas por estuario, informes en PDF, máscaras, tablas y figuras. |

**No están** los datos pesados: los almacenes Zarr con las imágenes, el modelo de marea EOT20, los registros de los
mareógrafos y el LiDAR de referencia. Van en una carpeta `data/` que no se sube al repositorio;
[`3_productos/README.md`](../../3_productos/README.md) dice qué hay en la copia completa de los datos.

---

## 3. Plan de lectura

| Paso | Qué leer o hacer | Para qué | Tiempo |
|---|---|---|---|
| 1 | Esta página, [`METODO.md`](METODO.md) secciones 0 y 1, y el [`GLOSARIO.md`](GLOSARIO.md) | La idea y las palabras | 1 h |
| 2 | El [cuaderno de ejemplo ya ejecutado](../notebooks/ejemplo/README.md) (Bahía de Santander, 2023-2025) | Ver qué sale en cada paso, con datos reales, sin instalar nada | 1 h |
| 3 | [`MAPA_DEL_CODIGO.md`](MAPA_DEL_CODIGO.md) y la cabecera de [`pyintertidal/marea.py`](../pyintertidal/marea.py) | Saber qué fichero hace qué y qué datos pasan de un paso a otro | 1 h |
| 4 | Instalar y pasar las pruebas ([`README.md`, Instalación](../README.md#instalación)) | Tener el entorno listo | 30 min |
| 5 | [`GUIA.md`](GUIA.md): el mapa de un estuario nuevo | El primer mapa propio | medio día |
| 6 | [`CAMPANA.md`](CAMPANA.md): descargas y muchos estuarios a la vez | Escalar | 1 h |
| 7 | [`METODO.md`](METODO.md) entero y [`PARAMETROS.md`](PARAMETROS.md) | El detalle de cada paso y de cada valor fijo | 1 día |
| 8 | [`2_registros/decisiones.md`](../../2_registros/decisiones.md) y los informes de [`3_productos/informes/`](../../3_productos/informes/) | Por qué el método es así y qué se sabe de su calidad | 1 día |

La guía visual, para cualquier paso: [`ARQUITECTURA.md`](ARQUITECTURA.md), el código y el método en diagramas sencillos.

---

## 4. El recorrido de los datos

```mermaid
flowchart LR
    A["Copernicus Data Space<br/>(openEO)"] -->|cuaderno 01| B[("almacenes Zarr<br/>un año por almacén")]
    B -->|cuaderno 02| C["cribado, máscara,<br/>marea en la bocana,<br/>retardos, cota"]
    T["EOT20<br/>(+ mareógrafo IOC)"] --> C
    C --> D[("data/maps/&lt;site&gt;/<br/>GeoTIFF, npz, summary.json")]
    L["lista de estuarios<br/>estuaries/*.json"] -->|scripts/run_campaign.py| A
```

El detalle, función por función, está en [`MAPA_DEL_CODIGO.md`](MAPA_DEL_CODIGO.md#1-la-cadena-completa-en-una-figura).

---

## 5. Quiero...

| Quiero... | Dónde |
|---|---|
| entender el método | [`METODO.md`](METODO.md) |
| saber qué significa una palabra o una variable | [`GLOSARIO.md`](GLOSARIO.md) |
| ver un mapa ya hecho | [`3_productos/mapas/`](../../3_productos/mapas/) |
| hacer el mapa de un estuario nuevo | [`GUIA.md`](GUIA.md) |
| bajar las imágenes de un estuario | [`GUIA.md`, sección 3](GUIA.md#3-planificar-y-descargar), cuaderno [`01_download_site.ipynb`](../notebooks/01_download_site.ipynb) |
| lanzar muchos estuarios | [`CAMPANA.md`](CAMPANA.md), [`scripts/run_campaign.py`](../scripts/run_campaign.py) |
| elegir estuarios de Europa | [`estuaries/europe.json`](../estuaries/europe.json) y su mapa [`europe_map.html`](../estuaries/europe_map.html) (se abre en el navegador) |
| saber cuántos créditos costará | [`CAMPANA.md`, sección 7](CAMPANA.md#7-créditos-estimación-libro-y-tope); el plan del cuaderno 01 |
| encontrar dónde se calcula algo | [`MAPA_DEL_CODIGO.md`](MAPA_DEL_CODIGO.md#2-el-mapa-de-un-estuario-sección-a-sección) |
| cambiar un valor del método | [`PARAMETROS.md`](PARAMETROS.md), y antes, [la costumbre del proyecto](#7-costumbres-del-proyecto) |
| añadir otra fuente de marea u otra lectura | [`MAPA_DEL_CODIGO.md`, sección 7](MAPA_DEL_CODIGO.md#7-cómo-ampliar-o-cambiar-algo) |
| leer un mapa en Python | [`MAPA_DEL_CODIGO.md`, sección 3.8](MAPA_DEL_CODIGO.md#38-los-productos) |
| saber qué está demostrado y qué no | [`METODO.md`, secciones 9 y 10](METODO.md#9-qué-dicen-las-validaciones) |
| saber por qué se decidió algo | [`2_registros/decisiones.md`](../../2_registros/decisiones.md) |
| arreglar un fallo | [`GUIA.md`, sección 7](GUIA.md#7-si-algo-falla); [`CAMPANA.md`, sección 8](CAMPANA.md#8-reanudar-tras-un-fallo) |

---

## 6. Preguntas frecuentes

**¿Puedo hacer un mapa sin descargar nada?** Hace falta el cubo del estuario en almacenes Zarr. Si el estuario ya se
descargó, basta con copiar su carpeta a `data/stores/<site>/`; si no, se baja con el cuaderno 01, que gasta créditos de
openEO. El cuaderno 01 con `plan_only = True` (el valor por defecto) solo consulta el catálogo y no gasta nada.

**¿Cuánto tarda y cuánto ocupa?** Un mapa tarda de 4 a 50 min según el tamaño del estuario y ocupa de 1 a 5 GB de
memoria con `threads = 3`. Un año de imágenes de un estuario mediano ocupa unos 100 MB en Zarr.

**¿Qué cota uso, V0 o MAREA-0?** Las dos salen en cada mapa (`z_v0.tif`, `z_marea0.tif`). V0 es la de los mapas de
producción; MAREA-0 es la que se usa para comparar con otros métodos y con el LiDAR, porque todos se leen en NDWI = 0.
La diferencia y su porqué están en [`METODO.md`, sección 7](METODO.md#7-las-lecturas-de-la-cota-v0-y-marea-0).

**¿Sobre qué cero están las cotas?** Sobre el cero de la marea usada en la bocana, no sobre un datum nacional. En
España, `datum_rule = 'spain'` calcula la constante C y, si se conoce, añade `z_nmma.tif`, sobre el NMMA. C solo se
conoce sin mareógrafo o con uno de los que tienen su cero sobre el NMMA (`bil3`, `fer2` o `san2`).

**¿Hace falta un mareógrafo?** No. Sin mareógrafo (`gauge = ''`) la marea sale solo de EOT20. El mareógrafo mejora la
marea en la bocana cuando tiene datos cerca de las fechas de las imágenes.

**¿Funciona fuera de España?** Sí. Solo la sección 17 (alturas sobre el NMMA) es española; fuera se deja
`datum_rule = ''`. En mares casi sin marea (Báltico, Mediterráneo) el método apenas tiene con qué trabajar.

**¿Cuándo importa el retardo?** En estuarios largos, aguas arriba. En el test registrado de seis estuarios largos,
quitar el retardo subió el error de la parte interior entre 11 y 23 cm en el Elba, el Ems y Tauranga, donde la marea
llega 90 min o más tarde que a la bocana; en el Oosterschelde, en cambio, el retardo empeoró el resultado. Véase
[`METODO.md`, sección 9.2](METODO.md#92-seis-estuarios-largos-enmienda-28-test-registrado).

**¿Cómo sé si un mapa ha salido bien?** En la tabla de la sección 12 del cuaderno 02, el retardo del último tramo y su
intervalo no deben pegarse a `max_delay_min`; en las vistas rápidas de la sección 19, la máscara debe seguir la llanura
y `sigma` ser pequeña en las llanuras abiertas. La comparación con un LiDAR es la única prueba de calidad; llega en
la segunda entrega.

**¿Por qué los nombres del código están en inglés y los comentarios en español?** Los módulos y las funciones conservan
los nombres de la librería original, para que los registros antiguos sigan apuntando al código correcto. Las claves de
salida se renombraron al inglés; las equivalencias están en la sección 18 del cuaderno 02 y en el
[`README.md`](../README.md#de-dónde-viene-cada-pieza). Los comentarios y la documentación están en español.

**¿Qué hago si cambio el código?** Pasa las pruebas (`python -m pytest -q tests`). Si el cambio toca un valor o un paso
del método, lee antes la sección siguiente.

---

## 7. Costumbres del proyecto

Son las reglas con las que se ha trabajado. Seguirlas mantiene los resultados comparables y defendibles.

* **Registrar antes de calcular.** Una validación empieza por un protocolo escrito (qué se compara, con qué datos, qué
  resultado se espera y qué se considera éxito). Cada cambio posterior es una enmienda fechada, escrita antes de ver los
  números. Lo calculado después de ver los resultados se marca como *post hoc*. Los protocolos están en
  [`2_registros/protocolos/`](../../2_registros/protocolos/).
* **Un cuaderno por experimento.** Cada resultado sale de un cuaderno que se ejecuta entero y se guarda ejecutado, con su
  procedencia (`provenance.json`), para poder rehacerlo.
* **No cambiar los valores fijos sin dejarlo escrito.** Cambiar uno de [`PARAMETROS.md`](PARAMETROS.md) da otro método;
  los mapas anteriores dejan de ser comparables.
* **Los datos no van al repositorio.** Los almacenes, el modelo de marea y los registros de mareógrafos viven en `data/`.
  Los registros IOC tienen licencia no comercial: no se redistribuyen.
* **Las descargas pasan por openEO, con tope de créditos.** Nunca se lanza una descarga sin `--cap`. Un trabajo fallido
  también se cobra.
* **Figuras con datos reales.** Ni píxeles ni mareas simulados en las figuras, tampoco en los esquemas.
* **Informes cortos.** Dos páginas, pocas tablas, y los detalles en un anexo aparte.
