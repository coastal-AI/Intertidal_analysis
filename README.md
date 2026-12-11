# MAREA: traspaso del proyecto

MAREA hace mapas de la cota del intermareal de estuarios y rías con el archivo de Sentinel-2. Cada imagen dice qué
píxeles están mojados y la marea dice a qué altura estaba el agua en ese momento. Con los cientos de imágenes de varios
años, cada píxel queda situado en altura. En los estuarios largos la marea llega tarde a la parte interior, y MAREA
mide ese retardo tramo a tramo antes de calcular las cotas.

Esta rama reúne lo necesario para seguir el trabajo, en tres carpetas enlazadas entre sí:

| Carpeta | Qué contiene | Empieza por |
|---|---|---|
| [`1_codigo/`](1_codigo/) | Solo el código fundamental: la descarga de Sentinel-2 a almacenes Zarr, el mapa MAREA de un estuario y la campaña en paralelo de muchos estuarios. Lleva el método explicado paso a paso. | [`1_codigo/README.md`](1_codigo/README.md) |
| [`2_registros/`](2_registros/) | Los registros: decisiones, protocolos prerregistrados con sus enmiendas, historia del proyecto y resúmenes de las descargas y producciones. | [`2_registros/README.md`](2_registros/README.md) |
| [`3_productos/`](3_productos/) | Los productos: mapas por estuario, informes en PDF, máscaras, tablas y figuras. | [`3_productos/README.md`](3_productos/README.md) |

## Cómo se enlazan

* Cada producto de `3_productos/` dice qué cuaderno de `1_codigo/` lo genera y qué registro de `2_registros/` lo
  respalda.
* Cada registro de `2_registros/` apunta al código y a los productos a los que se refiere.
* El documento del método, [`1_codigo/docs/METODO.md`](1_codigo/docs/METODO.md), cita los informes de
  `3_productos/informes/` para cada resultado.

## Por dónde empezar

**Lee primero [`1_codigo/docs/EMPIEZA_AQUI.md`](1_codigo/docs/EMPIEZA_AQUI.md).** Trae un plan de lectura por pasos,
una tabla «quiero... → dónde» y las preguntas frecuentes. Después:

1. Para ver qué sale en cada paso sin instalar nada: el
   [cuaderno de ejemplo ya ejecutado](1_codigo/notebooks/ejemplo/README.md) (Bahía de Santander, 2023-2025).
2. Para entender el método: [`1_codigo/docs/METODO.md`](1_codigo/docs/METODO.md) y el
   [`GLOSARIO.md`](1_codigo/docs/GLOSARIO.md).
3. Para moverse por el código: [`1_codigo/docs/MAPA_DEL_CODIGO.md`](1_codigo/docs/MAPA_DEL_CODIGO.md).
4. Para hacer el mapa de un estuario nuevo: [`1_codigo/docs/GUIA.md`](1_codigo/docs/GUIA.md).
5. Para lanzar muchos estuarios a la vez: [`1_codigo/docs/CAMPANA.md`](1_codigo/docs/CAMPANA.md).
6. Para saber por qué se hizo cada cosa: [`2_registros/decisiones.md`](2_registros/decisiones.md).

## Lo que no está en esta rama

Los cubos de Sentinel-2, las extracciones intermedias, el LiDAR de referencia, los ficheros del modelo de marea EOT20 y
los registros de los mareógrafos no se suben al repositorio, por tamaño o por licencia. El código los descarga o los
lee de una carpeta local; [`3_productos/README.md`](3_productos/README.md) lista qué hay en la copia completa de los
datos.

La validación frente al LiDAR (comparación con NIDEM, DEA y CXR) se añadirá en una segunda entrega.

## Licencias

El código tiene licencia MIT ([`LICENSE`](LICENSE)). Los textos, figuras, tablas y mapas tienen licencia CC BY 4.0,
salvo los mapas que usan registros de mareógrafos IOC, que son CC BY-NC 4.0 ([`LICENSE-docs.md`](LICENSE-docs.md)).
