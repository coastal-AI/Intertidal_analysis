# Licencia de los textos, figuras y datos

Todo lo que en esta rama no es código fuente tiene licencia Creative Commons Atribución 4.0 Internacional (CC BY 4.0),
https://creativecommons.org/licenses/by/4.0/legalcode.es. Esto incluye los documentos, el texto de los cuadernos, las
figuras, las tablas, los registros y los mapas, salvo las excepciones de abajo.

Copyright (c) 2026 Jorge Alías Álvarez, Fernando García-González, Pablo González.

El código fuente tiene licencia MIT: véase [`LICENSE`](LICENSE). Es código el paquete `pyintertidal`, los scripts,
las pruebas y las celdas de código de los cuadernos.

## Excepción: mapas que usan mareógrafos

Algunos mapas de `3_productos/mapas/` toman la marea en la bocana de un mareógrafo de la red IOC. Esos datos son de uso
no comercial, así que esos mapas tienen licencia **CC BY-NC 4.0**
(https://creativecommons.org/licenses/by-nc/4.0/legalcode.es). El catálogo [`3_productos/README.md`](3_productos/README.md)
indica la licencia de cada sitio.

## Datos y servicios de terceros

Conservan su propia licencia y hay que citarlos cuando se reutiliza lo que deriva de ellos:

* **Sentinel-2.** Los productos contienen datos Copernicus Sentinel modificados (2015-2026), procesados con openEO en
  el Copernicus Data Space Ecosystem. Los datos Copernicus Sentinel son libres, completos y abiertos (aviso legal de
  los datos Copernicus Sentinel).
* **Modelo de marea EOT20.** Hart-Davis, M., Piccioni, G., Dettmering, D., Schwatke, C., Passaro, M. y Seitz, F.
  (2021). EOT20: a global ocean tide model from multi-mission satellite altimetry. SEANOE,
  [doi:10.17882/79489](https://doi.org/10.17882/79489). CC BY 4.0. Los ficheros del modelo no se distribuyen aquí.
* **Registros de mareógrafos.** Proceden del IOC Sea Level Station Monitoring Facility (VLIZ/IOC),
  [doi:10.14284/482](https://doi.org/10.14284/482), con licencia de uso no comercial (CC BY-NC 4.0). Los registros
  no se distribuyen aquí; el código los lee de una copia local.
* **LiDAR de referencia.** Las validaciones usan los modelos digitales del PNOA (CNIG, CC BY 4.0 scne.es). Los
  modelos no se distribuyen aquí; las máscaras de `3_productos/mascaras/` derivan de ellos.
