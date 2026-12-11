# -*- coding: utf-8 -*-
"""download: bajar las imágenes Sentinel-2 de un estuario con openEO y guardarlas como almacenes Zarr anuales.

Qué hace
    Reúne los cuatro módulos de la descarga. Importar el paquete no ejecuta nada: cada módulo se
    importa por separado (``from pyintertidal.download import plan as planner``, como hace el
    cuaderno 01).

Dónde encaja
    Lo usa el cuaderno ``notebooks/01_download_site.ipynb``, que ``scripts/run_campaign.py`` lanza
    para cada estuario de una lista. El recorrido de un año es siempre el mismo:

        plan (catálogo y créditos) -> reserva en el libro de créditos -> trabajo de openEO
        -> netCDF en disco -> cierre de la reserva con el coste real -> hora de paso de cada
        escena en ``overpass_times.json`` -> almacén Zarr del año -> verificación bit a bit
        -> ``complete = 1`` -> borrado del netCDF (salvo ``keep_netcdf = True``)

    Cada paso deja un fichero en disco, así que volver a lanzar el cuaderno continúa donde se cortó.

Contenido
    plan     el catálogo (gratis): imágenes por año, el marco de la caja y la estimación de créditos
    jobs     los trabajos de openEO: grafo de procesos, creación, recuperación, sondeo y descarga
    credits  el libro de créditos que comparten las descargas en paralelo y el tope que no deben pasar
    to_zarr  el netCDF (o los netCDF) de un año -> el almacén Zarr del año, comprobado bit a bit

Más detalle: docs/CAMPANA.md; parámetros del cuaderno 01 en docs/PARAMETROS.md.
"""
