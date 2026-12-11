"""gauges.py: los registros de los mareógrafos IOC, leídos de la copia local, y su limpieza.

Qué hace
    Lee el registro de un mareógrafo de la red IOC (Sea Level Station Monitoring Facility) de la copia local de
    sus trozos JSON en bruto, ``ioc_<código>_<inicio>_<fin>.json``, y le quita lo que no es nivel del mar: los
    picos (por ejemplo valores centinela de -10 m) y las mesetas de un sensor atascado.

Dónde encaja
    Sección 8 «Marea en la bocana» del cuaderno 02: el mareógrafo del consenso (``load_cached_ioc`` y ``despike``;
    luego el cuaderno le resta su mediana y lo pasa a ``boundary.GaugeBoundary``). Sección 17 «Alturas sobre el
    NMMA»: el mareógrafo de la regla de Villaviciosa (Ferrol 2, ``fer2``) cuando no hay mareógrafo en la bocana.
    Sección 20 «Procedencia»: ``cached_chunks`` da los ficheros cuya huella se guarda. Usa
    ``boundary.PERIODS_H`` y ``boundary.hours_since_epoch``.

    Aquí no se descarga nada: un mareógrafo sin trozos en la copia da None, y decide quien llama (el cuaderno 02
    se para con un error claro cuando el mareógrafo que se le dio no tiene registro).

Contenido
    despike          quita picos y mesetas de un registro
    cached_chunks    los ficheros de la copia local de un mareógrafo
    load_cached_ioc  el registro completo de un mareógrafo como tabla (time, level_m)

Licencia
    Los datos de nivel del mar de IOC se distribuyen con licencia CC BY-NC; por eso los registros no se
    redistribuyen con el código.

Más detalle: docs/METODO.md, sección 3.1. Los umbrales de ``despike`` (ventana de 61 min, 0,75 m, 6 m, 2,5 m) son
los valores por defecto que usa el cuaderno 02 y no figuran en docs/PARAMETROS.md.
"""

from __future__ import annotations   # anotaciones de tipo como texto (compatibilidad entre versiones de Python)

import os                            # rutas de la copia local

import numpy as np                   # el ajuste armónico; pandas se importa dentro de las funciones


def despike(df, window="61min", max_dev_m=0.75, max_abs_m=6.0, harmonic_cap_m=2.5):
    """Quita de un registro IOC lo que no es nivel del mar.

    Dos reglas:

    - picos (por ejemplo centinelas de -10 m): se quita una medida cuando está a más de ``max_dev_m`` de la
      mediana móvil de su ventana ``window`` (ventana en tiempo, centrada en la medida) o a más de ``max_abs_m``
      de la mediana de todo el registro;
    - mesetas de un sensor atascado: si quedan más de 5.000 medidas buenas, se quita una medida cuando está a más
      de ``harmonic_cap_m`` del ajuste armónico del propio registro (las componentes de ``boundary.PERIODS_H``,
      por mínimos cuadrados). El ajuste se hace dos veces, la segunda sin las medidas que quitó la primera. Para
      que sea rápido, se ajusta con una de cada ``step`` medidas buenas, con ``step`` = parte entera de
      (medidas buenas / 200.000), como mínimo 1: los registros con menos de 400.000 medidas buenas se ajustan
      enteros, y los más largos con entre 200.000 y 300.000 filas.

    Las mesetas no son picos: si el sensor repite un valor durante más tiempo que la ventana, la mediana móvil
    lo acompaña y la primera regla no lo ve; solo se ve comparando con la marea que debería haber, que es lo que
    da el ajuste armónico.

    Parámetros
    ----------
    df : tabla de pandas con las columnas ``time`` (instantes UTC) y ``level_m`` (m sobre el cero del mareógrafo),
        tal como la da ``load_cached_ioc``.
    window : str de pandas, la anchura de la ventana de la mediana móvil (61 min).
    max_dev_m : float, distancia máxima (m) a la mediana móvil.
    max_abs_m : float, distancia máxima (m) a la mediana de todo el registro.
    harmonic_cap_m : float o None, distancia máxima (m) al ajuste armónico; None se salta la segunda regla.

    Devuelve
    --------
    Una tabla (time, level_m) sin las medidas quitadas, ordenada por tiempo y sin instantes repetidos. ``level_m``
    sigue en m sobre el cero del mareógrafo (los valores que quedan no se modifican).

    Quién la llama: las secciones 8 y 17 del cuaderno 02.
    """
    import pandas as pd                                      # series temporales y ventanas móviles en tiempo

    from .boundary import PERIODS_H, hours_since_epoch       # periodos de las componentes y fases desde EPOCH

    # el registro como serie temporal (índice = instantes), sin instantes repetidos y en orden temporal
    series = pd.Series(df["level_m"].to_numpy(float), index=pd.DatetimeIndex(df["time"]))
    series = series[~series.index.duplicated()].sort_index()   # se queda la primera de cada instante repetido
    # anomalía: nivel menos la mediana de todo el registro (m), para comparar con max_abs_m
    anomaly = series - series.median()
    # mediana móvil de la anomalía en una ventana de 61 min centrada en cada medida (m)
    rolling_median = anomaly.rolling(window, center=True).median()
    # regla de los picos: cerca de su mediana móvil y no demasiado lejos de la mediana del registro
    ok = ((anomaly - rolling_median).abs() <= max_dev_m) & (anomaly.abs() <= max_abs_m)
    ok = ok.to_numpy()                                       # bool (medidas,): True = medida buena
    # regla de las mesetas, solo con registros largos (más de 5.000 medidas buenas)
    if harmonic_cap_m is not None and ok.sum() > 5000:
        hours = hours_since_epoch(series.index)              # float (medidas,), horas desde 1992-01-01
        values = anomaly.to_numpy()                          # float (medidas,), m
        # matriz de diseño: una constante y un coseno y un seno por componente (1 + 2 x 12 = 25 columnas)
        columns = [np.ones_like(hours)]
        for name in PERIODS_H:                               # las 12 componentes, siempre en el mismo orden
            omega = 2 * np.pi / PERIODS_H[name]              # frecuencia angular (rad/h)
            columns += [np.cos(omega * hours), np.sin(omega * hours)]
        design = np.column_stack(columns)                    # float (medidas, 25)
        # dos pasadas: la segunda se ajusta sin las medidas que la primera dejó fuera
        for _ in range(2):
            fit_rows = ok.copy()                             # las medidas buenas hasta ahora
            step = max(1, int(fit_rows.sum() // 200000))          # una de cada step: unas 200.000 filas bastan
            rows = np.flatnonzero(fit_rows)[::step]          # índices de las filas del ajuste
            # mínimos cuadrados: la constante y la amplitud del coseno y del seno de cada componente
            coefficients = np.linalg.lstsq(design[rows], values[rows], rcond=None)[0]
            # residuo de cada medida (también las ya quitadas) respecto a la marea ajustada (m)
            residual = values - design @ coefficients
            # fuera las que se alejan más de harmonic_cap_m; nunca vuelve a entrar una medida ya quitada
            ok = ok & (np.abs(residual) <= harmonic_cap_m)
    # las medidas buenas con su nivel original (no la anomalía)
    return pd.DataFrame({"time": series.index[ok], "level_m": series.to_numpy()[ok]})


def cached_chunks(code, cache_dir):
    """Los ficheros de la copia local IOC del mareógrafo ``code`` en ``cache_dir``, ordenados por nombre.

    Parámetros
    ----------
    code : str, el código IOC del mareógrafo (por ejemplo ``"san2"``).
    cache_dir : carpeta de la copia local (``gauges_dir`` del cuaderno 02).

    Devuelve
    --------
    Lista de rutas (str) ``ioc_<code>_*.json``, ordenadas por nombre; vacía si no hay ninguna.

    Quién la llama: ``load_cached_ioc`` y la sección 20 «Procedencia» del cuaderno 02 (huella de los trozos).
    """
    import glob                                              # búsqueda de ficheros por patrón

    # todos los trozos del mareógrafo, en orden de nombre (que es el orden de fechas de inicio)
    return sorted(glob.glob(os.path.join(cache_dir, f"ioc_{code}_*.json")))


def load_cached_ioc(code, cache_dir):
    """Un registro IOC de la copia local como tabla (time, level_m), o None cuando no hay nada en la copia.

    Se leen y se juntan todos los trozos del mareógrafo; cuando la estación da varios sensores, se queda el que
    tiene más medidas. Los instantes se ordenan y se quitan los repetidos (los trozos se solapan). ``level_m`` está
    en m sobre el cero propio del mareógrafo (el cero del mareógrafo, no el NMMA).

    Parámetros
    ----------
    code : str, el código IOC del mareógrafo.
    cache_dir : carpeta de la copia local.

    Devuelve
    --------
    Tabla de pandas con ``time`` (datetime64, UTC) y ``level_m`` (float, m), ordenada y sin instantes repetidos ni
    valores vacíos; o None si el mareógrafo no tiene trozos (nunca se descarga nada).

    Quién la llama: las secciones 8 y 17 del cuaderno 02.
    """
    import json                                              # los trozos son JSON

    import pandas as pd                                      # la tabla del registro

    # cada trozo es una lista de medidas IOC (diccionarios con stime, slevel y sensor); se juntan todas
    raw = []
    for path in cached_chunks(code, cache_dir):              # los trozos en orden de nombre
        with open(path, encoding="utf-8") as handle:
            raw += json.load(handle)                         # se añaden sus medidas a la lista
    # nada en la copia: None, y decide quien llama
    if not raw:
        return None                                          # sin registro; nunca se descarga aquí
    frame = pd.DataFrame(raw)                                # una fila por medida
    # varios sensores en la misma estación: se queda el que más medidas tiene en todos los trozos
    if "sensor" in frame:
        frame = frame[frame["sensor"] == frame["sensor"].value_counts().idxmax()]   # el sensor más frecuente
    # stime -> instante, slevel -> nivel (m; lo que no sea número pasa a NaN); sin vacíos, ordenado, sin repetidos
    return (pd.DataFrame({"time": pd.to_datetime(frame["stime"]),
                          "level_m": pd.to_numeric(frame["slevel"], errors="coerce")})   # m sobre el cero del mareógrafo
            .dropna().sort_values("time").drop_duplicates("time"))   # los trozos se solapan: un valor por instante
