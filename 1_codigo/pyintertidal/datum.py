"""datum.py: la constante C que pasa una cota MAREA a altura sobre el NMMA (solo en España).

Qué hace
    Las cotas de MAREA están sobre el cero del nivel de la marea en la bocana (el cero de la marea usada,
    docs/METODO.md, sección 3.2), que no es un datum nacional. Una altura sobre el NMMA (REDNAP, el nivel medio del
    mar en Alicante; el datum del LiDAR del PNOA) es

        z_NMMA = z_nivel + C,

    con C la altura sobre el NMMA del cero de la marea del mapa, una constante por sitio. Este módulo tiene las
    constantes y las fórmulas; el cálculo lo monta la sección 17 del cuaderno 02.

De dónde sale C
    En una escena k del registro, el cero del nivel, en m sobre el NMMA, es

        cero_k = Z0 + 0.5 D_k + 0.5 med   donde el mareógrafo de la marea en la bocana lee en la escena,
                 Z0 + D_k                 donde no lee,

    con Z0 el cero del mareógrafo (CERO REDMAR) sobre el NMMA, med la mediana del registro del mareógrafo en la
    copia local (la que se le resta en la sección 8 del cuaderno), y D_k la media de 25 horas de
    (mareógrafo - EOT20) alrededor de la escena: el nivel no mareal (nivel medio del mar sobre el cero del
    mareógrafo, temporales y la parte estacional que no coincide con los términos estacionales de EOT20).

    Por qué esa fórmula. El mareógrafo mide G = E + D_k sobre su cero (la marea, que se supone la de EOT20, E, más
    el nivel no mareal), así que el agua está a Z0 + E + D_k sobre el NMMA. El nivel de la marea en la bocana es
    el consenso h = (E + (G - med)) / 2 = E + 0.5 D_k - 0.5 med donde el mareógrafo lee, y h = E (EOT20 solo)
    donde no lee. El cero del nivel es la diferencia entre las dos alturas del agua, (Z0 + E + D_k) - h, que da
    las dos líneas de arriba.

    Para un nivel de EOT20 solo (sin mareógrafo en el sitio), cero_k = 0.288 + (D_k en Ferrol2 - 2.161): la regla
    de Villaviciosa. 0.288 m es el nivel medio del mar de 2011 en esta costa sobre el NMMA y 2.161 m es la media
    de 2011 de Ferrol2 sobre su CERO REDMAR; D_k - 2.161 es lo que el nivel no mareal de Ferrol2 se aparta de su
    media de 2011 en la escena k, y se supone igual en el estuario.

    C es la media de cero_k sobre las escenas del registro que tienen D_k.

Dónde encaja
    Sección 17 «Alturas sobre el NMMA» del cuaderno 02, solo con ``datum_rule = 'spain'``: arma la rejilla de
    instantes a ±12 h 25 min de cada escena con ``HALF_MIN`` y ``STEP_MIN``, lee en ella EOT20 y el mareógrafo
    (el de la bocana sobre su propio cero o, sin mareógrafo, Ferrol2), calcula D_k con ``mean_25h``, los ceros con
    ``zero_of_scenes`` más ``Z0`` o con ``villaviciosa_zero``, y C como su media; la 1σ se toma de ``UNCERTAINTY``.
    La sección 18 escribe la capa ``z_nmma`` = cota V0 + C.

Contenido
    Z0                         cero de cada mareógrafo (CERO REDMAR) sobre el NMMA (m)
    MSL2011_NMMA, FER2_MSL2011 nivel medio de 2011 en NMMA y media de 2011 de Ferrol2 sobre su cero (m)
    HALF_MIN, STEP_MIN         media ventana de 25 h y paso de la media (min)
    UNCERTAINTY                1σ de C (m) en las verdades de validación
    zero_of_scenes             cero_k de cada escena de un sitio con mareógrafo
    villaviciosa_zero          cero de un nivel de EOT20 solo (regla de Villaviciosa)
    mean_25h                   D_k, la media de 25 h de (mareógrafo - EOT20) alrededor de cada escena

Fuentes (consultadas el 2026-11-09):
  Bilbao3 (REDMAR 3114): la señal de nivelación MAREOG.2-NEW está a 4.891 m sobre el NMMA y a 6.954 m sobre el
      CERO REDMAR (2009), así que Z0 = -2.063 m; https://portus.puertos.es/Portus/pdf/datums/3114.pdf
  Ferrol2 (REDMAR 3217): la señal NGX-804 = REDNAP 4583018, H 3.6793 m; el CERO REDMAR está 5.559 m por debajo,
      así que Z0 = -1.880 m; https://portus.puertos.es/Portus/pdf/datums/3217.pdf
  Nivel medio del mar de 2011 sobre el NMMA (0.288 m en esta costa: Ferrol2 +0.282, A Coruña +0.287,
      Bilbao3 +0.296):
      https://portus.puertos.es/Portus/pdf/referencias/Descripcion_Referencia_NivelDelMar_es.pdf
  Santander2 (san2): no se usa ningún enlace de su CERO REDMAR con el NMMA; su cero efectivo es
      Z0_eff = 0.288 - 2.846 = -2.558 m, con 2.846 m la media de 2011 de Santander2 sobre su CERO REDMAR (la regla
      de tipo Villaviciosa de notebooks/validation/est10_datum_cantabria.ipynb, 2026-11-24, un cuaderno del
      repositorio original cuyas tablas están en 3_productos/tablas/est10/datum_cantabria/; sensibilidades: el
      enlace propio del mareógrafo de 1998, +0.103 m; la media de 2011 de Bilbao3, +0.008 m; 1σ 0.055 m por
      analogía con Villaviciosa).
  Alturas del PNOA: ortométricas sobre REDNAP/NMMA con EGM08-REDNAP (3.8 cm):
      https://datos-geodesia.ign.es/geoide/EGM08-REDNAP_Spain_IGN.pdf

Fuera de España este paso no existe: las cotas se quedan sobre el cero de la marea.

Más detalle: docs/METODO.md, sección 8; valores fijos en docs/PARAMETROS.md, sección 10.
"""

from __future__ import annotations   # anotaciones de tipo como texto (compatibilidad entre versiones de Python)

import numpy as np                   # arrays; pandas se importa dentro de mean_25h

#: El cero del mareógrafo (CERO REDMAR) sobre el NMMA (m), por código IOC: Bilbao3, Ferrol2 y Santander2. El de
#: san2 es un cero efectivo (ver la cabecera del módulo), no un enlace medido.
Z0 = {"bil3": -2.063, "fer2": -1.880, "san2": -2.558}
#: El nivel medio del mar de 2011 de esta costa enlazado a REDNAP (m sobre el NMMA) y la media de 2011 de Ferrol2
#: (m sobre su CERO REDMAR); los dos los usa la regla de Villaviciosa.
MSL2011_NMMA, FER2_MSL2011 = 0.288, 2.161
#: La mitad de 24 h 50 min (745 min = 12 h 25 min) y el paso de la media de 25 horas (5 min). La ventana dura un día
#: lunar (dos periodos de M2), de modo que lo que quede de marea en la diferencia mareógrafo - EOT20 se promedia.
HALF_MIN, STEP_MIN = 745, 5
#: Incertidumbre 1σ de C (m), de las verdades de validación: EGM08-REDNAP 3,8 cm, el paso del mareógrafo al
#: estuario, el enlace y D. La sección 17 del cuaderno toma la de Villaviciosa sin mareógrafo o con san2, y la de
#: Foz en los demás casos.
UNCERTAINTY = {"urdaibai_2017": 0.042, "urdaibai_2024": 0.042, "foz_2016": 0.047, "eo_2020": 0.047,
               "villaviciosa_2020": 0.055}   # m; claves: estuario_año de la verdad LiDAR


def zero_of_scenes(D, reads, z0, med):
    """cero_k (m) de cada escena: z0 + 0.5 D + 0.5 med donde el mareógrafo lee, z0 + D donde no.

    La deducción está en la cabecera del módulo: donde el mareógrafo lee, el nivel es el consenso (media de EOT20
    y del mareógrafo menos su mediana) y su cero queda 0.5 D + 0.5 med por encima del cero del mareógrafo; donde no
    lee, el nivel es EOT20 solo y su cero queda D por encima del cero del mareógrafo.

    Parámetros
    ----------
    D : (escenas,) medias de 25 horas (m), de ``mean_25h``; un NaN sigue siendo NaN.
    reads : (escenas,) bool, True donde el mareógrafo de la marea en la bocana tiene una medida a menos de 1 h de
        la escena (es decir, donde entró en el consenso).
    z0 : float, el cero del mareógrafo sobre el NMMA (m). El cuaderno pasa 0.0 (ceros sobre el cero del
        mareógrafo) y suma ``Z0[gauge]`` después, si se conoce.
    med : float, la mediana del registro del mareógrafo (m sobre su cero).

    Devuelve
    --------
    float64 (escenas,): el cero del nivel en cada escena (m sobre el NMMA si z0 es el de ``Z0``).

    Quién la llama: la sección 17 «Alturas sobre el NMMA» del cuaderno 02, en los sitios con mareógrafo.
    """
    # arrays: D en metros, reads como bool
    D, reads = np.asarray(D, float), np.asarray(reads, bool)
    # consenso donde el mareógrafo lee; EOT20 solo donde no
    return np.where(reads, z0 + 0.5 * D + 0.5 * med, z0 + D)


def villaviciosa_zero(D_mean_fer2):
    """cero (m sobre el NMMA) de un nivel de EOT20 solo: 0.288 + (D en Ferrol2 - 2.161).

    Parámetros
    ----------
    D_mean_fer2 : float o array (escenas,), la media de 25 h de (Ferrol2 - EOT20) (m). Pese al nombre, el cuaderno
        pasa un valor por escena (el D_k de cada una) y luego hace la media de los ceros; la fórmula es la misma.

    Devuelve
    --------
    float o array con la forma de la entrada: el cero en m sobre el NMMA.

    Quién la llama: la sección 17 «Alturas sobre el NMMA» del cuaderno 02, cuando ``gauge`` es '' (sin mareógrafo).
    """
    # nivel medio de 2011 en NMMA, más lo que el nivel no mareal de Ferrol2 se aparta de su media de 2011
    return MSL2011_NMMA + (D_mean_fer2 - FER2_MSL2011)


def mean_25h(G, E, grid, times):
    """D_k: la media de G - E sobre t_k ± 12 h 25 min en pasos de 5 min, para cada instante.

    Parámetros
    ----------
    G, E : float (instantes de la rejilla,), los niveles del mareógrafo y del modelo (m) en ``grid``. G sobre el
        cero propio del mareógrafo (con NaN donde no hay medida); E de EOT20.
    grid : pandas.DatetimeIndex que contiene todos los instantes t_k + desfase, para cada escena y cada uno de los
        299 desfases de -745 a +745 min cada 5; si falta alguno, KeyError.
    times : pandas.DatetimeIndex (escenas,), los instantes t_k del registro.

    Devuelve
    --------
    float64 (escenas,): las medias (m); NaN donde menos del 80 % de los pasos tienen los dos valores.

    Quién la llama: la sección 17 «Alturas sobre el NMMA» del cuaderno 02.
    """
    import pandas as pd                                       # los desfases como intervalos de tiempo

    # posición de cada instante en la rejilla, para leer G y E sin buscar
    position = {instant: i for i, instant in enumerate(grid)}
    # los 299 desfases de -745 a +745 min cada 5 min
    offsets = pd.to_timedelta(np.arange(-HALF_MIN, HALF_MIN + 1, STEP_MIN), unit="min")
    D = np.full(len(times), np.nan)                           # (escenas,), NaN hasta que se calcule
    for k, instant in enumerate(times):
        # mareógrafo menos modelo en los 299 instantes alrededor de la escena (m); NaN donde falta el mareógrafo
        differences = np.asarray([G[position[x]] - E[position[x]] for x in (instant + offsets)], float)
        # solo con el 80 % de la ventana o más; la media ignora los NaN
        if np.isfinite(differences).mean() >= 0.8:
            D[k] = np.nanmean(differences)                    # m sobre el cero del mareógrafo
    return D                                                  # (escenas,), NaN sin datos suficientes
