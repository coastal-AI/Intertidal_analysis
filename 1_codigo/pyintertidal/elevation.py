"""elevation.py: el ajuste de la curva de NDWI de cada píxel, del que sale toda cota de MAREA.

Qué hace
    El NDWI de un píxel frente al nivel del agua h sigue un escalón suavizado por el relieve dentro del
    píxel: NDWI(h) = a + b·Φ((h − mu)/sigma), con Φ la función de distribución normal estándar, mu la cota
    (el punto medio de la curva) y sigma la anchura del escalón. ``_fit_block`` ajusta esa curva a un bloque
    de píxeles a la vez, con un barrido de una rejilla (mu, sigma) y sin optimizador iterativo.

Dónde encaja
    Solo lo llama ``marea.invert_series``. En la sección 14 del cuaderno 02 («Cota V0 y regla de calidad»)
    se llega a ella a través de ``marea.invert_with_delays`` (la cota V0) y también directamente (la cota sin
    retardo, ``z_no_delay``). No depende de otros módulos del paquete.

Contenido
    _fit_block   ajuste por mínimos cuadrados de la curva para un bloque de píxeles con la misma serie de niveles

Nombres: aquí la cota se llama ``mu`` (en el resto del paquete, ``z``) y la anchura ``sg`` o ``sigma``; a es el
nivel seco (el NDWI del píxel seco) y b el salto de seco a mojado (a + b es el NDWI del píxel inundado).

Más detalle: docs/METODO.md, secciones 4 (el modelo del píxel) y 6 (la inversión, con las mismas fórmulas);
valores fijos en docs/PARAMETROS.md, sección 7.
"""

from __future__ import annotations   # anotaciones de tipo como texto (compatibilidad)

import numpy as np                   # arrays y productos de matrices
from scipy.special import erf        # función error: Φ(x) = ½·(1 + erf(x/√2))


# El ajuste de la sección 6 de METODO.md, para un bloque de píxeles que comparten la serie de niveles.
def _fit_block(Y, C, tide, mu_grid, sg_grid):
    """Ajuste por mínimos cuadrados de la curva de NDWI para un bloque de píxeles.

    Para cada pareja candidata (mu, sigma) de las rejillas, Φ((h − mu)/sigma) es conocida en cada escena y el
    modelo es una recta en Φ: NDWI = a + b·Φ. El nivel seco a y el salto b tienen entonces solución cerrada
    de mínimos cuadrados (las ecuaciones normales de una recta), así que el ajuste es un barrido de una
    rejilla 2-D en vez de un optimizador iterativo; cada píxel se queda con el (a, b, mu, sigma) de menor
    error cuadrático. Con las rejillas de MAREA son 50 cotas × 8 anchuras = 400 parejas.

    Todos los píxeles del bloque comparten la serie de niveles ``tide``, así que las sumas por píxel son
    productos de matrices: cada pareja cuesta tres productos (escenas × píxeles) y la pérdida se calcula con
    esas sumas, sin volver a recorrer las escenas.

    Parámetros
    ----------
    Y : float (escenas, píxeles), el NDWI. Donde el peso es 0 su valor no cuenta (puede ser NaN); donde el
        peso es mayor que 0 tiene que ser finito.
    C : (escenas, píxeles), el peso de cada mirada: 0/1 (despejada o no) o un peso real.
    tide : float (escenas,), el nivel de la marea en cada mirada (m), el mismo para todos los píxeles.
    mu_grid, sg_grid : secuencias de float, las cotas y las anchuras candidatas (m).

    Devuelve
    --------
    (a, b, mu, sigma, rmse, n_obs), float64 (píxeles,) cada uno: el nivel seco y el salto (unidades de
    NDWI), la cota y la anchura (m), la raíz del error cuadrático medio ponderado del mejor ajuste (NDWI) y
    n_obs, la suma de los pesos (con pesos 0/1, el número de miradas despejadas). Un píxel sin ninguna
    pareja resoluble se queda con a = b = mu = sigma = 0 y rmse infinito (las guardas de
    ``marea.invert_series`` lo rechazan por b).

    Quién la llama: ``marea.invert_series``.
    """
    # Los pesos w de cada mirada (escenas, píxeles); con C booleano, 1 en las despejadas y 0 en las demás.
    weight = C.astype(np.float64)
    # El NDWI ponderado w·y (escenas, píxeles). np.where pone 0 donde el peso es 0, para que un NaN de una
    # mirada que no cuenta no contamine las sumas.
    weighted_y = np.where(weight > 0, Y, 0.0).astype(np.float64) * weight

    # Las sumas que no dependen de (mu, sigma), una por píxel (píxeles,); se calculan una sola vez.
    n_obs = weight.sum(axis=0)                                         # N = Σ w
    sum_y = weighted_y.sum(axis=0)                                     # S_y = Σ w·y
    sum_yy = (np.where(weight > 0, Y, 0.0) * weighted_y).sum(axis=0)   # S_yy = Σ w·y²

    # El mejor ajuste encontrado hasta ahora para cada píxel: su pérdida y sus parámetros.
    best_loss = np.full(Y.shape[1], np.inf)   # (píxeles,) empieza en infinito: cualquier pareja resoluble gana
    best = np.zeros((4, Y.shape[1]))          # (4, píxeles): fila 0 a, fila 1 b, fila 2 mu, fila 3 sigma

    # El barrido de la rejilla: cotas por fuera, anchuras por dentro. La comparación es estricta, así que en
    # un empate exacto gana la primera pareja del barrido (con las rejillas de MAREA, que van de menor a
    # mayor, la de cota más baja y, a igual cota, la anchura más estrecha).
    for mu in mu_grid:                                                     # cota candidata (m)
        for sg in sg_grid:                                                 # anchura candidata (m)
            # Φ((h − mu)/sigma) en cada escena: la fracción del píxel inundada que predice el modelo. Es la
            # misma para todos los píxeles del bloque, porque comparten la serie de niveles.
            phi = 0.5 * (1.0 + erf((tide - mu) / (sg * np.sqrt(2.0))))    # (escenas,)
            # Las sumas que dependen de la pareja, como productos matriz-vector (píxeles,) cada una.
            sum_p = weight.T @ phi                                         # S_φ = Σ w·φ
            sum_pp = weight.T @ (phi * phi)                                # S_φφ = Σ w·φ²
            sum_yp = weighted_y.T @ phi                                    # S_yφ = Σ w·y·φ
            # Las ecuaciones normales de la recta y = a + b·φ son
            #     [ N    S_φ  ] [a]   [ S_y  ]
            #     [ S_φ  S_φφ ] [b] = [ S_yφ ]
            # det es el determinante de esa matriz, N²·(varianza ponderada de φ): casi 0 cuando φ apenas
            # cambia entre las miradas del píxel (todas muy por encima o muy por debajo de mu), y entonces b
            # no se puede determinar. El umbral 1e-9 está en docs/PARAMETROS.md (sección 7).
            det = n_obs * sum_pp - sum_p * sum_p
            ok = det > 1e-9                                                # un sistema 2 × 2 resoluble
            # La solución (regla de Cramer): b = (N·S_yφ − S_φ·S_y)/det, y b = 0 donde no hay solución (el
            # np.where interior solo evita dividir por 0).
            b = np.where(ok, (n_obs * sum_yp - sum_p * sum_y) / np.where(ok, det, 1.0), 0.0)
            # a = (S_y − b·S_φ)/N: la recta pasa por la media ponderada de los puntos (φ medio, y medio).
            a = np.where(n_obs > 0, (sum_y - b * sum_p) / np.where(n_obs > 0, n_obs, 1.0), 0.0)
            # La suma ponderada de los residuos al cuadrado, L = Σ w·(y − a − b·φ)², desarrollada y escrita
            # solo con las sumas, sin volver a recorrer las escenas:
            #     L = S_yy − 2a·S_y − 2b·S_yφ + a²·N + 2ab·S_φ + b²·S_φφ
            loss = (sum_yy - 2 * a * sum_y - 2 * b * sum_yp + a * a * n_obs
                    + 2 * a * b * sum_p + b * b * sum_pp)                  # (píxeles,)
            # Los píxeles donde esta pareja es resoluble y mejora estrictamente a la mejor anterior se
            # quedan con ella.
            better = ok & (loss < best_loss)
            best_loss = np.where(better, loss, best_loss)                  # la nueva mejor pérdida
            best[0] = np.where(better, a, best[0])                         # nivel seco a
            best[1] = np.where(better, b, best[1])                         # salto b
            best[2] = np.where(better, mu, best[2])                        # cota mu (m)
            best[3] = np.where(better, sg, best[3])                        # anchura sigma (m)

    # La RMSE ponderada del mejor ajuste, √(L/N). El max(·, 0) quita los negativos minúsculos que puede dejar
    # el redondeo de la fórmula desarrollada; max(N, 1) evita dividir por 0.
    rmse = np.sqrt(np.maximum(best_loss, 0.0) / np.maximum(n_obs, 1.0))
    return best[0], best[1], best[2], best[3], rmse, n_obs           # a, b, mu, sigma, rmse, n_obs
