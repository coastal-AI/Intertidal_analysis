"""tide_estimators.py: el retardo de la marea dentro del estuario.

Qué hace
    El nivel en un punto del estuario se toma como el nivel en la bocana leído unos minutos antes,
    h(s, t) = h_bocana(t − tau(s)), con el retardo tau creciendo con la distancia s a la bocana. tau se ajusta
    por tramos del estuario a partir del registro de miradas mojadas y secas de sus píxeles, con una
    verosimilitud de Bernoulli: un píxel de cota z está mojado con probabilidad Φ((h − z)/sigma), con Φ la
    función de distribución normal estándar. La cota z y la anchura sigma de cada píxel se perfilan (cada
    píxel toma su mejor valor en una rejilla), de modo que al optimizador solo llegan los retardos de los
    tramos.

    Solo se ajusta el retardo, nunca una ganancia del nivel: el teorema afín del proyecto (METODO.md,
    sección 3.3) muestra que los datos binarios mojado/seco no pueden medir ni la ganancia ni el cero del
    nivel, solo su fase (cuándo llega la marea).

Dónde encaja
    Lo usa marea.py: ``ShiftBank`` en ``marea.delay_bank``; ``make_bands_fixed``, ``m2a_rasch`` y
    ``bootstrap_lags`` en ``marea.fit_section_delays`` (los dos en la sección 12 del cuaderno 02, «Retardo de
    cada tramo»; la sección 11, «Bocana, distancia y tramos», llama además a ``make_bands_fixed`` para mostrar
    los tramos), y ``smooth_lag_profile`` en ``marea.pixel_delays`` (sección 13, «Retardo de cada píxel»).
    Solo depende de numpy y scipy (y de joblib, si está instalado, para el bootstrap en hilos).

Contenido
    _phi                 la función de distribución normal estándar Φ
    ShiftBank            el banco de mareas desplazadas: el nivel en la bocana con cualquier retardo
    _band_nll            la puntuación de un tramo: −log-verosimilitud de Bernoulli media, perfilada
    make_bands_fixed     los tramos de longitud fija (3 km) a lo largo de la distancia a la bocana
    smooth_lag_profile   el retardo como función suave de la distancia (núcleo gaussiano de 3 km)
    bootstrap_lags       el intervalo de los retardos por remuestreo de escenas
    m2a_rasch            los retardos de los tramos por verosimilitud perfilada, crecientes tierra adentro

Nombres: ``lag``, ``delay`` y ``tau`` son el retardo (en minutos salvo que se diga otra cosa); ``band`` es un
tramo; ``centers_km`` son los centros de los tramos. Los nombres de las funciones son los de la biblioteca
original y se conservan para que los registros antiguos sigan apuntando al código correcto.

Más detalle: docs/METODO.md, secciones 3.3 y 5; valores fijos en docs/PARAMETROS.md, secciones 4-6 y 11.
"""

from __future__ import annotations   # anotaciones de tipo como texto (compatibilidad)

import numpy as np                   # arrays y productos de matrices
from scipy.special import erf        # función error, para Φ


# Φ, la curva en S que da la probabilidad de ver mojado un píxel (METODO.md, sección 4.2).
def _phi(x):
    """La función de distribución normal estándar Φ(x) = ½·(1 + erf(x/√2))."""
    return 0.5 * (1.0 + erf(x / np.sqrt(2.0)))   # misma forma que x


# El banco de mareas desplazadas (METODO.md, sección 5.5); lo construye marea.delay_bank.
class ShiftBank:
    """El banco de mareas desplazadas: el nivel en la bocana h_bocana(t − tau) para cualquier retardo tau.

    Guarda una serie de niveles por cada retardo de una rejilla (en MAREA, de −45 a 180 min cada 15 min,
    ``marea.BANK_TAUS``), calculadas una sola vez por ``marea.delay_bank``. ``at(tau)`` interpola linealmente
    entre los dos desplazamientos más cercanos, para que la verosimilitud sea una función continua del
    retardo para el optimizador. Fuera de la rejilla el nivel se queda en el extremo, sin avisar.

    Parámetros
    ----------
    shifts_min : secuencia de float, los retardos del banco (min), en cualquier orden.
    series : una serie de niveles (m) por retardo, cada una con un valor por escena: (retardos, escenas).

    Atributos
    ---------
    taus : float (retardos,), los retardos ordenados de menor a mayor (min).
    H : float (retardos, escenas), los niveles (m), en el mismo orden que ``taus``.
    """

    def __init__(self, shifts_min, series):   # retardos (min) y una serie de niveles por retardo
        """Ordena los retardos de menor a mayor y las series con ellos."""
        order = np.argsort(shifts_min)                  # el orden creciente de los retardos
        self.taus = np.asarray(shifts_min, float)[order]   # (retardos,) min
        self.H = np.asarray(series, float)[order]      # (retardos, escenas) m

    def at(self, tau_min):   # tau_min: un retardo (min), cualquier valor real
        """La serie de niveles (m, uno por escena) con retardo ``tau_min``, recortado al banco.

        Es exacta en los retardos del banco y lineal entre ellos. Para una marea semidiurna de 2 m de
        amplitud, interpolar cada 15 min en vez de calcular la marea se equivoca como mucho en unos 4 mm
        (error de la interpolación lineal ≤ A·(π·Δ/T)²/2, con Δ = 15 min y T = 745 min).
        """
        # el retardo pedido, recortado al primer y al último retardo del banco (fuera, el nivel del extremo)
        tau = float(np.clip(tau_min, self.taus[0], self.taus[-1]))
        # índice del desplazamiento justo por debajo; se limita a [0, n − 2] para que siempre haya uno por
        # encima (lower + 1)
        lower = int(np.searchsorted(self.taus, tau) - 1)
        lower = max(0, min(lower, len(self.taus) - 2))   # en un retardo del banco, lower + 1 es ese retardo
        # peso del desplazamiento de arriba: 0 en taus[lower], 1 en taus[lower + 1]
        weight = (tau - self.taus[lower]) / (self.taus[lower + 1] - self.taus[lower])
        # interpolación lineal escena a escena
        return (1 - weight) * self.H[lower] + weight * self.H[lower + 1]   # (escenas,) m


# La puntuación ℓ_k de un tramo para un retardo candidato (METODO.md, sección 5.3).
def _band_nll(wet, clear, h, z_grid, sigma0, sg_grid=None, min_looks=6):
    """La puntuación de un tramo: la −log-verosimilitud de Bernoulli media por mirada despejada, perfilada.

    Todos los píxeles del tramo reciben la misma serie de niveles ``h`` (la marea en la bocana con el retardo
    candidato del tramo). Cada píxel toma su mejor cota z (en ``z_grid``) y su mejor anchura sigma (en
    ``sg_grid``, o la fija ``sigma0`` cuando ``sg_grid`` es None): eso es «perfilar». La probabilidad de una
    mirada es Φ((h − z)/sigma) si está mojada y 1 − Φ(...) si está seca, recortada a [1e-4, 1 − 1e-4] para
    que una sola mirada contradictoria no cueste infinito.

    En fórmula (METODO.md, sección 5.3), con w_pt = 1 en las miradas despejadas y mojadas, d_pt = 1 en las
    despejadas y secas, y π_t = Φ((h_t − z)/sigma):

        ℓ = −(1/N) · Σ_p max_{z, sigma} Σ_t [ w_pt·log π_t + d_pt·log(1 − π_t) ],

    donde la suma en p recorre los píxeles con al menos ``min_looks`` miradas despejadas y N es la suma de sus
    miradas despejadas. Menor es mejor: una mirada que el modelo esperaba cuesta casi nada y una
    contradicción (seca con π cerca de 1, o mojada con π cerca de 0) cuesta mucho.

    Parámetros
    ----------
    wet, clear : bool (escenas, píxeles), mirada mojada y mirada despejada.
    h : float (escenas,), el nivel (m). z_grid : float (niveles,), las cotas candidatas (m).
    sigma0 : float, la anchura fija (m) cuando no hay rejilla de anchuras (en MAREA no se usa).
    sg_grid : secuencia de float o None, las anchuras candidatas (m).
    min_looks : int, los píxeles con menos miradas despejadas se dejan fuera.

    Devuelve
    --------
    (−log-verosimilitud media por mirada despejada, número de píxeles usados).

    Quién la llama: ``m2a_rasch``, una vez por tramo en cada evaluación de su función objetivo.
    """
    # w_pt y d_pt de la fórmula como matrices 0/1 (escenas, píxeles); una mirada no despejada no es ni
    # mojada ni seca y no cuenta.
    wet_looks = (wet & clear).astype(np.float32)
    dry_looks = (~wet & clear).astype(np.float32)          # (escenas, píxeles) 1 = despejada y seca
    # el mejor log-verosimilitud de cada píxel entre las anchuras ya probadas (píxeles,)
    best = None
    for width in ([sigma0] if sg_grid is None else sg_grid):   # cada anchura candidata (m)
        # π para cada escena y cada cota candidata, recortada; no depende del píxel, porque todos los del
        # tramo comparten h
        p_wet = np.clip(_phi((h[:, None] - z_grid[None, :]) / width), 1e-4, 1 - 1e-4)   # (escenas, niveles)
        # El log-verosimilitud de cada píxel en cada cota candidata con dos productos de matrices: la suma en
        # t de w·log π más la de d·log(1 − π) (log1p(−π) es log(1 − π) con más precisión).
        log_lik = wet_looks.T @ np.log(p_wet) + dry_looks.T @ np.log1p(-p_wet)   # (píxeles, niveles)
        # perfilar la cota: la mejor de cada píxel
        pixel_best = log_lik.max(axis=1)                       # (píxeles,)
        # perfilar la anchura: el máximo sobre las anchuras probadas hasta ahora
        best = pixel_best if best is None else np.maximum(best, pixel_best)
    # Miradas despejadas de cada píxel (píxeles,); solo puntúan los que tienen al menos min_looks.
    n_clear = clear.sum(axis=0)
    used = n_clear >= min_looks                                # (píxeles,) bool
    # −(suma de los mejores log-verosimilitudes)/(suma de sus miradas despejadas); max(·, 1) evita dividir por 0
    return -float(best[used].sum() / max(n_clear[used].sum(), 1)), int(used.sum())


# Los tramos de 3 km (METODO.md, sección 5.2).
def make_bands_fixed(s_km, length_km=3.0, min_px=500):
    """Tramos de longitud fija a lo largo de la distancia a la bocana.

    El tramo bruto k abarca [k·L, (k + 1)·L) km, con L = ``length_km``. Un tramo con menos de ``min_px``
    píxeles se une al siguiente (y un último tramo escaso, al anterior), para que cada tramo tenga píxeles
    suficientes para fijar su propio retardo; la longitud del estuario decide cuántos hay. Ejemplo (de
    tests/test_tide_estimators.py): con L = 3 km, 500 píxeles mínimos y 600, 100 y 700 píxeles en los tramos
    brutos 0-3, 3-6 y 6-9 km, salen dos tramos, 0-3 y 3-9 km.

    Parámetros
    ----------
    s_km : float (píxeles,), la distancia a la bocana (km), NaN sin camino de agua.
    length_km : float, la longitud L del tramo (km).
    min_px : int, los píxeles mínimos de un tramo.

    Devuelve
    --------
    (edges_km, centres_km, section):
        edges_km : float (tramos brutos + 1,), los bordes de los tramos brutos antes de unirlos (0, L, 2L...);
        centres_km : float (tramos,), la mediana de las distancias de los píxeles de cada tramo ya unido;
        section : int (píxeles,), el tramo ya unido de cada píxel, numerado desde 0 en la bocana; −1 sin
            distancia.

    Quién la llama: ``marea.fit_section_delays`` (sección 12 del cuaderno 02) y la sección 11 del cuaderno,
    para mostrar los tramos.
    """
    s = np.asarray(s_km, float)                     # (píxeles,) km
    finite = np.isfinite(s)                         # los píxeles con distancia
    # número de tramos brutos que cubren de 0 km a la distancia máxima
    n_raw = int(np.floor(np.nanmax(s) / length_km)) + 1
    # tramo bruto de cada píxel, floor(s/L); −1 sin distancia (lo que da floor con un NaN se descarta)
    raw = np.where(finite, np.floor(s / length_km).astype(int), -1)
    raw = np.clip(raw, -1, n_raw - 1)               # seguridad: ningún índice fuera de [−1, n_raw − 1]
    counts = np.bincount(raw[raw >= 0], minlength=n_raw)   # (n_raw,) píxeles de cada tramo bruto
    # Unión hacia delante de los tramos escasos: label[k] es el grupo (el tramo unido) del tramo bruto k.
    # Desde el tramo bruto k se le van sumando los siguientes hasta que el grupo llega a min_px píxeles o se
    # acaban los tramos; el grupo siguiente empieza en el primer tramo bruto que no se absorbió.
    label = np.arange(n_raw)                        # al principio, cada tramo bruto es su propio grupo
    k = 0                                           # primer tramo bruto del grupo que se está formando
    while k < n_raw:
        j = k                                       # último tramo bruto absorbido por el grupo de k
        while counts[label == label[k]].sum() < min_px and j + 1 < n_raw:   # grupo escaso y quedan tramos
            j += 1
            label[label == label[j]] = label[k]     # el tramo bruto j pasa al grupo de k
        k = j + 1                                   # el siguiente grupo empieza detrás
    # Un último grupo escaso (sin siguiente al que unirse) se une al anterior.
    labels = np.unique(label)                       # los grupos, en orden de distancia
    if len(labels) > 1 and counts[label == labels[-1]].sum() < min_px:
        label[label == labels[-1]] = labels[-2]     # el último grupo pasa al penúltimo
    # Renumerar los grupos como 0, 1, 2... en orden de distancia.
    labels = np.unique(label)
    renumber = {old: new for new, old in enumerate(labels)}   # {grupo: número de tramo}
    # el tramo de cada píxel: −1 sin distancia; los demás, el número de su grupo
    section = np.full(len(s), -1, int)
    section[raw >= 0] = [renumber[label[r]] for r in raw[raw >= 0]]   # tramo bruto → grupo → número
    # los bordes de los tramos brutos (km) y el centro de cada tramo unido: la mediana de las distancias
    edges = np.array([k * length_km for k in range(n_raw + 1)])
    centres = np.array([float(np.median(s[section == b])) for b in range(len(labels))])   # (tramos,) km
    return edges, centres, section                  # ver la docstring


# Del retardo de cada tramo a un perfil continuo a lo largo de la distancia (METODO.md, sección 5.7).
def smooth_lag_profile(centers_km, tau_min, s_query_km, bandwidth_km=3.0):
    """El retardo como función suave de la distancia a la bocana.

    Suavizado con núcleo gaussiano (desviación ``bandwidth_km``) de los retardos de los tramos, con un ancla
    de retardo 0 a distancia 0; después se obliga a que no baje a lo largo de s y a que no sea negativo. En
    fórmula (METODO.md, sección 5.7), una media ponderada de los retardos:

        tau(s) = Σ_j K(s − c_j)·tau_j / Σ_j K(s − c_j),   K(d) = exp(−d²/(2·bandwidth²)),

    con c_j y tau_j los centros y los retardos de los tramos más el ancla (0 km, 0 min). Consecuencias: cerca
    de la bocana los píxeles ya reciben algún minuto, y el último tramo, sin vecino más adentro, recibe menos
    retardo del que se le ajustó.

    Parámetros
    ----------
    centers_km : float (tramos,), los centros de los tramos (km).
    tau_min : float (tramos,), sus retardos (min).
    s_query_km : float (píxeles,), las distancias donde se evalúa (km), NaN sin camino de agua.
    bandwidth_km : float, la desviación del núcleo (km); en MAREA, la longitud del tramo (3 km).

    Devuelve float64 (píxeles,), el retardo (min) en cada ``s_query_km``, sin redondear (lo redondea
    ``marea.pixel_delays``); NaN donde s es NaN.

    Quién la llama: ``marea.pixel_delays`` (sección 13 del cuaderno 02).
    """
    # el ancla (0 km, 0 min) delante de los centros y de los retardos de los tramos
    centres = np.concatenate([[0.0], np.asarray(centers_km, float)])   # (tramos + 1,) km
    delays = np.concatenate([[0.0], np.asarray(tau_min, float)])       # (tramos + 1,) min
    s = np.asarray(s_query_km, float)                # (píxeles,) km
    out = np.full(s.shape, np.nan)                   # NaN donde no hay distancia
    finite = np.isfinite(s)
    # los pesos gaussianos K(s − c_j) de cada píxel con distancia y cada centro
    weights = np.exp(-0.5 * ((s[finite][:, None] - centres[None, :]) / bandwidth_km) ** 2)   # (píxeles, tramos + 1)
    # la media ponderada de los retardos (min)
    out[finite] = (weights * delays[None, :]).sum(axis=1) / weights.sum(axis=1)
    # Monótono a lo largo de s: los píxeles ordenados por distancia y, a cada uno, el máximo acumulado de los
    # retardos suavizados de los que están más cerca de la bocana.
    order = np.argsort(s[finite])                    # orden de distancia creciente
    values = out[finite][order]                      # retardos suavizados en ese orden
    out_finite = out[finite]                         # copia (indexar con una máscara copia)
    out_finite[order] = np.maximum.accumulate(values)   # máximo acumulado, devuelto a su sitio
    # no negativo, y de vuelta a los píxeles con distancia
    out[finite] = np.maximum(out_finite, 0.0)
    return out                                       # (píxeles,) min


# El intervalo de cada retardo por remuestreo de escenas (METODO.md, sección 5.6).
def bootstrap_lags(wet, clear, bank, band_of, centers_km, n_bands, n_boot=30, seed=7, **kwargs):
    """Bootstrap de escenas de los retardos de los tramos.

    ``m2a_rasch`` se vuelve a ajustar en ``n_boot`` remuestreos de las escenas (con reemplazo; el remuestreo b
    usa su propio generador, semilla + 100 + b, para la submuestra de píxeles). Los percentiles 2,5 y 97,5 de
    cada columna son el intervalo del 95 % del retardo de ese tramo (los calcula
    ``marea.fit_section_delays``). Los remuestreos corren en hilos (los productos de matrices de la
    verosimilitud liberan el GIL); el resultado no depende del número de hilos, porque las escenas de todos
    los remuestreos se sortean antes, en orden, y cada remuestreo tiene su propio generador.

    Parámetros
    ----------
    wet, clear : bool (escenas, píxeles). bank : ShiftBank de la marea en la bocana.
    band_of : int (píxeles,), el tramo de cada píxel (−1 sin tramo). centers_km : los centros (km).
    n_bands : int, número de tramos. n_boot : int, número de remuestreos (30 en MAREA).
    seed : int, semilla de los sorteos de escenas (MAREA pasa la semilla base de configs/m2.yaml, 20260819;
        el 7 por defecto no se usa en las producciones).
    **kwargs : se pasan tal cual a ``m2a_rasch`` (en MAREA, las opciones del ajuste con max_px_band = 600).

    Devuelve float64 (n_boot, n_bands), los retardos (min) de cada remuestreo.

    Quién la llama: ``marea.fit_section_delays`` (sección 12 del cuaderno 02).
    """
    # Un generador para los sorteos de escenas; las n_boot listas de índices se sacan todas aquí, en orden,
    # para que no dependan de en qué orden trabajen los hilos.
    rng = np.random.default_rng(seed)
    n_scenes = wet.shape[0]                          # escenas del registro
    draws =[rng.integers(0, n_scenes, n_scenes) for _ in range(n_boot)]   # n_boot × (escenas,), con reemplazo

    def one(b):   # b: número del remuestreo, de 0 a n_boot − 1
        """El remuestreo b: el ajuste completo con las escenas sorteadas (repetidas o no)."""
        scenes = draws[b]                            # (escenas,) índices
        # las mismas escenas en el banco y en las miradas; la rejilla de cotas de m2a_rasch sale del
        # intervalo de niveles de estas escenas
        resampled_bank = ShiftBank(bank.taus, bank.H[:, scenes])
        # su propio generador para la submuestra de píxeles de cada tramo: semilla + 100 + b
        fit = m2a_rasch(wet[scenes], clear[scenes], resampled_bank, band_of, centers_km, n_bands,
                        rng=np.random.default_rng(seed + 100 + b), **kwargs)   # mismas opciones que el ajuste
        return fit["tau"]                            # (tramos,) min

    # En hilos con joblib si está instalado (dejando dos núcleos libres); si no, uno detrás de otro.
    try:
        import os   # número de núcleos

        from joblib import Parallel, delayed        # ImportError si joblib no está instalado
        n_jobs = max(1, min(n_boot, (os.cpu_count() or 2) - 2))   # entre 1 y n_boot hilos
        # Parallel devuelve los resultados en el orden de b, sea cual sea el hilo que los calcule
        taus = Parallel(n_jobs=n_jobs, prefer="threads")(delayed(one)(b) for b in range(n_boot))
    except ImportError:   # sin joblib
        taus = [one(b) for b in range(n_boot)]
    return np.asarray(taus, float)                   # (n_boot, tramos) min


# Los retardos de los tramos (METODO.md, secciones 5.3 y 5.4). Los valores por defecto de tau_bounds y
# sg_grid no son los de MAREA: marea.fit_section_delays pasa siempre los suyos (TAU_BOUNDS y configs/m2.yaml).
def m2a_rasch(wet, clear, bank, band_of, centers_km, n_bands, sigma0=0.20,
              tau_bounds=(-30.0, 120.0), z_points=60, rng=None, max_px_band=1200,   # MAREA: (−45, 180)
              sg_grid=None, min_looks=6):                                           # MAREA: 6 anchuras
    """Los retardos de los tramos por verosimilitud de Bernoulli perfilada, crecientes tierra adentro.

    El tramo de la bocana (el 0) está fijo en retardo 0. Los parámetros libres son los incrementos del retardo
    de un tramo al siguiente, cada uno entre 0 y ``tau_bounds[1]`` / 60 h, de modo que el retardo solo puede
    crecer tierra adentro: tau_k = δ_1 + ... + δ_k. Se ajustan en horas (todos los parámetros de orden 1) con
    L-BFGS-B (como mucho 60 iteraciones, paso de diferencias finitas 1e-3 h = 3,6 s), empezando con todos en
    0. ``tau_bounds[0]`` no se usa. Cada tramo usa como mucho ``max_px_band`` píxeles (una submuestra al azar
    sacada con ``rng``); un tramo con menos de 50 píxeles no entra en la verosimilitud. La rejilla de cotas
    tiene ``z_points`` niveles desde 0,3 m por debajo hasta 0,3 m por encima del intervalo de niveles del
    registro con retardo 0.

    La función objetivo es la media de las puntuaciones de los tramos (``_band_nll``) pesada por sus píxeles
    usados, J = Σ_k P_k·ℓ_k(tau_k) / Σ_k P_k (METODO.md, secciones 5.3 y 5.4). Con un solo tramo no hay
    ningún parámetro libre y scipy falla con ValueError (``marea.fit_section_delays`` no lo evita). Sale un
    solo tramo en un estuario de menos de 3 km, y también cuando todo lo que queda más allá del primer tramo
    suma menos de ``min_px`` (500) píxeles y se une a él (``make_bands_fixed``).

    Parámetros
    ----------
    wet, clear : bool (escenas, píxeles), mirada mojada y mirada despejada.
    bank : ShiftBank de la marea en la bocana.
    band_of : int (píxeles,), el tramo de cada píxel (los −1 no entran). centers_km : los centros de los
        tramos (km; solo se devuelven). n_bands : int, número de tramos.
    sigma0 : float, anchura fija (m) si ``sg_grid`` es None (en MAREA no se usa: siempre hay rejilla).
    tau_bounds : (mínimo, máximo) en min; solo cuenta el máximo.
    z_points : int, cotas de la rejilla perfilada (60 en MAREA).
    rng : numpy.random.Generator de la submuestra de píxeles (si es None, uno con semilla 1).
    max_px_band : int, píxeles máximos por tramo (1.200 en el ajuste de MAREA, 600 en el bootstrap).
    sg_grid : secuencia de float, las anchuras sigma perfiladas por píxel (m); en MAREA, las 6 de
        configs/m2.yaml (0,06 a 0,45 m).
    min_looks : int, miradas despejadas mínimas de un píxel para puntuar.

    Devuelve
    --------
    dict con
        tau : float (tramos,), el retardo de cada tramo, la bocana incluida (min);
        nll : float, la −log-verosimilitud media alcanzada (J en el mínimo encontrado);
        centers_km : los centros recibidos, sin cambios;
        converged : bool, el ``success`` de scipy (False si paró por el límite de iteraciones u otro motivo).

    Quién la llama: ``marea.fit_section_delays`` y ``bootstrap_lags`` (sección 12 del cuaderno 02).
    """
    from scipy.optimize import minimize   # L-BFGS-B

    # El generador de la submuestra de píxeles; MAREA siempre pasa uno (semilla base + 31 en el ajuste,
    # semilla base + 100 + b en el remuestreo b del bootstrap).
    rng = rng or np.random.default_rng(1)
    # Q_k de METODO.md: las columnas (píxeles) de cada tramo; si pasan de max_px_band, una submuestra sin
    # reemplazo, ordenada. Los tramos se sortean en orden 0, 1, 2... con el mismo generador.
    cols_by_band = []
    for k in range(n_bands):                             # en orden de distancia: el sorteo depende de él
        cols = np.where(band_of == k)[0]                 # los píxeles del tramo k
        if len(cols) > max_px_band:                      # demasiados: submuestra
            cols = np.sort(rng.choice(cols, max_px_band, replace=False))   # sin reemplazo, ordenada
        cols_by_band.append(cols)                        # (como mucho max_px_band,) índices de columna

    # La rejilla de cotas perfiladas, común a todos los tramos y a todos los retardos candidatos: el intervalo
    # de niveles con retardo 0 del registro, ampliado 0,3 m por cada lado.
    level_at_zero = bank.at(0.0)                         # (escenas,) m
    z_grid = np.linspace(level_at_zero.min() - 0.3, level_at_zero.max() + 0.3, z_points)   # (z_points,) m
    n_free = n_bands - 1                                 # un incremento por tramo, salvo la bocana

    def unpack(theta):   # theta: (tramos − 1,) incrementos en horas
        """De los parámetros (incrementos en horas) a los retardos de todos los tramos (min)."""
        # la suma acumulada de los incrementos da tau_1 ... tau_{K−1}; delante va el 0 de la bocana
        lags = np.cumsum(theta)
        return np.concatenate([[0.0], lags * 60.0])     # (tramos,) min

    def objective(theta):   # lo que minimiza L-BFGS-B
        """J(theta): la media de las puntuaciones de los tramos, pesada por sus píxeles usados."""
        tau = unpack(theta)                              # (tramos,) min
        total, n_used = 0.0, 0                           # Σ P_k·ℓ_k y Σ P_k
        for k in range(n_bands):
            cols = cols_by_band[k]                       # Q_k
            # un tramo con menos de 50 píxeles en su muestra no puntúa
            if len(cols) < 50:
                continue                                 # tramo casi vacío
            # ℓ_k con la marea leída tau_k minutos antes (interpolada en el banco) y P_k
            nll, n_px = _band_nll(wet[:, cols], clear[:, cols], bank.at(tau[k]),
                                  z_grid, sigma0, sg_grid=sg_grid, min_looks=min_looks)   # cota y anchura perfiladas
            total += nll * n_px                          # P_k·ℓ_k
            n_used += n_px                               # P_k (no depende del retardo)
        # El tramo de la bocana entra como una constante (su retardo no cambia): no mueve el mínimo.
        return total / max(n_used, 1)

    # Cada incremento entre 0 y tau_bounds[1]/60 h (3 h con el banco de 180 min). La suma de varios puede pasar
    # del último retardo del banco; ahí ShiftBank.at se queda en el extremo y la puntuación deja de cambiar.
    bounds = [(0.0, tau_bounds[1] / 60.0)] * n_free
    # L-BFGS-B desde todos los incrementos en 0, como mucho 60 iteraciones; el gradiente sale de diferencias
    # finitas con paso 1e-3 h (3,6 s). Con n_free = 0 (un solo tramo) esta llamada falla con ValueError.
    result = minimize(objective, np.zeros(n_free), method="L-BFGS-B", bounds=bounds,
                      options={"maxiter": 60, "eps": 1e-3})   # eps en horas, porque theta va en horas
    # las claves se explican en la docstring
    return {"tau": unpack(result.x), "nll": float(result.fun),
            "centers_km": centers_km, "converged": bool(result.success)}   # tau en min, de los incrementos
