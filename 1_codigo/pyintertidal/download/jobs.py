# -*- coding: utf-8 -*-
"""jobs.py: los trabajos de openEO que entregan las imágenes de un estuario, uno por parte.

Qué hace
    Habla con el backend de openEO del Copernicus Data Space Ecosystem: crea el trabajo de cada
    parte, lo recupera si una ejecución anterior lo dejó en marcha, espera a que termine y baja
    el netCDF que entrega. También comprueba que la sesión abierta es la de la cuenta esperada y
    apunta la hora de paso de cada escena.

    Cada trabajo pide al backend

        load_collection SENTINEL2_L2A, bandas B03 B08 SCL, max_cloud_cover = 100 (todas las escenas)
        -> resample_spatial a 10 m con el método "near" (SCL es una banda de 20 m)
        -> save_result en netCDF

    sobre la caja y la ventana temporal de la parte (con el último día excluido). El backend no
    filtra nubes: el método criba las escenas por su cuenta con SCL.

Dónde encaja
    Lo usa el cuaderno 01: ``jobs.connect`` y ``jobs.check_account`` en la sección 4,
    ``jobs.fetch_part`` en la función ``get_part`` (sección 5) y ``jobs.update_overpass`` en la
    función ``get_year`` (sección 8). Depende de la librería ``openeo``, de xarray (para leer el
    netCDF), de ``pyintertidal.overpass`` (el catálogo) y de ``pyintertidal.net`` (los certificados).

Lo que pasa con una parte (``fetch_part``)
    Si su netCDF ya está en disco, no se pide nada a openEO. Si no, se recupera el trabajo anotado
    en ``<parte>.job.json`` (``<año>_<ventana>.job.json`` si el año se parte), o un trabajo con
    el mismo título si una ejecución se cortó antes de anotarlo; si no hay ninguno, se crea un
    trabajo nuevo y se anota antes de arrancarlo. Se pregunta por el trabajo hasta que termina,
    y su único fichero netCDF se baja a un fichero temporal, se comprueba y se renombra. El
    registro del trabajo no guarda ningún correo: solo las 12 primeras cifras hexadecimales del
    sha256 del correo de la cuenta, lo justo para distinguir dos cuentas.

Contenido
    utc_now, write_json     hora UTC en texto y escritura de JSON sin dejar ficheros a medias
    build_cube              la petición de openEO de una parte (el grafo de procesos)
    process_graph           ese grafo como dict, construido sin conexión
    job_title               el título del trabajo, con una huella del grafo
    account_name            el correo (texto con «@») en la respuesta de openEO sobre la cuenta
    account_digest          las 12 cifras del sha256 de ese correo
    check_account           para todo si la cuenta abierta no es la esperada
    load_record             el registro de trabajos de una parte (``<parte>.job.json``)
    part_info               fechas, tamaño y resolución de un netCDF entregado, o None
    credit_refusal          ¿openEO rechazó por falta de créditos?
    capacity_refusal        ¿openEO rechazó por falta de capacidad?
    find_by_title           el trabajo más reciente con un título dado que no falló
    create_job              crea (sin arrancar) el trabajo de una parte
    start_job               arranca un trabajo, reintentando mientras falte capacidad
    wait_job                pregunta por un trabajo hasta que termina
    download                baja el netCDF de un trabajo terminado
    fetch_part              el netCDF de una parte por el camino más barato
    update_overpass         añade la hora de paso de cada fecha a ``overpass_times.json``
    connect                 la conexión con openEO usando la sesión guardada en la máquina

Más detalle: docs/CAMPANA.md, secciones 3, 8 y 9 (trampas conocidas de openEO).
"""
# datetime: la hora UTC de cada registro y los tiempos de espera
import datetime as dt
# hashlib: sha256 del grafo (título del trabajo) y de la cuenta (huella de 12 cifras)
import hashlib
# json: los registros <parte>.job.json y overpass_times.json
import json
# os: ficheros, carpetas y renombrados atómicos
import os
# re: reconocer los mensajes de error de openEO
import re
# time: las esperas entre preguntas al backend
import time

# numpy: las fechas del netCDF como días
import numpy as np

#: la colección de openEO, las bandas y la rejilla de todos los trabajos
COLLECTION = "SENTINEL2_L2A"            # Sentinel-2 nivel 2A (reflectancia en superficie)
BANDS = ("B03", "B08", "SCL")           # verde, infrarrojo cercano y clasificación de escena
RESOLUTION_M = 10                       # tamaño del píxel de la entrega, en metros
RESAMPLE_METHOD = "near"                # vecino más próximo: no inventa clases SCL intermedias
#: un filtro de propiedades que deja pasar todas las escenas (las nubes se criban después, con SCL)
MAX_CLOUD_COVER = 100
#: memoria de los ejecutores del backend; nunca más de 8 GB en total
JOB_OPTIONS = {"executor-memory": "4G", "executor-memoryOverhead": "4G"}
#: segundos entre dos preguntas por el estado de un trabajo en marcha
POLL_S = 120
#: segundos de espera antes de volver a arrancar un trabajo tras un rechazo por capacidad (HTTP 429, 5xx)
CAPACITY_WAIT_S = 600


class CreditsExhausted(RuntimeError):
    """openEO rechazó un trabajo por falta de créditos (HTTP 402 o un mensaje sobre créditos).

    El cuaderno 01 la captura en ``get_part`` y da la parte por fallida («no credits»): el
    estuario se para.
    """


class AccountMismatch(RuntimeError):
    """La cuenta con la sesión abierta en openEO no es la esperada (la lanza ``check_account``)."""


def utc_now():
    """La hora UTC actual como texto ISO, al segundo (p. ej. '2026-12-09T16:00:00+00:00')."""
    return dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat()   # sin microsegundos


def write_json(obj, path):
    """Escribe ``obj`` como JSON en ``path`` a través de un fichero temporal (nunca medio fichero).

    Parámetros
    ----------
    obj : lo que se guarda; lo que JSON no sabe escribir (fechas...) se escribe como texto.
    path : str, la ruta del fichero; su carpeta se crea si no existe.

    Quién la llama: ``fetch_part`` y ``update_overpass`` (los registros), y la sección 9 del
    cuaderno 01 (``download_summary.json``).
    """
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)   # la carpeta puede no existir
    tmp = str(path) + ".tmp"                         # p. ej. 2024.job.json.tmp, en la misma carpeta
    with open(tmp, "w", encoding="utf-8") as handle:
        json.dump(obj, handle, indent=1, default=str)      # default=str: fechas y otros como texto
    # el renombrado sustituye el fichero de una vez: un corte deja el viejo o el nuevo
    os.replace(tmp, path)


# ---------------------------------------------------------------------------
#  El grafo de procesos
# ---------------------------------------------------------------------------

def build_cube(box, window, connection=None):
    """La petición de openEO de una parte, lista para ``create_job``.

    Parámetros
    ----------
    box : dict con ``west``, ``south``, ``east``, ``north`` en grados.
    window : [inicio, fin) como texto 'AAAA-MM-DD'; openEO excluye el día ``fin``.
    connection : conexión de openEO, o None. Sin conexión la petición se construye sin red
        (para mirarla o para calcular su huella en ``job_title``).

    Devuelve
    --------
    El objeto de openEO que termina en ``save_result`` (netCDF); ``.create_job`` lo convierte en
    un trabajo y ``.flat_graph()`` da el grafo como dict.
    """
    # la librería openeo solo hace falta al construir la petición
    from openeo.rest.datacube import DataCube

    # la caja como floats (openEO no acepta, p. ej., tipos de numpy al serializar)
    extent = {key: float(box[key]) for key in ("west", "south", "east", "north")}
    # 1. cargar la colección: las tres bandas, la caja, la ventana y todas las escenas (nube <= 100 %)
    if connection is None:
        # sin conexión: el mismo grafo, construido a mano para poder calcular su huella sin red
        cube = DataCube.load_collection(COLLECTION, connection=None, spatial_extent=extent,
                                        temporal_extent=list(window), bands=list(BANDS),
                                        max_cloud_cover=MAX_CLOUD_COVER)
    else:
        # con conexión: la petición de verdad, la que se convierte en trabajo
        cube = connection.load_collection(COLLECTION, spatial_extent=extent,
                                          temporal_extent=list(window), bands=list(BANDS),
                                          max_cloud_cover=MAX_CLOUD_COVER)
    # 2. remuestrear todo a 10 m por vecino más próximo (B03 y B08 ya son de 10 m; SCL es de 20 m)
    cube = cube.resample_spatial(resolution=RESOLUTION_M, method=RESAMPLE_METHOD)
    # 3. guardar en netCDF (la entrega directa en Zarr no se usa: véase docs/CAMPANA.md, sección 9)
    return cube.save_result(format="netCDF")


def process_graph(box, window):
    """El grafo de procesos de una parte como dict normal (construido sin conexión).

    Parámetros: los de ``build_cube``. Devuelve el dict de ``flat_graph()``.
    """
    return build_cube(box, window).flat_graph()        # {id del nodo: {process_id, arguments...}}


def job_title(site, part, box, window):
    """El título del trabajo: ``marea_<site>_<part>_<8 cifras hexadecimales del sha256 del grafo>``.

    Las cifras cambian con la caja o la ventana, así que nunca se recupera por error un trabajo
    antiguo de otra petición (``find_by_title`` busca por este título).

    Parámetros
    ----------
    site : str, el estuario; part : str, la parte ("2024" o "2024_H1").
    box, window : los de ``build_cube``.

    Devuelve
    --------
    str, p. ej. ``"marea_noia_2024_1a2b3c4d"``.
    """
    # el grafo como texto con las claves ordenadas: el mismo grafo da siempre el mismo texto
    text = json.dumps(process_graph(box, window), sort_keys=True)
    return f"marea_{site}_{part}_{hashlib.sha256(text.encode()).hexdigest()[:8]}"


# ---------------------------------------------------------------------------
#  La cuenta
# ---------------------------------------------------------------------------

def account_name(description):
    """El correo de la cuenta (un texto con «@») en la respuesta de ``describe_account()``, o None.

    La respuesta de openEO sobre la cuenta (/me) es un dict anidado cuya forma puede variar. Se
    recorre entero, se recogen los textos que contienen una «@» y se elige el que está bajo la
    clave más fiable: ``email`` antes que ``preferred_username``, ``user_id``, ``name`` o
    ``username``; un texto con «@» bajo cualquier otra clave no se tiene en cuenta. Un nombre de
    usuario sin «@» nunca se recoge: en la práctica sale el correo de la cuenta.

    Parámetros
    ----------
    description : dict, lo que devuelve ``connection.describe_account()``.

    Devuelve
    --------
    str, el nombre de la cuenta, o None si no aparece ninguno.
    """
    found = []                       # parejas (rango, texto); rango 0 es el más fiable

    def walk(item, key=""):
        """Recoge los textos con una «@», con un rango según la clave que los contiene.

        Recursiva: entra en dicts y listas; ``key`` es la clave (en minúsculas) del dict que
        contiene ``item`` (en una lista, la de la lista).
        """
        if isinstance(item, dict):                   # un dict: cada valor, con su clave
            for sub_key, value in item.items():
                walk(value, str(sub_key).lower())
        elif isinstance(item, (list, tuple)):        # una lista: cada elemento hereda la clave
            for value in item:
                walk(value, key)
        elif isinstance(item, str) and "@" in item:  # un texto con «@»: un candidato
            # rango 0: email; rango 1: claves de nombre de usuario; rango 2: cualquier otra
            rank = 0 if key == "email" else 1 if key in ("preferred_username", "user_id", "name",
                                                         "username") else 2
            found.append((rank, item.strip()))

    walk(description)                                # recorre toda la respuesta
    # los textos bajo otras claves (rango 2) se descartan; de los demás, el de menor rango
    found = [entry for entry in found if entry[0] < 2]
    return min(found, key=lambda entry: entry[0])[1] if found else None


def account_digest(name):
    """Las 12 primeras cifras hexadecimales del sha256 del nombre de cuenta en minúsculas ('' si no hay).

    Es la huella que se imprime y se guarda en vez del correo: permite comprobar que dos cuentas
    son la misma sin escribir ninguna.
    """
    if not name:                                     # sin cuenta (None o '')
        return ""
    # strip y lower: «Ana@x.org » y «ana@x.org» dan la misma huella
    return hashlib.sha256(name.strip().lower().encode()).hexdigest()[:12]


def check_account(connection, expected, log=print):
    """Para todo si la cuenta abierta no es ``expected``; devuelve la huella de la cuenta.

    Solo se imprimen huellas, así que ningún correo llega a un cuaderno ni a un registro.

    Parámetros
    ----------
    connection : la conexión de ``connect``.
    expected : str, el correo de la cuenta que debe estar abierta (del parámetro ``account`` del
        cuaderno 01 o de la variable de entorno ``MAREA_OPENEO_ACCOUNT``). Un nombre de usuario
        sin «@» no sirve: ``account_name`` solo recoge textos con «@», las huellas no coinciden y
        salta ``AccountMismatch``.
    log : función que recibe cada línea de texto.

    Devuelve
    --------
    str, la huella de 12 cifras de la cuenta (``account_digest``), que ``fetch_part`` guarda en
    cada registro de trabajo. Lanza ``AccountMismatch`` si no hay cuenta o es otra.

    Quién la llama: la sección 4 del cuaderno 01, antes de crear ningún trabajo.
    """
    # quién tiene abierta la sesión, según openEO
    name = account_name(connection.describe_account())
    logged, wanted = account_digest(name), account_digest(expected)
    log(f"openEO account {logged or '(none)'}; expected {wanted}")    # solo huellas, nunca el nombre
    # se comparan huellas, no nombres; el mensaje se queda en inglés como el resto de la librería
    if not logged or logged != wanted:
        raise AccountMismatch("the logged-in openEO account is not the expected one; nothing "
                              "was started (OPENEO_CONFIG_HOME selects another saved login)")
    return logged                                    # la huella, para los registros de trabajo


# ---------------------------------------------------------------------------
#  El registro del trabajo y el fichero entregado
# ---------------------------------------------------------------------------

def load_record(path, site, part, box, window):
    """El registro de trabajos de una parte (``<año>.job.json`` o ``<año>_<ventana>.job.json``).

    Si el fichero existe se lee tal cual; si no, se devuelve un registro nuevo sin trabajos (no
    se escribe nada: lo escribe ``fetch_part`` cuando hay algo que anotar).

    Parámetros
    ----------
    path : str, la ruta del registro.
    site, part, box, window : el estuario, la parte, la caja y la ventana [inicio, fin).

    Devuelve
    --------
    dict con ``site``, ``part``, ``bbox``, ``temporal_extent``, ``collection``, ``bands``,
    ``resolution_m`` y ``jobs`` (una lista de dicts, uno por trabajo de openEO, en el orden en
    que se anotaron: ``job_id``, ``title``, ``created_utc``, ``status``, ``account_sha256_12``,
    ``job_options`` y, cuando terminó, ``costs``, ``usage`` y ``updated_utc``). Tras la descarga
    ``fetch_part`` añade ``netcdf``, ``dates``, ``shape``, ``bytes``, ``first``, ``last`` y
    ``downloaded_utc``.
    """
    # el registro que dejó una ejecución anterior
    if os.path.isfile(path):
        with open(path, encoding="utf-8") as handle:
            return json.load(handle)
    # registro nuevo: qué se pide y una lista de trabajos vacía
    return {"site": site, "part": str(part), "bbox": dict(box), "temporal_extent": list(window),
            "collection": COLLECTION, "bands": list(BANDS), "resolution_m": RESOLUTION_M,
            "jobs": []}


def part_info(path):
    """``{"dates", "shape", "res"}`` de un netCDF entregado legible y con las tres bandas, o None.

    Sirve para saber si una parte ya está en disco (``fetch_part``) y para comprobar una descarga
    recién terminada (``download``).

    Parámetros
    ----------
    path : str, la ruta del netCDF.

    Devuelve
    --------
    dict con ``dates`` (list de 'AAAA-MM-DD', en el orden del fichero), ``shape`` ([filas,
    columnas]) y ``res`` (float, separación de los centros de píxel en x, en metros); None si el
    fichero no existe, no se puede leer (p. ej. una descarga cortada) o le falta alguna banda.
    """
    if not os.path.isfile(path):                     # la parte no se ha bajado todavía
        return None
    import xarray as xr

    # cualquier error al abrir o leer significa que el fichero no sirve
    try:
        with xr.open_dataset(path) as dataset:
            # las tres bandas deben estar, con su nombre tal cual (B03, B08, SCL)
            if any(band not in dataset for band in BANDS):
                return None
            # el eje del tiempo es la dimensión de B03 que no es x ni y (se llame t o time)
            time_dim = [dim for dim in dataset["B03"].dims if dim not in ("x", "y")][0]
            dates = [str(np.datetime64(value, "D")) for value in dataset[time_dim].values]   # 'AAAA-MM-DD'
            # resolución: distancia entre los dos primeros centros de píxel en x
            res = float(abs(dataset["x"].values[1] - dataset["x"].values[0]))
            return {"dates": dates, "shape": [int(dataset.sizes["y"]), int(dataset.sizes["x"])],
                    "res": res}
    except Exception:                                # ilegible: una descarga que se cortó
        return None


# ---------------------------------------------------------------------------
#  Hablar con el backend
# ---------------------------------------------------------------------------

def _status_code(error):
    """El código HTTP de un error de openEO, o None si el error no lo trae."""
    return getattr(error, "http_status_code", None)   # p. ej. 402, 404, 429


def credit_refusal(error):
    """True cuando openEO rechazó por falta de créditos (HTTP 402, o un mensaje de créditos o pago).

    Parámetros: ``error``, la excepción de openEO. Se mira el código HTTP y, por si no viene, el
    texto del error (sin distinguir mayúsculas).
    """
    # el código de error de openEO (si lo hay) y el texto del error, juntos
    message = f"{getattr(error, 'code', '')} {error}"
    return _status_code(error) == 402 or bool(
        re.search(r"credit|payment|insufficient funds", message, re.I))


def capacity_refusal(error):
    """True cuando openEO rechazó por falta de capacidad (HTTP 429/502/503/504, o un mensaje así).

    429 es «demasiadas peticiones» (p. ej. varios trabajos arrancados a la vez); 502, 503 y 504
    son errores pasajeros del servidor. Son rechazos que merece la pena reintentar.
    """
    message = f"{getattr(error, 'code', '')} {error}"   # el código de openEO y el texto, juntos
    # concurren(cy), too many (requests), rate limit, capacity, try again
    return _status_code(error) in (429, 502, 503, 504) or bool(
        re.search(r"concurren|too many|rate.?limit|capacity|try again", message, re.I))


def find_by_title(connection, title):
    """El trabajo más reciente de la cuenta con el título ``title`` que no falló, o None.

    Recupera un trabajo creado por una ejecución que se cortó antes de anotarlo en el registro.
    Se descartan los trabajos en ``error`` o ``canceled``.

    Parámetros
    ----------
    connection : la conexión de openEO; title : str, de ``job_title``.

    Devuelve
    --------
    El objeto de trabajo de openEO (``connection.job``), o None.
    """
    # todos los trabajos de la cuenta con ese título que no terminaron mal
    candidates = [job for job in connection.list_jobs()
                  if job.get("title") == title and job.get("status") not in ("error", "canceled")]
    if not candidates:                               # ninguno: habrá que crearlo
        return None
    # la fecha de creación es texto ISO, así que el máximo como texto es el más reciente
    newest = max(candidates, key=lambda job: str(job.get("created", "")))
    return connection.job(newest["id"])              # el objeto de trabajo, por su identificador


def create_job(connection, box, window, title):
    """Crea (sin arrancar) el trabajo de una parte; ``CreditsExhausted`` si openEO lo rechaza por créditos.

    Crear y arrancar van por separado para poder anotar el identificador del trabajo en el
    registro antes de que empiece a gastar (véase ``fetch_part``). Un rechazo por capacidad al
    crear no se reintenta aquí: sube como error.

    Parámetros
    ----------
    connection : la conexión; box, window : los de ``build_cube``; title : de ``job_title``.

    Devuelve
    --------
    El trabajo de openEO creado (estado ``created``).
    """
    # la excepción que lanza la librería openeo cuando el backend responde con un error
    from openeo.rest import OpenEoApiPlainError

    try:
        # la petición con la conexión de verdad, y las opciones de memoria
        return build_cube(box, window, connection).create_job(title=title,
                                                              job_options=dict(JOB_OPTIONS))
    except OpenEoApiPlainError as error:
        # sin créditos: una excepción propia, que el cuaderno reconoce
        if credit_refusal(error):
            raise CreditsExhausted(f"job creation refused: {error}") from error
        raise


def start_job(job, log, max_wait_s):
    """Arranca un trabajo creado, reintentando cada 10 minutos mientras openEO lo rechace por capacidad.

    Parámetros
    ----------
    job : el trabajo de openEO (estado ``created``).
    log : función que recibe cada línea de texto.
    max_wait_s : float, segundos máximos de reintentos (``max_wait_h`` × 3600); pasado ese
        tiempo, el rechazo sube como error.

    Lanza ``CreditsExhausted`` si el rechazo es por créditos; cualquier otro error sube tal cual.
    """
    # la excepción que lanza la librería openeo cuando el backend responde con un error
    from openeo.rest import OpenEoApiPlainError

    began = time.time()                         # el reloj de los reintentos
    while True:
        try:
            job.start()                         # el backend lo pone en cola: desde aquí puede cobrar
            return
        except OpenEoApiPlainError as error:
            # sin créditos: reintentar no sirve de nada
            if credit_refusal(error):
                raise CreditsExhausted(f"job {job.job_id} refused at start: {error}") from error
            # otro error, o demasiado tiempo esperando: se rinde
            if not capacity_refusal(error) or time.time() - began > max_wait_s:
                raise
            # falta de capacidad: se espera CAPACITY_WAIT_S (10 min) y se vuelve a intentar
            log(f"job {job.job_id} not started ({str(error)[:200]}); retrying in "
                f"{CAPACITY_WAIT_S // 60} min")
            time.sleep(CAPACITY_WAIT_S)


def wait_job(job, log, max_wait_s):
    """Pregunta por un trabajo cada 2 minutos hasta que termina, falla o se cancela; devuelve su descripción.

    Parámetros
    ----------
    job : el trabajo de openEO, ya arrancado.
    log : función que recibe cada línea; solo se escribe cuando el estado cambia.
    max_wait_s : float, segundos máximos de espera.

    Devuelve
    --------
    dict, la descripción del trabajo según openEO (``status`` es ``finished``, ``error`` o
    ``canceled``; ``costs`` los créditos cobrados; ``usage`` los recursos usados).

    Lanza ``TimeoutError`` si pasa ``max_wait_s``: el trabajo sigue en el backend, y volver a
    lanzar el cuaderno lo recupera (por su identificador en el registro).
    """
    began, last = time.time(), None             # last: el último estado conocido
    while True:
        try:
            info = job.describe()               # estado, coste y uso, según openEO
        except Exception as error:                   # un corte de red: se pregunta otra vez luego
            log(f"job {job.job_id}: status unknown ({type(error).__name__}: {str(error)[:150]})")
            info = {"status": last or "running"}    # se supone que sigue como estaba
        status = info.get("status")
        # los tres estados finales de openEO
        if status in ("finished", "error", "canceled"):
            return info
        # queued, running...: una línea solo cuando cambia, con el tiempo transcurrido
        if status != last:
            log(f"job {job.job_id}: {status} after {dt.timedelta(seconds=int(time.time() - began))}")
        last = status
        # se acabó el tiempo: el trabajo no se cancela, se deja seguir en el backend
        if time.time() - began > max_wait_s:
            raise TimeoutError(f"job {job.job_id} still {status} after {max_wait_s / 3600:.1f} h; "
                               f"it keeps running on the backend: run again to reattach it")
        time.sleep(POLL_S)                          # 120 s hasta la próxima pregunta


def download(job, netcdf_path, log):
    """Baja el único fichero netCDF del trabajo a ``netcdf_path`` a través de un fichero temporal.

    El fichero se baja como ``<netcdf_path>.download``, se comprueba que tiene las tres bandas,
    alguna fecha y la rejilla de 10 m, y solo entonces se renombra. Si la comprobación falla, el
    temporal se queda en disco para poder mirarlo.

    Parámetros
    ----------
    job : el trabajo de openEO terminado; netcdf_path : str, dónde dejar el netCDF.
    log : función que recibe cada línea de texto.

    Devuelve
    --------
    dict de ``part_info`` del fichero bajado.
    """
    # los resultados de un trabajo son una lista de ficheros («assets»); debe haber un solo .nc
    assets = [asset for asset in job.get_results().get_assets() if str(asset.name).endswith(".nc")]
    if len(assets) != 1:                         # ninguno o varios: no se adivina cuál es
        raise RuntimeError(f"job {job.job_id}: expected one netCDF asset, got "
                           f"{[asset.name for asset in job.get_results().get_assets()]}")
    # se baja con otro nombre: un .nc a medias nunca parece una parte terminada
    tmp = str(netcdf_path) + ".download"
    assets[0].download(tmp)                      # puede tardar: un año son cientos de MB
    # comprobaciones antes de aceptarlo: bandas, fechas y resolución
    info = part_info(tmp)
    if info is None or not info["dates"]:        # ilegible, sin alguna banda o sin fechas
        raise RuntimeError(f"job {job.job_id}: {tmp} has no {'/'.join(BANDS)} or no date "
                           f"(kept for inspection)")
    # la rejilla debe ser la de 10 m que se pidió
    if abs(info["res"] - RESOLUTION_M) > 1e-6:
        raise RuntimeError(f"job {job.job_id}: grid of {info['res']} m, not {RESOLUTION_M} m "
                           f"(kept as {tmp})")
    # todo en orden: el temporal pasa a ser el netCDF de la parte
    os.replace(tmp, netcdf_path)
    log(f"-> {netcdf_path}: {len(info['dates'])} dates, {info['shape'][0]} x {info['shape'][1]} px, "
        f"{os.path.getsize(netcdf_path) / 1e6:.0f} MB")
    return info                                      # fechas, forma y resolución del fichero


def fetch_part(connection, site, part, box, window, netcdf_path, record_path, account,
               max_wait_h, log=print, retry_failed=False):
    """Consigue el netCDF de una parte por el camino más barato. Devuelve ``(result, jobs)``.

    El orden es: (1) el netCDF ya está en disco: no se pide nada; (2) hay un trabajo anotado en
    el registro: se recupera (si terminó en error, no se paga otro salvo ``retry_failed``; si
    se canceló o el backend ya no lo conoce, se sigue al paso 3); (3) hay un trabajo con el mismo
    título: se recupera; (4) si no, se crea uno nuevo y se anota antes de arrancarlo. Después se
    espera a que termine y se baja su netCDF.

    Parámetros
    ----------
    connection : la conexión de openEO (puede ser None si el netCDF ya está en disco).
    site : str, el estuario; part : str, la parte ("2024" o "2024_H1").
    box : dict de la caja en grados; window : [inicio, fin) de la parte.
    netcdf_path : str, ``<stores_root>/<site>/netcdf/<parte>.nc`` en el cuaderno 01.
    record_path : str, ``<stores_root>/<site>/<parte>.job.json``.
    account : str, la huella de ``check_account``, que se guarda en el registro.
    max_wait_h : float, horas máximas de espera por un trabajo. Los reintentos de arranque
        (``start_job``) y la espera del trabajo (``wait_job``) llevan cada uno su reloj, así que
        en el peor caso suman hasta 2 × ``max_wait_h``.
    log : función que recibe cada línea de texto.
    retry_failed : bool, si True un trabajo que terminó en error se vuelve a pedir (y a pagar).
        El cuaderno 01 nunca lo pone a True: para repetir una parte fallida hay que borrar su
        ``<parte>.job.json``.

    Devuelve
    --------
    result : str, ``"cached"`` (el fichero estaba en disco: ningún trabajo), ``"downloaded"`` o
        ``"failed"``.
    jobs : list de dict, todos los trabajos anotados para la parte (``job_id``, ``costs``...),
        para que el libro de créditos cierre la cuenta de todos (``credits.settle``).

    Un trabajo que no termina a tiempo lanza ``TimeoutError`` (de ``wait_job``); la falta de
    créditos lanza ``CreditsExhausted``. Quién la llama: la función ``get_part`` del cuaderno 01.
    """
    # (1) gratis: el netCDF de una ejecución anterior sigue en disco y se puede leer
    if part_info(netcdf_path) is not None:
        log(f"{part}: netCDF already on disk, no job")
        return "cached", load_record(record_path, site, part, box, window)["jobs"]
    from openeo.rest import OpenEoApiPlainError       # solo hace falta cuando se pregunta a openEO

    record = load_record(record_path, site, part, box, window)   # el registro, o uno nuevo vacío
    title = job_title(site, part, box, window)       # el título que tendría el trabajo de esta petición
    job, status = None, None                         # todavía sin trabajo
    # (2) hay un trabajo en el registro: se pregunta a openEO en qué estado está
    if record["jobs"]:                               # un trabajo anotado por una ejecución anterior
        last = record["jobs"][-1]
        try:
            job = connection.job(last["job_id"])     # el trabajo, por su identificador
            status = job.status()                    # created, queued, running, finished, error...
        except OpenEoApiPlainError as error:
            if _status_code(error) != 404:           # cualquier otro error sube
                raise
            status = "gone"                          # el backend lo ha olvidado (404)
        last["status"] = status
        write_json(record, record_path)              # el estado actual queda anotado
        if status in ("error", "canceled", "gone"):
            # un trabajo que terminó en error puede haberse cobrado (los fallidos también se
            # cobran): no se paga otro sin permiso explícito
            if status == "error" and not retry_failed:
                log(f"job {last['job_id']} ended in error; not paid again without retry_failed")
                return "failed", record["jobs"]
            # cancelado u olvidado (o error con retry_failed): se busca o se crea otro
            job = None
        else:
            # en marcha o terminado: se sigue con él (si terminó, solo falta bajar el fichero)
            log(f"reattached job {last['job_id']} ({status})")
    # (3) y (4): sin trabajo utilizable en el registro
    if job is None:
        job = find_by_title(connection, title)       # creado, pero el registro no llegó a escribirse
        if job is not None:
            status = job.status()
            log(f"reattached job {job.job_id} by its title ({status})")
        else:                                        # (4) ni en el registro ni por título
            job = create_job(connection, box, window, title)   # nuevo: creado, aún sin arrancar
            status = "created"
            log(f"job {job.job_id} created")
        # se anota el trabajo (nuevo o recuperado por título); created_utc es la hora de la
        # anotación, que en un trabajo recuperado por título no es la de su creación
        record["jobs"].append({"job_id": job.job_id, "title": title, "created_utc": utc_now(),
                               "status": status, "account_sha256_12": account,
                               "job_options": dict(JOB_OPTIONS)})
        write_json(record, record_path)              # anotado antes de arrancar
    # un trabajo creado pero no arrancado (nuevo, o de una ejecución que se cortó justo aquí)
    if status == "created":
        start_job(job, log, max_wait_h * 3600)       # desde aquí corre (y cobra)
    # esperar al final y anotar el estado, el coste y el uso que da openEO
    info = wait_job(job, log, max_wait_h * 3600)
    record["jobs"][-1].update(status=info.get("status"), costs=info.get("costs"),
                              usage=info.get("usage"), updated_utc=utc_now())
    write_json(record, record_path)                  # el coste queda anotado aunque falle la descarga
    log(f"job {job.job_id}: {info.get('status')}, {info.get('costs')} credits")
    # terminó mal: se copian al registro del cuaderno hasta 20 errores del backend
    if info.get("status") != "finished":
        try:
            for entry in job.logs(level="error")[:20]:
                log(f"  backend error: {str(entry.get('message', entry))[:300]}")   # 300 caracteres
        except Exception:                            # los registros del backend son una cortesía
            pass
        return "failed", record["jobs"]
    # terminó bien: se baja el netCDF y se anota qué llegó (fechas, tamaño, bytes)
    got = download(job, netcdf_path, log)
    record.update(netcdf=os.path.basename(netcdf_path), dates=len(got["dates"]),
                  shape=got["shape"], bytes=os.path.getsize(netcdf_path), first=got["dates"][0],
                  last=got["dates"][-1], downloaded_utc=utc_now())   # primera y última fecha
    write_json(record, record_path)                  # el registro final de la parte
    return "downloaded", record["jobs"]


def update_overpass(path, box, year, dates, log=print):
    """Añade la hora UTC de cada fecha de ``dates`` al fichero de horas de paso ``path`` (del catálogo).

    El método lee la marea en la hora de paso real de cada escena, y el netCDF solo trae la
    fecha (00:00 UTC). La hora sale del catálogo STAC (inicio de la toma en el nombre del producto;
    véase ``overpass.get_overpass_times``). Solo se consulta el catálogo si falta alguna fecha.

    Parámetros
    ----------
    path : str, ``<stores_root>/<site>/overpass_times.json`` ({'AAAA-MM-DD': hora ISO}).
    box : dict de la caja en grados; year : int, el año que se consulta.
    dates : list de 'AAAA-MM-DD', las fechas que llegaron en el netCDF del año.
    log : función que recibe cada línea de texto.

    Devuelve
    --------
    list de str, las fechas que siguen sin hora; quien la llama lo trata como un fallo y para el
    estuario. La siguiente ejecución repite la consulta, pero si openEO etiqueta una escena con
    otro día que el catálogo, esa fecha seguirá sin hora. Ojo: si el catálogo no responde,
    ``overpass.get_overpass_times`` lanza RuntimeError tras sus reintentos, y esa excepción sube.

    Quién la llama: la función ``get_year`` del cuaderno 01, antes de escribir el almacén Zarr.
    """
    # pandas para pasar la hora a texto ISO; overpass hace la consulta al catálogo
    import pandas as pd

    from .. import overpass

    # las horas ya guardadas por años anteriores o por otra ejecución
    have = {}
    if os.path.isfile(path):
        with open(path, encoding="utf-8") as handle:
            have = json.load(handle)                 # {'AAAA-MM-DD': hora ISO}
    missing = [day for day in dates if day not in have]    # fechas de este año aún sin hora
    if missing:
        # una consulta al catálogo para todo el año (sus dos extremos incluidos)
        fresh = overpass.get_overpass_times(box, (f"{year}-01-01", f"{year}-12-31"), verbose=False)
        for day in missing:                          # las horas ya guardadas no se tocan
            if day in fresh:
                # la hora como texto ISO (sin zona: es UTC)
                have[day] = pd.Timestamp(fresh[day]).to_pydatetime().isoformat()
        write_json(dict(sorted(have.items())), path)     # ordenado por fecha
    # las fechas que el catálogo no conoce (o con otro día que el de openEO)
    still = [day for day in dates if day not in have]
    log(f"overpass times: {len(dates) - len(still)} of {len(dates)} dates in {os.path.basename(path)}"
        + (f"; STILL MISSING {still}" if still else ""))
    return still                                     # [] cuando todas tienen hora


#: el backend de openEO del Copernicus Data Space Ecosystem
BACKEND = "openeo.dataspace.copernicus.eu"


def connect(backend=BACKEND):
    """Una conexión con openEO usando la sesión guardada en esta máquina (su refresh token).

    Nunca recurre a abrir sesión en el navegador, que esperaría para siempre en una ejecución
    desatendida: sin sesión guardada lanza un error, y la sesión hay que abrirla antes una vez a
    mano con ``openeo.connect(BACKEND).authenticate_oidc()``. La librería openeo guarda la sesión
    en su carpeta de configuración; la variable de entorno ``OPENEO_CONFIG_HOME`` elige otra
    carpeta (y con ella otra sesión guardada).

    Parámetros: ``backend``, la dirección del backend. Devuelve la conexión autenticada.

    Quién la llama: la sección 4 del cuaderno 01, solo cuando se descarga.
    """
    # la librería openeo y el módulo de certificados del paquete
    import openeo

    from .. import net

    net.use_system_certificates()                # los certificados de la máquina, para https
    connection = openeo.connect(backend)
    # solo el refresh token guardado; nunca el inicio de sesión interactivo
    try:
        connection.authenticate_oidc_refresh_token()
    except Exception as error:
        # sin sesión guardada (o caducada): un error claro en vez de esperar al navegador
        raise RuntimeError("no saved openEO login on this machine; log in once with "
                           "openeo.connect(BACKEND).authenticate_oidc()") from error
    return connection                                # autenticada, lista para crear trabajos
