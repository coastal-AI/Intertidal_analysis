# -*- coding: utf-8 -*-
"""Run the two notebooks of MAREA for one estuary or a list of them, several at a time.

run_campaign.py: lanza los dos cuadernos de MAREA para un estuario o una lista, varios a la vez.

(La primera línea de esta docstring se queda en inglés a propósito: ``main`` la usa como
descripción de ``--help``, y los textos de argparse no se traducen.)

Qué hace
    Para cada estuario de una lista, ejecuta el cuaderno de descarga, el del mapa o los dos, con
    los valores de ese estuario (nombre, caja y cualquier otro parámetro), y deja una copia
    ejecutada de cada cuaderno y un registro de lo que pasó.

Etapas (``--stage``)
    download  notebooks/01_download_site.ipynb: las imágenes Sentinel-2 a almacenes Zarr anuales
    map       notebooks/02_marea_map.ipynb: el mapa MAREA a partir de esos almacenes
    both      la descarga y, en cuanto termina, el mapa del mismo estuario

Cómo se ejecuta cada estuario
    Cada estuario corre en su propio proceso y su propio núcleo (kernel) de Jupyter; ``--parallel``
    fija cuántos a la vez. El cuaderno se copia con los valores del estuario en una celda con la
    etiqueta "injected-parameters", justo después de la celda con la etiqueta "parameters"; como
    la celda inyectada se ejecuta después, sus valores sustituyen a los de la celda
    "parameters". La copia se ejecuta con papermill si está instalado y, si no, con nbclient, al
    que se le pone la misma celda inyectada (``inject_parameters``). El directorio de trabajo es
    siempre la carpeta 1_codigo.

Dónde queda cada ejecución
    Las copias ejecutadas y los registros van a ``<out>/<site>/notebooks/``:
    ``<site>_01_download_site.ipynb`` y ``<site>_01_download_site.log`` (lo mismo con
    ``02_marea_map``). Una línea por suceso (inicio y fin de cada etapa de cada estuario, inicio y
    fin de la campaña) va a la pantalla y a ``<out>/STATUS``. Por defecto ``out = data/campaign``.

La cuenta de openEO
    Viaja en la variable de entorno ``MAREA_OPENEO_ACCOUNT`` (o ``--account``, que la rellena),
    nunca en la lista ni en ``--set``: los cuadernos reciben ``account = ''`` y la leen del
    entorno, así que ninguna copia ejecutada ni ningún registro la contiene.

Ejemplos (desde la carpeta 1_codigo):

  # un estuario, solo el catálogo y la estimación de créditos (no se descarga nada)
  python scripts/run_campaign.py --site noia --box -8.99 42.735 -8.85 42.85

  # una lista, 4 estuarios a la vez, descargando bajo un mismo tope y luego cada mapa
  python scripts/run_campaign.py --sites estuaries/example.json --parallel 4 --stage both \\
      --download --cap 500

La lista
    En JSON, {"estuaries": [{"site", "west", "south", "east", "north", "info": {...}}]}, o en CSV
    con las columnas site, west, south, east, north. "info" es para las personas y nunca se pasa
    a los cuadernos. Cualquier otra clave debe ser un parámetro de alguno de los cuadernos, y se
    pasa solo al cuaderno (o los cuadernos) que lo tienen; una clave que no es parámetro de
    ninguno se rechaza antes de empezar.

Contenido
    notebook_parameters   los parámetros de un cuaderno y sus valores por defecto
    literal               un valor de la línea de órdenes o del CSV como valor de Python
    read_estuaries        la lista de estuarios
    stage_values          los valores que recibe un cuaderno para un estuario
    plan_runs             todas las ejecuciones, después de todas las comprobaciones
    inject_parameters     la copia del cuaderno con la celda "injected-parameters"
    executor_name         papermill o nbclient
    execute               ejecuta un cuaderno con unos valores
    note                  una línea de STATUS
    run_estuary           las etapas de un estuario, en orden (en un proceso aparte)
    utc_now               la hora UTC en texto
    main                  la línea de órdenes y el reparto en paralelo

Más detalle: docs/CAMPANA.md; los parámetros de cada cuaderno, en docs/PARAMETROS.md.
"""
# argparse: la línea de órdenes
import argparse
# ast: leer la celda "parameters" y convertir valores de texto a Python
import ast
# copy: copiar el cuaderno antes de inyectar la celda
import copy
# csv: listas de estuarios en CSV
import csv
# datetime: la hora de cada línea de STATUS
import datetime as dt
# json: cuadernos .ipynb, listas en JSON y valores en los registros
import json
# os: la variable de entorno de la cuenta
import os
# re: limpiar los códigos de color de los mensajes de error
import re
# sys: el código de salida
import sys
# time: la duración de cada etapa
import time
# traceback: el error completo de una etapa fallida, en su registro
import traceback
# un proceso por estuario; as_completed da cada estuario en cuanto termina
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

#: la carpeta del código (este fichero está en 1_codigo/scripts/)
CODE_DIR = Path(__file__).resolve().parents[1]
#: el cuaderno de cada etapa
NOTEBOOKS = {"download": CODE_DIR / "notebooks" / "01_download_site.ipynb",
             "map": CODE_DIR / "notebooks" / "02_marea_map.ipynb"}
#: las claves que todo estuario debe tener
BOX_KEYS = ("site", "west", "south", "east", "north")
#: notas libres sobre un estuario, que nunca se pasan a un cuaderno
INFO_KEY = "info"


def notebook_parameters(path):
    """Los parámetros de un cuaderno: ``{nombre: valor por defecto}`` de su celda "parameters".

    Solo se leen asignaciones simples de valores literales (una por línea, como las tienen los
    cuadernos: ``target_scenes = 130``). Sirve para saber qué claves acepta cada cuaderno y
    rechazar las demás antes de ejecutar nada.

    Parámetros: ``path``, la ruta del .ipynb. Devuelve un dict. Lanza ValueError si el cuaderno
    no tiene celda "parameters".
    """
    # un .ipynb es un JSON con una lista de celdas
    with open(path, encoding="utf-8") as handle:
        notebook = json.load(handle)
    for cell in notebook["cells"]:
        # la primera celda de código con la etiqueta "parameters"
        if cell["cell_type"] == "code" and "parameters" in cell.get("metadata", {}).get("tags", []):
            source = "".join(cell["source"])        # el código de la celda en un solo texto
            parameters = {}
            # se analiza el código sin ejecutarlo; los comentarios se ignoran
            for node in ast.parse(source).body:
                if isinstance(node, ast.Assign) and len(node.targets) == 1 \
                        and isinstance(node.targets[0], ast.Name):     # «nombre = valor»
                    # literal_eval: solo números, textos, listas... (falla con una expresión)
                    parameters[node.targets[0].id] = ast.literal_eval(node.value)
            return parameters                   # p. ej. {'site': 'noia', 'target_scenes': 130, ...}
    # el mensaje se queda en inglés, como todos los de la librería y de este programa
    raise ValueError(f"{path}: no cell tagged 'parameters'")


def literal(text):
    """Un valor de la línea de órdenes o del CSV como valor de Python (si no lo es, el propio texto).

    Un número, True/False, una lista...: ``"130"`` -> 130, ``"True"`` -> True, ``"[1, 2]"`` -> [1, 2],
    ``"noia"`` -> ``"noia"``.
    """
    # literal_eval no ejecuta código: solo acepta literales (números, textos, listas, True...)
    try:
        return ast.literal_eval(text)
    except (ValueError, SyntaxError):           # no es un literal de Python: se queda como texto
        return text                             # p. ej. 'noia' (sin comillas en la línea de órdenes)


def read_estuaries(args):
    """Los estuarios que hay que ejecutar, como lista de dicts (site, caja y cualquier parámetro propio).

    Con ``--site`` y ``--box``, un solo estuario; con ``--sites``, el fichero JSON o CSV. Comprueba
    que todos tienen las claves de ``BOX_KEYS`` y que ningún nombre se repite.

    Parámetros: ``args``, el resultado de argparse. Devuelve la lista de dicts.
    """
    # un solo estuario desde la línea de órdenes
    if args.site:
        west, south, east, north = args.box     # el orden de --box
        return [{"site": args.site, "west": west, "south": south, "east": east, "north": north}]
    path = Path(args.sites)
    # JSON: la lista va bajo la clave "estuaries" (las demás claves, como "description", se ignoran)
    if path.suffix.lower() == ".json":
        with open(path, encoding="utf-8") as handle:
            estuaries = json.load(handle)["estuaries"]      # una lista de dicts
    else:                                                   # cualquier otra extensión se lee como CSV
        # CSV: cada fila es un estuario; cada celda se convierte con literal (números, True...)
        with open(path, encoding="utf-8", newline="") as handle:
            estuaries = [{key: literal(value) for key, value in row.items()}
                         for row in csv.DictReader(handle)]
    # todos deben traer nombre y caja
    for estuary in estuaries:
        missing = [key for key in BOX_KEYS if key not in estuary]
        if missing:                                         # p. ej. un estuario sin 'north'
            raise ValueError(f"{path}: an estuary lacks {missing}: {estuary}")
    # dos estuarios con el mismo nombre escribirían en las mismas carpetas
    names = [estuary["site"] for estuary in estuaries]
    if len(names) != len(set(names)):
        raise ValueError(f"{path}: a site appears twice in {names}")
    return estuaries                                        # en el orden del fichero


def stage_values(estuary, stage, parameters, args, settings):
    """Los valores que recibe un cuaderno para un estuario (solo los nombres que son parámetros suyos).

    El orden importa, porque cada paso puede pisar al anterior:

    1. las claves del estuario que son parámetros de este cuaderno (``info`` nunca);
    2. ``stores_root`` = ``--stores-root``, en los dos cuadernos;
    3. en la descarga, ``plan_only`` = no ``--download``, ``credit_cap`` = ``--cap`` y
       ``account = ''`` (la cuenta va en el entorno);
    4. en el mapa, ``maps_root`` = ``--maps-root``;
    5. ``--set nombre=valor``, que pisa todo lo anterior.

    Así, una clave ``stores_root``, ``plan_only``, ``credit_cap`` o ``maps_root`` puesta en la lista
    de estuarios queda sustituida por la opción de la línea de órdenes; para cambiarlas hay que
    usar la opción o ``--set``.

    Parámetros
    ----------
    estuary : dict del estuario (de ``read_estuaries``).
    stage : "download" o "map".
    parameters : dict, los parámetros del cuaderno de esa etapa (``notebook_parameters``).
    args : el resultado de argparse; settings : dict de los ``--set``.

    Devuelve
    --------
    dict {parámetro: valor}, lo que se inyecta en el cuaderno.
    """
    # 1. las claves propias del estuario que este cuaderno entiende
    values = {key: value for key, value in estuary.items()
              if key != INFO_KEY and key in parameters}
    # 2. los dos cuadernos leen los almacenes
    values["stores_root"] = args.stores_root                 # pisa un stores_root puesto en la lista
    if stage == "download":
        # 3. planificar o descargar, y el tope; la cuenta viaja en $MAREA_OPENEO_ACCOUNT, nunca en
        # una copia del cuaderno ni en un registro
        values.update(plan_only=not args.download, credit_cap=args.cap, account="")
    if stage == "map" and "maps_root" in parameters:        # 4. la carpeta de los mapas
        values["maps_root"] = args.maps_root
    # 5. los --set, al final: pisan todo lo anterior
    for name, value in settings.items():                    # --set nombre=valor
        if name in parameters:                              # solo si este cuaderno lo tiene
            values[name] = value
    return values                                           # p. ej. {'site': 'noia', 'west': -8.99, ...}


def plan_runs(args):
    """``[(site, [(stage, values), ...]), ...]`` para cada estuario, después de todas las comprobaciones.

    Todo lo que puede estar mal (un cuaderno que falta, un ``--set`` mal escrito, una clave
    desconocida, la cuenta en la lista) se comprueba aquí, antes de lanzar nada, y para el
    programa con un mensaje (``SystemExit``).

    Parámetros: ``args``, el resultado de argparse. Devuelve la lista de ejecuciones.
    """
    # las etapas de cada estuario, en orden
    stages = ["download", "map"] if args.stage == "both" else [args.stage]
    if "map" in stages and not NOTEBOOKS["map"].is_file():
        # el mensaje da la ruta del cuaderno relativa a 1_codigo
        raise SystemExit(f"the map stage needs {NOTEBOOKS['map'].relative_to(CODE_DIR).as_posix()}, which does "
                         f"not exist yet; run --stage download")
    # los parámetros de cada cuaderno que existe
    parameters = {stage: notebook_parameters(path) for stage, path in NOTEBOOKS.items()
                  if path.is_file()}
    known = set().union(*parameters.values())                # parámetros de cualquiera de los dos
    # los --set: cada uno NOMBRE=VALOR, con NOMBRE un parámetro de algún cuaderno
    settings = {}
    for item in args.set:
        name, sep, text = item.partition("=")            # sep es '' si no hay «=»
        if not sep or name not in known:
            raise SystemExit(f"--set {item!r}: not NAME=VALUE with NAME a notebook parameter")
        settings[name] = literal(text)                   # '2019' -> 2019
    estuaries = read_estuaries(args)
    # la cuenta nunca en la lista ni en --set: acabaría escrita en las copias de los cuadernos
    if "account" in settings or any("account" in estuary for estuary in estuaries):
        raise SystemExit("give the openEO account with --account or $MAREA_OPENEO_ACCOUNT, "
                         "not in a list or --set (it would be written into the notebook copies)")
    # las ejecuciones: para cada estuario, sus etapas con los valores de cada una
    runs = []
    for estuary in estuaries:
        # una clave que no es parámetro de ningún cuaderno es casi seguro un error de escritura
        unknown = [key for key in estuary if key != INFO_KEY and key not in known]
        if unknown:
            raise SystemExit(f"{estuary['site']}: {unknown} are parameters of neither notebook")
        # (estuario, [(etapa, valores), ...]): lo que run_estuary recibe
        runs.append((estuary["site"], [(stage, stage_values(estuary, stage, parameters[stage],
                                                            args, settings))
                                       for stage in stages]))   # un (etapa, valores) por etapa
    return runs                                             # en el orden de la lista


def inject_parameters(notebook, values):
    """Una copia de ``notebook`` con ``values`` en una celda con la etiqueta "injected-parameters".

    La celda va justo después de la celda con la etiqueta "parameters" (si ya había una celda
    inyectada, se quita), como hace papermill, para que los valores nuevos sustituyan a los de
    por defecto. Solo la usa el camino de nbclient; papermill inyecta su propia celda igual.

    Parámetros
    ----------
    notebook : dict, el .ipynb leído con json.
    values : dict {parámetro: valor}, de ``stage_values``.

    Devuelve
    --------
    dict, el cuaderno nuevo (el original no se toca).
    """
    notebook = copy.deepcopy(notebook)                      # el original no se toca
    # las celdas sin la inyectada de una ejecución anterior (si la copia se reutilizara)
    cells = [cell for cell in notebook["cells"]
             if "injected-parameters" not in cell.get("metadata", {}).get("tags", [])]
    # la posición: justo detrás de la celda "parameters"
    position = next(index for index, cell in enumerate(cells)
                    if "parameters" in cell.get("metadata", {}).get("tags", [])) + 1
    # una línea por parámetro, «nombre = repr(valor)», que es código Python válido
    source = "# Parameters\n" + "".join(f"{name} = {value!r}\n" for name, value in values.items())
    # una celda de código nueva, sin salidas, con la misma etiqueta que pone papermill
    injected = {"cell_type": "code", "execution_count": None, "id": "injected-parameters",
                "metadata": {"tags": ["injected-parameters"]}, "outputs": [], "source": source}
    cells.insert(position, injected)                        # justo detrás de "parameters"
    notebook["cells"] = cells
    return notebook                                         # listo para nbclient


def executor_name():
    """'papermill' cuando papermill se puede importar; si no, 'nbclient'."""
    # solo se prueba a importarlo; noqa: el nombre no se usa aquí
    try:
        import papermill  # noqa: F401
    except ImportError:
        return "nbclient"
    return "papermill"


def execute(notebook_path, output_path, values, kernel):
    """Ejecuta un cuaderno con ``values``; la copia ejecutada va a ``output_path``.

    Con papermill si se puede importar; si no, con nbclient y la misma celda inyectada. La
    carpeta de trabajo es la del código (1_codigo), así que las rutas relativas de los
    parámetros se leen desde ella. Lanza la excepción de la primera celda que falla (la copia se
    escribe igualmente, con las salidas hasta el error).

    Parámetros
    ----------
    notebook_path : Path del cuaderno original; output_path : Path de la copia ejecutada.
    values : dict {parámetro: valor}; kernel : str, el núcleo de Jupyter (``--kernel``).

    Devuelve
    --------
    str, "papermill" o "nbclient", según con qué se ejecutó.
    """
    # camino 1: papermill, si está instalado
    if executor_name() == "papermill":
        import papermill

        # papermill inyecta la celda, ejecuta y va escribiendo la copia; cwd: la carpeta de trabajo
        papermill.execute_notebook(str(notebook_path), str(output_path), parameters=values,
                                   kernel_name=kernel, cwd=str(CODE_DIR), progress_bar=False)
        return "papermill"
    # sin papermill: nbclient con la celda inyectada por inject_parameters
    import nbformat
    from nbclient import NotebookClient

    # el cuaderno con la celda inyectada, convertido al objeto que espera nbclient
    with open(notebook_path, encoding="utf-8") as handle:
        notebook = nbformat.reads(json.dumps(inject_parameters(json.load(handle), values)),
                                  as_version=4)
    # timeout=None: una celda puede tardar horas (un trabajo de openEO); metadata.path es la
    # carpeta de trabajo del núcleo
    client = NotebookClient(notebook, timeout=None, kernel_name=kernel,
                            resources={"metadata": {"path": str(CODE_DIR)}})
    try:
        client.execute()                                    # todas las celdas; para en la primera que falla
    finally:
        nbformat.write(notebook, str(output_path))          # la copia, también si una celda falló
    return "nbclient"                                       # camino 2 terminado sin error


def note(status_path, text):
    """Una línea de STATUS, en pantalla y añadida al final de ``status_path``.

    Varios procesos escriben en el mismo fichero sin cerrojo; cada línea va en una sola escritura
    en modo añadir.
    """
    line = f"{utc_now()} {text}"                # p. ej. «2026-12-09T16:00:00Z noia download: ok (...)»
    print(line, flush=True)
    with open(status_path, "a", encoding="utf-8") as handle:
        handle.write(line + "\n")


def run_estuary(site, stage_runs, out_dir, kernel, status_path):
    """Ejecuta las etapas de un estuario en orden (en un proceso aparte); para en el primer fallo.

    Cada inicio y cada fin van a STATUS en el momento en que ocurren. Si la descarga falla, el
    mapa no se hace.

    Parámetros
    ----------
    site : str, el estuario; stage_runs : list de (etapa, valores), de ``plan_runs``.
    out_dir : str, la carpeta ``--out`` ya resuelta; kernel : str, el núcleo de Jupyter.
    status_path : str, la ruta de ``<out>/STATUS``.

    Devuelve
    --------
    list de ``(stage, outcome)``; outcome es "ok" o el error («failed: Tipo: última línea»).

    Quién la llama: ``main``, a través del ProcessPoolExecutor (por eso recibe rutas como texto).
    """
    # <out>/<site>/notebooks/: las copias ejecutadas y los registros de este estuario
    folder = Path(out_dir) / site / "notebooks"
    folder.mkdir(parents=True, exist_ok=True)
    done = []                                                    # (etapa, resultado) de cada etapa
    for stage, values in stage_runs:
        notebook_path = NOTEBOOKS[stage]
        output_path = folder / f"{site}_{notebook_path.name}"     # p. ej. noia_01_download_site.ipynb
        log_path = folder / f"{site}_{notebook_path.stem}.log"    # p. ej. noia_01_download_site.log
        began = time.time()
        executor = executor_name()                               # papermill o nbclient, para STATUS
        note(status_path, f"{site} {stage}: started with {executor}")
        try:
            execute(notebook_path, output_path, values, kernel)  # puede tardar horas
            outcome = "ok"                                       # todas las celdas sin error
        except Exception as error:                           # el error de la celda que falló
            # la última línea del mensaje, sin los códigos de color del terminal (\x1b[...m)
            last_line = re.sub(r"\x1b\[[0-9;]*m", "", str(error)).strip().splitlines()[-1]
            outcome = f"failed: {type(error).__name__}: {last_line[:200]}"
            # el error completo, al registro del estuario
            with open(log_path, "a", encoding="utf-8") as handle:
                handle.write(traceback.format_exc())
        # una línea de resumen en el registro: etapa, resultado, duración y los valores usados
        # (los valores nunca contienen la cuenta: account es siempre '')
        with open(log_path, "a", encoding="utf-8") as handle:
            handle.write(f"{utc_now()} {stage} {outcome} ({(time.time() - began) / 60:.1f} min) "
                         f"values {json.dumps(values)}\n")
        # y la misma línea, más corta, en STATUS y en pantalla
        note(status_path, f"{site} {stage}: {outcome} ({(time.time() - began) / 60:.1f} min, "
                          f"{executor})")
        done.append((stage, outcome))
        if outcome != "ok":                                  # una etapa fallida para el estuario
            break                                            # sin descarga no hay mapa
    return done                                              # lo que main mira para contar fallos


# la hora de las líneas de STATUS y de los registros (con Z: UTC)
def utc_now():
    """La hora UTC actual, p. ej. '2026-12-09T16:00:00Z'."""
    return f"{dt.datetime.now(dt.timezone.utc):%Y-%m-%dT%H:%M:%SZ}"   # al segundo


def main(argv=None):
    """Lee la línea de órdenes, comprueba todos los estuarios y los ejecuta de N en N.

    Parámetros: ``argv``, la lista de argumentos (None: los de la línea de órdenes; las pruebas
    pasan la suya). Devuelve el código de salida: 0 si todo fue bien, 1 si algún estuario falló.
    """
    # las opciones (los textos de ayuda se quedan en inglés: son textos de argparse)
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    # o un estuario (--site con --box) o una lista (--sites), uno de los dos obligatorio
    which = parser.add_mutually_exclusive_group(required=True)
    which.add_argument("--site", help="name of one estuary (give its box with --box)")
    which.add_argument("--sites", help="JSON or CSV file with the estuaries")
    # --box: la caja de --site, cuatro números en grados: oeste, sur, este y norte
    parser.add_argument("--box", nargs=4, type=float, metavar=("WEST", "SOUTH", "EAST", "NORTH"),
                        help="box of the estuary in degrees (lon/lat)")
    # --stage: download (cuaderno 01), map (cuaderno 02) o both (los dos, en ese orden)
    parser.add_argument("--stage", choices=("download", "map", "both"), default="download",
                        help="which notebook(s) to run (default: %(default)s)")
    # las carpetas: relativas a 1_codigo, o absolutas para usar otro disco
    parser.add_argument("--stores-root", default="data/stores",
                        help="folder of the Zarr stores, relative to 1_codigo (default: %(default)s)")
    # --maps-root: dónde deja el cuaderno 02 los productos, <maps_root>/<site>/
    parser.add_argument("--maps-root", default="data/maps",
                        help="folder of the maps, relative to 1_codigo (default: %(default)s)")
    # --out: las copias ejecutadas, los registros y STATUS de esta campaña
    parser.add_argument("--out", default="data/campaign",
                        help="folder of the executed notebooks, logs and STATUS (default: %(default)s)")
    # descargar o solo planificar, y el tope de créditos de toda la campaña
    parser.add_argument("--download", action="store_true",
                        help="download; without it the download notebook only plans")
    parser.add_argument("--cap", type=float, default=0.0, help="credit limit of the whole campaign")
    # --account: la cuenta de openEO; por defecto, la de la variable de entorno
    parser.add_argument("--account", default=os.environ.get("MAREA_OPENEO_ACCOUNT", ""),
                        help="the openEO account that must be logged in "
                             "(default: $MAREA_OPENEO_ACCOUNT)")
    # --parallel: cuántos estuarios a la vez (cada uno es un proceso y un núcleo de Jupyter)
    parser.add_argument("--parallel", type=int, default=2,
                        help="estuaries at the same time (default: %(default)s)")
    # --set puede repetirse; cada uno se acumula en la lista args.set
    parser.add_argument("--set", action="append", default=[], metavar="NAME=VALUE",
                        help="a notebook parameter for every estuary, e.g. oldest_year=2019")
    parser.add_argument("--kernel", default="python3", help="Jupyter kernel (default: %(default)s)")
    # --dry-run: imprime los valores de cada cuaderno sin ejecutar nada (para revisar una lista)
    parser.add_argument("--dry-run", action="store_true",
                        help="print the values each notebook would get, run nothing")
    args = parser.parse_args(argv)                            # argv None: sys.argv
    # combinaciones que argparse no puede comprobar solo
    if args.site and not args.box:
        parser.error("--site needs --box WEST SOUTH EAST NORTH")
    # descargar exige un tope positivo y una cuenta (basta con que falte uno de los dos)
    if args.download and (args.cap <= 0 or not args.account):
        parser.error("--download needs --cap and --account (or $MAREA_OPENEO_ACCOUNT)")

    # todas las comprobaciones antes de lanzar nada
    runs = plan_runs(args)
    # --dry-run: una línea por estuario y etapa con los valores que recibiría, y fin
    if args.dry_run:
        for site, stage_runs in runs:
            for stage, values in stage_runs:
                print(f"{site} {stage}: {json.dumps(values)}")    # p. ej. noia download: {...}
        return 0                                              # nada se ha ejecutado

    # la cuenta, en el entorno: la heredan los procesos de los estuarios y sus núcleos de Jupyter
    if args.account:
        os.environ["MAREA_OPENEO_ACCOUNT"] = args.account   # la hereda el núcleo de cada cuaderno
    out_dir = CODE_DIR / args.out                             # un --out absoluto se queda como está
    out_dir.mkdir(parents=True, exist_ok=True)
    status_path = out_dir / "STATUS"                          # un solo fichero para toda la campaña
    mode = f"downloading, cap {args.cap:g} credits" if args.download else "download plans only"
    note(status_path, f"start: {len(runs)} estuaries, stage {args.stage}, {args.parallel} at a time, {mode}")
    failed = []                                               # estuarios con alguna etapa fallida
    # un proceso por estuario, como mucho --parallel a la vez; cada uno arranca sus propios núcleos
    with ProcessPoolExecutor(max_workers=max(1, args.parallel)) as pool:
        futures = {pool.submit(run_estuary, site, stage_runs, str(out_dir), args.kernel,
                               str(status_path)): site for site, stage_runs in runs}   # futuro -> estuario
        # según van terminando (no en el orden de la lista)
        for future in as_completed(futures):
            site = futures[future]
            # result() es la lista de (etapa, resultado) que devolvió run_estuary
            if any(outcome != "ok" for _, outcome in future.result()):
                failed.append(site)
    # la línea final de STATUS: cuántos bien, cuántos mal y cuáles
    note(status_path, f"end: {len(runs) - len(failed)} ok, {len(failed)} failed {' '.join(sorted(failed))}"
         .rstrip())
    return 1 if failed else 0


# el guardia es imprescindible: en Windows cada proceso del ProcessPoolExecutor vuelve a importar
# este fichero, y sin él cada uno lanzaría otra campaña
if __name__ == "__main__":
    sys.exit(main())
