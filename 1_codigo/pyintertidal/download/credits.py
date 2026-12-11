# -*- coding: utf-8 -*-
"""credits.py: un libro de créditos para toda una campaña, para no pasar del tope en paralelo.

Qué hace
    Lleva la cuenta de los créditos de openEO que gasta una campaña de descarga en un fichero de
    texto compartido, y no deja lanzar un trabajo si con él la campaña pudiera pasar del tope
    (``credit_cap`` en el cuaderno 01, ``--cap`` en ``run_campaign.py``).

Dónde encaja
    Lo usa el cuaderno 01: ``credits.state`` en la sección 3 (lo gastado hasta ahora) y
    ``credits.reserve`` y ``credits.settle`` en la función ``get_part`` (sección 5), antes y
    después de cada trabajo de openEO. No depende de ningún otro módulo del paquete.

El libro
    Es un fichero de texto separado por tabuladores (``<stores_root>/credits.tsv``), uno para
    todos los estuarios que comparten ``stores_root``, con una fila por parte (un año, o una
    ventana menor que un año cuando la caja es grande):

        site  part  credits  state  formula  measured  jobs

    ``site`` es el estuario y ``part`` la parte ("2024" o "2024_H1"); ``credits`` son los créditos
    de la fila (la reserva mientras está abierta, lo gastado cuando se cierra); ``state`` es
    ``reserved`` (el trabajo puede estar en marcha), ``done`` o ``failed``; ``formula`` es la
    estimación del modelo de coste (``plan.estimate_credits``); ``measured`` vale 1 cuando
    ``credits`` es lo que openEO dijo que costó; ``jobs`` son los identificadores de los trabajos
    de openEO de la parte, separados por comas.

Cómo se usa, para cada parte
    1. ``reserve`` antes del trabajo: se apunta el coste previsto (fórmula × factor). Si
       gastado + reservado + previsto pasara del tope, no se apunta nada y el trabajo no se lanza.
    2. ``settle`` después del trabajo: la reserva pasa a ``done`` o ``failed`` con la suma de lo
       que costaron TODOS los trabajos de la parte (una parte que necesitó un segundo trabajo paga
       los dos). Los trabajos fallidos también pueden cobrarse, así que su coste cuenta. Cada
       trabajo se cuenta en una sola fila, de modo que un trabajo fallido que una ejecución
       posterior vuelve a encontrar no se cobra dos veces. Una parte sin trabajos nuevos (todos
       contados ya en otra fila, o ninguno) se cierra con 0; con trabajos nuevos pero ninguno con
       coste, se queda la previsión.

El factor
    El factor es 1,25, o 1,1 × (real / fórmula) de las partes ya medidas si eso es mayor (las reglas
    de las descargas est10 del 23-11-2026). Así, si los trabajos de la campaña están saliendo más
    caros que la fórmula, las reservas siguientes crecen con ellos.

Varios procesos a la vez
    Un cerrojo de fichero (fcntl en Linux y macOS, msvcrt en Windows) hace exclusiva cada
    lectura-modificación-escritura del libro, así que varios cuadernos pueden compartirlo sin
    pisarse. Cada escritura pasa por un fichero temporal que se renombra al final.

Más detalle: docs/CAMPANA.md, secciones 7 y 8.
"""
# contextlib: para escribir el cerrojo como un bloque «with»
import contextlib
# os: rutas, carpetas y el renombrado atómico
import os
# time: la espera entre intentos del cerrojo en Windows
import time

#: las columnas del libro, en orden
COLUMNS = ("site", "part", "credits", "state", "formula", "measured", "jobs")
#: la previsión nunca es menor que 1,25 × la fórmula
MIN_FACTOR = 1.25
#: ni menor que 1,1 × la razón real/fórmula medida hasta ahora
RATIO_MARGIN = 1.1


# contextmanager convierte la función en un bloque «with»: lo que va antes de «yield» se ejecuta
# al entrar en el bloque y lo que va después, al salir
@contextlib.contextmanager
def locked(path):
    """Mantiene un cerrojo exclusivo sobre ``<path>.lock`` mientras se ejecuta el bloque.

    Se usa como ``with locked(ruta_del_libro): ...``. El cerrojo va sobre un fichero aparte
    (``credits.tsv.lock``) y no sobre el libro, porque el libro se sustituye entero en cada
    escritura (``_write``) y un cerrojo sobre él se perdería con el fichero viejo.

    Parámetros
    ----------
    path : str o Path, la ruta del libro.
    """
    lock_path = str(path) + ".lock"                    # p. ej. data/stores/credits.tsv.lock
    # la carpeta del libro puede no existir todavía (primera descarga de la campaña)
    os.makedirs(os.path.dirname(os.path.abspath(lock_path)), exist_ok=True)
    # "a+": crea el fichero si no existe y no borra nada si ya existe
    with open(lock_path, "a+") as handle:
        # fcntl solo existe en sistemas Unix; en Windows se usa msvcrt
        try:
            import fcntl                                # Linux y macOS
        except ImportError:
            fcntl = None                                # Windows
        if fcntl is not None:
            fcntl.flock(handle, fcntl.LOCK_EX)          # espera hasta que el cerrojo esté libre
        else:
            import msvcrt
            # msvcrt bloquea un byte (el primero) del fichero; LK_NBLCK no espera, así que se
            # reintenta cada 0,05 s hasta conseguirlo
            while True:                                 # msvcrt no espera: se vuelve a intentar
                try:
                    handle.seek(0)                      # el byte bloqueado es siempre el primero
                    msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
                    break
                except OSError:                         # otro proceso lo tiene: se espera un poco
                    time.sleep(0.05)
        # el bloque del «with» se ejecuta aquí, con el cerrojo tomado
        try:
            yield
        finally:
            # se suelta el cerrojo también si el bloque terminó con un error
            if fcntl is not None:
                fcntl.flock(handle, fcntl.LOCK_UN)
            else:
                handle.seek(0)                          # el mismo byte que se bloqueó
                msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)


def read(path):
    """Las filas del libro como dicts.

    No toma el cerrojo: quien la llama debe tenerlo (``state``, ``reserve`` y ``settle`` lo hacen).

    Parámetros
    ----------
    path : str o Path, la ruta del libro.

    Devuelve
    --------
    list de dict con las claves de ``COLUMNS``: ``credits`` y ``formula`` float, ``measured`` int,
    ``jobs`` una lista de identificadores (str) y el resto texto. Sin libro, una lista vacía.
    """
    # sin libro todavía: nada gastado ni reservado
    if not os.path.isfile(path):
        return []
    rows = []
    # el libro es pequeño (una fila por parte): se lee entero
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            # rstrip("\n") y no strip(): así se conserva el último campo aunque esté vacío (jobs)
            fields = line.rstrip("\n").split("\t")
            if not line.strip() or fields[0] == "site":     # línea en blanco o cabecera
                continue
            # una fila con menos campos (p. ej. sin la última columna, jobs, que puede ir
            # vacía) se completa con ''
            row = dict(zip(COLUMNS, fields + [""] * (len(COLUMNS) - len(fields))))
            # los campos numéricos y la lista de trabajos, del texto a su tipo
            row["credits"], row["formula"] = float(row["credits"]), float(row["formula"])
            row["measured"] = int(row["measured"])
            row["jobs"] = [job for job in row["jobs"].split(",") if job]
            rows.append(row)
    return rows                                         # en el orden del fichero


def _write(path, rows):
    """Escribe todas las filas a través de un fichero temporal que se renombra al final.

    ``os.replace`` sustituye el libro de una vez, así que nunca queda medio libro escrito
    aunque el proceso se corte. Los créditos y la fórmula se escriben con un decimal.

    Parámetros
    ----------
    path : str o Path, la ruta del libro; rows : list de dict como los de ``read``.
    """
    # el temporal va en la misma carpeta que el libro: os.replace solo es atómico en el mismo disco
    tmp = str(path) + ".tmp"
    with open(tmp, "w", encoding="utf-8") as handle:
        handle.write("\t".join(COLUMNS) + "\n")                # la cabecera
        for row in rows:
            # una fila por parte; los identificadores de trabajo, unidos por comas
            handle.write(f"{row['site']}\t{row['part']}\t{row['credits']:.1f}\t{row['state']}\t"
                         f"{row['formula']:.1f}\t{row['measured']}\t{','.join(row['jobs'])}\n")
    # el renombrado es atómico: los demás procesos ven el libro viejo o el nuevo, nunca uno a medias
    os.replace(tmp, path)


def totals(rows):
    """``(spent, reserved, factor)``: lo gastado, lo reservado y el factor de la próxima previsión.

    Parámetros
    ----------
    rows : list de dict, las filas del libro (de ``read``), de todos los estuarios.

    Devuelve
    --------
    spent : float, créditos de las partes cerradas (``done`` o ``failed``).
    reserved : float, créditos de las reservas abiertas (``reserved``).
    factor : float, el número por el que se multiplica la siguiente estimación de la fórmula
        para obtener la previsión: max(1,25; 1,1 × Σ real / Σ fórmula), con las sumas sobre las
        filas medidas (``measured = 1``) de toda la campaña; 1,25 si aún no hay ninguna medida.
    """
    # lo ya gastado: las filas cerradas, con éxito o sin él (los fallos también se cobran)
    spent = sum(row["credits"] for row in rows if row["state"] in ("done", "failed"))
    # lo comprometido: reservas de trabajos que pueden estar todavía en marcha
    reserved = sum(row["credits"] for row in rows if row["state"] == "reserved")
    # las parejas (real, fórmula) de las filas cuyo coste dio openEO
    measured = [(row["credits"], row["formula"]) for row in rows
                if row["measured"] == 1 and row["formula"] > 0]
    factor = MIN_FACTOR                                 # sin medidas todavía: 1,25
    if measured:
        # razón agregada: suma de lo real entre suma de lo previsto (no la media de las razones)
        ratio = sum(real for real, _ in measured) / sum(formula for _, formula in measured)
        factor = max(MIN_FACTOR, RATIO_MARGIN * ratio)  # nunca por debajo de 1,25
    return spent, reserved, factor


def state(path):
    """``(spent, reserved, factor)`` del libro de ``path``, leído con su cerrojo tomado.

    Quién la llama: la sección 3 del cuaderno 01, para imprimir lo gastado hasta ahora.
    """
    with locked(path):                                  # solo lectura, pero bajo el cerrojo
        return totals(read(path))


def reserve(path, site, part, formula, cap):
    """Reserva el coste previsto de una parte. Devuelve ``(ok, créditos previstos, mensaje)``.

    Una reserva que dejó abierta una ejecución que se cortó se reutiliza, no se añade otra (y no
    se vuelve a comparar con el tope: ya está contada en lo reservado).

    Parámetros
    ----------
    path : str, la ruta del libro.
    site : str, el estuario; part : str o int, la parte ("2024" o "2024_H1").
    formula : float, la estimación del modelo de coste para la parte (``plan.split_year``).
    cap : float, el tope de créditos de toda la campaña.

    Devuelve
    --------
    ok : bool, True si el trabajo puede lanzarse (reserva nueva o reutilizada).
    projected : float, los créditos reservados (previsión = fórmula × factor).
    message : str, una línea para el registro del cuaderno (en inglés, como los demás mensajes).

    Quién la llama: la función ``get_part`` del cuaderno 01, antes de ``jobs.fetch_part``.
    """
    # toda la operación (leer, decidir, escribir) bajo el cerrojo, para que dos estuarios no
    # reserven a la vez el mismo hueco bajo el tope
    with locked(path):
        rows = read(path)                               # el libro tal como está ahora
        spent, reserved, factor = totals(rows)          # de toda la campaña, todos los estuarios
        # ¿quedó abierta una reserva de esta misma parte (una ejecución anterior que se cortó)?
        open_rows = [row for row in rows if row["site"] == site and row["part"] == str(part)
                     and row["state"] == "reserved"]
        if open_rows:
            # se reutiliza la última; el libro no cambia
            projected = open_rows[-1]["credits"]
            return True, projected, (f"credits: {site} {part} keeps its reservation of "
                                     f"{projected:.1f} (spent {spent:.1f}, reserved {reserved:.1f}, "
                                     f"cap {cap:g})")
        # reserva nueva: la estimación por el factor, y solo si cabe bajo el tope
        projected = float(formula) * factor
        ok = spent + reserved + projected <= float(cap)     # el tope incluye lo aún reservado
        message = (f"credits: {site} {part} projected {projected:.1f} (formula {float(formula):.1f} "
                   f"x {factor:.2f}); spent {spent:.1f}, reserved {reserved:.1f}, cap {cap:g}: "
                   f"{'reserved' if ok else 'OVER THE CAP, not run'}")
        if ok:                                          # fuera del tope no se escribe nada
            # la fila nueva: abierta, sin medir y sin trabajos todavía
            rows.append({"site": site, "part": str(part), "credits": projected, "state": "reserved",
                         "formula": float(formula), "measured": 0, "jobs": []})
            _write(path, rows)
        return ok, projected, message                   # el cuaderno imprime message y para si no ok


def settle(path, site, part, outcome, jobs):
    """Cierra la reserva abierta de ``(site, part)`` como ``outcome`` (``done`` o ``failed``).

    Los trabajos ya contados en otra fila de la parte (un trabajo fallido que una ejecución
    posterior vuelve a ver) se dejan fuera. Los créditos de la fila pasan a ser la suma de los
    costes que openEO dio para los demás trabajos; 0 si no queda ningún otro trabajo; la
    previsión si ninguno de ellos tiene coste.

    Una consecuencia de contar cada trabajo una sola vez: si una ejecución cierra la parte sin
    coste (p. ej. ``failed`` porque se agotó ``max_wait_h`` con el trabajo aún en marcha), la
    previsión queda como gasto de ese trabajo, y cuando otra ejecución lo recupera más tarde su
    coste real ya no se suma (el trabajo está contado en la fila anterior).

    Parámetros
    ----------
    path : str, la ruta del libro.
    site : str, el estuario; part : str o int, la parte.
    outcome : str, ``"done"`` o ``"failed"``.
    jobs : list de dict, todos los trabajos de openEO de la parte, con ``job_id`` y ``costs``
        (None cuando openEO no dio coste); es la lista de ``<parte>.job.json``.

    Devuelve
    --------
    float, los créditos de la fila, o None si no había reserva abierta.

    Quién la llama: la función ``get_part`` del cuaderno 01, después de ``jobs.fetch_part``.
    """
    # el mensaje de error se queda en inglés, como todos los de la librería
    if outcome not in ("done", "failed"):
        raise ValueError(f"outcome must be done or failed, not {outcome!r}")
    with locked(path):                                  # leer, cerrar la fila y escribir, sin cortes
        rows = read(path)
        # la reserva abierta de esta parte; sin ella no hay nada que cerrar
        open_rows = [row for row in rows if row["site"] == site and row["part"] == str(part)
                     and row["state"] == "reserved"]
        if not open_rows:                               # p. ej. una parte que no llegó a reservarse
            return None
        row = open_rows[-1]                             # la última, si hubiera varias
        row["state"] = outcome                          # done o failed: la fila queda cerrada
        # los trabajos que ya cuentan en otras filas de la misma parte (de ejecuciones anteriores)
        counted = {job_id for other in rows if other is not row and other["site"] == site
                   and other["part"] == str(part) for job_id in other["jobs"]}
        # un trabajo recuperado puede aparecer dos veces en la lista: se queda una entrada por id
        unique = {str(job["job_id"]): job for job in jobs}     # un trabajo recuperado cuenta una vez
        new_jobs = {job_id: job for job_id, job in unique.items() if job_id not in counted}
        row["jobs"] = list(new_jobs)                           # cada trabajo en una sola fila
        # los costes que openEO dio para los trabajos nuevos (los que no tienen coste no suman)
        costs = [float(job["costs"]) for job in new_jobs.values() if job.get("costs") is not None]
        if costs:                                         # lo que openEO dice que costó la parte
            row["credits"], row["measured"] = sum(costs), 1
        elif not new_jobs:                                # ningún trabajo nuevo: no se gastó nada más
            row["credits"] = 0.0
        # si hay trabajos nuevos pero ninguno con coste, la fila conserva la previsión (measured = 0)
        _write(path, rows)
        return row["credits"]
