"""net.py: los certificados TLS de las llamadas por red (openEO y el catálogo STAC).

Qué hace
    Hace que Python compruebe los certificados HTTPS con el almacén de certificados del sistema operativo en vez de
    con el suyo propio, si el paquete ``truststore`` está instalado.

Dónde encaja
    ``overpass._session_with_retries`` (las consultas al catálogo STAC) y la descarga (``download/jobs.py``, las
    llamadas a openEO) llaman a ``use_system_certificates`` antes de conectarse. El cuaderno 02 no usa la red.

Contenido
    _INJECTED                si ya se activaron los certificados del sistema en este proceso
    use_system_certificates  activa los certificados del sistema (una vez por proceso)
"""

from __future__ import annotations   # anotaciones de tipo como texto (compatibilidad entre versiones de Python)

# True cuando truststore ya se activó en este proceso (así la segunda llamada no hace nada)
_INJECTED = False


def use_system_certificates():
    """Comprueba los certificados TLS con el almacén de confianza del sistema operativo.

    En una red de universidad o de empresa, la inspección TLS presenta un certificado raíz que el paquete de
    certificados propio de Python no tiene, y toda llamada HTTPS falla con CERTIFICATE_VERIFY_FAILED.
    ``truststore`` hace que Python use el almacén del sistema, que sí lo tiene. Se puede llamar todas las veces que
    se quiera; no hace nada cuando ``truststore`` no está instalado.

    Devuelve
    --------
    bool, True cuando se están usando los certificados del sistema.

    Quién la llama: ``overpass._session_with_retries`` y ``download/jobs.py``.
    """
    global _INJECTED                                         # se modifica la marca del módulo
    if _INJECTED:                                            # segunda llamada o siguientes
        return True                                          # ya activado antes
    try:
        import truststore                                    # opcional: si no está, se sigue sin él

        # a partir de aquí, el módulo ssl de Python usa los certificados del sistema
        truststore.inject_into_ssl()
        _INJECTED = True                                     # para no inyectarlo dos veces
    except ImportError:
        pass                                                 # sin truststore: los certificados propios de Python
    return _INJECTED                                         # True si se usan los del sistema
