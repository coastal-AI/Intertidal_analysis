"""net.py: TLS certificates for the network calls (openEO, the STAC catalogue)."""

from __future__ import annotations

_INJECTED = False


def use_system_certificates():
    """Check TLS certificates against the operating system's trust store.

    On a university or corporate network the TLS inspection presents a root certificate
    that Python's own bundle lacks, and every HTTPS call fails with
    CERTIFICATE_VERIFY_FAILED. ``truststore`` makes Python use the system store, which
    has it. Safe to call repeatedly; a no-op when ``truststore`` is not installed.

    Returns True when the system certificates are in use.
    """
    global _INJECTED
    if _INJECTED:
        return True
    try:
        import truststore

        truststore.inject_into_ssl()
        _INJECTED = True
    except ImportError:
        pass
    return _INJECTED
