"""Proof gates: check in CPython normal and -O/-OO modes, never Python assert.

All formal verifiers must use proof_require for statements governing certificate
validity, spectral identity, interval bounds or program integrity.
"""
class ProofGateError(RuntimeError):
    """A mathematical, certificate, or trust-boundary gate was not verified."""


def proof_require(condition, detail=None, *, location="unspecified"):
    """Reject false proof conditions, independent of Python optimization flags.

    detail is optionally a zero-argument function to preserve assert's lazy
    diagnostic evaluation without altering successful-code arithmetic.
    """
    if condition:
        return
    if callable(detail):
        detail = detail()
    suffix = "" if detail is None else f"; detail={detail!r}"
    raise ProofGateError(f"PROOF_GATE_FAILED {location}{suffix}")
