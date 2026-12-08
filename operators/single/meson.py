"""Single-meson interpolators.

Assumptions
-----------
* Dirac–Pauli gamma basis (package default via ``tensors.Gamma``).
* Local color-singlet bilinears ``qbar Gamma q``.
* Pseudoscalar pion interpolator uses ``Gamma = gamma_5``.
* Flavor / phase conventions match ``tests/single_hadrons.py``::

      π⁺ = dbar γ₅ u
      π⁰ = (dbar γ₅ d − ubar γ₅ u) / √2
      π⁻ = − ubar γ₅ d

  Overall phases are conventional; only relative phases enter isospin CGs.
"""

from sympy import S, eye, sqrt

from ..core.operators import AntiQuarkField, Operator, QuarkField
from ..core.tensors import Gamma

_GAMMA = Gamma()

# Dirac matrices Gamma for meson bilinears qbar Gamma q, keyed by name.
MESON_GAMMAS = {
    "1": eye(4),
    "g4": _GAMMA.four,
    "g5": _GAMMA.five,
    "g4g5": _GAMMA.four * _GAMMA.five,
    "g1": _GAMMA.one,
    "g2": _GAMMA.two,
    "g3": _GAMMA.three,
    "g4g1": _GAMMA.four * _GAMMA.one,
    "g4g2": _GAMMA.four * _GAMMA.two,
    "g4g3": _GAMMA.four * _GAMMA.three,
    "g5g1": _GAMMA.five * _GAMMA.one,
    "g5g2": _GAMMA.five * _GAMMA.two,
    "g5g3": _GAMMA.five * _GAMMA.three,
}

MESON_SCALAR = ("1",)
MESON_PSEUDOSCALAR = ("g5",)
MESON_VECTOR = ("g1", "g2", "g3")
MESON_AXIAL_VECTOR = ("g5g1", "g5g2", "g5g3")

PION_GAMMA = "g5"


def _nonzero_entries(matrix):
    return [(a, b, matrix[a, b]) for a in range(4) for b in range(4) if matrix[a, b] != 0]


def _structure(table, gamma):
    if isinstance(gamma, str):
        try:
            return table[gamma]
        except KeyError:
            raise KeyError(
                "unknown Dirac structure '{}'; choose from {}".format(gamma, list(table))
            )
    return gamma


def meson_field(qbar, q, gamma):
    """Color-singlet bilinear ``sum_c qbar[c, a] Gamma_ab q[c, b]``.

    ``qbar`` is an ``AntiQuarkField``, ``q`` a ``QuarkField`` and ``gamma`` a
    name from ``MESON_GAMMAS`` or an explicit 4x4 matrix.
    """
    entries = _nonzero_entries(_structure(MESON_GAMMAS, gamma))
    expr = S.Zero
    for c in range(3):
        for a, b, coeff in entries:
            expr += coeff * qbar[c, a] * q[c, b]
    return expr


def create_light_fields(u_name="u", d_name="d"):
    """Return ``(u, d, ubar, dbar)`` QuarkField / AntiQuarkField instances."""
    u = QuarkField.create(u_name)
    d = QuarkField.create(d_name)
    ubar = AntiQuarkField.create(u_name)
    dbar = AntiQuarkField.create(d_name)
    return u, d, ubar, dbar


def _resolve_light_fields(ubar, dbar, u, d):
    if None in (ubar, dbar, u, d):
        u0, d0, ubar0, dbar0 = create_light_fields()
        u = u if u is not None else u0
        d = d if d is not None else d0
        ubar = ubar if ubar is not None else ubar0
        dbar = dbar if dbar is not None else dbar0
    return ubar, dbar, u, d


def pion_plus_field(ubar=None, dbar=None, u=None, d=None, gamma=PION_GAMMA):
    """π⁺ interpolating field ``dbar γ₅ u`` (charge +1)."""
    ubar, dbar, u, d = _resolve_light_fields(ubar, dbar, u, d)
    return meson_field(dbar, u, gamma)


def pion_minus_field(ubar=None, dbar=None, u=None, d=None, gamma=PION_GAMMA):
    """π⁻ interpolating field ``−ubar γ₅ d``."""
    ubar, dbar, u, d = _resolve_light_fields(ubar, dbar, u, d)
    return -meson_field(ubar, d, gamma)


def pion_zero_field(ubar=None, dbar=None, u=None, d=None, gamma=PION_GAMMA):
    """π⁰ interpolating field ``(dbar γ₅ d − ubar γ₅ u) / √2``."""
    ubar, dbar, u, d = _resolve_light_fields(ubar, dbar, u, d)
    return (S.One / sqrt(2)) * (
        meson_field(dbar, d, gamma) - meson_field(ubar, u, gamma)
    )


def pion_fields(ubar=None, dbar=None, u=None, d=None, gamma=PION_GAMMA):
    """Return ``{"pi+": expr, "pi0": expr, "pi-": expr}``."""
    ubar, dbar, u, d = _resolve_light_fields(ubar, dbar, u, d)
    return {
        "pi+": pion_plus_field(ubar=ubar, dbar=dbar, u=u, d=d, gamma=gamma),
        "pi0": pion_zero_field(ubar=ubar, dbar=dbar, u=u, d=d, gamma=gamma),
        "pi-": pion_minus_field(ubar=ubar, dbar=dbar, u=u, d=d, gamma=gamma),
    }


def meson_operator(expr, momentum):
    """Wrap a meson field expression as an ``Operator`` at ``momentum``."""
    return Operator(expr, momentum)


def meson_ops_builder(expr):
    """Return ``momentum -> [Operator]`` for a spin-0 meson interpolator."""

    def builder(momentum):
        return [Operator(expr, momentum)]

    return builder


__all__ = [
    "MESON_AXIAL_VECTOR",
    "MESON_GAMMAS",
    "MESON_PSEUDOSCALAR",
    "MESON_SCALAR",
    "MESON_VECTOR",
    "PION_GAMMA",
    "create_light_fields",
    "meson_field",
    "meson_operator",
    "meson_ops_builder",
    "pion_fields",
    "pion_minus_field",
    "pion_plus_field",
    "pion_zero_field",
]
