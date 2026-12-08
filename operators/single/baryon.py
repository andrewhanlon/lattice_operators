"""Single-baryon interpolating fields and little-group row helpers.

Assumptions
-----------
* Dirac–Pauli basis (package default).
* Local color-singlet baryon field with diquark structure ``C γ₅ P₊``
  (same convention historically used by the dibaryon pipeline).
* ``single_baryon_dirac_rows`` takes the upper Dirac components as the
  positive-parity spin-1/2 rows (``G1g`` at rest, ``G1``/``G`` in flight).
"""

from sympy import Array, Eijk, Matrix, S, simplify

from ..core.cubic_rotations import LittleGroup, spinor_representation
from ..core.operators import ColorIdx, DiracIdx, Operator, OperatorRepresentation
from ..core.tensors import Gamma, GammaRep

_GAMMA = Gamma()
_PARITY_PLUS = _GAMMA.parityPlus
_C = _GAMMA.chargeConj

# Diquark Dirac structures used by local baryon interpolators (C Γ P₊).
BARYON_DIQUARK_STRUCTURES = (
    Array(_C * _GAMMA.five * _PARITY_PLUS),
    Array(_C * _GAMMA.one * _PARITY_PLUS),
    Array(_C * _GAMMA.two * _PARITY_PLUS),
    Array(_C * _GAMMA.three * _PARITY_PLUS),
)

# Historical alias expected by dibaryon / tribaryon spin coupling.
DIBARYON_SPIN_DIRAC_STRUCTURES = BARYON_DIQUARK_STRUCTURES

_SPIN_HALF_IRREP_CACHE = {}


def baryon_field(q1, q2, q3, alpha):
    """Color-singlet baryon field with free Dirac index ``alpha``.

    Uses the scalar-diquark structure ``C γ₅ P₊`` on ``(q2, q3)`` with ``q1``
    carrying the free spinor index.
    """
    a = ColorIdx("color_a_baryon")
    b = ColorIdx("color_b_baryon")
    c = ColorIdx("color_c_baryon")
    iB = DiracIdx("dirac_i_baryon")
    jB = DiracIdx("dirac_j_baryon")
    return (
        Eijk(a, b, c)
        * q2[a, iB]
        * BARYON_DIQUARK_STRUCTURES[0][iB, jB]
        * q3[b, jB]
        * q1[c, alpha]
    )


def single_baryon_dirac_rows(baryon_alpha, alpha, momentum, n_rows=2):
    """Return the leading ``n_rows`` Dirac components as operators at ``momentum``."""
    return [
        Operator(baryon_alpha.subs(alpha, i), momentum) for i in range(n_rows)
    ]


def single_baryon_irrep_ops(baryon_alpha, alpha, momentum, irrep, include_odd_parity=True):
    """Project a free-Dirac baryon field onto one little-group irrep at ``momentum``."""
    from ..core.cubic_rotations import E as _E

    dirac_ops = [Operator(baryon_alpha.subs(alpha, i), momentum) for i in range(4)]
    rep = OperatorRepresentation(*dirac_ops)
    accessor = rep.getDiracPauliIrrepAccessor(include_odd_parity=include_odd_parity)
    dim = int(rep.little_group.getCharacter(irrep, _E))

    row_ops = []
    for row in range(1, dim + 1):
        projected = rep.getLinearlyIndependentProjectedOperators(
            irrep, row=row, irrep_matrices=accessor, use_generators=True
        )
        if not projected:
            raise ValueError(
                "No independent operators for {} row {} at momentum {}".format(
                    irrep, row, momentum
                )
            )
        row_ops.append(projected[0])
    return row_ops


def _format_irrep_content(contents):
    pieces = []
    for irrep, mult in contents:
        if mult == 1:
            pieces.append(irrep)
        else:
            pieces.append("{}*{}".format(mult, irrep))
    return "+".join(pieces) if pieces else "unknown"


def spin_half_irrep_content(momentum):
    """Little-group spin-1/2 irrep content of the upper Dirac–Pauli block."""
    key = tuple(momentum.reduced_pref)
    if key in _SPIN_HALF_IRREP_CACHE:
        return _SPIN_HALF_IRREP_CACHE[key]

    little_group = LittleGroup(False, momentum)
    old_gamma_rep = spinor_representation.gammaRep
    spinor_representation.gammaRep = GammaRep.DIRAC_PAULI
    try:
        rep = {}
        for rotation in little_group.elements:
            spinor_mat = Matrix(spinor_representation.rotation(rotation, False))
            rep[rotation] = Matrix(spinor_mat[:2, :2])

        contents = []
        for irrep in little_group.irreps:
            mult = S.Zero
            for rotation in little_group.elements:
                mult += (
                    little_group.getCharacter(irrep, rotation).conjugate()
                    * rep[rotation].trace()
                )
            mult = simplify(mult / S(little_group.order))
            if mult == 0:
                continue
            mult_int = int(mult)
            if mult != mult_int:
                raise ValueError(
                    "spin-1/2 irrep multiplicity is not integral for momentum {}".format(
                        momentum
                    )
                )
            contents.append((irrep, mult_int))
    finally:
        spinor_representation.gammaRep = old_gamma_rep

    info = {
        "little_group": str(little_group),
        "irreps": tuple(contents),
    }
    _SPIN_HALF_IRREP_CACHE[key] = info
    return info


def nucleon_p_spinor(u, d, label="proton"):
    alpha = DiracIdx("alpha_{}".format(label))
    return baryon_field(u, u, d, alpha), alpha


def nucleon_n_spinor(u, d, label="neutron"):
    alpha = DiracIdx("alpha_{}".format(label))
    return baryon_field(d, u, d, alpha), alpha


def lambda_like_spinor(u, d, s, label="lambda"):
    alpha = DiracIdx("alpha_{}".format(label))
    return baryon_field(s, u, d, alpha), alpha


def cascade_0_spinor(u, s, label="xi0"):
    alpha = DiracIdx("alpha_{}".format(label))
    return baryon_field(u, s, s, alpha), alpha


def cascade_minus_spinor(d, s, label="xim"):
    alpha = DiracIdx("alpha_{}".format(label))
    return baryon_field(d, s, s, alpha), alpha


__all__ = [
    "BARYON_DIQUARK_STRUCTURES",
    "DIBARYON_SPIN_DIRAC_STRUCTURES",
    "baryon_field",
    "cascade_0_spinor",
    "cascade_minus_spinor",
    "lambda_like_spinor",
    "nucleon_n_spinor",
    "nucleon_p_spinor",
    "single_baryon_dirac_rows",
    "single_baryon_irrep_ops",
    "spin_half_irrep_content",
]
