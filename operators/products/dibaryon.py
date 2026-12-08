# dibaryon operator construction pipeline

from collections import OrderedDict

from sympy import S, simplify

from ..core.momentum import (
    format_momentum,
    momentum_shell,
    momentum_shell_pairs,
    prune_to_independent_basis,
    write_h5,
)
from ..core.operators import Operator, OperatorRepresentation
from ..single.baryon import (
    DIBARYON_SPIN_DIRAC_STRUCTURES,
    baryon_field,
    cascade_0_spinor,
    cascade_minus_spinor,
    lambda_like_spinor,
    nucleon_n_spinor,
    nucleon_p_spinor,
    single_baryon_dirac_rows,
    single_baryon_irrep_ops,
    spin_half_irrep_content,
)

# Historical private aliases used inside this module / by siblings.
_format_momentum = format_momentum
_write_h5 = write_h5
_SPIN_HALF_IRREP_CACHE = {}

SPIN_SINGLET = (0,)
SPIN_TRIPLET = (1, 2, 3)
SPIN_ALL = (0, 1, 2, 3)



def two_baryon_spin_components(baryon_a_alpha, baryon_b_alpha, alpha):
    components = []
    for spin_idx in range(4):
        Cmat = DIBARYON_SPIN_DIRAC_STRUCTURES[spin_idx]
        op_sum = S.Zero
        for i_int in range(4):
            for j_int in range(4):
                coeff = Cmat[i_int, j_int]
                if coeff == 0:
                    continue
                a_op = Operator(baryon_a_alpha.subs(alpha, i_int))
                b_op = Operator(baryon_b_alpha.subs(alpha, j_int))
                op_sum = op_sum + coeff * (a_op * b_op)
        components.append(op_sum)
    return components


# Clebsch-Gordan helpers


def _coeff(channel, weight, spin_components):
    if simplify(weight) == 0:
        return None
    coeff = S(weight)
    return [coeff * comp for comp in spin_components]


def _add_term_lists(term_lists):
    if not term_lists:
        raise ValueError("at least one term list is required")
    out = list(term_lists[0])
    for terms in term_lists[1:]:
        if len(terms) != len(out):
            raise ValueError("isospin term lists must have the same length")
        out = [a + b for a, b in zip(out, terms)]
    return out


def isospin_combinations(channel_components, channel_isospin, target_total_isospin):
    target_I, target_I3 = target_total_isospin

    candidates = OrderedDict()
    for label, components in channel_components.items():
        if label not in channel_isospin:
            raise KeyError("missing isospin assignment for channel {}".format(label))
        I_a, I3_a, I_b, I3_b = channel_isospin[label]
        if I3_a + I3_b != target_I3:
            continue
        candidates[label] = components

    if not candidates:
        raise ValueError(
            "no flavor channels match target total I_3 = {}".format(target_I3)
        )

    if len(candidates) == 1:
        ((label, comps),) = candidates.items()
        I_a, I3_a, I_b, I3_b = channel_isospin[label]
        if target_I < abs(I_a - I_b) or target_I > I_a + I_b:
            raise ValueError(
                "target I={} not allowed for I_a={} I_b={}".format(
                    target_I, I_a, I_b
                )
            )
        return list(comps)

    if len(candidates) == 2 and target_I3 == 0:
        labels = list(candidates.keys())
        if target_I == 0:
            return _add_term_lists([
                candidates[labels[0]],
                [-c for c in candidates[labels[1]]],
            ])
        if target_I == 1:
            return _add_term_lists([
                candidates[labels[0]],
                candidates[labels[1]],
            ])

    raise NotImplementedError(
        "Generic Clebsch-Gordan reduction for {} channels and "
        "(I, I_3) = ({}, {}) is not yet implemented; "
        "build the linear combination explicitly using "
        "_add_term_lists / _coeff helpers.".format(
            len(candidates), target_I, target_I3
        )
    )


def _format_irrep_content(contents):
    pieces = []
    for irrep, mult in contents:
        if mult == 1:
            pieces.append(irrep)
        else:
            pieces.append("{}*{}".format(mult, irrep))
    return "+".join(pieces) if pieces else "unknown"


def _spin_half_irrep_content(momentum):
    return spin_half_irrep_content(momentum)


def irrep_product_basis(
    baryon_a_alpha,
    baryon_b_alpha,
    alpha,
    total_momentum,
    momentum_shells,
    irrep_a,
    irrep_b,
    identical_prune=True,
    use_dirac_rows=True,
):
    """Build a dibaryon basis as products of single-baryon LG-irrep operators.

    This matches the factorization used by external BB operator tables
    (``mom1_Λ1_mom2_Λ2``): each basis element is
    ``B_{Λ_a,row_a}(p_a) * B_{Λ_b,row_b}(p_b)`` with ``p_a + p_b = P_tot``.

    By default ``use_dirac_rows=True`` takes the upper Dirac components as the
    spin-1/2 irrep rows.  Set it to ``False`` to LG-project at each momentum
    separately (correct for a single ray; the resulting products need not be
    closed under the full octahedral group when several rays are combined).
    """
    basis = []
    labels = {}
    for n_a, n_b in momentum_shells:
        pairs = momentum_shell_pairs(n_a, n_b, total_momentum)
        for p_a, p_b in pairs:
            if use_dirac_rows:
                ops_a = single_baryon_dirac_rows(baryon_a_alpha, alpha, p_a)
                ops_b = single_baryon_dirac_rows(baryon_b_alpha, alpha, p_b)
            else:
                ops_a = single_baryon_irrep_ops(baryon_a_alpha, alpha, p_a, irrep_a)
                ops_b = single_baryon_irrep_ops(baryon_b_alpha, alpha, p_b, irrep_b)
            for r_a, op_a in enumerate(ops_a, start=1):
                for r_b, op_b in enumerate(ops_b, start=1):
                    prod = op_a * op_b
                    label = "{ia}_r{ra}{pa}__{ib}_r{rb}{pb}".format(
                        ia=irrep_a,
                        ra=r_a,
                        pa=_format_momentum(p_a),
                        ib=irrep_b,
                        rb=r_b,
                        pb=_format_momentum(p_b),
                    )
                    basis.append(prod)
                    labels[repr(prod)] = label

    if not basis:
        raise ValueError("Empty irrep-product basis for shells {}".format(momentum_shells))

    if identical_prune:
        basis, labels = Dibaryon._prune_to_independent_basis(basis, labels)

    return basis, labels


class IrrepProductDibaryon:
    """Dibaryon operators built from single-baryon LG-irrep products.

    Prefer this construction when comparing against external CG / projection
    coefficient tables that factor operators as
    ``(p1, Λ1, row1) ⊗ (p2, Λ2, row2)``.
    """

    def __init__(
        self,
        baryon_a_alpha,
        baryon_b_alpha,
        alpha,
        total_momentum,
        momentum_shells,
        irrep_a,
        irrep_b,
        channel_label="BB",
        identical_prune=True,
    ):
        self._total_momentum = total_momentum
        self._irrep_a = irrep_a
        self._irrep_b = irrep_b
        self._channel_label = channel_label
        self._basis, self._labels = irrep_product_basis(
            baryon_a_alpha,
            baryon_b_alpha,
            alpha,
            total_momentum,
            momentum_shells,
            irrep_a,
            irrep_b,
            identical_prune=identical_prune,
        )
        # Prefix channel label onto stored labels for printing.
        self._labels = {
            k: "{}_{}".format(channel_label, v) for k, v in self._labels.items()
        }
        self._representation = OperatorRepresentation(*self._basis)

    @property
    def basis(self):
        return list(self._basis)

    @property
    def basis_labels(self):
        return dict(self._labels)

    @property
    def representation(self):
        return self._representation

    def little_group_contents(self, nice=True, use_generators=False):
        return self._representation.littleGroupContents(
            nice=nice, use_generators=use_generators
        )

    def get_irrep_accessor(self):
        return self._representation.getBosonicIrrepAccessor()

    def get_projection_matrix(self, irrep, row=1, irrep_matrices=None, use_generators=False):
        return self._representation.getProjectionMatrix(
            irrep,
            row=row,
            irrep_matrices=irrep_matrices,
            use_generators=use_generators,
        )

    def get_projected_operators(
        self, irrep, row=1, irrep_matrices=None, use_generators=False
    ):
        return self._representation.getLinearlyIndependentProjectedOperators(
            irrep,
            row=row,
            irrep_matrices=irrep_matrices,
            use_generators=use_generators,
        )

    def print_projected_operators(self, irreps, irrep_matrices, use_generators=False):
        self._representation.print_projected_operators_raw(
            irreps,
            irrep_matrices,
            operator_labels=self._labels,
            use_generators=use_generators,
        )

    def projected_coefficient_rows(
        self, irrep, row=1, irrep_matrices=None, use_generators=False
    ):
        return self._representation.getLinearlyIndependentProjectedCoefficientRows(
            irrep,
            row=row,
            irrep_matrices=irrep_matrices,
            use_generators=use_generators,
        )

    def write_h5(self, irreps, filename, irrep_matrices=None, mode="a", use_generators=False,
                 **kwargs):
        """Write the projected operators to HDF5; see ``write_projected_operators_h5``."""
        return _write_h5(self._representation, irreps, filename, irrep_matrices,
                         self._channel_label, mode, use_generators, **kwargs)


def _constituent_metadata(label, momentum, shell):
    info = _spin_half_irrep_content(momentum)
    return "{label}{mom}[n={shell}; {lg}; {irrep}]".format(
        label=label,
        mom=_format_momentum(momentum),
        shell=shell,
        lg=info["little_group"],
        irrep=_format_irrep_content(info["irreps"]),
    )


def dibaryon_basis(spin_components, total_momentum, momentum_shells, spin_indices):
    basis = []
    for n_a, n_b in momentum_shells:
        pairs = momentum_shell_pairs(n_a, n_b, total_momentum)
        if not pairs:
            continue
        for p_a, p_b in pairs:
            for spin_idx in spin_indices:
                comp = spin_components[spin_idx]
                basis.append(comp.projectMomentum(p_a, p_b))
    return basis


class Dibaryon:
    def __init__(
        self,
        spin_components,
        total_momentum,
        momentum_shells,
        spin_indices=SPIN_SINGLET,
        channel_label="dibaryon",
        prune_redundant=True,
    ):
        self._spin_components = list(spin_components)
        self._total_momentum = total_momentum
        self._momentum_shells = tuple((int(a), int(b)) for a, b in momentum_shells)
        self._spin_indices = tuple(int(s) for s in spin_indices)
        self._channel_label = channel_label

        raw_basis = dibaryon_basis(
            self._spin_components,
            self._total_momentum,
            self._momentum_shells,
            self._spin_indices,
        )
        if not raw_basis:
            raise ValueError(
                "Empty dibaryon basis: no momentum pair satisfies the requested "
                "shells {} for P_tot = {}".format(
                    list(self._momentum_shells), total_momentum
                )
            )

        raw_labels = self._make_basis_labels(raw_basis)

        if prune_redundant:
            self._basis, self._labels = self._prune_to_independent_basis(
                raw_basis, raw_labels
            )
        else:
            self._basis = raw_basis
            self._labels = raw_labels

        self._representation = OperatorRepresentation(*self._basis)

    @property
    def basis(self):
        return list(self._basis)

    @property
    def basis_labels(self):
        return dict(self._labels)

    @property
    def representation(self):
        return self._representation

    @property
    def little_group(self):
        return self._representation.little_group

    @property
    def total_momentum(self):
        return self._total_momentum

    def _make_basis_labels(self, basis):
        labels = {}
        spin_tags = {0: "S0", 1: "Sx", 2: "Sy", 3: "Sz"}
        slot = 0
        for n_a, n_b in self._momentum_shells:
            pairs = momentum_shell_pairs(n_a, n_b, self._total_momentum)
            for p_a, p_b in pairs:
                a_meta = _constituent_metadata("pa", p_a, n_a)
                b_meta = _constituent_metadata("pb", p_b, n_b)
                for spin_idx in self._spin_indices:
                    op = basis[slot]
                    label = "{label}_{spin}_{a}_{b}".format(
                        label=self._channel_label,
                        spin=spin_tags[spin_idx],
                        a=a_meta,
                        b=b_meta,
                    )
                    labels[repr(op)] = label
                    slot += 1
        return labels

    @staticmethod
    def _prune_to_independent_basis(raw_basis, raw_labels):
        return prune_to_independent_basis(raw_basis, raw_labels)

    def little_group_contents(self, nice=True, use_generators=False):
        return self._representation.littleGroupContents(
            nice=nice, use_generators=use_generators
        )

    def get_irrep_accessor(self):
        return self._representation.getBosonicIrrepAccessor()

    def get_projection_matrix(self, irrep, row=1, irrep_matrices=None, use_generators=False):
        return self._representation.getProjectionMatrix(
            irrep,
            row=row,
            irrep_matrices=irrep_matrices,
            use_generators=use_generators,
        )

    def get_projected_operators(
        self, irrep, row=1, irrep_matrices=None, use_generators=False
    ):
        return self._representation.getLinearlyIndependentProjectedOperators(
            irrep,
            row=row,
            irrep_matrices=irrep_matrices,
            use_generators=use_generators,
        )

    def print_projected_operators(self, irreps, irrep_matrices, use_generators=False):
        self._representation.print_projected_operators_raw(
            irreps,
            irrep_matrices,
            operator_labels=self._labels,
            use_generators=use_generators,
        )

    def write_h5(self, irreps, filename, irrep_matrices=None, mode="a", use_generators=False,
                 **kwargs):
        """Write the projected operators to HDF5; see ``write_projected_operators_h5``."""
        return _write_h5(self._representation, irreps, filename, irrep_matrices,
                         self._channel_label, mode, use_generators, **kwargs)




__all__ = [
    "DIBARYON_SPIN_DIRAC_STRUCTURES",
    "SPIN_SINGLET",
    "SPIN_TRIPLET",
    "SPIN_ALL",
    "Dibaryon",
    "IrrepProductDibaryon",
    "baryon_field",
    "two_baryon_spin_components",
    "isospin_combinations",
    "momentum_shell",
    "momentum_shell_pairs",
    "dibaryon_basis",
    "single_baryon_irrep_ops",
    "single_baryon_dirac_rows",
    "irrep_product_basis",
    "lambda_like_spinor",
    "nucleon_p_spinor",
    "nucleon_n_spinor",
    "cascade_0_spinor",
    "cascade_minus_spinor",
]
