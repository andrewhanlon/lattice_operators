# Generic two-hadron interpolators as products of single-hadron operators. Builds
# from already-constructed single-hadron operator sets.

"""
I'm trying this implementation out, in short this generalizes the shell / product 
loop of ``dibaryon.irrep_product_basis`` and the channel weighted products of 
``tetraquark.meson_meson_basis`` beyond baryon×baryon and meson×meson.  
It is intentionally limited to two hadrons as I haven't decided on a dedicated N body 
engine yet.
"""

from collections import OrderedDict
from sympy import S, simplify

from ..core.momentum import format_momentum, momentum_shell_pairs, prune_to_independent_basis, write_h5
from ..core.operators import OperatorRepresentation

_format_momentum = format_momentum
_write_h5 = write_h5


def isospin_channel_weights(channels, target_isospin=None):
    del target_isospin  # documented by wrappers; weights are already CG-ready
    out = []
    for entry in channels:
        if len(entry) == 3:
            weight, builder_a, builder_b = entry
            label = "ch{}".format(len(out))
        elif len(entry) == 4:
            weight, builder_a, builder_b, label = entry
        else:
            raise ValueError(
                "channel entry must be (weight, builder_a, builder_b[, label]); "
                "got length {}".format(len(entry))
            )
        if simplify(S(weight)) == 0:
            continue
        if not callable(builder_a) or not callable(builder_b):
            raise TypeError("channel builders must be callables momentum -> list[Operator]")
        out.append((S(weight), builder_a, builder_b, str(label)))
    if not out:
        raise ValueError("no nonzero isospin channels supplied")
    return out


def two_hadron_product_basis(
    channels,
    total_momentum,
    momentum_shells,
    channel_label="AB",
    identical_prune=True,
    row_product="all",
):
    #Build a two-hadron product basis with momentum shells and isospin weights.
    channel_list = isospin_channel_weights(channels)
    basis = []
    labels = OrderedDict()

    for n_a, n_b in momentum_shells:
        pairs = momentum_shell_pairs(n_a, n_b, total_momentum)
        for p_a, p_b in pairs:
            channel_rows = []
            for weight, builder_a, builder_b, ch_label in channel_list:
                ops_a = list(builder_a(p_a))
                ops_b = list(builder_b(p_b))
                if not ops_a or not ops_b:
                    raise ValueError(
                        "empty single-hadron rows for channel {} at momenta {}, {}".format(
                            ch_label, p_a, p_b
                        )
                    )
                channel_rows.append((weight, ops_a, ops_b, ch_label))

            n_rows_a = len(channel_rows[0][1])
            n_rows_b = len(channel_rows[0][2])
            for weight, ops_a, ops_b, ch_label in channel_rows[1:]:
                if len(ops_a) != n_rows_a or len(ops_b) != n_rows_b:
                    raise ValueError(
                        "isospin channels must share identical row counts; "
                        "channel {} has ({}, {}), expected ({}, {})".format(
                            ch_label, len(ops_a), len(ops_b), n_rows_a, n_rows_b
                        )
                    )

            for r_a in range(n_rows_a):
                for r_b in range(n_rows_b):
                    if row_product == "diagonal" and r_a != r_b:
                        continue
                    if row_product not in ("all", "diagonal"):
                        raise ValueError(
                            "row_product must be 'all' or 'diagonal', got {!r}".format(
                                row_product
                            )
                        )
                    op = S.Zero
                    for weight, ops_a, ops_b, _ch_label in channel_rows:
                        op = op + weight * (ops_a[r_a] * ops_b[r_b])
                    if op == S.Zero:
                        continue
                    label = "{lab}_r{ra}{pa}__r{rb}{pb}".format(
                        lab=channel_label,
                        ra=r_a + 1,
                        pa=_format_momentum(p_a),
                        rb=r_b + 1,
                        pb=_format_momentum(p_b),
                    )
                    basis.append(op)
                    labels[repr(op)] = label

    if not basis:
        raise ValueError(
            "Empty two-hadron basis for shells {} at P = {}".format(
                list(momentum_shells), total_momentum
            )
        )

    if identical_prune:
        basis, labels = prune_to_independent_basis(basis, labels)

    return basis, labels


class TwoHadronProduct:
    # OperatorRepresentation wrapper around ``two_hadron_product_basis``
    def __init__(
        self,
        channels,
        total_momentum,
        momentum_shells,
        channel_label="AB",
        identical_prune=True,
        row_product="all",
        include_odd_parity=True,
    ):
        self._total_momentum = total_momentum
        self._momentum_shells = tuple((int(a), int(b)) for a, b in momentum_shells)
        self._channel_label = channel_label
        self._include_odd_parity = include_odd_parity
        self._basis, self._labels = two_hadron_product_basis(
            channels,
            total_momentum,
            self._momentum_shells,
            channel_label=channel_label,
            identical_prune=identical_prune,
            row_product=row_product,
        )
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

    @property
    def momentum_shells(self):
        return self._momentum_shells

    @property
    def channel_label(self):
        return self._channel_label

    @property
    def bosonic(self):
        return self._representation.basis.bosonic

    def little_group_contents(self, nice=True, use_generators=False):
        return self._representation.littleGroupContents(
            nice=nice, use_generators=use_generators
        )

    def get_irrep_accessor(self, include_odd_parity=None):
        """Bosonic or Dirac–Pauli accessor according to the product statistics."""
        odd = self._include_odd_parity if include_odd_parity is None else include_odd_parity
        if self.bosonic:
            return self._representation.getBosonicIrrepAccessor()
        return self._representation.getDiracPauliIrrepAccessor(
            include_odd_parity=odd
        )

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

    def projected_coefficient_rows(
        self, irrep, row=1, irrep_matrices=None, use_generators=False
    ):
        return self._representation.getLinearlyIndependentProjectedCoefficientRows(
            irrep,
            row=row,
            irrep_matrices=irrep_matrices,
            use_generators=use_generators,
        )

    def print_projected_operators(self, irreps, irrep_matrices=None, use_generators=False):
        if irrep_matrices is None:
            irrep_matrices = self.get_irrep_accessor()
        self._representation.print_projected_operators_raw(
            irreps,
            irrep_matrices,
            operator_labels=self._labels,
            use_generators=use_generators,
        )

    def write_h5(
        self,
        irreps,
        filename,
        irrep_matrices=None,
        mode="a",
        use_generators=False,
        **kwargs
    ):
        """Write projected operators to HDF5 (``MH`` multi-hadron layout)."""
        if irrep_matrices is None:
            irrep_matrices = self.get_irrep_accessor()
        return _write_h5(
            self._representation,
            irreps,
            filename,
            irrep_matrices,
            self._channel_label,
            mode,
            use_generators,
            **kwargs
        )


__all__ = [
    "TwoHadronProduct",
    "isospin_channel_weights",
    "two_hadron_product_basis",
]
