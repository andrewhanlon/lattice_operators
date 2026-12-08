"""Unit tests for the generic two-hadron product engine."""

from sympy import S, simplify, sqrt

from context import operators  # noqa: F401

from operators.core.cubic_rotations import P, P0
from operators.products.dibaryon import (
    momentum_shell_pairs,
    nucleon_n_spinor,
    nucleon_p_spinor,
    single_baryon_dirac_rows,
)
from operators.single.meson import create_light_fields, meson_ops_builder, pion_fields
from operators.core.operators import Operator, OperatorAdd
from operators.products.two_hadron import TwoHadronProduct, two_hadron_product_basis


def _np_channels():
    u, d, ubar, dbar = create_light_fields()
    p_field, alpha_p = nucleon_p_spinor(u, d)
    n_field, alpha_n = nucleon_n_spinor(u, d)
    pions = pion_fields(ubar=ubar, dbar=dbar, u=u, d=d)

    def proton(p):
        return single_baryon_dirac_rows(p_field, alpha_p, p)

    def neutron(p):
        return single_baryon_dirac_rows(n_field, alpha_n, p)

    return [
        (-sqrt(S(1) / 3), proton, meson_ops_builder(pions["pi0"]), "p_pi0"),
        (sqrt(S(2) / 3), neutron, meson_ops_builder(pions["pi+"]), "n_pip"),
    ]


def test_momentum_conservation_in_product_basis():
    channels = _np_channels()
    Ptot = P([0, 0, 1])
    basis, _labels = two_hadron_product_basis(
        channels, Ptot, [(0, 1), (1, 0)], channel_label="Np", identical_prune=False
    )
    for op in basis:
        assert op.momentum == Ptot


def test_shell_pairs_match_engine_enumeration():
    Ptot = P0
    shells = [(0, 0), (1, 1)]
    expected_pairs = []
    for n_a, n_b in shells:
        expected_pairs.extend(momentum_shell_pairs(n_a, n_b, Ptot))
    channels = _np_channels()
    basis, labels = two_hadron_product_basis(
        channels, Ptot, shells, channel_label="Np", identical_prune=False
    )
    # Two nucleon rows × one pion row per momentum pair.
    assert len(basis) == 2 * len(expected_pairs)
    for label in labels.values():
        assert "Np_r" in label


def test_isospin_cg_structure_rest_frame():
    """Each rest-frame basis op equals −√(1/3) pπ⁰ + √(2/3) nπ⁺ at matching rows."""
    u, d, ubar, dbar = create_light_fields()
    p_field, alpha_p = nucleon_p_spinor(u, d)
    n_field, alpha_n = nucleon_n_spinor(u, d)
    pions = pion_fields(ubar=ubar, dbar=dbar, u=u, d=d)
    w_p = -sqrt(S(1) / 3)
    w_n = sqrt(S(2) / 3)

    channels = _np_channels()
    basis, _ = two_hadron_product_basis(
        channels, P0, [(0, 0)], channel_label="Np", identical_prune=False
    )
    assert len(basis) == 2

    p_rows = single_baryon_dirac_rows(p_field, alpha_p, P0)
    n_rows = single_baryon_dirac_rows(n_field, alpha_n, P0)
    pi0 = Operator(pions["pi0"], P0)
    pip = Operator(pions["pi+"], P0)
    for row, op in enumerate(basis):
        expected = w_p * (p_rows[row] * pi0) + w_n * (n_rows[row] * pip)
        assert repr(op) == repr(expected)
        assert isinstance(op, OperatorAdd)
        assert len(op.operators) == 2


def test_cg_relative_weight_ratio():
    """|w(n π⁺)/w(p π⁰)| = √2 for I=1/2."""
    assert simplify(abs(sqrt(S(2) / 3) / (-sqrt(S(1) / 3))) - sqrt(2)) == 0


def test_irrep_projection_nonzero_at_rest():
    prod = TwoHadronProduct(_np_channels(), P0, [(0, 0)], channel_label="Np")
    assert not prod.bosonic
    acc = prod.get_irrep_accessor()
    # S-wave Nπ at rest → G1u.
    projected = prod.get_projected_operators(
        "G1u", row=1, irrep_matrices=acc, use_generators=True
    )
    assert len(projected) >= 1


def test_row_count_mismatch_raises():
    u, d, ubar, dbar = create_light_fields()
    p_field, alpha_p = nucleon_p_spinor(u, d)
    pions = pion_fields(ubar=ubar, dbar=dbar, u=u, d=d)

    def two_rows(p):
        return single_baryon_dirac_rows(p_field, alpha_p, p, n_rows=2)

    def one_row(p):
        return single_baryon_dirac_rows(p_field, alpha_p, p, n_rows=1)

    channels = [
        (1, two_rows, meson_ops_builder(pions["pi0"]), "a"),
        (1, one_row, meson_ops_builder(pions["pi+"]), "b"),
    ]
    try:
        two_hadron_product_basis(channels, P0, [(0, 0)], identical_prune=False)
        assert False, "expected ValueError"
    except ValueError as exc:
        assert "row counts" in str(exc)


def test_generic_engine_accepts_explicit_builders_without_np_module():
    """ππ-style usage: two meson builders, no nucleon_pion imports in the engine."""
    u, d, ubar, dbar = create_light_fields()
    pions = pion_fields(ubar=ubar, dbar=dbar, u=u, d=d)
    channels = [
        (1, meson_ops_builder(pions["pi+"]), meson_ops_builder(pions["pi-"]), "pip_pim"),
    ]
    basis, labels = two_hadron_product_basis(
        channels, P0, [(0, 0)], channel_label="pipi", identical_prune=False
    )
    assert len(basis) == 1
    assert basis[0].bosonic
    assert "pipi" in next(iter(labels.values()))
