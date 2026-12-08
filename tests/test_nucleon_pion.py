"""Tests for the NucleonPion channel wrapper and MH HDF5 output."""

import h5py
from sympy import S, simplify, sqrt

from context import operators  # noqa: F401

from operators.core.cubic_rotations import P, P0
from operators.core.hdf5_output import read_operator
from operators.channels.nucleon_pion import (
    DEFAULT_REST_SHELLS,
    NP_I12_I3P_WEIGHTS,
    NucleonPion,
    default_moving_psq1_irreps,
    default_rest_irreps,
    nucleon_pion_channels,
)


def test_cg_weights_match_condon_shortley():
    assert simplify(NP_I12_I3P_WEIGHTS["p_pi0"] + sqrt(S(1) / 3)) == 0
    assert simplify(NP_I12_I3P_WEIGHTS["n_pip"] - sqrt(S(2) / 3)) == 0


def test_nucleon_pion_channels_have_two_entries():
    channels = nucleon_pion_channels()
    assert len(channels) == 2
    labels = [c[3] for c in channels]
    assert labels == ["p_pi0", "n_pip"]


def test_rest_frame_g1u_from_zero_shell():
    np_ops = NucleonPion(total_momentum=P0, momentum_shells=[(0, 0)])
    assert np_ops.isospin == (S(1) / 2, S(1) / 2)
    assert not np_ops.bosonic
    contents = np_ops.little_group_contents(nice=False, use_generators=True)
    assert contents.get("G1u", 0) >= 1
    acc = np_ops.get_irrep_accessor()
    projected = np_ops.get_projected_operators(
        "G1u", row=1, irrep_matrices=acc, use_generators=True
    )
    assert len(projected) >= 1


def test_rest_frame_g1g_with_back_to_back_shell():
    np_ops = NucleonPion(total_momentum=P0, momentum_shells=DEFAULT_REST_SHELLS)
    contents = np_ops.little_group_contents(nice=False, use_generators=True)
    assert contents.get("G1g", 0) >= 1
    assert contents.get("G1u", 0) >= 1
    acc = np_ops.get_irrep_accessor()
    for irrep in default_rest_irreps():
        projected = np_ops.get_projected_operators(
            irrep, row=1, irrep_matrices=acc, use_generators=True
        )
        assert len(projected) >= 1


def test_moving_frame_g1_projection():
    np_ops = NucleonPion(
        total_momentum=P([0, 0, 1]),
        momentum_shells=[(0, 1), (1, 0)],
    )
    assert str(np_ops.little_group).startswith("C")
    contents = np_ops.little_group_contents(nice=False, use_generators=True)
    assert contents.get("G1", 0) >= 1
    acc = np_ops.get_irrep_accessor()
    projected = np_ops.get_projected_operators(
        "G1", row=1, irrep_matrices=acc, use_generators=True
    )
    assert len(projected) >= 1
    assert default_moving_psq1_irreps() == ("G1",)


def test_hdf5_mh_layout_rest(tmp_path):
    np_ops = NucleonPion(total_momentum=P0, momentum_shells=[(0, 0)])
    path = tmp_path / "np_rest.h5"
    acc = np_ops.get_irrep_accessor()
    written = np_ops.write_h5(
        ("G1u",), str(path), irrep_matrices=acc, mode="w", use_generators=True
    )
    assert written
    with h5py.File(path, "r") as h5:
        assert "multi_hadron_operators" in h5
        channel = h5["multi_hadron_operators/Np_I12"]
        assert "G1u_1" in channel
        assert "G1u_2" in channel
        op_group = channel["G1u_1"]
        mh_names = [name for name in op_group if name.startswith("MH_")]
        assert mh_names
        mh = op_group[mh_names[0]]
        assert set(mh) >= {"OperatorInfo", "ivals", "dvals"}
        assert "flavor_table" in mh.attrs
        assert " | " in mh.attrs["layout"]
        # Baryon (3) then meson (2) after MH block normalization.
        assert "f1_1" in mh.attrs["layout"] and "f2_1" in mh.attrs["layout"]
        terms = read_operator(mh)
        assert terms
        for _coeff, hadrons in terms:
            assert len(hadrons) == 2
            sizes = sorted(len(h["flavors"]) for h in hadrons)
            assert sizes == [2, 3]
            total = [0, 0, 0]
            for h in hadrons:
                for i in range(3):
                    total[i] += h["momentum"][i]
            assert total == [0, 0, 0]


def test_hdf5_includes_nontrivial_shell(tmp_path):
    np_ops = NucleonPion(total_momentum=P0, momentum_shells=[(0, 0), (1, 1)])
    path = tmp_path / "np_shells.h5"
    acc = np_ops.get_irrep_accessor()
    np_ops.write_h5(
        ("G1g", "G1u"), str(path), irrep_matrices=acc, mode="w", use_generators=True
    )
    with h5py.File(path, "r") as h5:
        g1g = h5["multi_hadron_operators/Np_I12/G1g_1"]
        assert any(name.startswith("MH_") for name in g1g)
