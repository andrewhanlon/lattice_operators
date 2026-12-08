# Nucleon–pion (Nπ) two hadron interpolators via ``TwoHadronProduct``.

from sympy import S, sqrt

from ..core.cubic_rotations import P0
from ..products.two_hadron import TwoHadronProduct
from ..single.baryon import nucleon_n_spinor, nucleon_p_spinor, single_baryon_dirac_rows
from ..single.meson import create_light_fields, meson_ops_builder, pion_fields

# Default rest-frame shells: S-wave (0,0) → G1u; back-to-back (1,1) → G1g/Hg/...
DEFAULT_REST_SHELLS = ((0, 0), (1, 1))
# Moving frame |P|² = 1: one hadron carries the total momentum, or share (1,0)/(0,1).
DEFAULT_MOVING_SHELLS_PSQ1 = ((0, 1), (1, 0), (1, 2), (2, 1))

# I = 1/2, I3 = +1/2 CG weights (Condon–Shortley).
NP_I12_I3P_WEIGHTS = {
    "p_pi0": -sqrt(S(1) / 3),
    "n_pip": sqrt(S(2) / 3),
}


def _baryon_rows_builder(baryon_alpha, alpha, n_rows=2):
    def builder(momentum):
        return single_baryon_dirac_rows(baryon_alpha, alpha, momentum, n_rows=n_rows)

    return builder


def nucleon_pion_channels(u=None, d=None, n_rows=2):
    # Return CG-weighted channel tuples for ``I=1/2``, ``I3=+1/2`` Nπ.

    u0, d0, ubar, dbar = create_light_fields()
    u = u if u is not None else u0
    d = d if d is not None else d0

    # Proton / neutron free Dirac indices must differ (see dibaryon spinors).
    p_field, alpha_p = nucleon_p_spinor(u, d)
    n_field, alpha_n = nucleon_n_spinor(u, d)
    pions = pion_fields(ubar=ubar, dbar=dbar, u=u, d=d)

    return [
        (
            NP_I12_I3P_WEIGHTS["p_pi0"],
            _baryon_rows_builder(p_field, alpha_p, n_rows=n_rows),
            meson_ops_builder(pions["pi0"]),
            "p_pi0",
        ),
        (
            NP_I12_I3P_WEIGHTS["n_pip"],
            _baryon_rows_builder(n_field, alpha_n, n_rows=n_rows),
            meson_ops_builder(pions["pi+"]),
            "n_pip",
        ),
    ]


class NucleonPion(TwoHadronProduct):
    def __init__(
        self,
        total_momentum=None,
        momentum_shells=None,
        channel_label="Np_I12",
        u=None,
        d=None,
        n_rows=2,
        identical_prune=True,
        include_odd_parity=True,
    ):
        if total_momentum is None:
            total_momentum = P0
        if momentum_shells is None:
            if total_momentum.psq == 0:
                momentum_shells = DEFAULT_REST_SHELLS
            elif total_momentum.psq == 1:
                momentum_shells = DEFAULT_MOVING_SHELLS_PSQ1
            else:
                raise ValueError(
                    "No default momentum shells for |P|^2 = {}; pass momentum_shells "
                    "explicitly".format(total_momentum.psq)
                )

        channels = nucleon_pion_channels(u=u, d=d, n_rows=n_rows)
        super().__init__(
            channels,
            total_momentum,
            momentum_shells,
            channel_label=channel_label,
            identical_prune=identical_prune,
            row_product="all",
            include_odd_parity=include_odd_parity,
        )
        self._isospin = (S(1) / 2, S(1) / 2)

    @property
    def isospin(self):
        """``(I, I3)`` for this channel."""
        return self._isospin


def default_rest_irreps():
    """Nucleon-like Oh irreps commonly retained for rest-frame Nπ GEVP bases."""
    return ("G1g", "G1u")


def default_moving_psq1_irreps():
    """Nucleon-like little-group irreps for ``|P|² = 1`` (``C4v`` double cover)."""
    return ("G1",)


__all__ = [
    "DEFAULT_MOVING_SHELLS_PSQ1",
    "DEFAULT_REST_SHELLS",
    "NP_I12_I3P_WEIGHTS",
    "NucleonPion",
    "default_moving_psq1_irreps",
    "default_rest_irreps",
    "nucleon_pion_channels",
]
