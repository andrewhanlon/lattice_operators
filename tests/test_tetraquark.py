import pytest
from sympy import S, expand

from context import operators  # noqa: F401
from operators.core.cubic_rotations import Momentum, P0
from operators.core.operators import AntiQuarkField, Operator, OperatorRepresentation, QuarkField
from operators.products.tetraquark import (
    ANTIDIQUARK_AXIAL,
    ANTIDIQUARK_SCALAR,
    DIQUARK_AXIAL,
    DIQUARK_SCALAR,
    MESON_AXIAL_VECTOR,
    MESON_PSEUDOSCALAR,
    MESON_SCALAR,
    MESON_VECTOR,
    DiquarkAntidiquark,
    MesonMeson,
    apply_g_parity,
    meson_field,
    project_g_parity,
)

u, d, c = QuarkField.create("u"), QuarkField.create("d"), QuarkField.create("c")
ubar, dbar = AntiQuarkField.create("u"), AntiQuarkField.create("d")

DDSTAR_I0 = [(1, (ubar, c), (dbar, c)), (-1, (dbar, c), (ubar, c))]


def _coefficient_ratio(op_a, op_b):
  """Return ``s`` if ``op_a == s * op_b``, otherwise ``None``."""
  ca, cb = op_a.coefficients, op_b.coefficients
  if set(ca) != set(cb):
    return None
  scale = None
  for key in ca:
    if expand(cb[key]) == 0:
      if expand(ca[key]) != 0:
        return None
      continue
    term_scale = expand(ca[key] / cb[key])
    if scale is None:
      scale = term_scale
    elif expand(scale - term_scale) != 0:
      return None
  return scale


@pytest.mark.parametrize("gammas, expected", [
    (MESON_SCALAR, "A1g"),
    (MESON_PSEUDOSCALAR, "A1u"),
    (MESON_VECTOR, "T1u"),
    (MESON_AXIAL_VECTOR, "T1g"),
])
def test_meson_bilinears_at_rest(gammas, expected):
  ops = [Operator(meson_field(ubar, d, g), P0) for g in gammas]
  assert OperatorRepresentation(*ops).littleGroupContents(nice=True) == expected


def test_identical_pions_back_to_back_are_even_waves_only():
  pipi = MesonMeson([(1, (dbar, u), (dbar, u))], MESON_PSEUDOSCALAR, MESON_PSEUDOSCALAR,
                    P0, [(1, 1)])
  assert len(pipi.basis) == 3
  assert pipi.little_group_contents() == "A1g + Eg"


def test_identical_pions_at_rest():
  pipi = MesonMeson([(1, (dbar, u), (dbar, u))], MESON_PSEUDOSCALAR, MESON_PSEUDOSCALAR,
                    P0, [(0, 0)])
  assert pipi.little_group_contents() == "A1g"


def test_meson_products_commute():
  pi_p = Operator(meson_field(dbar, u, "g5"), Momentum([0, 0, 1]))
  pi_m = Operator(meson_field(dbar, u, "g5"), Momentum([0, 0, -1]))
  ab, ba = (pi_p * pi_m).coefficients, (pi_m * pi_p).coefficients
  assert set(ab) == set(ba)
  assert all(ab[k] - ba[k] == 0 for k in ab)


def test_scalar_diquark_of_identical_quarks_vanishes():
  with pytest.raises(ValueError):
    DiquarkAntidiquark(c, c, ubar, dbar, P0, DIQUARK_SCALAR, ANTIDIQUARK_SCALAR)


def test_tcc_compact_quantum_numbers():
  axial_scalar = DiquarkAntidiquark(c, c, ubar, dbar, P0, DIQUARK_AXIAL, ANTIDIQUARK_SCALAR)
  assert axial_scalar.little_group_contents() == "T1g"
  axial_axial = DiquarkAntidiquark(c, c, ubar, dbar, P0, DIQUARK_AXIAL, ANTIDIQUARK_AXIAL)
  assert axial_axial.little_group_contents() == "A1g + Eg + T1g + T2g"


def test_tcc_compact_moving_subduces_t1g():
  moving = DiquarkAntidiquark(c, c, ubar, dbar, Momentum([0, 0, 1]),
                              DIQUARK_AXIAL, ANTIDIQUARK_SCALAR)
  assert moving.little_group.little_group == "C4v"
  assert moving.little_group_contents(use_generators=True) == "A2 + E"


def test_ddstar_at_rest_is_s_wave_t1g():
  ddstar = MesonMeson(DDSTAR_I0, MESON_PSEUDOSCALAR, MESON_VECTOR, P0, [(0, 0)])
  assert len(ddstar.basis) == 3
  assert ddstar.little_group_contents() == "T1g"
  rows = ddstar.projected_coefficient_rows("T1g", row=2,
                                           irrep_matrices=ddstar.get_irrep_accessor())
  assert len(rows) == 1
  assert sum(1 for x in rows[0] if x != S.Zero) == 1


@pytest.mark.parametrize("gamma, g_eigen", [
    ("g5", -1),
    ("1", -1),
    ("g1", 1),
    ("g2", 1),
    ("g3", 1),
    ("g5g1", -1),
    ("g5g2", -1),
    ("g5g3", -1),
])
def test_light_meson_g_parity_eigenvalues(gamma, g_eigen):
  op = Operator(meson_field(dbar, u, gamma), P0)
  assert _coefficient_ratio(apply_g_parity(op), op) == g_eigen
  kept, _ = project_g_parity([op], g_eigen)
  dropped, _ = project_g_parity([op], -g_eigen)
  assert len(kept) == 1
  assert dropped == []


def test_identical_pions_are_g_even():
  pipi = MesonMeson([(1, (dbar, u), (dbar, u))], MESON_PSEUDOSCALAR, MESON_PSEUDOSCALAR,
                    P0, [(0, 0)])
  assert pipi.project_g_parity(+1).little_group_contents() == "A1g"
  with pytest.raises(ValueError, match="empty basis"):
    pipi.project_g_parity(-1)

  pipi_moving = MesonMeson([(1, (dbar, u), (dbar, u))], MESON_PSEUDOSCALAR, MESON_PSEUDOSCALAR,
                           P0, [(1, 1)])
  assert pipi_moving.project_g_parity(+1).little_group_contents() == "A1g + Eg"
  with pytest.raises(ValueError, match="empty basis"):
    pipi_moving.project_g_parity(-1)


def test_compact_light_tetraquark_g_parity_sectors():
  compact = DiquarkAntidiquark(u, d, ubar, dbar, P0, DIQUARK_AXIAL, ANTIDIQUARK_SCALAR)
  plus = compact.project_g_parity(+1)
  minus = compact.project_g_parity(-1)
  assert plus.basis and minus.basis
  for op in plus.basis:
    assert _coefficient_ratio(apply_g_parity(op), op) == 1
  for op in minus.basis:
    assert _coefficient_ratio(apply_g_parity(op), op) == -1


def test_open_flavor_g_parity_rejected():
  tcc = DiquarkAntidiquark(c, c, ubar, dbar, P0, DIQUARK_AXIAL, ANTIDIQUARK_SCALAR)
  with pytest.raises(ValueError, match="light u/d"):
    tcc.project_g_parity(+1)
  with pytest.raises(ValueError, match="light u/d"):
    apply_g_parity(tcc.basis[0])
