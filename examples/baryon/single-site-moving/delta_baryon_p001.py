from sympy import *
from operators.core.operators import *
from operators.core.cubic_rotations import *
from operators.core.hdf5_output import write_projected_operators_h5

P_ref = Momentum([0, 0, 1])

u = QuarkField.create('u')

a = ColorIdx('a')
b = ColorIdx('b')
c = ColorIdx('c')
i = DiracIdx('i')
j = DiracIdx('j')
k = DiracIdx('k')

delta = Eijk(a, b, c) * u[a, i] * u[b, j] * u[c, k]

ops = list()
op_labels = dict()
for i_int in range(4):
  for j_int in range(i_int, 4):
    for k_int in range(j_int, 4):
      op = delta.subs({i: i_int, j: j_int, k: k_int})
      op_obj = Operator(op, P_ref)
      ops.append(op_obj)
      op_labels[repr(op_obj)] = f"Delta_{{{i_int+1}{j_int+1}{k_int+1}}}"

op_rep = OperatorRepresentation(*ops)

op_rep.littleGroupContents(True)

irrep_accessor = op_rep.getDiracPauliIrrepAccessor(include_odd_parity=True)

P_G1_row1 = op_rep.getProjectionMatrix(
    "G1", row=1, irrep_matrices=irrep_accessor
)


P_G1_row2 = op_rep.getProjectionMatrix(
    "G1", row=2, irrep_matrices=irrep_accessor
)

P_G2_row1 = op_rep.getProjectionMatrix(
    "G2", row=1, irrep_matrices=irrep_accessor
)

print("\nP_G1_row1:")
pprint(P_G1_row1)


print("\nP_G1_row2:")
pprint(P_G1_row2)

print("\nP_G2_row1:")
pprint(P_G2_row1)

print("\nProjected operators:")
op_rep.print_projected_operators_raw(
    ("G1", "G2"),
    irrep_accessor,
    operator_labels=op_labels,
)

write_projected_operators_h5(op_rep, ("G1", "G2"), "delta_baryon_p001_operators.h5",
                             irrep_matrices=irrep_accessor, mode="w")
