from operators.core.cubic_rotations import P
from operators.channels.nucleon_pion import (
    DEFAULT_MOVING_SHELLS_PSQ1,
    NucleonPion,
    default_moving_psq1_irreps,
)

P001 = P([0, 0, 1])
np_ops = NucleonPion(
    total_momentum=P001,
    momentum_shells=DEFAULT_MOVING_SHELLS_PSQ1,
    channel_label="Np_I12",
)
acc = np_ops.get_irrep_accessor()
irreps = default_moving_psq1_irreps()

print("Little group:", np_ops.little_group)
print("Basis size:", len(np_ops.basis))
print("Decomposition (nonzero):")
contents = np_ops.little_group_contents(nice=False, use_generators=True)
for irrep, mult in contents.items():
    if mult:
        print("  {}: {}".format(irrep, mult))

print("\nProjected operators:")
# G2 can appear from orbital structure; write G1 (nucleon-like) by default.
extra = tuple(ir for ir in ("G2",) if contents.get(ir, 0))
write_irreps = irreps + extra
np_ops.print_projected_operators(write_irreps, acc, use_generators=True)

np_ops.write_h5(
    write_irreps,
    "nucleon_pion_p001_operators.h5",
    irrep_matrices=acc,
    mode="w",
    use_generators=True,
)
print("\nWrote nucleon_pion_p001_operators.h5")
