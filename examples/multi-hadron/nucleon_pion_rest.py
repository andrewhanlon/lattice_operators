from operators.core.cubic_rotations import P0
from operators.channels.nucleon_pion import (
    DEFAULT_REST_SHELLS,
    NucleonPion,
    default_rest_irreps,
)

np_ops = NucleonPion(
    total_momentum=P0,
    momentum_shells=DEFAULT_REST_SHELLS,
    channel_label="Np_I12",
)
acc = np_ops.get_irrep_accessor()
irreps = default_rest_irreps()

print("Little group:", np_ops.little_group)
print("Basis size:", len(np_ops.basis))
print("Decomposition (nonzero):")
contents = np_ops.little_group_contents(nice=False, use_generators=True)
for irrep, mult in contents.items():
    if mult:
        print("  {}: {}".format(irrep, mult))

print("\nProjected operators:")
np_ops.print_projected_operators(irreps, acc, use_generators=True)

# Also report Hg/Hu if present 
extra = tuple(ir for ir in ("Hg", "Hu") if contents.get(ir, 0))
if extra:
    print("\nAdditional irreps with content:", extra)
    np_ops.print_projected_operators(extra, acc, use_generators=True)

write_irreps = irreps + extra
np_ops.write_h5(
    write_irreps,
    "nucleon_pion_rest_operators.h5",
    irrep_matrices=acc,
    mode="w",
    use_generators=True,
)
print("\nWrote nucleon_pion_rest_operators.h5")
