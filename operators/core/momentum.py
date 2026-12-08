"""Shared momentum-shell helpers and multi-hadron bookkeeping utilities.

These helpers are used by every product engine (dibaryon, two-hadron, tetraquark
meson–meson, tribaryon).  They are intentionally physics-channel agnostic.
"""

from math import isqrt

from sympy import Matrix

from .cubic_rotations import Momentum


_MOMENTUM_SHELL_CACHE = {}


def momentum_shell(n):
    """Return all integer momenta with ``p² = n``."""
    if n < 0:
        return []
    if n in _MOMENTUM_SHELL_CACHE:
        return list(_MOMENTUM_SHELL_CACHE[n])

    shell = []
    if n == 0:
        shell.append(Momentum([0, 0, 0]))
    else:
        bound = isqrt(n) + 1
        for x in range(-bound, bound + 1):
            for y in range(-bound, bound + 1):
                for z in range(-bound, bound + 1):
                    if x * x + y * y + z * z == n:
                        shell.append(Momentum([x, y, z]))

    _MOMENTUM_SHELL_CACHE[n] = list(shell)
    return list(shell)


def momentum_shell_pairs(n_a, n_b, total_momentum):
    """Pairs ``(p_a, p_b)`` with ``p_a² = n_a``, ``p_b² = n_b``, ``p_a + p_b = P``."""
    pairs = []
    for p_a in momentum_shell(n_a):
        p_b = total_momentum - p_a
        if p_b.psq == n_b:
            pairs.append((p_a, p_b))
    return pairs


def format_momentum(momentum):
    """Printable ``(x,y,z)`` label for basis / HDF5 naming."""
    return "({},{},{})".format(momentum.x, momentum.y, momentum.z)


# Backward-compatible private alias used by older product modules.
_format_momentum = format_momentum


def prune_to_independent_basis(raw_basis, raw_labels):
    """Greedy linear-independence filter over an operator basis.

    ``raw_labels`` maps ``repr(op)`` (or parallel keys) to printable names.
    Returns ``(kept_ops, kept_labels)``.
    """
    from .operators import OperatorBasis

    if not raw_basis:
        return list(raw_basis), dict(raw_labels)

    full_basis = OperatorBasis(*raw_basis)
    kept = []
    kept_indices = []
    running = None
    for idx, op in enumerate(raw_basis):
        vec = Matrix(full_basis.vector(op))
        trial = vec if running is None else running.row_join(vec)
        if int(trial.rank()) > (int(running.rank()) if running is not None else 0):
            kept.append(op)
            kept_indices.append(idx)
            running = trial

    kept_label_map = {}
    keys = list(raw_labels.keys())
    for keep_idx in kept_indices:
        key = repr(raw_basis[keep_idx])
        if key in raw_labels:
            kept_label_map[key] = raw_labels[key]
        else:
            kept_label_map[key] = keys[keep_idx] if keep_idx < len(keys) else key

    return kept, kept_label_map


def write_h5(representation, irreps, filename, irrep_matrices, channel, mode,
             use_generators, **kwargs):
    """Thin bridge to ``hdf5_output.write_projected_operators_h5``."""
    from .hdf5_output import write_projected_operators_h5

    kwargs.setdefault("channel", channel)
    return write_projected_operators_h5(
        representation,
        irreps,
        filename,
        irrep_matrices=irrep_matrices,
        mode=mode,
        use_generators=use_generators,
        **kwargs
    )


# Private alias matching historical dibaryon / tetraquark call sites.
_write_h5 = write_h5


__all__ = [
    "format_momentum",
    "momentum_shell",
    "momentum_shell_pairs",
    "prune_to_independent_basis",
    "write_h5",
]
