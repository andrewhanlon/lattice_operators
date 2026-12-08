"""lattice_operators package layout.

Layers
------
* ``operators.core`` — Operator algebra, cubic/little-group irreps, momentum
  shells, HDF5 I/O
* ``operators.single`` — single-hadron builders (baryon, meson / pion)
* ``operators.products`` — combination engines (two-hadron, dibaryon, tribaryon,
  tetraquark)
* ``operators.channels`` — thin channel recipes (e.g. Nπ)

Import from these layered modules directly; see the wiki page
``package_architecture``.
"""
