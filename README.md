# Operators

This repository contains a set of python modules for constructing Hadron operators in Lattice QCD and analyzing their transformation properties.

# Requirements

- `numpy>=1.24`
- `sortedcontainers>=2.4.0`
- `sympy>=1.12`
- `h5py>=3.8`

Install with:

```bash
pip install -r requirements.txt
```

# Package layout

Code is organized in layers (see the wiki [Package architecture](https://github.com/chasekosborne/lattice_operators/wiki/package_architecture)):

| Layer | Path | Role |
|-------|------|------|
| Core | `operators/core/` | Operator algebra, irreps, momentum shells, HDF5 |
| Single hadrons | `operators/single/` | Baryon / meson field builders |
| Products | `operators/products/` | Two-hadron, dibaryon, tribaryon, tetraquark engines |
| Channels | `operators/channels/` | Thin recipes (e.g. Nπ with CG + default shells) |

# Two-hadron products

```text
O_AB(P) = sum_{p_A + p_B = P} sum_c c_iso^{(c)} O_A^{(c)}(p_A) O_B^{(c)}(p_B)
```

- Engine: `operators/products/two_hadron.py`
- Nπ channel: `operators/channels/nucleon_pion.py`
- Examples: `examples/multi-hadron/nucleon_pion_rest.py`, `nucleon_pion_moving.py`

To add another channel (e.g. ππ), feed different single-hadron builders and CG weights into `TwoHadronProduct`.

# Docs

All documentation is contained within the [Github Wiki](https://github.com/chasekosborne/lattice_operators/wiki), alongside user guides to get started using this package.
