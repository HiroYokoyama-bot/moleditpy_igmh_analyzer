# IGMH Analyzer

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25703795.svg)](https://doi.org/10.5281/zenodo.25703795)
[![MoleditPy](https://img.shields.io/badge/MoleditPy->=5.0.0-3577F7)](https://github.com/HiroYokoyama/python_molecular_editor)
[![CI](https://github.com/HiroYokoyama/moleditpy_igmh_analyzer/actions/workflows/test.yml/badge.svg)](https://github.com/HiroYokoyama/moleditpy_igmh_analyzer/actions/workflows/test.yml)
[![GitHub Release](https://img.shields.io/github/v/release/HiroYokoyama/moleditpy_igmh_analyzer)](https://github.com/HiroYokoyama/moleditpy_igmh_analyzer/releases)
[![GitHub Downloads](https://img.shields.io/github/downloads/HiroYokoyama/moleditpy_igmh_analyzer/total)](https://github.com/HiroYokoyama/moleditpy_igmh_analyzer/releases)
[![Python](https://img.shields.io/badge/python->=3.9-blue)](https://www.python.org/)
![License](https://img.shields.io/badge/license-LGPL--3.0--or--later-blue)

Independent Gradient Model based on Hirshfeld partition (IGMH) analysis plugin for [MoleditPy](https://github.com/HiroYokoyama/python_molecular_editor).

Reads wavefunction files (`.wfn` / `.wfx` from ORCA, Gaussian, etc.), partitions the
electron density into Hirshfeld atomic densities, computes inter-fragment (δg_inter),
intra-fragment (δg_intra), and total (δg) grids, renders
color-mapped 3D isosurfaces colored by sign(λ₂)ρ, plots interactive
2D δg vs. sign(λ₂)ρ scatter diagrams, and reports atomic
δg_inter contributions.

![IGMH 3D isosurface of the water dimer](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_igmh_analyzer/main/img/igmh_3d.png)

![IGMH 2D scatter plot of the water dimer](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_igmh_analyzer/main/img/igmh_scatter.png)

## Usage

1. Generate a `.wfn` or `.wfx` file (e.g. `orca_2aim name` for ORCA, `Output=WFN`/`Output=WFX` for Gaussian).
2. Choose **Extensions ▸ IGMH Analyzer...** in MoleditPy.
3. Click **Open WFN/WFX File...** — fragments are auto-detected from covalent connectivity (e.g. `1-3; 4-6`) and can be edited freely.
4. Click **Calculate IGMH Grid**, then switch between δg_inter, δg_intra, and δg_total, adjust isovalue/colors/opacity interactively, or open **2D Scatter Plot...**.

## Notes

- Hirshfeld weights use sum-of-exponentials free-atom densities whose shapes
  follow Contreras-García et al. (2011) for H–Ar, renormalized so each
  element integrates to exactly its electron count Z (the tabulated
  coefficients alone integrate to roughly 1.0–5.6× Z, and the Z > 18
  fallback to exactly Z; renormalizing removes that inconsistency).
  Delta-g values therefore differ from versions before this change, and a
  quantitative comparison of delta-g against Multiwfn is still pending —
  it has not been verified.
- Atomic δg_inter contributions use this plugin's allocation rule (fragment
  share of fragment-gradient magnitude, then |∇ρ_i^H| share within the
  fragment), not the atom-pair indices of Lu & Chen; they sum to the
  integrated δg_inter.
- Atoms left out of every fragment contribute nothing, and with such partial
  coverage δg_intra is only the remainder max(δg_total − δg_inter, 0), not a
  within-fragment δg. A single fragment gives δg_inter = 0 by definition.
- For ECP wavefunctions without core density, a warning is shown and δg /
  sign(λ₂)ρ use the valence density only.

## Reference

- T. Lu, Q. Chen, *J. Comput. Chem.* **43**, 539–555 (2022).

## License

LGPL-3.0-or-later. See [LICENSE](LICENSE) and [LICENSING.md](LICENSING.md).

## Verification

See [tests/README.md](tests/README.md) for test data and independent numerical verification against Multiwfn.
