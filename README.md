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
electron density into Hirshfeld atomic densities, computes inter-fragment ($\delta g^{\mathrm{inter}}$),
intra-fragment ($\delta g^{\mathrm{intra}}$), and total ($\delta g$) grids, renders
color-mapped 3D isosurfaces colored by $\mathrm{sign}(\lambda_2)\rho$, plots interactive
2D $\delta g$ vs. $\mathrm{sign}(\lambda_2)\rho$ scatter diagrams, and reports atomic
$\delta g^{\mathrm{inter}}$ contributions.

![IGMH 3D isosurface of the water dimer](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_igmh_analyzer/main/img/igmh_3d.png)

![IGMH 2D scatter plot of the water dimer](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_igmh_analyzer/main/img/igmh_scatter.png)

## Usage

1. Generate a `.wfn` or `.wfx` file (e.g. `orca_2aim name` for ORCA, `Output=WFN`/`Output=WFX` for Gaussian).
2. Choose **Extensions ▸ IGMH Analyzer...** in MoleditPy.
3. Click **Open WFN/WFX File...** — fragments are auto-detected from covalent connectivity (e.g. `1-3; 4-6`) and can be edited freely.
4. Click **Calculate IGMH Grid**, then switch between $\delta g^{\mathrm{inter}}$, $\delta g^{\mathrm{intra}}$, and $\delta g^{\mathrm{total}}$, adjust isovalue/colors/opacity interactively, or open **2D Scatter Plot...**.

## Reference

- T. Lu, Q. Chen, *J. Comput. Chem.* **43**, 539–555 (2022).

## License

LGPL-3.0-or-later. See [LICENSE](LICENSE) and [LICENSING.md](LICENSING.md).

## Verification

See [tests/README.md](tests/README.md) for test data and independent numerical verification against Multiwfn.
