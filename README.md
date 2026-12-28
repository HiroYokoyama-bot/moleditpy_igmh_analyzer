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

- δg definitions follow Lu & Chen (2022): δg_total = Σᵢ|∇ρᵢᴴ| − |∇ρ|,
  δg_inter = Σ_A|∇ρ_A| − |∇ρ| (scalar gradient magnitudes), and
  δg_intra = δg_total − δg_inter. The atomic gradient uses the
  published special form ∇ρᵢᴴ := wᵢ∇ρ − ρ∇wᵢ (erratum, ChemRxiv
  2022, doi:10.26434/chemrxiv-2022-g1m34), a defined descriptor rather
  than the product-rule gradient of wᵢρ; the sum rule
  Σᵢ∇ρᵢᴴ = ∇ρ still holds.
- Hirshfeld weights use spherically averaged free-atom densities for
  H–Kr fitted to restricted Hartree–Fock atomic densities computed for
  this plugin with PySCF (aug-cc-pVQZ for Z ≤ 18, def2-TZVPP for
  19 ≤ Z ≤ 36), each integrating to exactly Z electrons; see
  `scripts/generate_free_atom_densities.py` for provenance and basis-set
  references. No third-party density table is reproduced. For Z > 36 a
  documented two-shell Slater-type fallback is used, so weights there
  are less quantitative.
- Validation against Multiwfn 2026.12.26 output for the water dimer
  test fixture (same grid, fragments 1-3 / 4-6): sign(λ₂)ρ agrees
  exactly (correlation 1.000000) and δg_inter now agrees
  quantitatively within the free-atom density difference (integrated
  0.071 vs 0.081, about 12% low; max 0.0308 vs 0.0349; correlation
  0.995). The remaining difference comes from the shape of this
  plugin's computed free-atom densities versus Multiwfn's own
  spherically averaged atomic densities; see tests/README.md.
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

- T. Lu, Q. Chen, "Independent gradient model based on Hirshfeld
  partition: A new method for visual study of interactions in chemical
  systems", *J. Comput. Chem.* **43**, 539–555 (2022).
  [doi:10.1002/jcc.26812](https://doi.org/10.1002/jcc.26812);
  erratum, ChemRxiv (2022),
  [doi:10.26434/chemrxiv-2022-g1m34](https://doi.org/10.26434/chemrxiv-2022-g1m34)
- Free-atom densities: computed with PySCF (Sun et al.,
  *J. Chem. Phys.* **153**, 024109 (2020), Apache-2.0); basis sets
  aug-cc-pVQZ (Dunning 1989; Woon & Dunning 1993) and def2-TZVPP
  (Weigend & Ahlrichs, *Phys. Chem. Chem. Phys.* **7**, 3297–3305
  (2005)). See `scripts/generate_free_atom_densities.py`.

## License

LGPL-3.0-or-later. See [LICENSE](LICENSE) and [LICENSING.md](LICENSING.md).

## Verification

See [tests/README.md](tests/README.md) for test data and independent numerical verification against Multiwfn.
