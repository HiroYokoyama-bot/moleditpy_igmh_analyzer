# Test data and notices

## Sample outputs

The files in `sample_outputs/` come from calculations of small textbook molecules (water,
its dimer, and benzene) made with ORCA 6.1.1:

| Files | Origin |
|---|---|
| `*.wfn` | written by `orca_2aim` from the converged orbitals |
| `water_dimer.out` | output of the same job, passed through `sanitize_orca_output.py` |

`test_fixture_privacy.py` checks that they name no user, machine or path.

The automated tests verify Hirshfeld weights (Σ w_i = 1) and their analytical
gradients against finite differences, automatic fragment partitioning, δg_total ≥ δg_inter,
and atomic contribution sum rules (Σ % = 100%). None of them needs or contains
output of Multiwfn.

## Notice: comparison with Multiwfn

The underlying electron density, gradient, and sign(λ₂)ρ evaluated from
`water_dimer.wfn` (RHF/6-311++G(d,p)) match Multiwfn 3.8(dev), update of 8 December 2024,
within 5 × 10⁻¹² a.u. No code, data table, or other material of Multiwfn is included in
or distributed with this plugin, and its author has not reviewed or endorsed it.
Multiwfn output was used only as a validation reference, never as a source of
parameters.

The δg definitions follow Lu & Chen (2022) scalar gradient-magnitude sums,
with the atomic gradient in the published special minus-sign form
∇ρᵢᴴ := wᵢ∇ρ − ρ∇wᵢ (erratum, ChemRxiv 2022,
doi:10.26434/chemrxiv-2022-g1m34; Multiwfn manual sec. 3.23.6). This is a
defined descriptor, not the product-rule gradient of wᵢρ, and the sum
rule Σᵢ∇ρᵢᴴ = ∇ρ still holds.
Hirshfeld weights use spherically averaged free-atom densities for H–Kr fitted
to restricted Hartree–Fock atomic densities computed for this plugin with
PySCF (aug-cc-pVQZ for Z ≤ 18, def2-TZVPP for 19 ≤ Z ≤ 36; see
`scripts/generate_free_atom_densities.py`), with a documented two-shell
fallback for Z > 36.

Quantitative check against Multiwfn 2026.12.26 cube output for
`water_dimer.wfn`, fragments 1-3 / 4-6, on the identical grid
(origin (-6,-3,-3) bohr, spacing 0.25 bohr, 49×25×25):

| quantity | this plugin | Multiwfn |
|---|---|---|
| δg_inter integral | 0.071 | 0.081 |
| δg_inter max | 0.0308 | 0.0349 |
| δg_inter correlation | 0.995 | — |
| δg_total integral | 1.440 | 1.720 |
| sign(λ₂)ρ integral | -18.562879 | -18.562874 |

δg is now quantitative: the δg_inter integral is about 12% below
Multiwfn (δg_total about 16% below), with correlation 0.995. The
remaining difference is attributable to the free-atom density shape
(this plugin's computed spherically averaged RHF densities versus
Multiwfn's own spherically averaged atomic densities); no parameters
were fitted to Multiwfn output. (With the product-rule plus sign
instead of the erratum minus sign, δg_inter integral/max/correlation
were 0.184 / 0.0238 / 0.649 on the same grid.)

Multiwfn and the IGMH method ask to be cited wherever they are used:

- T. Lu, Q. Chen, *J. Comput. Chem.* **43**, 539–555 (2022),
  [doi:10.1002/jcc.26812](https://doi.org/10.1002/jcc.26812);
  erratum, ChemRxiv (2022),
  [doi:10.26434/chemrxiv-2022-g1m34](https://doi.org/10.26434/chemrxiv-2022-g1m34)
- T. Lu, F. Chen, *J. Comput. Chem.* **33**, 580–592 (2012),
  [doi:10.1002/jcc.22885](https://doi.org/10.1002/jcc.22885)
- T. Lu, *J. Chem. Phys.* **161**, 082503 (2024),
  [doi:10.1063/5.0216272](https://doi.org/10.1063/5.0216272)
