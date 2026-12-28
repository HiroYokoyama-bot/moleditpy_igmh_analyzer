# Test data and notices

## Sample outputs

The files in `sample_outputs/` come from calculations of small textbook molecules (water,
its dimer, and benzene) made with ORCA 6.1.1:

| Files | Origin |
|---|---|
| `*.wfn` | written by `orca_2aim` from the converged orbitals |
| `water_dimer.out` | output of the same job, passed through `sanitize_orca_output.py` |

`test_fixture_privacy.py` checks that they name no user, machine or path.

The automated tests verify Hirshfeld weights ($\sum_i w_i = 1$) and their analytical
gradients against finite differences, automatic fragment partitioning, $\delta g^{\mathrm{total}} \ge \delta g^{\mathrm{inter}}$,
and atomic contribution sum rules ($\sum_i \% = 100\%$). None of them needs or contains
output of Multiwfn.

## Notice: comparison with Multiwfn

The underlying electron density, gradient, and $\mathrm{sign}(\lambda_2)\rho$ evaluated from
`water_dimer.wfn` (RHF/6-311++G(d,p)) match Multiwfn 3.8(dev), update of 8 December 2024,
within 5 × 10⁻¹² a.u. No code of Multiwfn is included in or distributed with this plugin,
and its author has not reviewed or endorsed it. Note that this plugin uses analytical
exponential-sum free-atom radial densities (Contreras-García et al., *J. Chem. Theory Comput.*
**7**, 625–632 (2011)) for Hirshfeld weights, whereas Multiwfn uses its own tabulated atomic
radial densities.

Multiwfn and the IGMH method ask to be cited wherever they are used:

- T. Lu, Q. Chen, *J. Comput. Chem.* **43**, 539–555 (2022),
  [doi:10.1002/jcc.26812](https://doi.org/10.1002/jcc.26812)
- T. Lu, F. Chen, *J. Comput. Chem.* **33**, 580–592 (2012),
  [doi:10.1002/jcc.22885](https://doi.org/10.1002/jcc.22885)
- T. Lu, *J. Chem. Phys.* **161**, 082503 (2024),
  [doi:10.1063/5.0216272](https://doi.org/10.1063/5.0216272)
