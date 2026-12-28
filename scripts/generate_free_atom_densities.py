"""Regenerate the free-atom density coefficients in promolecular.py.

Provenance: the coefficients are computed here, not copied from any
published table.  For Z = 1..36 a spherically averaged restricted
Hartree-Fock free-atom density is calculated with PySCF
(AtomSphAverageRHF; aug-cc-pVQZ for Z <= 18, def2-TZVPP for
19 <= Z <= 36, ground-state spin) and fitted by non-negative least
squares to rho(r) = sum_k c_k r**p_k exp(-r/zeta_k), p_k in {0, 2},
with relative-error weighting over 0.05 < r < 8 bohr.  Coefficients
are renormalized so each element integrates to exactly Z.

Requires PySCF and SciPy (development only; neither is a runtime
dependency of the plugin).  PySCF is Apache-2.0 licensed:
Sun et al., J. Chem. Phys. 153, 024109 (2020).
Basis sets: Dunning, J. Chem. Phys. 90, 1007-1023 (1989);
Woon & Dunning, J. Chem. Phys. 98, 1358-1371 (1993);
Weigend & Ahlrichs, Phys. Chem. Chem. Phys. 7, 3297-3305 (2005).

Usage: python scripts/generate_free_atom_densities.py > table.py
then paste the output into _FREE_ATOM_TERMS in promolecular.py.
"""

import numpy as np
from pyscf import gto
from pyscf.scf import atom_hf
from scipy.optimize import nnls

SYMBOLS = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn "
    "Fe Co Ni Cu Zn Ga Ge As Se Br Kr"
).split()
SPINS = [
    1, 0, 1, 0, 1, 2, 3, 2, 1, 0, 1, 0, 1, 2, 3, 2, 1, 0,
    1, 0, 1, 2, 3, 6, 5, 4, 3, 2, 1, 0, 1, 2, 3, 2, 1, 0,
]
ZETAS = np.geomspace(0.015, 3.0, 28)


def main():
    for z, (sym, spin) in enumerate(zip(SYMBOLS, SPINS), start=1):
        basis = "aug-cc-pvqz" if z <= 18 else "def2-tzvpp"
        mol = gto.M(atom=f"{sym} 0 0 0", basis=basis, spin=spin, verbose=0)
        mf = atom_hf.AtomSphAverageRHF(mol)
        mf.kernel()
        if not mf.converged:
            raise RuntimeError(f"Atomic SCF did not converge for {sym}")
        rs = np.concatenate([[0.0], np.logspace(-2.5, 1.15, 260)])
        pts = np.c_[rs, np.zeros_like(rs), np.zeros_like(rs)]
        ao = mol.eval_gto("GTOval_sph", pts)
        rho = np.einsum("pi,ij,pj->p", ao, mf.make_rdm1(), ao)
        design = np.hstack(
            [
                np.exp(-rs[:, None] / ZETAS[None, :]),
                (rs**2)[:, None] * np.exp(-rs[:, None] / ZETAS[None, :]),
            ]
        )
        weight = np.where((rs > 0.05) & (rs < 8), 1.0 / (rho + 1e-5), 0.0)
        coef, _ = nnls(design * weight[:, None], rho * weight)
        terms = []
        for i, c in enumerate(coef):
            if c <= 0:
                continue
            power = 0 if i < len(ZETAS) else 2
            terms.append((power, c, ZETAS[i % len(ZETAS)]))
        integral = sum(
            4.0 * np.pi * c * (2.0 * zeta**3 if p == 0 else 24.0 * zeta**5)
            for p, c, zeta in terms
        )
        scale = z / integral
        print(f"    {z}: (  # {sym}")
        for power, c, zeta in terms:
            print(f"        ({power}, {c * scale:.10g}, {zeta:.10g}),")
        print("    ),")


if __name__ == "__main__":
    main()
