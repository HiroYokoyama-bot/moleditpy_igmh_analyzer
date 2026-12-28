"""Free-atom spherically averaged atomic densities for Hirshfeld partitioning.

Uses sum-of-exponentials free-atom radial densities
rho_Z(r) = sum_k c_k * exp(-r / zeta_k) (atomic units) with the shapes
(decay lengths and relative coefficients) of Contreras-Garcia et al.,
J. Chem. Theory Comput. 7, 625-632 (2011) for H-Ar, and a smooth two-shell
Slater-type fallback for heavier elements (Z > 18).

The tabulated coefficients as published integrate to between about 1.0x
and 5.6x the electron count Z (they are a low-density shape fit, not a
normalized free-atom density), while the Z > 18 fallback integrates to
exactly Z.  Using both as-is would distort Hirshfeld weights between
elements, so every element's coefficients are renormalized here to
integrate to exactly Z, preserving the radial shape.  This changes
delta-g values relative to earlier versions; a quantitative comparison
of delta-g against Multiwfn is still pending (not verified).
"""

from __future__ import annotations

import numpy as np

from .wavefunction import _ELEMENTS

_SYMBOL_TO_Z = {sym: z for z, sym in enumerate(_ELEMENTS) if sym}

#: (coefficients, decay lengths zeta in bohr) for Z = 1..18 (NCIPLOT/IGM table).
_FREE_ATOM_EXPONENTIALS = {
    1: ((0.2815,), (0.5288,)),
    2: ((2.437,), (0.3379,)),
    3: ((11.84, 0.06332), (0.1873, 1.555)),
    4: ((31.34, 0.3694), (0.1364, 1.076)),
    5: ((67.82, 0.8527), (0.1069, 0.8548)),
    6: ((120.2, 1.792), (0.0882, 0.6941)),
    7: ((190.9, 3.249), (0.0751, 0.5858)),
    8: ((289.5, 5.250), (0.0653, 0.5067)),
    9: ((406.3, 7.835), (0.0578, 0.4470)),
    10: ((561.3, 11.04), (0.0518, 0.3999)),
    11: ((760.8, 22.42, 0.06358), (0.0469, 0.3490, 1.758)),
    12: ((1016.0, 37.17, 0.3331), (0.0429, 0.3088, 1.320)),
    13: ((1319.0, 57.95, 0.8878), (0.0396, 0.2764, 1.094)),
    14: ((1658.0, 87.16, 1.788), (0.0367, 0.2502, 0.9465)),
    15: ((2042.0, 115.7, 2.905), (0.0342, 0.2286, 0.8380)),
    16: ((2501.0, 158.0, 4.669), (0.0320, 0.2102, 0.7510)),
    17: ((3024.0, 205.5, 7.049), (0.0301, 0.1945, 0.6805)),
    18: ((3625.0, 260.0, 9.515), (0.0284, 0.1810, 0.6223)),
}


def atomic_number(symbol, charge=0.0):
    z = _SYMBOL_TO_Z.get(symbol, 0)
    if z > 0:
        return z
    return max(0, round(float(charge)))


def _integral(coeffs, zetas):
    """Electron count of sum_k c_k exp(-r/zeta_k): 8*pi*sum(c_k*zeta_k**3)."""
    return float(8.0 * np.pi * sum(c * zeta**3 for c, zeta in zip(coeffs, zetas)))


def _atom_params(z):
    if z in _FREE_ATOM_EXPONENTIALS:
        coeffs, zetas = _FREE_ATOM_EXPONENTIALS[z]
        scale = z / _integral(coeffs, zetas)
        return (tuple(c * scale for c in coeffs), zetas)
    if z <= 0:
        return ((), ())
    # Smooth two-shell fallback for Z > 18 (core + valence exponential decay)
    zeta_core = 0.5 / max(z, 1)
    zeta_val = 0.75
    c_core = (z - 2.0) / (8.0 * np.pi * zeta_core**3)
    c_val = 2.0 / (8.0 * np.pi * zeta_val**3)
    return ((c_core, c_val), (zeta_core, zeta_val))


def hirshfeld_weights(wfn, points):
    """Return (weights, grad_weights) for all atoms at *points* (bohr, shape (N, 3)).

    weights: shape (N, n_atoms), sum_i weights[:, i] == 1 where promolecular density > 0.
    grad_weights: shape (N, n_atoms, 3), exact analytical gradient of weights.
    """
    pts = np.asarray(points, dtype=float).reshape(-1, 3)
    n_pts = len(pts)
    n_atoms = len(wfn.symbols)
    rho_free = np.zeros((n_pts, n_atoms), dtype=float)
    grad_free = np.zeros((n_pts, n_atoms, 3), dtype=float)

    for i in range(n_atoms):
        z = atomic_number(wfn.symbols[i], wfn.charges[i])
        coeffs, zetas = _atom_params(z)
        if not coeffs:
            continue
        diff = pts - wfn.coords[i]  # (N, 3)
        r = np.linalg.norm(diff, axis=1)  # (N,)
        inv_r = np.where(r > 1e-12, 1.0 / np.maximum(r, 1e-12), 0.0)
        val = np.zeros(n_pts, dtype=float)
        dval_dr = np.zeros(n_pts, dtype=float)
        for c, zeta in zip(coeffs, zetas):
            term = c * np.exp(-r / zeta)
            val += term
            dval_dr -= term / zeta
        rho_free[:, i] = val
        grad_free[:, i, :] = (dval_dr * inv_r)[:, None] * diff

    total = rho_free.sum(axis=1)  # (N,)
    total_grad = grad_free.sum(axis=1)  # (N, 3)
    safe = total > 1e-30
    inv_total = np.where(safe, 1.0 / np.where(safe, total, 1.0), 0.0)
    weights = rho_free * inv_total[:, None]
    grad_weights = (
        grad_free * inv_total[:, None, None]
        - weights[:, :, None] * (total_grad * inv_total[:, None])[:, None, :]
    )
    return weights, grad_weights
