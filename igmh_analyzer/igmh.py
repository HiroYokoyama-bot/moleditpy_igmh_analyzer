"""Independent Gradient Model based on Hirshfeld partition (IGMH).

No Qt here. Atomic units throughout; lengths become angstrom only when building
a 3D mesh for the viewer.

Reference:
    T. Lu, Q. Chen, J. Comput. Chem. 43, 539-555 (2022).
"""

from __future__ import annotations

import hashlib
import json
import logging
import os
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass

import numpy as np

from . import PLUGIN_VERSION
from .promolecular import atomic_number, hirshfeld_weights
from .wavefunction import BOHR_TO_ANGSTROM

_LOG = logging.getLogger(__name__)
_MIN_RHO = 1e-12
_CHUNK = 2048
_THREADS = min(4, max(1, os.cpu_count() or 1))
CACHE_DIR = os.path.join(
    os.path.expanduser("~"), ".moleditpy", "igmh_analyzer", "cache"
)

#: Approximate covalent radii in bohr for automatic fragment splitting.
_COVALENT_BOHR = {
    1: 0.60,
    6: 1.44,
    7: 1.34,
    8: 1.25,
    9: 1.08,
    14: 2.10,
    15: 2.02,
    16: 1.98,
    17: 1.93,
    35: 2.27,
    53: 2.63,
}


@dataclass
class IgmhGrid:
    """IGMH delta-g fields and atomic contributions on a 3D Cartesian grid."""

    origin: np.ndarray  # bohr, shape (3,)
    spacing: float  # bohr
    fragments: list[list[int]]  # zero-based atom indices per fragment
    rho: np.ndarray  # (nx, ny, nz)
    dg_inter: np.ndarray  # (nx, ny, nz)
    dg_intra: np.ndarray  # (nx, ny, nz)
    dg_total: np.ndarray  # (nx, ny, nz)
    sign_lambda2_rho: np.ndarray  # (nx, ny, nz)
    atom_dg_inter: np.ndarray  # (n_atoms,) integrated atomic delta-g_inter
    version: str = PLUGIN_VERSION

    @property
    def shape(self):
        return self.rho.shape

    @property
    def n_points(self):
        return int(self.rho.size)

    @property
    def atom_dg_percent(self):
        total = float(self.atom_dg_inter.sum())
        if total <= 0.0:
            return np.zeros_like(self.atom_dg_inter)
        return 100.0 * self.atom_dg_inter / total


def auto_fragments(wfn):
    """Split *wfn* into connected components using covalent radii (0-based indices)."""
    n = len(wfn.symbols)
    if n == 0:
        return []
    radii = np.array(
        [
            _COVALENT_BOHR.get(atomic_number(s, c), 1.6)
            for s, c in zip(wfn.symbols, wfn.charges)
        ]
    )
    adj = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            dist = float(np.linalg.norm(wfn.coords[i] - wfn.coords[j]))
            if dist <= 1.3 * (radii[i] + radii[j]):
                adj[i].append(j)
                adj[j].append(i)
    seen = [False] * n
    groups = []
    for start in range(n):
        if seen[start]:
            continue
        comp = []
        stack = [start]
        seen[start] = True
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in adj[u]:
                if not seen[v]:
                    seen[v] = True
                    stack.append(v)
        groups.append(sorted(comp))
    return groups


def format_fragments(fragments):
    """Format zero-based fragment lists as a compact 1-based string, e.g. '1-3; 4-6'."""
    parts = []
    for group in fragments:
        if not group:
            continue
        nums = sorted(set(group))
        ranges = []
        start = prev = nums[0]
        for idx in nums[1:]:
            if idx == prev + 1:
                prev = idx
            else:
                ranges.append(
                    f"{start + 1}-{prev + 1}" if prev > start else f"{start + 1}"
                )
                start = prev = idx
        ranges.append(f"{start + 1}-{prev + 1}" if prev > start else f"{start + 1}")
        parts.append(",".join(ranges))
    return "; ".join(parts)


def parse_fragments(text, n_atoms):
    """Parse a 1-based fragment specification like '1-3; 4-6' into 0-based lists."""
    if not isinstance(text, str) or not text.strip():
        raise ValueError("Fragment specification is empty.")
    groups = []
    used = set()
    for raw_part in text.split(";"):
        part = raw_part.strip()
        if not part:
            continue
        group = []
        for token in part.split(","):
            tok = token.strip()
            if not tok:
                continue
            if "-" in tok:
                pieces = tok.split("-")
                if len(pieces) != 2:
                    raise ValueError(f"Invalid atom range '{tok}'.")
                a, b = int(pieces[0]), int(pieces[1])
                if a < 1 or b < a or b > n_atoms:
                    raise ValueError(f"Atom range '{tok}' is outside 1..{n_atoms}.")
                indices = list(range(a - 1, b))
            else:
                a = int(tok)
                if a < 1 or a > n_atoms:
                    raise ValueError(f"Atom index {a} is outside 1..{n_atoms}.")
                indices = [a - 1]
            for idx in indices:
                if idx in used:
                    raise ValueError(
                        f"Atom {idx + 1} appears in more than one fragment."
                    )
                used.add(idx)
                group.append(idx)
        if group:
            groups.append(sorted(group))
    if not groups:
        raise ValueError("At least one fragment is required.")
    return groups


def evaluate_points(wfn, points, fragments, chunk=_CHUNK, cancelled=None):
    """Evaluate (rho, dg_inter, dg_intra, dg_total, sign_lambda2_rho, atom_inter_sum).

    *fragments* is a list of lists of 0-based atom indices.
    atom_inter_sum has shape (n_atoms,) and sums each atom's contribution to
    dg_inter over *points* (multiply by dV to get the integrated atomic contribution).
    Returns None if *cancelled* returns True during evaluation.
    """
    pts = np.asarray(points, dtype=float).reshape(-1, 3)
    n = len(pts)
    n_atoms = len(wfn.symbols)
    rho_out = np.empty(n, dtype=float)
    dgi_out = np.empty(n, dtype=float)
    dgia_out = np.empty(n, dtype=float)
    dgt_out = np.empty(n, dtype=float)
    sl2_out = np.empty(n, dtype=float)
    atom_sum = np.zeros(n_atoms, dtype=float)

    for start in range(0, n, chunk):
        if cancelled is not None and cancelled():
            return None
        end = min(start + chunk, n)
        sub = pts[start:end]
        rho, grad, hessian, _ = wfn.derivatives(sub)
        weights, grad_weights = hirshfeld_weights(wfn, sub)
        # Hirshfeld atomic density gradient: grad(w_i * rho) = w_i * grad(rho) + rho * grad(w_i)
        grad_h = (
            weights[:, :, None] * grad[:, None, :] + rho[:, None, None] * grad_weights
        )  # (M, n_atoms, 3)

        grad_norm = np.linalg.norm(grad, axis=1)
        g_igm_vec = np.abs(grad_h).sum(axis=1)  # (M, 3)
        g_igm = np.linalg.norm(g_igm_vec, axis=1)
        dg_total = np.maximum(g_igm - grad_norm, 0.0)

        valid = rho > _MIN_RHO
        if len(fragments) >= 2:
            frag_grads = np.stack(
                [grad_h[:, grp, :].sum(axis=1) for grp in fragments], axis=1
            )  # (M, n_frag, 3)
            g_inter_vec = np.abs(frag_grads).sum(axis=1)  # (M, 3)
            g_inter = np.linalg.norm(g_inter_vec, axis=1)
            frag_sum_norm = np.linalg.norm(frag_grads.sum(axis=1), axis=1)
            dg_inter = np.maximum(g_inter - frag_sum_norm, 0.0)
            dg_inter_valid = np.where(valid, dg_inter, 0.0)
            # Atomic contribution to dg_inter: weight each atom by its share of
            # the fragment gradient magnitude along the inter-fragment direction.
            abs_atom_norm = np.linalg.norm(grad_h, axis=2)  # (M, n_atoms)
            frag_mags = np.linalg.norm(frag_grads, axis=2)  # (M, n_frag)
            total_fmag = frag_mags.sum(axis=1)
            safe_fmag = np.where(total_fmag > 1e-30, total_fmag, 1.0)
            for f_idx, grp in enumerate(fragments):
                grp_share = abs_atom_norm[:, grp]
                denom = grp_share.sum(axis=1, keepdims=True)
                frac = np.where(
                    denom > 1e-30, grp_share / np.where(denom > 1e-30, denom, 1.0), 0.0
                )
                f_weight = np.where(
                    total_fmag > 1e-30, frag_mags[:, f_idx] / safe_fmag, 0.0
                )
                atom_sum[grp] += (
                    dg_inter_valid[:, None] * f_weight[:, None] * frac
                ).sum(axis=0)
        else:
            dg_inter = np.zeros(len(rho), dtype=float)
            dg_inter_valid = dg_inter

        dg_intra = np.maximum(dg_total - dg_inter, 0.0)
        eigvals = np.linalg.eigvalsh(hessian)
        lam2 = eigvals[:, 1]
        sign = np.where(lam2 < 0.0, -1.0, np.where(lam2 > 0.0, 1.0, 0.0))
        sl2 = np.where(valid, sign * rho, 0.0)

        rho_out[start:end] = rho
        dgi_out[start:end] = dg_inter_valid
        dgia_out[start:end] = np.where(valid, dg_intra, 0.0)
        dgt_out[start:end] = np.where(valid, dg_total, 0.0)
        sl2_out[start:end] = sl2

    return rho_out, dgi_out, dgia_out, dgt_out, sl2_out, atom_sum


def grid_axes(wfn, spacing=0.20, margin=3.0):
    if spacing <= 0:
        raise ValueError("Grid spacing must be positive.")
    if margin < 0:
        raise ValueError("Grid margin must be non-negative.")
    if len(wfn.coords) == 0:
        raise ValueError("Wavefunction has no atoms.")
    lo = wfn.coords.min(axis=0) - margin
    hi = wfn.coords.max(axis=0) + margin
    counts = np.maximum(np.ceil((hi - lo) / spacing).astype(int) + 1, 2)
    return [lo[i] + spacing * np.arange(counts[i]) for i in range(3)]


def compute_grid(
    wfn, fragments, spacing=0.20, margin=3.0, progress=None, cancelled=None
):
    """Evaluate IGMH fields on a regular 3D Cartesian grid covering *wfn*."""
    xs, ys, zs = grid_axes(wfn, spacing=spacing, margin=margin)
    nx, ny, nz = len(xs), len(ys), len(zs)
    yy, zz = np.meshgrid(ys, zs, indexing="ij")
    yz = np.column_stack([yy.ravel(), zz.ravel()])
    plane_n = len(yz)

    def eval_slab(ix):
        if cancelled is not None and cancelled():
            return None
        pts = np.empty((plane_n, 3), dtype=float)
        pts[:, 0] = xs[ix]
        pts[:, 1:] = yz
        result = evaluate_points(wfn, pts, fragments, cancelled=cancelled)
        if result is None:
            return None
        rho, dgi, dgia, dgt, sl2, asum = result
        return (
            ix,
            rho.reshape(ny, nz),
            dgi.reshape(ny, nz),
            dgia.reshape(ny, nz),
            dgt.reshape(ny, nz),
            sl2.reshape(ny, nz),
            asum,
        )

    rho_grid = np.empty((nx, ny, nz), dtype=float)
    dgi_grid = np.empty((nx, ny, nz), dtype=float)
    dgia_grid = np.empty((nx, ny, nz), dtype=float)
    dgt_grid = np.empty((nx, ny, nz), dtype=float)
    sl2_grid = np.empty((nx, ny, nz), dtype=float)
    atom_total = np.zeros(len(wfn.symbols), dtype=float)

    if progress is not None:
        progress("Evaluating IGMH grid...", 0.0)

    done = 0
    with ThreadPoolExecutor(max_workers=_THREADS) as pool:
        futures = [pool.submit(eval_slab, ix) for ix in range(nx)]
        for fut in futures:
            if cancelled is not None and cancelled():
                for pending in futures:
                    pending.cancel()
                return None
            res = fut.result()
            if res is None:
                for pending in futures:
                    pending.cancel()
                return None
            ix, r_s, i_s, ia_s, t_s, s_s, asum = res
            rho_grid[ix] = r_s
            dgi_grid[ix] = i_s
            dgia_grid[ix] = ia_s
            dgt_grid[ix] = t_s
            sl2_grid[ix] = s_s
            atom_total += asum
            done += 1
            if progress is not None:
                progress("Evaluating IGMH grid...", done / nx)

    dv = float(spacing) ** 3
    origin = np.array([xs[0], ys[0], zs[0]], dtype=float)
    return IgmhGrid(
        origin=origin,
        spacing=float(spacing),
        fragments=[list(g) for g in fragments],
        rho=rho_grid,
        dg_inter=dgi_grid,
        dg_intra=dgia_grid,
        dg_total=dgt_grid,
        sign_lambda2_rho=sl2_grid,
        atom_dg_inter=atom_total * dv,
    )


def field_array(grid, quantity="dg_inter"):
    if quantity == "dg_inter":
        return grid.dg_inter
    if quantity == "dg_intra":
        return grid.dg_intra
    if quantity == "dg_total":
        return grid.dg_total
    if quantity == "sign_lambda2_rho":
        return grid.sign_lambda2_rho
    raise ValueError(f"Unknown IGMH quantity: {quantity}")


def cache_key(path, fragments, spacing, margin, version=PLUGIN_VERSION):
    """Return a deterministic SHA-256 cache key for a file and calculation settings."""
    hasher = hashlib.sha256()
    with open(path, "rb") as handle:
        while True:
            block = handle.read(65536)
            if not block:
                break
            hasher.update(block)
    meta = {
        "fragments": [sorted(int(i) for i in g) for g in fragments],
        "spacing": round(float(spacing), 6),
        "margin": round(float(margin), 6),
        "version": str(version),
    }
    hasher.update(json.dumps(meta, sort_keys=True, separators=(",", ":")).encode())
    return hasher.hexdigest()


def save_cache(grid, key, cache_dir=None):
    """Persist *grid* to *cache_dir*/<key>.npz atomically."""
    if not key:
        return None
    base_dir = CACHE_DIR if cache_dir is None else cache_dir
    target = os.path.join(base_dir, f"{key}.npz")
    tmp = os.path.join(base_dir, f".{key}.{os.getpid()}.tmp.npz")
    try:
        os.makedirs(base_dir, exist_ok=True)
        np.savez_compressed(
            tmp,
            origin=np.asarray(grid.origin, dtype=float),
            spacing=np.array(float(grid.spacing), dtype=float),
            fragments_json=np.array(json.dumps(grid.fragments)),
            rho=np.asarray(grid.rho, dtype=float),
            dg_inter=np.asarray(grid.dg_inter, dtype=float),
            dg_intra=np.asarray(grid.dg_intra, dtype=float),
            dg_total=np.asarray(grid.dg_total, dtype=float),
            sign_lambda2_rho=np.asarray(grid.sign_lambda2_rho, dtype=float),
            atom_dg_inter=np.asarray(grid.atom_dg_inter, dtype=float),
            version=np.array(str(grid.version)),
        )
        os.replace(tmp, target)
        return target
    except OSError as exc:
        _LOG.warning("IGMH Analyzer: saving grid cache failed: %s", exc)
        try:
            if os.path.exists(tmp):
                os.remove(tmp)
        except OSError:
            pass
        return None


def load_cache(key, cache_dir=None, version=PLUGIN_VERSION):
    """Load a cached IgmhGrid for *key* from *cache_dir*, or return None on miss."""
    if not key:
        return None
    base_dir = CACHE_DIR if cache_dir is None else cache_dir
    target = os.path.join(base_dir, f"{key}.npz")
    if not os.path.isfile(target):
        return None
    try:
        with np.load(target, allow_pickle=False) as data:
            cached_ver = str(data["version"].item())
            if cached_ver != str(version):
                return None
            fragments = json.loads(str(data["fragments_json"].item()))
            return IgmhGrid(
                origin=np.array(data["origin"], dtype=float),
                spacing=float(data["spacing"].item()),
                fragments=[[int(i) for i in g] for g in fragments],
                rho=np.array(data["rho"], dtype=float),
                dg_inter=np.array(data["dg_inter"], dtype=float),
                dg_intra=np.array(data["dg_intra"], dtype=float),
                dg_total=np.array(data["dg_total"], dtype=float),
                sign_lambda2_rho=np.array(data["sign_lambda2_rho"], dtype=float),
                atom_dg_inter=np.array(data["atom_dg_inter"], dtype=float),
                version=cached_ver,
            )
    except (OSError, ValueError, KeyError, EOFError, json.JSONDecodeError) as exc:
        _LOG.warning("IGMH Analyzer: loading grid cache failed: %s", exc)
        return None


def write_cube(path, wfn, grid, quantity="dg_inter"):
    """Write a 3D IGMH field from *grid* in standard Gaussian .cube format (Bohr)."""
    arr = field_array(grid, quantity)
    nx, ny, nz = arr.shape
    ox, oy, oz = (float(v) for v in grid.origin)
    step = float(grid.spacing)
    n_atoms = len(wfn.symbols)

    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(f"IGMH Analyzer v{PLUGIN_VERSION} ({quantity})\n")
        handle.write("Outer loop: X, middle loop: Y, inner loop: Z (bohr)\n")
        handle.write(f"{n_atoms:5d}{ox:12.6f}{oy:12.6f}{oz:12.6f}\n")
        handle.write(f"{nx:5d}{step:12.6f}{0.0:12.6f}{0.0:12.6f}\n")
        handle.write(f"{ny:5d}{0.0:12.6f}{step:12.6f}{0.0:12.6f}\n")
        handle.write(f"{nz:5d}{0.0:12.6f}{0.0:12.6f}{step:12.6f}\n")
        for sym, charge, coord in zip(wfn.symbols, wfn.charges, wfn.coords):
            z = atomic_number(sym, charge)
            x, y, zc = (float(c) for c in coord)
            handle.write(f"{z:5d}{float(charge):12.6f}{x:12.6f}{y:12.6f}{zc:12.6f}\n")
        for ix in range(nx):
            for iy in range(ny):
                row = arr[ix, iy]
                for start in range(0, nz, 6):
                    chunk = row[start : start + 6]
                    handle.write("".join(f"{val:13.5E}" for val in chunk) + "\n")


def scatter_data(grid, quantity="dg_inter", x_range=(-0.05, 0.05), y_max=0.10):
    x_lo, x_hi = sorted((float(x_range[0]), float(x_range[1])))
    x = grid.sign_lambda2_rho.ravel()
    y = field_array(grid, quantity).ravel()
    mask = (x >= x_lo) & (x <= x_hi) & (y > 0.0) & (y <= float(y_max))
    return x[mask], y[mask]


def isosurface_mesh(grid, quantity="dg_inter", isovalue=0.005, smooth=True):
    """Build a PyVista PolyData delta-g isosurface colored by sign(lambda2)*rho (Angstrom)."""
    import pyvista as pv

    arr = field_array(grid, quantity)
    vol = pv.ImageData(
        dimensions=grid.shape,
        spacing=(grid.spacing * BOHR_TO_ANGSTROM,) * 3,
        origin=tuple(grid.origin * BOHR_TO_ANGSTROM),
    )
    vol.point_data["dg"] = arr.ravel(order="F")
    vol.point_data["sign_lambda2_rho"] = grid.sign_lambda2_rho.ravel(order="F")
    surf = vol.contour([float(isovalue)], scalars="dg")
    if surf.n_points == 0 or surf.n_cells == 0:
        return None
    if smooth:
        surf = surf.smooth(n_iter=15, relaxation_factor=0.1)
    return surf
