"""Unit tests for IGMH Hirshfeld partitioning, fragment parsing, and 3D/2D fields."""

import os

import numpy as np
import pytest

from igmh_analyzer import igmh, promolecular, settings
from igmh_analyzer.wavefunction import read_wfn

FOLDER = os.path.join(os.path.dirname(__file__), "sample_outputs")


def load(name):
    return read_wfn(os.path.join(FOLDER, name))


def test_hirshfeld_weights_sum_to_one_and_match_finite_differences():
    wfn = load("water_dimer.wfn")
    o_coords = [c for s, c in zip(wfn.symbols, wfn.coords) if s == "O"]
    pt = 0.5 * (o_coords[0] + o_coords[1]) + np.array([0.2, -0.1, 0.15])
    w, gw = promolecular.hirshfeld_weights(wfn, pt[None])
    assert w.sum() == pytest.approx(1.0, abs=1e-12)
    assert np.allclose(gw.sum(axis=1), 0.0, atol=1e-12)

    h = 1e-6
    for axis in range(3):
        step = np.zeros(3)
        step[axis] = h
        wp, _ = promolecular.hirshfeld_weights(wfn, (pt + step)[None])
        wm, _ = promolecular.hirshfeld_weights(wfn, (pt - step)[None])
        fd = (wp[0] - wm[0]) / (2 * h)
        assert gw[0, :, axis] == pytest.approx(fd, abs=1e-7)


def test_auto_fragments_and_parser():
    wfn = load("water_dimer.wfn")
    groups = igmh.auto_fragments(wfn)
    assert len(groups) == 2
    assert sorted(len(g) for g in groups) == [3, 3]
    text = igmh.format_fragments(groups)
    assert igmh.parse_fragments(text, len(wfn.symbols)) == groups

    with pytest.raises(ValueError):
        igmh.parse_fragments("1-3; 3-6", 6)  # overlapping atom 3
    with pytest.raises(ValueError):
        igmh.parse_fragments("1-7", 6)  # out of range


def test_water_dimer_igmh_grid_and_isosurface():
    pytest.importorskip("pyvista")
    wfn = load("water_dimer.wfn")
    groups = igmh.auto_fragments(wfn)
    seen = []
    grid = igmh.compute_grid(
        wfn, groups, spacing=0.30, margin=1.5, progress=lambda m, f: seen.append(f)
    )
    assert grid is not None and seen[-1] == pytest.approx(1.0)
    assert grid.dg_inter.max() > 0.01
    assert np.all(grid.dg_total + 1e-12 >= grid.dg_inter)
    assert grid.atom_dg_percent.sum() == pytest.approx(100.0, abs=1e-6)

    x, y = igmh.scatter_data(grid, "dg_inter", (-0.05, 0.05), y_max=0.20)
    assert len(x) > 0 and ((x < -0.01) & (y > 0.005)).any()

    mesh = igmh.isosurface_mesh(grid, "dg_inter", isovalue=0.005, smooth=True)
    assert mesh is not None and mesh.n_points > 0
    assert "sign_lambda2_rho" in mesh.point_data


def test_settings_sanitize(tmp_path):
    clean = settings.sanitize({"quantity": "bad", "isovalue": -1.0, "opacity": 0.6})
    assert clean["quantity"] == settings.DEFAULTS["quantity"]
    assert clean["isovalue"] == settings.DEFAULTS["isovalue"]
    assert clean["opacity"] == 0.6
    p = tmp_path / "settings.json"
    settings.save_settings(clean, path=str(p))
    assert settings.load_settings(path=str(p)) == clean
