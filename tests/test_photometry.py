#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Offline tests for the experimental (v1.3.0 beta) photometry grid and CMD plotting.

A synthetic set of tracks is built in tmp_path: Teff, L and two magnitudes are linear in
(mass, log_age), so linear griddata interpolation must reproduce them exactly at the grid nodes.
"""

import matplotlib
matplotlib.use("Agg")  # non-interactive backend for testing
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from ysoisochrone import utils, registry
from ysoisochrone.isochrone import Isochrone
from ysoisochrone.plotting import plot_cm_diagram

BANDS = ['MKO_J', 'MKO_K']


def _mags(mass, log_age):
    """Analytic absolute magnitudes (J, K): fainter and redder at lower mass and older age."""
    j = 12.0 - 60.0 * mass + 1.0 * (log_age - 6.0)
    k = 11.0 - 50.0 * mass + 0.8 * (log_age - 6.0)
    return np.column_stack([j, k])


def _tracks():
    masses = np.array([0.01, 0.02, 0.03, 0.05, 0.07])
    log_ages = np.linspace(6.0, 8.0, 11)
    mm, aa = np.meshgrid(masses, log_ages, indexing='ij')
    mass, log_age = mm.ravel(), aa.ravel()
    teff = 2000.0 + 10000.0 * mass - 100.0 * (log_age - 6.0)
    log_l = -3.0 + 20.0 * mass - 0.5 * (log_age - 6.0)
    data_points = np.column_stack([mass, log_age, teff, log_l])
    return data_points, _mags(mass, log_age)


@pytest.fixture
def synthetic_grid(tmp_path, monkeypatch):
    """Build a logt_logl .mat and a matching photometry .mat in tmp_path."""
    monkeypatch.setattr(plt, "show", lambda *a, **k: None)
    data_points, mags = _tracks()
    masses_i, log_age_i, logtlogl, _, _ = utils.create_meshgrid(data_points, min_age=1.0, max_age=100.0,
                                                                max_mass=0.075)
    mag_grid = utils.create_photometry_grid(data_points[:, 0], data_points[:, 1], mags, masses_i, log_age_i)

    track_file = str(tmp_path / 'synthetic_matrix.mat')
    phot_file = str(tmp_path / 'synthetic_photometry.mat')
    utils.save_as_mat(masses_i, log_age_i, logtlogl, track_file)
    utils.save_photometry_mat(masses_i, log_age_i, mag_grid, BANDS, phot_file, chemistry='test')
    return dict(masses_i=masses_i, log_age_i=log_age_i, mag_grid=mag_grid,
                track_file=track_file, phot_file=phot_file)


def test_photometry_grid_shape_and_values(synthetic_grid):
    g = synthetic_grid
    assert g['mag_grid'].shape == (len(g['log_age_i']), len(g['masses_i']), len(BANDS))

    # interior nodes inside the tracks reproduce the analytic magnitudes
    aa, mm = np.meshgrid(g['log_age_i'], g['masses_i'], indexing='ij')
    inside = (mm >= 0.0101) & (mm <= 0.0699) & (aa >= 6.01) & (aa <= 7.99)
    expected = _mags(mm[inside], aa[inside])
    got = g['mag_grid'][inside]
    assert np.all(np.isfinite(got))
    assert np.max(np.abs(got - expected)) < 0.01


def test_photometry_mat_roundtrip(synthetic_grid):
    phot = utils.load_photometry_mat(synthetic_grid['phot_file'])
    assert phot['bands'] == BANDS
    assert phot['mag_system'] == 'Vega'
    assert phot['chemistry'] == 'test'
    np.testing.assert_allclose(phot['mass'], synthetic_grid['masses_i'])
    np.testing.assert_allclose(phot['log_age'], synthetic_grid['log_age_i'])
    np.testing.assert_allclose(phot['mag_grid'], synthetic_grid['mag_grid'], equal_nan=True)


def test_load_photometry_from_file(synthetic_grid):
    iso = Isochrone()
    iso.set_tracks('customize', load_file=synthetic_grid['track_file'])
    iso.load_photometry(load_file=synthetic_grid['phot_file'])
    assert iso.mag_bands == BANDS
    assert iso.mag_grid.shape == iso.logtlogl.shape[:2] + (len(BANDS),)


def test_load_photometry_requires_tracks():
    with pytest.raises(ValueError, match="set_tracks"):
        Isochrone().load_photometry()


def test_load_photometry_no_builtin_for_track():
    iso = Isochrone()
    iso.set_tracks('baraffe2015')
    assert 'baraffe2015' not in registry.PHOTOMETRY_FILES
    with pytest.raises(ValueError, match="No built-in photometry"):
        iso.load_photometry()


def test_load_photometry_axes_mismatch(synthetic_grid):
    iso = Isochrone()
    iso.set_tracks('baraffe2015')
    with pytest.raises(ValueError, match="does not share the mass/age axes"):
        iso.load_photometry(load_file=synthetic_grid['phot_file'])


def test_apparent_to_absolute_mag():
    # 100 pc -> distance modulus 5
    assert np.isclose(utils.apparent_to_absolute_mag(15.0, dist_pc=100.0), 10.0)
    assert np.isclose(utils.apparent_to_absolute_mag(15.0, dist_mod=5.0, A=0.5), 9.5)
    assert np.isclose(utils.apparent_to_absolute_mag(15.0, A=0.2), 14.8)
    np.testing.assert_allclose(utils.apparent_to_absolute_mag(np.array([10.0, 12.0]), dist_pc=np.array([10.0, 1000.0])),
                               [10.0, 2.0])
    with pytest.raises(ValueError):
        utils.apparent_to_absolute_mag(15.0, dist_pc=100.0, dist_mod=5.0)
    with pytest.raises(ValueError):
        utils.apparent_to_absolute_mag(15.0, dist_pc=-1.0)


def test_plot_cm_diagram(synthetic_grid, monkeypatch):
    monkeypatch.setattr(plt, "savefig", lambda *a, **k: None)
    iso = Isochrone()
    iso.set_tracks('customize', load_file=synthetic_grid['track_file'])
    iso.load_photometry(load_file=synthetic_grid['phot_file'])

    df_phot = pd.DataFrame({
        'Source': ['a', 'b'],
        'MKO_J': [16.0, 17.0], 'e_MKO_J': [0.05, 0.05],
        'MKO_K': [15.2, 16.1], 'e_MKO_K': [0.05, 0.05],
        'dist_pc': [140.0, 140.0], 'e_dist_pc': [5.0, 5.0],
        'A_MKO_K': [0.1, 0.0],
    })
    fig, ax = plt.subplots()
    out = plot_cm_diagram(iso, color=('MKO_J', 'MKO_K'), mag='MKO_K', df_phot=df_phot, ax_set=ax,
                          ages_to_plot=[1e6, 10e6, 1e9], masses_to_plot=[0.001, 0.02, 0.05])
    assert out is ax
    assert ax.yaxis_inverted()
    assert len(ax.lines) >= 4  # 2 isochrones + 2 mass tracks (1 Gyr and 0.001 Msun are skipped)
    plt.close(fig)

    with pytest.raises(ValueError, match="not in the photometry grid"):
        plot_cm_diagram(iso, color=('MKO_H', 'MKO_K'), mag='MKO_K')
