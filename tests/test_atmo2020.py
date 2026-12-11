#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Offline tests for the ATMO 2020 (Phillips et al. 2020) substellar tracks.

The raw-track tests use the small fixture in tests/atmo2020_fixture/ (3 masses, CEQ and
NEQ_weak, copied unchanged from ATMO_2020_models.tar.gz). The grid tests use the built-in
matrix ysoisochrone/data/ATMO2020_AgeMassGrid_YSO_builtin_matrix.mat.
"""
import os
import shutil

import numpy as np
import pandas as pd
import pytest

from ysoisochrone import bayesian, registry, utils
from ysoisochrone.isochrone import Isochrone

FIXTURE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'atmo2020_fixture')
FIXTURE_MASSES = (0.01, 0.025, 0.05)


# --- registry ------------------------------------------------------------------------------

@pytest.mark.parametrize('name', ['ATMO2020', 'atmo2020', 'atmo', 'atmo_2020', 'Phillips2020'])
def test_atmo2020_name_resolution(name):
    assert registry.normalize_track_name(name) == 'atmo2020'


def test_registry_aliases_unique():
    """No alias may map to two canonical tracks."""
    seen = {}
    for canonical, aliases in registry.TRACK_ALIASES.items():
        for a in set(aliases) | {canonical}:
            assert seen.setdefault(a, canonical) == canonical, f'{a} used by {seen[a]} and {canonical}'


# --- raw-track readers ---------------------------------------------------------------------

def test_read_atmo2020_file_format():
    d = utils.read_atmo2020_file(FIXTURE)
    assert d.shape[1] == 4
    assert np.allclose(np.unique(d[:, 0]), FIXTURE_MASSES)
    assert np.isclose(d[:, 1].min(), 6.0) and np.isclose(d[:, 1].max(), 10.0)   # log10(age/yr)
    assert 190 < d[:, 2].min() and d[:, 2].max() < 3100                          # Teff [K]
    assert np.all(d[:, 3] < 0)                                                   # log L/Lsun
    # sorted by mass, then age
    assert np.all(np.diff(d[:, 0]) >= 0)


def test_chemistry_does_not_change_teff_l():
    """Only magnitudes differ between CEQ and NEQ; one Teff-L grid is enough."""
    assert np.allclose(utils.read_atmo2020_file(FIXTURE, 'CEQ'),
                       utils.read_atmo2020_file(FIXTURE, 'NEQ_weak'))


def test_bad_chemistry():
    with pytest.raises(ValueError):
        utils.read_atmo2020_file(FIXTURE, 'NEQ')


def test_missing_tracks(tmp_path):
    with pytest.raises(FileNotFoundError):
        utils.read_atmo2020_file(str(tmp_path))


def test_flat_folder_layout(tmp_path):
    """A flat folder of *_ATMO_CEQ_vega.txt files is accepted too."""
    src = os.path.join(FIXTURE, 'evolutionary_tracks', 'ATMO_CEQ', 'MKO_WISE_IRAC')
    for f in os.listdir(src):
        shutil.copy(os.path.join(src, f), tmp_path)
    assert np.allclose(utils.read_atmo2020_file(str(tmp_path)), utils.read_atmo2020_file(FIXTURE))


# --- building the grid ---------------------------------------------------------------------

def test_prepare_atmo2020_tracks_offline(tmp_path, monkeypatch):
    """prepare_atmo2020_tracks builds a matrix from tracks already in <data_dir>/ATMO2020/."""
    shutil.copytree(FIXTURE, tmp_path / 'ATMO2020')

    def no_download(*args, **kwargs):
        raise AssertionError('should not download when the tracks are present')
    monkeypatch.setattr(utils, 'download_atmo2020_tracks', no_download)

    iso = Isochrone(data_dir=str(tmp_path))
    iso.set_tracks('ATMO2020')
    assert os.path.exists(tmp_path / 'ATMO2020_AgeMassGrid_YSO_matrix.mat')
    assert iso.track_type == 'atmo2020'
    assert np.isclose(iso.masses.min(), 0.01) and iso.masses.max() < 0.051
    assert iso.logtlogl.shape == (iso.log_age.size, iso.masses.size, 2)


# --- the built-in grid ---------------------------------------------------------------------

@pytest.fixture(scope='module')
def atmo_builtin():
    iso = Isochrone()
    iso.set_tracks('ATMO2020')
    return iso


def test_builtin_grid_layout(atmo_builtin):
    m, a, g = atmo_builtin.masses, atmo_builtin.log_age, atmo_builtin.logtlogl
    assert atmo_builtin.track_type == 'atmo2020'
    assert g.shape == (len(a), len(m), 2)
    assert np.isclose(a.min(), 6.0) and np.isclose(a.max(), 9.0)   # 1 Myr - 1 Gyr
    assert np.isclose(m.min(), 0.0005) and m.max() < 0.076
    # only the overshoot column above 0.075 Msun may be empty
    assert np.isfinite(g[..., 0]).any(axis=0).sum() >= len(m) - 1
    assert np.isnan(g[..., 0]).mean() < 0.05


def test_builtin_grid_reproduces_raw_tracks(atmo_builtin):
    m, a, g = atmo_builtin.masses, atmo_builtin.log_age, atmo_builtin.logtlogl
    raw = utils.read_atmo2020_file(FIXTURE)
    worst_t, worst_l = 0.0, 0.0
    for mass in FIXTURE_MASSES:
        j = np.argmin(np.abs(m - mass))
        assert np.isclose(m[j], mass, rtol=0.025)
        sel = np.isclose(raw[:, 0], mass) & (raw[:, 1] <= a.max())
        # compare at the nearest grid mass column; correct for the small mass offset by
        # requiring agreement within a tolerance that covers it
        lt = np.interp(raw[sel, 1], a, g[:, j, 0])
        ll = np.interp(raw[sel, 1], a, g[:, j, 1])
        ok = np.isfinite(lt) & np.isfinite(ll)
        worst_t = max(worst_t, np.max(np.abs(lt[ok] - np.log10(raw[sel, 2][ok]))))
        worst_l = max(worst_l, np.max(np.abs(ll[ok] - raw[sel, 3][ok])))
    assert worst_t < 0.01
    assert worst_l < 0.05


def test_example_brown_dwarf_mass_age():
    """Made-up young brown dwarf (example_BD_2 in tutorial 5): Teff 2700 +- 100 K,
    log L = -2.30 +- 0.2 -> ~0.025 Msun at a few Myr."""
    from ysoisochrone import bayesian
    lum = 10 ** -2.30
    df = pd.DataFrame({'Source': ['example_BD_2'], 'Teff[K]': [2700.0], 'e_Teff[K]': [100.0],
                       'Luminosity[Lsun]': [lum], 'e_Luminosity[Lsun]': [lum * np.log(10) * 0.2]})
    res = bayesian.derive_stellar_mass_age(df, model='ATMO2020')
    best_log_mass, best_log_age = res[0][0][0], res[1][0][0]   # rows are [best, lower, upper]
    assert 0.020 < 10 ** best_log_mass < 0.032
    assert 6.5 < best_log_age < 7.9


def test_grid_source_phrase_customize(tmp_path):
    """A 'customize' grid is reported as user-specified, not as built-in."""
    iso = Isochrone()
    iso.set_tracks('ATMO2020')
    assert iso.grid_source_phrase() == 'using the built-in isochrones'
    mat = tmp_path / 'grid.mat'
    utils.save_as_mat(iso.masses, iso.log_age, iso.logtlogl, str(mat))
    iso.set_tracks('customize', load_file=str(mat))
    assert iso.grid_source_phrase() == 'using a user-specified isochrone matrix'


def test_other_tracks_unchanged():
    iso = Isochrone()
    iso.set_tracks('Baraffe2015')
    assert iso.track_type == 'baraffe2015'
    assert iso.masses.max() > 1.0


# --- Baraffe_n_ATMO2020 combined model (v1.3.0) ----------------------------------------------

def test_hybrid_track_selection():
    from ysoisochrone import registry
    # ATMO 2020 below 2000 K, Baraffe 2015 from 2000 K
    assert registry.hybrid_track('Baraffe_n_ATMO2020', 1900.0) == 'atmo2020'
    assert registry.hybrid_track('Baraffe_n_ATMO2020', 1999.9) == 'atmo2020'
    assert registry.hybrid_track('Baraffe_n_ATMO2020', 2000.0) == 'baraffe2015_atmo2020'
    assert registry.hybrid_track('baraffe_n_atmo', 2100.0) == 'baraffe2015_atmo2020'
    # the default model keeps its rule: Feiden only above 3900 K, NaN goes to Baraffe
    assert registry.hybrid_track('Baraffe_n_Feiden', 3900.0) == 'baraffe2015'
    assert registry.hybrid_track('Baraffe_n_Feiden', 3900.1) == 'feiden2016'
    assert registry.hybrid_track('Baraffe_n_Feiden', np.nan) == 'baraffe2015'
    # single models are not combined models
    assert registry.hybrid_track('Baraffe2015', 1900.0) is None
    assert registry.hybrid_track('ATMO2020', 1900.0) is None


def test_baraffe_n_atmo2020_uses_one_model_per_target(tmp_path):
    """A 1900 K target gets exactly the ATMO2020 result; a 2100 K target exactly the result on the
    Baraffe2015 grid extended with ATMO2020 below 0.01 Msun."""
    lum = np.array([10**-3.6, 10**-3.4])
    df = pd.DataFrame({'Source': ['cool_1900K', 'warm_2100K'], 'Teff[K]': [1900.0, 2100.0],
                       'e_Teff[K]': [100.0, 100.0], 'Luminosity[Lsun]': lum,
                       'e_Luminosity[Lsun]': lum * np.log(10) * 0.2})
    m_c, a_c, *_ = bayesian.derive_stellar_mass_age(df, model='Baraffe_n_ATMO2020')
    m_a, a_a, *_ = bayesian.derive_stellar_mass_age(df.iloc[[0]], model='ATMO2020')
    iso_b = Isochrone()
    iso_b.set_tracks('baraffe2015_atmo2020')
    hot_grid = os.path.join(str(tmp_path), 'hot.mat')
    utils.save_as_mat(iso_b.masses, iso_b.log_age, iso_b.logtlogl, hot_grid)
    m_b, a_b, *_ = bayesian.derive_stellar_mass_age(df.iloc[[1]], model='customize', isochrone_mat_file=hot_grid)
    assert np.allclose(m_c[0], m_a[0]) and np.allclose(a_c[0], a_a[0])
    assert np.allclose(m_c[1], m_b[0]) and np.allclose(a_c[1], a_b[0])


def test_baraffe_n_atmo2020_other_entry_points():
    lum = np.array([10**-3.6, 10**-3.4])
    df = pd.DataFrame({'Source': ['cool_1900K', 'warm_2100K'], 'Teff[K]': [1900.0, 2100.0],
                       'e_Teff[K]': [100.0, 100.0], 'Luminosity[Lsun]': lum,
                       'e_Luminosity[Lsun]': lum * np.log(10) * 0.2})
    res = bayesian.derive_stellar_mass_assuming_age(df, assumed_age=30e6, model='Baraffe_n_ATMO2020')
    res_a = bayesian.derive_stellar_mass_assuming_age(df.iloc[[0]], assumed_age=30e6, model='ATMO2020')
    assert np.allclose(np.asarray(res[0])[0], np.asarray(res_a[0])[0])
    out = bayesian.derive_stellar_mass_age_closest_track(df, model='Baraffe_n_ATMO2020')
    assert np.all(np.isfinite(np.asarray(out[0], dtype=float)))


def test_baraffe2015_atmo2020_grid():
    """BHAC15 unchanged from 0.01 Msun up; ATMO 2020 below, on the same 0.01 dex mass steps."""
    hot = Isochrone()
    hot.set_tracks('baraffe2015_atmo2020')
    bhac = Isochrone()
    bhac.set_tracks('baraffe2015')
    atmo = Isochrone()
    atmo.set_tracks('atmo2020')

    n_low = hot.masses.size - bhac.masses.size
    assert n_low > 0 and hot.masses[0] >= atmo.masses[0] * (1 - 1e-9) and hot.masses[0] < 0.00052
    assert np.allclose(np.diff(np.log10(hot.masses)), 0.01)
    assert np.array_equal(hot.log_age, bhac.log_age)
    assert np.allclose(hot.masses[n_low:], bhac.masses)
    assert np.array_equal(hot.logtlogl[:, n_low:], bhac.logtlogl, equal_nan=True)
    assert np.all(hot.masses[:n_low] < 0.01)

    # below 0.01 Msun the values follow ATMO 2020 (nodes 0.003 dex apart in mass)
    i = np.argmin(np.abs(hot.log_age - np.log10(5e6)))
    ia = np.argmin(np.abs(atmo.log_age - np.log10(5e6)))
    j = np.argmin(np.abs(hot.masses - 0.005))
    ja = np.argmin(np.abs(atmo.masses - 0.005))
    assert abs(hot.logtlogl[i, j, 0] - atmo.logtlogl[ia, ja, 0]) < 0.01

    # the BHAC15 node at log age 5.999 (1 Myr) is filled from ATMO's first age; younger ages are not
    i1 = np.argmin(np.abs(hot.log_age - 6.0))
    assert np.all(np.isfinite(hot.logtlogl[i1, :n_low, 0]))
    assert np.all(np.isnan(hot.logtlogl[0, :n_low, 0]))
