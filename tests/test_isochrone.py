#!/usr/bin/env python
# -*- coding: utf-8 -*-
# author: Dingshan Deng @ SETI Institute
# contact: ddeng@seti.org
# created: 01/14/2025

import os
import pytest
from ysoisochrone.isochrone import Isochrone
from ysoisochrone import registry

@pytest.fixture
def isochrone():
    return Isochrone(data_dir="mock_data")

def test_isochrone_initialization(isochrone):
    assert isochrone.data_dir == "mock_data"
    assert isochrone.log_age is None
    assert isochrone.masses is None
    assert isochrone.logtlogl is None

def test_prepare_baraffe_tracks(isochrone, monkeypatch):
    """Test the prepare_baraffe_tracks method."""
    mock_data_dir = "mock_data"
    mock_input_file = os.path.join(mock_data_dir, "Baraffe2015", "BHAC15_tracks+structure")

    # Mock the os.path.exists to simulate file existence
    def mock_exists(path):
        if path == mock_input_file:
            return True  # Simulate that the input file already exists
        return False

    # Mock utility functions
    def mock_read_baraffe_file(file_path):
        assert file_path == mock_input_file, "Incorrect file path passed to read_baraffe_file."
        return {"data": "mock_data"}

    def mock_create_meshgrid(data):
        assert data == {"data": "mock_data"}, "Incorrect data passed to create_meshgrid_trackwise."
        return [[], [], [], [], []]  # Mocked meshgrid result

    def mock_save_as_mat(masses, log_ages, grid, output_path):
        assert "Baraffe_AgeMassGrid_YSO_matrix.mat" in output_path, "Incorrect output file name."

    # Monkeypatch the utility functions and os.path.exists
    monkeypatch.setattr(os.path, "exists", mock_exists)
    monkeypatch.setattr("ysoisochrone.utils.read_baraffe_file", mock_read_baraffe_file)
    monkeypatch.setattr("ysoisochrone.utils.create_meshgrid_trackwise", mock_create_meshgrid)
    monkeypatch.setattr("ysoisochrone.utils.save_as_mat", mock_save_as_mat)

    # Call the method
    result = isochrone.prepare_baraffe_tracks()
    assert result == 1, "prepare_baraffe_tracks did not return 1."


def test_parsec_v2p0_name_resolution():
    """PARSEC v2.0 aliases resolve to the expected canonical keys (v1.2.0)."""
    assert registry.normalize_track_name("parsec") == "parsec_v2p0"
    assert registry.normalize_track_name("parsec_v2p0") == "parsec_v2p0"
    assert registry.normalize_track_name("parsec_2022") == "parsec_v2p0_2022"
    assert registry.normalize_track_name("parsec_v2.0_2022") == "parsec_v2p0_2022"


def test_parsec_v2p0_builtin_grids_load():
    """Both the default (2025) and the frozen 2022 PARSEC v2.0 built-in grids load offline."""
    iso = Isochrone()
    iso.set_tracks("parsec")
    assert iso.track_type == "parsec_v2p0"
    assert iso.masses is not None and iso.log_age is not None and iso.logtlogl is not None
    assert iso.logtlogl.shape == (iso.log_age.size, iso.masses.size, 2)

    iso2022 = Isochrone()
    iso2022.set_tracks("parsec_v2p0_2022")
    assert iso2022.track_type == "parsec_v2p0_2022"
    assert iso2022.masses is not None and iso2022.log_age is not None and iso2022.logtlogl is not None

    # a user directory cannot rebuild the discontinued 2022 archive
    with pytest.raises(ValueError):
        Isochrone(data_dir="mock_data").load_parsecv2p0_2022_tracks()



def test_create_meshgrid_trackwise_synthetic():
    """Track-wise gridding: same axes as create_meshgrid, exact at track masses, NaN past track ends (v1.3.0)."""
    import numpy as np
    from ysoisochrone import utils

    rows = []
    for m, end in [(0.01, 7.5), (0.02, 8.0), (0.05, 8.5), (0.1, 8.5)]:
        for la in np.arange(5.7, end + 1e-9, 0.05):
            rows.append([m, la, 3000.0 * m**0.2 * (la / 6.0)**-0.5, np.log10(m) - 0.6 * (la - 6.0)])
    data = np.array(rows)

    masses, log_age, grid, mass_grid, age_grid = utils.create_meshgrid_trackwise(data, max_age=300.0)
    masses_ref, log_age_ref, _, _, _ = utils.create_meshgrid(data, max_age=300.0)
    assert np.allclose(masses, masses_ref) and np.allclose(log_age, log_age_ref)
    assert grid.shape == (log_age.size, masses.size, 2)
    assert mass_grid.shape == age_grid.shape == grid.shape[:2]

    # on the 0.1 Msun track the grid follows the track itself
    j = np.argmin(np.abs(masses - 0.1))
    assert np.isclose(masses[j], 0.1)
    inside = log_age <= 8.5
    expected = np.log10(0.1) - 0.6 * (log_age[inside] - 6.0)
    assert np.allclose(grid[inside, j, 1], expected, atol=1e-10)

    # after the 0.01 Msun track ends (log age 7.5) nothing below 0.02 Msun is filled
    old = log_age > 7.55
    low = masses < 0.0199
    assert np.all(np.isnan(grid[np.ix_(old, low)][..., 0]))


def test_builtin_baraffe_grid_smooth_low_mass():
    """The built-in BHAC15 grid has no spikes along the sparse 0.01-0.03 Msun tracks (v1.3.0 rebuild)."""
    import numpy as np

    iso = Isochrone()
    iso.set_tracks("Baraffe2015")
    assert iso.logtlogl.shape == (301, 216, 2)
    for m in [0.012, 0.015, 0.02, 0.025, 0.03]:
        j = np.argmin(np.abs(iso.masses - m))
        for c, tol in [(0, 0.02), (1, 0.05)]:
            x = iso.logtlogl[:, j, c]
            x = x[np.isfinite(x)]
            assert np.max(np.abs(np.diff(x, 2))) < tol, f"spike along {iso.masses[j]:.4f} Msun"
