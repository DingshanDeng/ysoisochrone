#!/usr/bin/env python
# -*- coding: utf-8 -*-
# author: Dingshan Deng @ SETI Institute
# contact: ddeng@seti.org
# created: 01/13/2026

from __future__ import annotations

# Canonical -> aliases accepted from user
TRACK_ALIASES: dict[str, list[str]] = {
    "baraffe2015": ["baraffe2015", "baraffe"],
    "feiden2016": ["feiden2016", "feiden2016_nob", "feiden2016_nonmagnetic", "feiden"],
    "feiden2016_magnetic": ["feiden2016_b", "feiden2016_magnetic", "feiden_magnetic", "feiden_b"],
    "parsec_v2p0": ["parsec", "parsec_v2p0", "parsecv2p0", "parsec_v2.0", "parsec2.0"],
    "parsec_v2p0_2022": ["parsec_v2p0_2022", "parsecv2p0_2022", "parsec_v2.0_2022", "parsec2022", "parsec_2022"],
    "parsec_v1p2": ["parsec_v1p2", "parsecv1p2", "parsec_v1.2", "parsec1.2"],
    "mist_v1p2": ["mist", "mist_v1p2"],
    "siess2000": ["siess2000", "siess"],
    "spots0000": ["spots0000"],
    "spots0169": ["spots0169"],
    "spots0339": ["spots0339"],
    "spots0508": ["spots0508"],
    "spots0847": ["spots0847"],
    "pisa": ["pisa", "pisa2011"],
    "atmo2020": ["atmo2020", "atmo_2020", "atmo", "phillips2020"],
    "baraffe2015_atmo2020": ["baraffe2015_atmo2020", "baraffe_atmo2020", "baraffe2015_atmo"],
    "customize": ["customize", "custom", "user", "usergrid"],
}

# What you want to show in user-facing error messages
TRACK_DISPLAY: list[str] = [
    "Baraffe2015",
    "Feiden2016",
    "Feiden2016_magnetic",
    "PARSEC_v2p0 (same as 'PARSEC')",
    "PARSEC_v2p0_2022 (discontinued upstream; kept for reproducibility)",
    "PARSEC_v1p2",
    "MIST_v1p2 (same as 'MIST')",
    "siess2000",
    "spots0000",
    "spots0169",
    "spots0339",
    "spots0508",
    "spots0847",
    "pisa",
    "ATMO2020 (substellar, 0.0005-0.075 Msun, ages >= 1 Myr)",
    "Baraffe2015_ATMO2020 (Baraffe2015, extended with ATMO2020 below 0.01 Msun)",
    "customize",
]

# Combined models for the derive_* functions in bayesian.py (not tracks: set_tracks does not take them).
# The observed Teff of each target picks ONE grid for that target. Nothing is blended.
#   - 'cool' grid when Teff is below t_switch, 'hot' grid above it;
#   - hot_includes_switch: whether Teff == t_switch counts as hot.
HYBRID_MODELS: dict[str, dict] = {
    # default model: Baraffe et al. (2015) up to 3900 K, Feiden (2016) above (unchanged since v1.0)
    "baraffe_n_feiden": {
        "aliases": ["baraffe_n_feiden"],
        "t_switch": 3900.0, "cool": "baraffe2015", "hot": "feiden2016", "hot_includes_switch": False,
    },
    # v1.3.0: ATMO 2020 below 2000 K (where its atmospheres are validated); from 2000 K, Baraffe et al. (2015),
    # extended with ATMO 2020 below 0.01 Msun, where BHAC15 has no tracks
    "baraffe_n_atmo2020": {
        "aliases": ["baraffe_n_atmo2020", "baraffe_n_atmo", "atmo2020_n_baraffe", "atmo_n_baraffe"],
        "t_switch": 2000.0, "cool": "atmo2020", "hot": "baraffe2015_atmo2020", "hot_includes_switch": True,
    },
}

HYBRID_DISPLAY: list[str] = [
    "Baraffe_n_Feiden (Baraffe2015 up to 3900 K, Feiden2016 above)",
    "Baraffe_n_ATMO2020 (ATMO2020 below 2000 K; from 2000 K, Baraffe2015 with ATMO2020 below 0.01 Msun)",
]


def normalize_hybrid_name(model) -> str | None:
    """Canonical key of a combined model, or None if `model` is not one."""
    if model is None:
        return None
    m = str(model).strip().lower()
    for canonical, spec in HYBRID_MODELS.items():
        if m == canonical or m in spec["aliases"]:
            return canonical
    return None


def hybrid_track(model, teff) -> str | None:
    """
    For a combined model, the canonical track to use for a target with this observed Teff [K].
    Returns None if `model` is not a combined model.
    A NaN Teff goes to the cool grid (as Baraffe_n_Feiden always did).
    """
    key = normalize_hybrid_name(model)
    if key is None:
        return None
    spec = HYBRID_MODELS[key]
    hot = teff >= spec["t_switch"] if spec["hot_includes_switch"] else teff > spec["t_switch"]
    return spec["hot"] if hot else spec["cool"]


def normalize_track_name(track_type: str) -> str:
    """
    Map a user-provided track_type to a canonical key used internally.
    Raises a single standardized ValueError if unknown.
    """
    if track_type is None:
        raise ValueError(invalid_track_message(track_type))

    t = str(track_type).strip().lower()

    # direct canonical match
    if t in TRACK_ALIASES:
        return t

    # alias match
    for canonical, aliases in TRACK_ALIASES.items():
        if t in aliases:
            return canonical

    raise ValueError(invalid_track_message(track_type))


def invalid_track_message(bad_track) -> str:
    choices = ", ".join([f"'{x}'" for x in TRACK_DISPLAY])
    hybrids = ", ".join([f"'{x}'" for x in HYBRID_DISPLAY])
    return (
        f"Invalid model: {bad_track}. Please choose from {choices}. "
        f"The derive_* functions also accept the combined models {hybrids}. "
        "If you want to use model='customize', provide the absolute path to the "
        "isochrone matrix file via load_file=... (please read the manual/tutorial notebook on how to use this option)."
    )


def list_valid_canonical_tracks() -> list[str]:
    """Canonical keys only (what set_tracks dispatches on)."""
    return list(TRACK_ALIASES.keys())