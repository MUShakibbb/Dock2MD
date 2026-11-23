"""
test_solvation.py

Pure-Python coverage for `solvation.resolve_solvation_config` -- no
GROMACS binary needed. Real `gmx editconf`/`solvate`/`genion` behavior
against these resolved values is separately verified in
`tests/integration/test_preparation_engine.py`.
"""

from __future__ import annotations

import pytest

from dock2md.exceptions import PreparationError
from dock2md.solvation import (
    DEFAULT_BOX_DISTANCE_NM,
    DEFAULT_BOX_TYPE,
    DEFAULT_ION_CONCENTRATION_M,
    DEFAULT_ION_NEGATIVE,
    DEFAULT_ION_POSITIVE,
    EDITCONF_DISTANCE_TO_OPENMM_PADDING,
    SolvationConfig,
    resolve_openmm_solvation,
    resolve_solvation_config,
)


# ==========================================================
# Default preservation -- omitting `solvation:` entirely, or any
# individual key, must reproduce today's exact prior hardcoded
# behavior, byte-for-byte.
# ==========================================================


def test_none_resolves_to_documented_defaults():
    config = resolve_solvation_config(None)
    assert config == SolvationConfig(
        box_type=DEFAULT_BOX_TYPE,
        box_distance_nm=DEFAULT_BOX_DISTANCE_NM,
        ion_concentration_m=DEFAULT_ION_CONCENTRATION_M,
        ion_positive=DEFAULT_ION_POSITIVE,
        ion_negative=DEFAULT_ION_NEGATIVE,
    )


def test_empty_dict_resolves_to_documented_defaults():
    assert resolve_solvation_config({}) == resolve_solvation_config(None)


def test_partial_box_section_only_overrides_given_keys():
    config = resolve_solvation_config({"box": {"type": "dodecahedron"}})
    assert config.box_type == "dodecahedron"
    assert config.box_distance_nm == DEFAULT_BOX_DISTANCE_NM  # untouched


def test_partial_ions_section_only_overrides_given_keys():
    config = resolve_solvation_config({"ions": {"concentration_m": 0.15}})
    assert config.ion_concentration_m == 0.15
    assert config.ion_positive == DEFAULT_ION_POSITIVE  # untouched
    assert config.ion_negative == DEFAULT_ION_NEGATIVE  # untouched


# ==========================================================
# User-declared values, transcribed exactly
# ==========================================================


def test_full_declaration_is_transcribed_exactly():
    config = resolve_solvation_config({
        "box": {"type": "octahedron", "distance_nm": 1.5},
        "ions": {"concentration_m": 0.15, "positive": "k", "negative": "cl"},
    })
    assert config == SolvationConfig(
        box_type="octahedron", box_distance_nm=1.5,
        ion_concentration_m=0.15, ion_positive="K", ion_negative="CL",
    )


def test_ion_names_are_case_normalized_to_uppercase():
    config = resolve_solvation_config({"ions": {"positive": "na", "negative": "cl"}})
    assert config.ion_positive == "NA"
    assert config.ion_negative == "CL"


# ==========================================================
# Refusals -- invalid values, never silently coerced
# ==========================================================


def test_unknown_box_type_is_refused():
    with pytest.raises(PreparationError, match="editconf box type"):
        resolve_solvation_config({"box": {"type": "membrane"}})


@pytest.mark.parametrize("distance", [0.0, -0.5])
def test_non_positive_box_distance_is_refused(distance):
    with pytest.raises(PreparationError, match="must be positive"):
        resolve_solvation_config({"box": {"distance_nm": distance}})


def test_negative_ion_concentration_is_refused():
    with pytest.raises(PreparationError, match="must not be negative"):
        resolve_solvation_config({"ions": {"concentration_m": -0.1}})


def test_zero_ion_concentration_is_accepted():
    """Zero is a real, valid concentration (neutralize-only, today's default) -- not refused."""

    config = resolve_solvation_config({"ions": {"concentration_m": 0.0}})
    assert config.ion_concentration_m == 0.0


def test_empty_positive_ion_name_is_refused():
    with pytest.raises(PreparationError, match="non-empty ion name"):
        resolve_solvation_config({"ions": {"positive": "  "}})


def test_empty_negative_ion_name_is_refused():
    with pytest.raises(PreparationError, match="non-empty ion name"):
        resolve_solvation_config({"ions": {"negative": ""}})


def test_identical_positive_and_negative_ion_is_refused():
    with pytest.raises(PreparationError, match="same ion"):
        resolve_solvation_config({"ions": {"positive": "NA", "negative": "NA"}})


def test_identical_ions_refused_even_after_case_normalization():
    """'na' and 'NA' resolve to the same ion -- the consistency check must run after normalization, not before."""

    with pytest.raises(PreparationError, match="same ion"):
        resolve_solvation_config({"ions": {"positive": "na", "negative": "NA"}})


# ==========================================================
# Real GROMACS box-type enum, confirmed exhaustive
# ==========================================================


@pytest.mark.parametrize("box_type", ["cubic", "dodecahedron", "octahedron", "triclinic"])
def test_every_real_gromacs_box_type_is_accepted(box_type):
    config = resolve_solvation_config({"box": {"type": box_type}})
    assert config.box_type == box_type


# ==========================================================
# F-22 / DD-267: OpenMM realisation of a resolved SolvationConfig
# ==========================================================


def test_openmm_solvation_default_is_neutralize_only_cubic():
    """F-22: md_standard's documented default (0.0 M) must reach OpenMM as 0.0, not 0.15."""
    r = resolve_openmm_solvation(resolve_solvation_config(None))
    assert r.ionic_strength_m == 0.0
    assert r.neutralize is True
    assert r.box_shape == "cube"
    assert r.positive_ion == "Na+" and r.negative_ion == "Cl-"
    assert r.padding_nm == pytest.approx(EDITCONF_DISTANCE_TO_OPENMM_PADDING * 1.2)


def test_openmm_padding_is_twice_the_editconf_distance():
    """F-22 / DD-267 (owner decision N1): editconf -d d gives diameter + 2d, so padding = 2d."""
    assert EDITCONF_DISTANCE_TO_OPENMM_PADDING == 2.0
    r = resolve_openmm_solvation(resolve_solvation_config({"box": {"distance_nm": 1.5}}))
    assert r.padding_nm == pytest.approx(3.0)


@pytest.mark.parametrize("box_type,shape", [("cubic", "cube"), ("dodecahedron", "dodecahedron"), ("octahedron", "octahedron")])
def test_openmm_solvation_maps_box_types(box_type, shape):
    r = resolve_openmm_solvation(resolve_solvation_config({"box": {"type": box_type}}))
    assert r.box_shape == shape


@pytest.mark.parametrize("pos,neg,omm_pos,omm_neg", [
    ("NA", "CL", "Na+", "Cl-"), ("K", "CL", "K+", "Cl-"), ("sod", "cla", "Na+", "Cl-"), ("POT", "CL", "K+", "Cl-"),
])
def test_openmm_solvation_maps_ions(pos, neg, omm_pos, omm_neg):
    r = resolve_openmm_solvation(resolve_solvation_config(
        {"ions": {"positive": pos, "negative": neg, "concentration_m": 0.15}},
    ))
    assert (r.positive_ion, r.negative_ion, r.ionic_strength_m) == (omm_pos, omm_neg, 0.15)


def test_openmm_solvation_refuses_triclinic():
    with pytest.raises(PreparationError, match="no OpenMM equivalent"):
        resolve_openmm_solvation(resolve_solvation_config({"box": {"type": "triclinic"}}))


@pytest.mark.parametrize("ions", [{"positive": "LI"}, {"positive": "MG"}, {"negative": "BR"}])
def test_openmm_solvation_refuses_unmapped_ions(ions):
    with pytest.raises(PreparationError, match="not supported with engine: openmm"):
        resolve_openmm_solvation(resolve_solvation_config({"ions": ions}))


def test_openmm_solvation_provenance_states_the_realisation():
    r = resolve_openmm_solvation(resolve_solvation_config(
        {"box": {"type": "octahedron", "distance_nm": 1.0}, "ions": {"concentration_m": 0.1, "positive": "K"}},
    ))
    rec = r.provenance()
    assert rec["openmm_box_shape"] == "octahedron"
    assert rec["openmm_padding_nm"] == pytest.approx(2.0)
    assert rec["openmm_positive_ion"] == "K+"
    assert rec["openmm_negative_ion"] == "Cl-"
    assert rec["openmm_ionic_strength_m"] == 0.1
    assert rec["openmm_neutralize"] is True
