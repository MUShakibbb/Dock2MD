"""
test_parameterization_backend.py

Unit-level tests for the typed handoff objects (DD-063E, revised by
DD-064A implementation evidence): no real AmberTools/ParmEd execution
here -- see tests/integration/test_gaff2_backend.py and
tests/integration/test_amber_to_gromacs_exporter.py for that.
"""

from __future__ import annotations

import dataclasses
from pathlib import Path

import pytest

from dock2md.parameterization_backend import (
    GromacsLigandTopology,
    NativeLigandParameters,
    ParameterSource,
)


def _native_params(**overrides) -> NativeLigandParameters:
    fields = dict(
        backend_identity="gaff2",
        backend_tool_version="24.8",
        force_field_family="GAFF2",
        force_field_version="2.2.20 (March 2021)",
        charge_method="AM1-BCC",
        atom_typing_method="GAFF2",
        source=ParameterSource.GENERATED,
        topology_path=Path("ligand.prmtop"),
        coordinate_path=Path("ligand.inpcrd"),
        parameter_quality_notes=(),
        backend_run_diagnostics="Errors=0; Warnings=0; Notes=0",
        net_charge=0.0,
    )
    fields.update(overrides)
    return NativeLigandParameters(**fields)


def test_native_ligand_parameters_constructs_with_all_fields():
    params = _native_params()
    assert params.backend_identity == "gaff2"
    assert params.source is ParameterSource.GENERATED


def test_native_ligand_parameters_is_frozen():
    params = _native_params()
    with pytest.raises(dataclasses.FrozenInstanceError):
        params.backend_identity = "openff"  # type: ignore[misc]


def test_native_ligand_parameters_has_no_optional_provenance_fields():
    """
    DD-063B Invariant 3 / DD-064A: every provenance field is a required
    constructor argument -- omitting one must fail construction, not
    silently default to None. This is the structural enforcement the
    DD-058F1 `dock2md_version` gap (a real field left unpopulated at
    three call sites) is meant to prevent from recurring here.
    """

    provenance_fields = (
        "backend_identity", "backend_tool_version", "force_field_family",
        "force_field_version", "charge_method", "atom_typing_method",
        "source", "backend_run_diagnostics",
    )
    for field in dataclasses.fields(NativeLigandParameters):
        if field.name in provenance_fields:
            assert field.default is dataclasses.MISSING, (
                f"'{field.name}' must not have a default -- provenance is "
                "mandatory, not optional (DD-063B Invariant 3)."
            )


def test_native_ligand_parameters_unknown_is_a_real_string_not_omission():
    """
    A backend that genuinely cannot determine a value records the
    literal string "unknown", per DD-064A's success criteria -- never
    omits the field.
    """

    params = _native_params(backend_tool_version="unknown")
    assert params.backend_tool_version == "unknown"


def test_gromacs_ligand_topology_nests_native_parameters_not_flattened():
    native = _native_params()
    topology = GromacsLigandTopology(
        itp_path=Path("ligand.itp"),
        coordinate_path=Path("ligand.gro"),
        exporter_identity="amber_to_gromacs",
        exporter_tool_identity="ParmEd",
        exporter_tool_version="4.3.1",
        native_parameters=native,
    )
    assert topology.native_parameters is native
    assert topology.native_parameters.backend_identity == "gaff2"


def test_gromacs_ligand_topology_is_frozen():
    native = _native_params()
    topology = GromacsLigandTopology(
        itp_path=Path("ligand.itp"),
        coordinate_path=Path("ligand.gro"),
        exporter_identity="amber_to_gromacs",
        exporter_tool_identity="ParmEd",
        exporter_tool_version="4.3.1",
        native_parameters=native,
    )
    with pytest.raises(dataclasses.FrozenInstanceError):
        topology.itp_path = Path("other.itp")  # type: ignore[misc]
