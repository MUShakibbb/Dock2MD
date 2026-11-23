"""
DD-203: biological-assembly expansion.

Covers the REMARK 350 parse, deterministic chain labelling, explicit
chain subsetting, the refusals, and -- the point of the whole module --
an interfacial-ligand case where a contact exists ONLY after expansion.

Every structure is a small synthetic PDB written per-test. No docking
engine, no MD, no network.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.biological_assembly import (
    expand_biological_assembly,
    parse_assembly_definitions,
    plan_expansion,
)
from dock2md.exceptions import PDBParseError


def _atom(serial, name, resname, chain, resseq, x, y, z, element="C", record="ATOM"):
    return (
        f"{record:<6}{serial:>5} {name:^4}{'':1}{resname:>3} {chain}"
        f"{resseq:>4}{'':1}   {x:8.3f}{y:8.3f}{z:8.3f}"
        f"{1.00:6.2f}{0.00:6.2f}          {element:>2}"
    )


def _biomt_block(operators):
    """`operators` is a list of (serial, rotation rows, translation)."""
    lines = ["REMARK 350 BIOMOLECULE: 1",
             "REMARK 350 APPLY THE FOLLOWING TO CHAINS: A"]
    for serial, rows, trans in operators:
        for i, row in enumerate(rows, start=1):
            lines.append(
                f"REMARK 350   BIOMT{i}{serial:>4}"
                f"{row[0]:>10.6f}{row[1]:>10.6f}{row[2]:>10.6f}"
                f"{trans[i - 1]:>15.5f}",
            )
    return lines


_IDENTITY = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
# A two-fold about z: (x, y, z) -> (-x, -y, z), then shifted along x.
_TWOFOLD = ((-1.0, 0.0, 0.0), (0.0, -1.0, 0.0), (0.0, 0.0, 1.0))


def _interfacial_structure(tmp_path: Path) -> Path:
    """
    One protomer whose THR57 sits 10 A from its OWN ligand, and a
    two-fold that brings the *other* copy's THR57 to 2.9 A of it.

    That is the whole scientific case in miniature: the contact does not
    exist in the deposited asymmetric unit and cannot be produced by any
    amount of care applied to a monomer.
    """

    lines = _biomt_block([
        (1, _IDENTITY, (0.0, 0.0, 0.0)),
        (2, _TWOFOLD, (12.9, 0.0, 0.0)),
    ])
    lines += [
        _atom(1, "N", "THR", "A", 57, 10.000, 0.000, 0.000, "N"),
        _atom(2, "CA", "THR", "A", 57, 11.000, 0.000, 0.000, "C"),
        _atom(3, "N1", "LIG", "A", 401, 0.000, 0.000, 0.000, "N", record="HETATM"),
        "END",
    ]
    path = tmp_path / "interfacial.pdb"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _read_atoms(path: Path):
    out = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            out.append({
                "serial": int(line[6:11]), "name": line[12:16].strip(),
                "resname": line[17:20].strip(), "chain": line[21],
                "resseq": int(line[22:26]),
                "xyz": (float(line[30:38]), float(line[38:46]), float(line[46:54])),
            })
    return out


def _distance(a, b):
    return sum((x - y) ** 2 for x, y in zip(a, b)) ** 0.5


# ----------------------------------------------------------------------
# The interfacial-ligand case
# ----------------------------------------------------------------------

def test_interfacial_contact_exists_only_after_expansion(tmp_path):
    source = _interfacial_structure(tmp_path)

    before = _read_atoms(source)
    lig = next(a for a in before if a["resname"] == "LIG")
    thr_n_before = next(
        a for a in before if a["resname"] == "THR" and a["name"] == "N"
    )
    assert _distance(lig["xyz"], thr_n_before["xyz"]) == pytest.approx(10.0, abs=1e-6), (
        "fixture is wrong: the ligand must NOT already contact THR57"
    )
    assert not [a for a in before if a["chain"] == "B"], (
        "fixture is wrong: there must be no second protomer before expansion"
    )

    out = tmp_path / "dimer.pdb"
    expand_biological_assembly(source, out, keep_chains=["A", "B"])

    after = _read_atoms(out)
    lig_a = next(
        a for a in after if a["resname"] == "LIG" and a["chain"] == "A"
    )
    thr_n_b = next(
        a for a in after
        if a["resname"] == "THR" and a["chain"] == "B" and a["name"] == "N"
    )
    assert _distance(lig_a["xyz"], thr_n_b["xyz"]) == pytest.approx(2.9, abs=1e-3), (
        "the interfacial contact the assembly exists to create is missing"
    )


def test_monomer_silently_lacks_the_interface_partner(tmp_path):
    """The failure DD-203 documents: keeping only chain A looks fine."""

    source = _interfacial_structure(tmp_path)
    out = tmp_path / "monomer.pdb"
    result = expand_biological_assembly(source, out, keep_chains=["A"])

    assert result.kept_chains == ("A",)
    chains = {a["chain"] for a in _read_atoms(out)}
    assert chains == {"A"}, "chain B must not leak into an A-only request"


# ----------------------------------------------------------------------
# Deterministic chain labelling
# ----------------------------------------------------------------------

def test_identity_operator_keeps_the_deposited_chain_id(tmp_path):
    plan = plan_expansion(_interfacial_structure(tmp_path))
    assert plan.chain_map[0] == (1, "A", "A")


def test_generated_chains_are_unique_and_deterministic(tmp_path):
    source = _interfacial_structure(tmp_path)
    first = plan_expansion(source).chain_map
    second = plan_expansion(source).chain_map
    assert first == second, "chain labelling must be reproducible"
    generated = [g for _, _, g in first]
    assert len(generated) == len(set(generated)), "chain IDs must be unique"
    assert generated == ["A", "B"]


def test_four_operators_label_a_b_c_d(tmp_path):
    lines = _biomt_block([
        (1, _IDENTITY, (0.0, 0.0, 0.0)),
        (2, _TWOFOLD, (12.9, 0.0, 0.0)),
        (3, _TWOFOLD, (0.0, 5.0, 0.0)),
        (4, _TWOFOLD, (0.0, 0.0, 7.0)),
    ])
    lines += [_atom(1, "N", "THR", "A", 57, 1.0, 2.0, 3.0, "N"), "END"]
    source = tmp_path / "tetramer.pdb"
    source.write_text("\n".join(lines) + "\n", encoding="utf-8")

    plan = plan_expansion(source)
    assert [g for _, _, g in plan.chain_map] == ["A", "B", "C", "D"]
    assert "B = chain A under BIOMT 2" in plan.describe()


def test_coordinates_are_transformed_not_copied(tmp_path):
    source = _interfacial_structure(tmp_path)
    out = tmp_path / "dimer.pdb"
    expand_biological_assembly(source, out)

    atoms = _read_atoms(out)
    thr_a = next(a for a in atoms if a["chain"] == "A" and a["name"] == "N")
    thr_b = next(a for a in atoms if a["chain"] == "B" and a["name"] == "N")
    assert thr_a["xyz"] == pytest.approx((10.0, 0.0, 0.0))
    assert thr_b["xyz"] == pytest.approx((2.9, 0.0, 0.0), abs=1e-3)


# ----------------------------------------------------------------------
# Explicit subsetting -- never inferred
# ----------------------------------------------------------------------

def test_keep_chains_defaults_to_every_generated_chain(tmp_path):
    source = _interfacial_structure(tmp_path)
    out = tmp_path / "all.pdb"
    result = expand_biological_assembly(source, out)
    assert result.kept_chains == ("A", "B")


def test_unknown_kept_chain_is_refused_and_names_what_exists(tmp_path):
    source = _interfacial_structure(tmp_path)
    with pytest.raises(PDBParseError) as excinfo:
        expand_biological_assembly(source, tmp_path / "x.pdb", keep_chains=["A", "Z"])
    message = str(excinfo.value)
    assert "Z" in message
    assert "Generated: A, B" in message, (
        "a rejected chain name must say what WAS generated, not just fail"
    )


def test_empty_keep_chains_is_refused_rather_than_treated_as_all(tmp_path):
    source = _interfacial_structure(tmp_path)
    with pytest.raises(PDBParseError):
        expand_biological_assembly(source, tmp_path / "x.pdb", keep_chains=[])


def test_a_distant_chain_is_kept_when_named(tmp_path):
    """
    No proximity rule: chain B is retained because it was NAMED, and the
    module never consults distance to decide membership. The companion
    assertion is `test_monomer_...`, where a chain that IS near the
    ligand is dropped simply because it was not named.
    """

    lines = _biomt_block([
        (1, _IDENTITY, (0.0, 0.0, 0.0)),
        (2, _IDENTITY, (500.0, 0.0, 0.0)),
    ])
    lines += [
        _atom(1, "N", "THR", "A", 57, 0.0, 0.0, 0.0, "N"),
        _atom(2, "N1", "LIG", "A", 401, 1.0, 0.0, 0.0, "N", record="HETATM"),
        "END",
    ]
    source = tmp_path / "distant.pdb"
    source.write_text("\n".join(lines) + "\n", encoding="utf-8")

    out = tmp_path / "far.pdb"
    result = expand_biological_assembly(source, out, keep_chains=["A", "B"])
    assert result.kept_chains == ("A", "B")
    assert {a["chain"] for a in _read_atoms(out)} == {"A", "B"}


# ----------------------------------------------------------------------
# Refusals
# ----------------------------------------------------------------------

def test_multi_model_input_is_refused(tmp_path):
    source = tmp_path / "multimodel.pdb"
    source.write_text(
        "\n".join(
            _biomt_block([(1, _IDENTITY, (0.0, 0.0, 0.0))])
            + ["MODEL        1",
               _atom(1, "N", "THR", "A", 57, 0.0, 0.0, 0.0, "N"),
               "ENDMDL",
               "MODEL        2",
               _atom(1, "N", "THR", "A", 57, 5.0, 0.0, 0.0, "N"),
               "ENDMDL", "END"],
        ) + "\n",
        encoding="utf-8",
    )
    with pytest.raises(PDBParseError) as excinfo:
        plan_expansion(source)
    assert "MODEL" in str(excinfo.value)


def test_an_already_expanded_file_cannot_be_expanded_again(tmp_path):
    source = _interfacial_structure(tmp_path)
    once = tmp_path / "once.pdb"
    expand_biological_assembly(source, once)
    with pytest.raises(PDBParseError) as excinfo:
        plan_expansion(once)
    assert "already" in str(excinfo.value).lower()


def test_structure_without_biomt_is_refused(tmp_path):
    source = tmp_path / "plain.pdb"
    source.write_text(
        _atom(1, "N", "THR", "A", 57, 0.0, 0.0, 0.0, "N") + "\nEND\n",
        encoding="utf-8",
    )
    with pytest.raises(PDBParseError) as excinfo:
        plan_expansion(source)
    assert "REMARK 350" in str(excinfo.value)


def test_multiple_assemblies_are_never_guessed(tmp_path):
    lines = _biomt_block([(1, _IDENTITY, (0.0, 0.0, 0.0))])
    lines += [
        "REMARK 350 BIOMOLECULE: 2",
        "REMARK 350 APPLY THE FOLLOWING TO CHAINS: A",
        f"REMARK 350   BIOMT1{2:>4}{1.0:>10.6f}{0.0:>10.6f}{0.0:>10.6f}{0.0:>15.5f}",
        f"REMARK 350   BIOMT2{2:>4}{0.0:>10.6f}{1.0:>10.6f}{0.0:>10.6f}{0.0:>15.5f}",
        f"REMARK 350   BIOMT3{2:>4}{0.0:>10.6f}{0.0:>10.6f}{1.0:>10.6f}{0.0:>15.5f}",
        _atom(1, "N", "THR", "A", 57, 0.0, 0.0, 0.0, "N"),
        "END",
    ]
    source = tmp_path / "two.pdb"
    source.write_text("\n".join(lines) + "\n", encoding="utf-8")

    with pytest.raises(PDBParseError) as excinfo:
        plan_expansion(source)
    assert "1" in str(excinfo.value) and "2" in str(excinfo.value)

    plan = plan_expansion(source, assembly_id="2")
    assert plan.assembly_id == "2"


def test_incomplete_biomt_triple_is_a_parse_error(tmp_path):
    lines = [
        "REMARK 350 BIOMOLECULE: 1",
        "REMARK 350 APPLY THE FOLLOWING TO CHAINS: A",
        f"REMARK 350   BIOMT1{1:>4}{1.0:>10.6f}{0.0:>10.6f}{0.0:>10.6f}{0.0:>15.5f}",
        f"REMARK 350   BIOMT2{1:>4}{0.0:>10.6f}{1.0:>10.6f}{0.0:>10.6f}{0.0:>15.5f}",
        _atom(1, "N", "THR", "A", 57, 0.0, 0.0, 0.0, "N"),
        "END",
    ]
    source = tmp_path / "broken.pdb"
    source.write_text("\n".join(lines) + "\n", encoding="utf-8")
    with pytest.raises(PDBParseError) as excinfo:
        plan_expansion(source)
    assert "BIOMT" in str(excinfo.value)


# ----------------------------------------------------------------------
# The existing multi-MODEL refusal must remain untouched
# ----------------------------------------------------------------------

def test_receptor_ligand_extraction_still_refuses_multi_model(tmp_path):
    """
    DD-203 deliberately does NOT relax this guard -- it exists so the
    correct system can be built without relaxing it. Pinned here so a
    later change cannot quietly trade one for the other.
    """

    from dock2md.exceptions import DockingRunnerError
    from dock2md.receptor_ligand_extraction import identify_receptor_bound_ligand

    source = tmp_path / "assembly_like.pdb"
    source.write_text(
        "\n".join([
            "MODEL        1",
            _atom(1, "N1", "LIG", "A", 401, 0.0, 0.0, 0.0, "N", record="HETATM"),
            "ENDMDL",
            "MODEL        2",
            _atom(1, "N1", "LIG", "A", 401, 5.0, 0.0, 0.0, "N", record="HETATM"),
            "ENDMDL", "END",
        ]) + "\n",
        encoding="utf-8",
    )
    with pytest.raises(DockingRunnerError) as excinfo:
        identify_receptor_bound_ligand(source)
    assert "MODEL" in str(excinfo.value)


# ----------------------------------------------------------------------
# Provenance
# ----------------------------------------------------------------------

def test_expanded_file_records_where_every_chain_came_from(tmp_path):
    source = _interfacial_structure(tmp_path)
    out = tmp_path / "dimer.pdb"
    expand_biological_assembly(source, out, keep_chains=["A"])

    text = out.read_text(encoding="utf-8")
    assert "CHAIN A = SOURCE CHAIN A UNDER BIOMT 1 [KEPT]" in text
    assert "CHAIN B = SOURCE CHAIN A UNDER BIOMT 2 [DROPPED]" in text, (
        "a dropped chain must still be recorded -- what was NOT built is "
        "part of the scientific record"
    )
    assert "NOT BY PROXIMITY" in text


def test_parse_assembly_definitions_reads_chains_and_operators(tmp_path):
    definitions = parse_assembly_definitions(_interfacial_structure(tmp_path))
    assert len(definitions) == 1
    assert definitions[0].source_chains == ("A",)
    assert len(definitions[0].operators) == 2
    assert definitions[0].operators[0].is_identity
    assert not definitions[0].operators[1].is_identity


# ----------------------------------------------------------------------
# The `receptor_assembly` config gate
# ----------------------------------------------------------------------

def _workflow_doc(tmp_path: Path, receptor: Path, assembly_block):
    import yaml as _yaml

    doc = {
        "receptor": str(receptor),
        "ligands": "l.sdf",
        "output": {"interactions_csv": str(tmp_path / "o.csv")},
        "docking": {
            "engine": "vina",
            "box": {"center": [0, 0, 0], "size": [10, 10, 10]},
        },
    }
    if assembly_block is not None:
        doc["receptor_assembly"] = assembly_block
    path = tmp_path / "workflow.yaml"
    path.write_text(_yaml.safe_dump(doc), encoding="utf-8")
    return path


def _expanded(tmp_path: Path, keep):
    source = _interfacial_structure(tmp_path)
    out = tmp_path / "expanded.pdb"
    expand_biological_assembly(source, out, keep_chains=keep)
    return out


def test_declared_assembly_matching_the_receptor_is_accepted(tmp_path):
    from dock2md.workflow_config import load_workflow_config

    receptor = _expanded(tmp_path, ["A", "B"])
    config = load_workflow_config(
        _workflow_doc(tmp_path, receptor, {"keep_chains": ["A", "B"]}),
    )
    assert config is not None


def test_declaring_an_assembly_over_an_unexpanded_receptor_is_refused(tmp_path):
    """The silent-monomer failure, now loud."""

    from dock2md.workflow_config import WorkflowConfigError, load_workflow_config

    receptor = _interfacial_structure(tmp_path)
    with pytest.raises(WorkflowConfigError) as excinfo:
        load_workflow_config(
            _workflow_doc(tmp_path, receptor, {"keep_chains": ["A", "B"]}),
        )
    assert "expand-assembly" in str(excinfo.value)


def test_declared_chains_must_match_the_receptor_on_disk(tmp_path):
    from dock2md.workflow_config import WorkflowConfigError, load_workflow_config

    receptor = _expanded(tmp_path, ["A"])
    with pytest.raises(WorkflowConfigError) as excinfo:
        load_workflow_config(
            _workflow_doc(tmp_path, receptor, {"keep_chains": ["A", "B"]}),
        )
    message = str(excinfo.value)
    assert "declares A, B" in message and "actually contains A" in message


def test_keep_chains_is_required_when_the_block_is_present(tmp_path):
    from dock2md.workflow_config import WorkflowConfigError, load_workflow_config

    receptor = _expanded(tmp_path, ["A", "B"])
    with pytest.raises(WorkflowConfigError) as excinfo:
        load_workflow_config(_workflow_doc(tmp_path, receptor, {"assembly_id": "1"}))
    assert "keep_chains" in str(excinfo.value)


def test_keep_chains_rejects_duplicates_and_multi_character_ids(tmp_path):
    from dock2md.workflow_config import WorkflowConfigError, load_workflow_config

    receptor = _expanded(tmp_path, ["A", "B"])
    with pytest.raises(WorkflowConfigError):
        load_workflow_config(
            _workflow_doc(tmp_path, receptor, {"keep_chains": ["A", "A"]}),
        )
    with pytest.raises(WorkflowConfigError):
        load_workflow_config(
            _workflow_doc(tmp_path, receptor, {"keep_chains": ["AB"]}),
        )


def test_unknown_receptor_assembly_key_is_rejected(tmp_path):
    from dock2md.workflow_config import WorkflowConfigError, load_workflow_config

    receptor = _expanded(tmp_path, ["A", "B"])
    with pytest.raises(WorkflowConfigError):
        load_workflow_config(
            _workflow_doc(
                tmp_path, receptor,
                {"keep_chains": ["A", "B"], "expand_if_needed": True},
            ),
        )


def test_mismatched_assembly_id_is_refused(tmp_path):
    from dock2md.workflow_config import WorkflowConfigError, load_workflow_config

    receptor = _expanded(tmp_path, ["A", "B"])
    with pytest.raises(WorkflowConfigError) as excinfo:
        load_workflow_config(
            _workflow_doc(
                tmp_path, receptor, {"assembly_id": "7", "keep_chains": ["A", "B"]},
            ),
        )
    assert "'7'" in str(excinfo.value)


def test_a_config_without_the_block_is_unaffected(tmp_path):
    from dock2md.workflow_config import load_workflow_config

    receptor = _interfacial_structure(tmp_path)
    assert load_workflow_config(_workflow_doc(tmp_path, receptor, None)) is not None
