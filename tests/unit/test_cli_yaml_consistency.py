"""
DD-142: the CLI and the workflow YAML agree.

The rule this file enforces:

    Every scientifically meaningful workflow option is expressible from
    both YAML and the CLI, unless deliberately excluded and recorded.

The defect that made this an entry rather than a naming pass: `dock
--config` and `run --config` each built `cli_overrides` from their own
hand-maintained list, and the lists had diverged -- `dock --config
wf.yaml --include-hetatm` accepted the flag and silently discarded it.
DD-141 then added smiles_column/id_column/sheet that NEITHER forwarded.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

from dock2md.cli import CLI


def _table_attrs() -> set:
    return {attr for attr, _key, _rule in CLI._WORKFLOW_OVERRIDE_TABLE}


def _shared_helper_flags() -> set:
    """Every flag defined on the two parser helpers `dock` and `run` share."""
    import inspect

    source = inspect.getsource(CLI._add_docking_target_args)
    source += inspect.getsource(CLI._add_docking_engine_args)
    return {f.replace("-", "_") for f in re.findall(r'"--([a-z0-9-]+)"', source)}


# Flags on the shared helpers that deliberately do NOT become overrides.
# Editing this set is the point: a new flag is forwarded by default and
# fails the test below until someone either wires it or records why not.
_DELIBERATELY_NOT_FORWARDED = {
    # `--no-validate` is forwarded, but under the key `validate` (inverted).
    "validate",
    # Positional/structural, handled by each command itself.
    "config", "output", "overwrite", "quiet",
    # Forwarded, but by `_collect_workflow_overrides` directly rather
    # than through the table: argparse yields lists and the parser
    # requires tuples, so they need a conversion the table cannot express.
    "box_center", "box_size",
}


class TestSingleOwner:
    def test_every_shared_flag_is_either_forwarded_or_recorded(self):
        """
        The property. A flag added to a shared helper without a table
        entry fails here, instead of being silently dropped at runtime --
        which is how the same defect reached main three times.
        """
        unwired = _shared_helper_flags() - _table_attrs() - _DELIBERATELY_NOT_FORWARDED
        assert not unwired, (
            f"CLI flag(s) on the shared parser helpers are not forwarded to "
            f"the workflow config: {sorted(unwired)}. Add them to "
            f"CLI._WORKFLOW_OVERRIDE_TABLE, or to "
            f"_DELIBERATELY_NOT_FORWARDED with a reason."
        )

    def test_the_three_regressions_that_motivated_this_entry(self):
        """
        Named explicitly so the specific historical gaps stay closed even
        if the property above is ever weakened.
        """
        attrs = _table_attrs()
        # DD-130: forwarded by `run`, not by `dock`.
        for attr in ("allow_salts", "optimize_existing_3d", "include_hetatm", "embedding_seed"):
            assert attr in attrs, f"{attr} (DD-130) must be forwarded"
        # `--no-validate` -> validate: false
        assert ("no_validate", "validate", "inverted") in CLI._WORKFLOW_OVERRIDE_TABLE
        # DD-141: forwarded by neither.
        for attr in ("smiles_column", "id_column", "sheet"):
            assert attr in attrs, f"{attr} (DD-141) must be forwarded"
        # DD-142's own additions.
        for attr in ("autobox_residues", "workers", "poses_per_compound"):
            assert attr in attrs, f"{attr} (DD-142) must be forwarded"


class TestForwardingRules:
    """An omitted flag must never override a YAML value."""

    class _Args:
        def __init__(self, **kw):
            for k, v in kw.items():
                setattr(self, k, v)

    def test_unset_scalars_are_omitted_entirely(self):
        overrides = CLI()._collect_workflow_overrides(
            self._Args(n_conformers=None, workers=None, smiles_column=None)
        )
        for key in ("n_conformers", "workers", "smiles_column"):
            assert key not in overrides

    def test_store_true_flags_are_forwarded_only_when_true(self):
        """
        DD-054D's rule, applied uniformly. An omitted store_true is
        False, and forwarding that False would override a YAML `true`.
        """
        off = CLI()._collect_workflow_overrides(
            self._Args(allow_salts=False, include_hetatm=False, autobox_receptor=False)
        )
        assert "allow_salts" not in off
        assert "include_hetatm" not in off
        assert "autobox_receptor" not in off

        on = CLI()._collect_workflow_overrides(self._Args(allow_salts=True))
        assert on["allow_salts"] is True

    def test_no_validate_inverts(self):
        assert CLI()._collect_workflow_overrides(self._Args(no_validate=True))["validate"] is False
        assert "validate" not in CLI()._collect_workflow_overrides(self._Args(no_validate=False))

    def test_box_coordinates_become_tuples(self):
        overrides = CLI()._collect_workflow_overrides(
            self._Args(box_center=[1.0, 2.0, 3.0], box_size=[20.0, 20.0, 20.0])
        )
        assert overrides["box_center"] == (1.0, 2.0, 3.0)
        assert overrides["box_size"] == (20.0, 20.0, 20.0)

    def test_missing_attributes_are_not_an_error(self):
        """
        The table is shared by commands whose parsers do not define every
        flag; an absent attribute means "this command has no such flag".
        """
        assert CLI()._collect_workflow_overrides(self._Args()) == {}


class TestEveryOverrideIsConsumed:
    """
    F-5 and F-6 (colab FINDINGS): `--autobox-residues`, `--workers` and
    `--poses-per-compound` were in the table and reached `cli_overrides`
    -- which is all the dict-only test this replaces ever checked -- but
    the loader never read them, so each was dropped with exit 0. The
    property here is behavioural: every table key, given alone (plus the
    context it needs), must change the RunConfig `load_workflow_config`
    builds. A future flag collected and then dropped fails here.
    """

    _REPO = Path(__file__).resolve().parents[2]
    _EXAMPLE = _REPO / "examples" / "protein-ligand-basic"

    # A non-default value for every table key. Adding a table entry
    # without a value here fails `test_every_key_has_a_probe_value`.
    _VALUES = {
        "receptor": str(_EXAMPLE / "receptor.pdb"),
        "ligands": "CCO",
        "ligand_reference": str(_EXAMPLE / "reference_ligand.sdf"),
        "score_threshold": -3.0,
        "engine": "smina",
        "gnina_score": "cnnaffinity",
        "box_padding": 7.5,
        "autobox_ligand": str(_EXAMPLE / "reference_ligand.sdf"),
        "autobox_receptor_ligand": "JZ4",
        "autobox_residues": ["A:LEU84"],
        "autobox_receptor": True,
        "smiles_column": "S",
        "id_column": "I",
        "sheet": "Sheet2",
        "n_conformers": 3,
        "embedding_seed": 7,
        "allow_salts": True,
        "optimize_existing_3d": True,
        "undefined_stereo": "refuse",
        "include_hetatm": True,
        "validate": False,
        "workers": 3,
        "poses_per_compound": 2,
        "prepare_batch_size": 4,
        "resume": "never",
        "keep_complexes": True,
        "keep_raw_docking_output": True,
        "keep_prepared_inputs": True,
        "keep_ligand_structures": True,
    }
    # Keys that only take effect alongside another; present in BOTH the
    # baseline and the probe, so only the key under test differs.
    _CONTEXT = {
        "gnina_score": {"engine": "gnina"},
        "autobox_receptor_ligand": {"autobox_receptor": True},
    }
    # No _KNOWN_DROPPED escape hatch remains. It once held
    # `autobox_residues` under a strict xfail, which XPASSed and failed
    # once PR #205 landed; that is exactly what it was for, so the marker
    # was removed rather than widened. Every key in
    # _WORKFLOW_OVERRIDE_TABLE must now change the RunConfig.

    def _load(self, tmp_path, overrides):
        import dataclasses

        import yaml

        from dock2md.workflow_config import load_workflow_config

        cfg = tmp_path / "wf.yaml"
        cfg.write_text(yaml.safe_dump({
            "receptor": str(self._EXAMPLE / "docked_complex.pdb"),
            "ligands": str(self._EXAMPLE / "reference_ligand.sdf"),
            "output": {"interactions_csv": str(tmp_path / "o.csv")},
            # DD-464: a run needs a box. The YAML supplies one unless an autobox
            # override does (a box in both places is a conflict); an autobox
            # override that is dropped then leaves no box and the load refuses.
            "docking": {"engine": "vina", **(
                {} if any(k.startswith("autobox") for k in overrides)
                else {"box": {"center": [0.0, 0.0, 0.0]}}
            )},
        }))
        run_config = load_workflow_config(cfg, cli_overrides=dict(overrides)).run_config
        return {f.name: getattr(run_config, f.name) for f in dataclasses.fields(run_config)}

    def test_every_key_has_a_probe_value(self):
        assert {key for _attr, key, _rule in CLI._WORKFLOW_OVERRIDE_TABLE} == set(self._VALUES)

    @pytest.mark.parametrize("key", [key for _attr, key, _rule in CLI._WORKFLOW_OVERRIDE_TABLE])
    def test_override_changes_the_loaded_run_config(self, tmp_path, key):
        context = self._CONTEXT.get(key, {})
        baseline = self._load(tmp_path, context)
        probed = self._load(tmp_path, {**context, key: self._VALUES[key]})
        changed = sorted(name for name in baseline if baseline[name] != probed[name])
        assert changed, (
            f"cli_overrides[{key!r}] reached load_workflow_config and changed "
            "nothing in the RunConfig -- the flag is collected and dropped."
        )


class TestNewFlagsExist:
    @pytest.mark.parametrize("flag", ["--autobox-residues", "--workers", "--poses-per-compound"])
    def test_flag_is_defined_on_the_shared_helpers(self, flag):
        import inspect

        source = inspect.getsource(CLI._add_docking_target_args)
        source += inspect.getsource(CLI._add_docking_engine_args)
        assert f'"{flag}"' in source


# ---------- admet_prediction -> admet_filter ----------


def _workflow(tmp_path, section: str) -> str:
    (tmp_path / "r.pdb").write_text("ATOM\n", encoding="utf-8")
    (tmp_path / "l.smi").write_text("CCO ethanol\n", encoding="utf-8")
    path = tmp_path / "w.yaml"
    path.write_text(
        f"""
meta: {{schema_version: 2}}
receptor: {tmp_path / "r.pdb"}
ligands: {tmp_path / "l.smi"}
docking: {{engine: vina, box: {{center: [0, 0, 0], size: [20, 20, 20]}}}}
output: {{interactions_csv: {tmp_path / "i.csv"}}}
{section}
""",
        encoding="utf-8",
    )
    return str(path)


_ADMET_BODY = "  enabled: true\n  bbb: {enabled: true, probability_min: 0.7}"


class TestAdmetAlias:
    def test_both_spellings_are_indistinguishable_downstream(self, tmp_path):
        """
        The load-bearing property. The alias normalizes in the parser,
        before any config object exists, so a run written with one
        spelling resumes against the identical run written with the
        other -- the fingerprint records what was computed, never which
        spelling was used.
        """
        from dock2md.workflow_config import load_workflow_config
        from dock2md.resume import RunProvenance

        new = load_workflow_config(_workflow(tmp_path, "admet_filter:\n" + _ADMET_BODY))
        old = load_workflow_config(_workflow(tmp_path, "admet_prediction:\n" + _ADMET_BODY))

        assert new.admet_prediction_enabled == old.admet_prediction_enabled is True
        assert new.admet_endpoint_thresholds == old.admet_endpoint_thresholds == {"bbb": (0.7, None)}
        assert new.effective_configuration == old.effective_configuration

        # And they resume against each other, in both directions.
        RunProvenance.capture(new.run_config, "1.0.0").check_compatible(old.run_config, "1.0.0")
        RunProvenance.capture(old.run_config, "1.0.0").check_compatible(new.run_config, "1.0.0")

    def test_old_spelling_warns_and_new_one_does_not(self, tmp_path):
        from dock2md.workflow_config import load_workflow_config

        old = load_workflow_config(_workflow(tmp_path, "admet_prediction:\n" + _ADMET_BODY))
        assert any("admet_filter" in w for w in old.deprecation_warnings)

        new = load_workflow_config(_workflow(tmp_path, "admet_filter:\n" + _ADMET_BODY))
        assert not new.deprecation_warnings

    def test_declaring_both_is_an_error(self, tmp_path):
        from dock2md.workflow_config import WorkflowConfigError, load_workflow_config

        with pytest.raises(WorkflowConfigError, match="two spellings"):
            load_workflow_config(_workflow(
                tmp_path,
                "admet_filter:\n" + _ADMET_BODY + "\nadmet_prediction:\n" + _ADMET_BODY,
            ))

    def test_internal_names_are_unchanged(self):
        """
        RunConfig's field names are compared on resume, so renaming them
        would break every existing checkpoint AND make the fingerprint
        encode the spelling. They stay.
        """
        from dataclasses import fields

        from dock2md.utils import RunConfig

        names = {f.name for f in fields(RunConfig)}
        assert "admet_prediction_enabled" in names
        assert "admet_endpoint_thresholds" in names
