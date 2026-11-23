"""
test_dd347_ld_seed_provenance.py

DD-347 (DN-026): `ld-seed` is recorded in the effective-parameters provenance.

`protocol.seed` fixes the initial velocities (`gen-seed`) and nothing else. The v-rescale / c-rescale
coupling the shipped templates use is seeded by `ld-seed`, which Dock2MD never writes, so GROMACS
draws a new one on every run and two runs of one seed differ. `mdout.mdp` holds the value in force --
`-1`, "randomize per run" -- so recording it states in a run's own methods record that the dynamics
were not pinned. The value a run actually drew is only in `<stage>.log` and is not captured.
"""

from __future__ import annotations

from dock2md.md_provenance_capture import _RECORDED_MDP_KEYS, recorded_mdp_parameters
from dock2md.publication_provenance import write_provenance_markdown
from dock2md.run_manifest import MDStageDetail, RunManifest


def _write_mdout(tmp_path, lines: list[str]):
    path = tmp_path / "mdout.mdp"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def test_ld_seed_is_a_recorded_key():
    assert "ld-seed" in _RECORDED_MDP_KEYS


def test_the_value_in_force_is_captured_from_mdout(tmp_path):
    path = _write_mdout(tmp_path, ["gen-vel = yes", "gen-seed = 42", "gen-temp = 300", "ld-seed = -1"])
    recorded = recorded_mdp_parameters(path)
    assert recorded["gen-seed"] == "42"
    assert recorded["ld-seed"] == "-1"
    # kept in the curated order, beside the other velocity-generation keys
    assert list(recorded) == ["gen-vel", "gen-seed", "gen-temp", "ld-seed"]


def test_an_underscore_spelling_is_still_found(tmp_path):
    # `gmx grompp` echoes whichever spelling the input used; the recorded key set is normalised.
    assert recorded_mdp_parameters(_write_mdout(tmp_path, ["ld_seed = -1"])) == {"ld-seed": "-1"}


def test_a_key_absent_from_mdout_is_omitted_not_invented(tmp_path):
    assert "ld-seed" not in recorded_mdp_parameters(_write_mdout(tmp_path, ["gen-seed = 42"]))


def test_provenance_markdown_states_ld_seed_beside_gen_seed(tmp_path):
    manifest = RunManifest()
    manifest.dock2md_version = "0.1.0"
    manifest.md_stage = MDStageDetail(
        force_field_family="GAFF2",
        effective_mdp={
            "nvt": {"gen-seed": "42", "ld-seed": "-1"},
            "production": {"gen-seed": "42", "ld-seed": "-1"},
        },
    )
    path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        path, manifest,
        run_manifest_path=tmp_path / "run_manifest.json",
        citation_path=tmp_path / "CITATION.txt",
    )
    text = path.read_text()
    assert "| `gen-seed` | 42 | 42 |" in text
    assert "| `ld-seed` | -1 | -1 |" in text
