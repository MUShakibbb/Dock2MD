"""
DD-150: equilibration evidence -- log parsing and the convergence claim.

The fixtures here are literal GROMACS `.log` text, in the exact
fixed-width layout `mdrun` writes, so these tests exercise the real
parsing path with no GROMACS install. The layout matters: several energy
terms contain spaces ("Kinetic En.", "Per. Imp. Dih.", "Constr. rmsd"),
which is precisely what a whitespace-splitting parser gets wrong.
"""

from __future__ import annotations

import textwrap
from pathlib import Path

import pytest

from dock2md.md_equilibration_evidence import (
    VERDICT_CONVERGED,
    VERDICT_DRIFTING,
    VERDICT_INSUFFICIENT_DATA,
    VERDICT_NOT_ASSESSED,
    assess_stage,
    build_equilibration_evidence,
)
from dock2md.md_provenance_capture import parse_log_averages, parse_log_energy_blocks


def _energy_block(step: int, time_ps: float, potential: float, temperature: float) -> str:
    """One `mdrun` energy block in GROMACS's fixed 15-column layout."""

    return (
        "           Step           Time\n"
        f"{step:>15d}{time_ps:>15.5f}\n"
        "\n"
        "   Energies (kJ/mol)\n"
        "      Potential    Kinetic En.   Total Energy    Temperature\n"
        f"{potential:>15.5e}{1.38e5:>15.5e}{-5.6e5:>15.5e}{temperature:>15.5e}\n"
        " Pres. DC (bar) Pressure (bar)   Constr. rmsd\n"
        f"{-1.2e2:>15.5e}{-2.8e2:>15.5e}{2.7e-6:>15.5e}\n"
        "\n"
    )


def _write_log(path: Path, blocks: str, averages: str = "") -> Path:
    path.write_text(blocks + averages, encoding="utf-8")
    return path


def _steady_log(path: Path, count: int = 20, temperature: float = 300.0) -> Path:
    """A stage that is genuinely converged: no drift in either series."""

    blocks = "".join(
        _energy_block(
            step=i * 1000,
            time_ps=i * 2.0,
            # Alternating sign keeps the mean flat while giving the
            # series a real standard deviation to divide by.
            potential=-7.0e5 + (10.0 if i % 2 else -10.0),
            temperature=temperature + (0.2 if i % 2 else -0.2),
        )
        for i in range(count)
    )
    return _write_log(path, blocks)


class TestLogParsing:
    def test_parses_multi_word_energy_terms(self, tmp_path):
        log = _steady_log(tmp_path / "npt.log", count=2)
        blocks = parse_log_energy_blocks(log)

        assert len(blocks) == 2
        # The whole point of fixed-width parsing: these survive intact.
        assert "Kinetic En." in blocks[0]
        assert "Constr. rmsd" in blocks[0]
        assert "Pressure (bar)" in blocks[0]

    def test_records_step_and_time(self, tmp_path):
        log = _steady_log(tmp_path / "npt.log", count=3)
        blocks = parse_log_energy_blocks(log)

        assert [b["step"] for b in blocks] == [0, 1000, 2000]
        assert [b["time_ps"] for b in blocks] == [0.0, 2.0, 4.0]

    def test_averages_block_is_excluded_from_the_time_series(self, tmp_path):
        """
        The averages block is a whole-run mean. Appending it to the time
        series would plant a value at the end that pulls any drift test
        toward "converged" -- silent corruption of the exact claim this
        module makes.
        """

        averages = (
            "\t<====  A V E R A G E S  ====>\n"
            "\n"
            "\tStatistics over 50001 steps using 501 frames\n"
            "\n"
            "   Energies (kJ/mol)\n"
            "      Potential    Kinetic En.   Total Energy    Temperature\n"
            f"{-7.0e5:>15.5e}{1.38e5:>15.5e}{-5.6e5:>15.5e}{3.0e2:>15.5e}\n"
            "\n"
        )
        log = _write_log(
            tmp_path / "npt.log",
            "".join(_energy_block(i * 1000, i * 2.0, -7.0e5, 300.0) for i in range(3)),
            averages,
        )

        assert len(parse_log_energy_blocks(log)) == 3

        recorded = parse_log_averages(log)
        assert recorded["steps"] == 50001
        assert recorded["frames"] == 501
        assert recorded["Temperature"] == pytest.approx(300.0)

    def test_missing_file_returns_empty_rather_than_raising(self, tmp_path):
        """Provenance enrichment never turns a completed run into a failure."""

        assert parse_log_energy_blocks(tmp_path / "absent.log") == []
        assert parse_log_averages(tmp_path / "absent.log") == {}


class TestConvergenceVerdicts:
    def test_steady_stage_converges(self, tmp_path):
        evidence = assess_stage(
            _steady_log(tmp_path / "npt.log"), "npt", reference_temperature_k=300.0
        )

        assert evidence is not None
        assert evidence.verdict == VERDICT_CONVERGED

    def test_drifting_potential_energy_is_caught_in_npt(self, tmp_path):
        blocks = "".join(
            _energy_block(i * 1000, i * 2.0, -7.0e5 + i * 5.0e3, 300.0)
            for i in range(20)
        )
        evidence = assess_stage(
            _write_log(tmp_path / "npt.log", blocks), "npt", reference_temperature_k=300.0
        )

        assert evidence.verdict == VERDICT_DRIFTING

    def test_same_drift_carries_no_verdict_in_nvt(self, tmp_path):
        """
        The measurement that drove `_STAGE_OBJECTIVES`: NVT potential
        energy climbed on all five corpus systems with real MD output,
        because heating a minimized system is what NVT is FOR. The
        number is still reported; only the pass/fail claim is withdrawn.
        """

        blocks = "".join(
            _energy_block(i * 1000, i * 2.0, -7.0e5 + i * 5.0e3, 300.0)
            for i in range(20)
        )
        evidence = assess_stage(
            _write_log(tmp_path / "nvt.log", blocks), "nvt", reference_temperature_k=300.0
        )

        assert evidence.verdict == VERDICT_CONVERGED

        potential = next(s for s in evidence.series if s.quantity == "potential_energy_kj_mol")
        assert potential.verdict == VERDICT_NOT_ASSESSED
        assert potential.drift_in_sigma is not None and potential.drift_in_sigma > 1.0

    def test_temperature_settling_on_the_wrong_value_is_not_converged(self, tmp_path):
        """
        A thermostat can hold a rock-steady temperature that is not the
        one requested. Drift alone would call that converged, which is
        the DD-136 failure mode exactly.
        """

        evidence = assess_stage(
            _steady_log(tmp_path / "npt.log", temperature=310.0),
            "npt",
            reference_temperature_k=300.0,
        )

        temperature = next(s for s in evidence.series if s.quantity == "temperature_k")
        assert temperature.verdict == VERDICT_DRIFTING
        assert temperature.deviation_from_reference == pytest.approx(10.0, abs=0.5)

    def test_pressure_is_reported_but_never_judged(self, tmp_path):
        evidence = assess_stage(
            _steady_log(tmp_path / "npt.log"), "npt", reference_temperature_k=300.0
        )

        pressure = next(s for s in evidence.series if s.quantity == "pressure_bar")
        assert pressure.verdict == VERDICT_NOT_ASSESSED
        assert pressure.second_half_mean is not None

    def test_too_few_blocks_reports_insufficient_data(self, tmp_path):
        evidence = assess_stage(
            _steady_log(tmp_path / "npt.log", count=4), "npt", reference_temperature_k=300.0
        )

        assert evidence.verdict == VERDICT_INSUFFICIENT_DATA

    def test_stage_verdict_takes_the_worst_series(self, tmp_path):
        """An optimistic half must not mask an unconverged one."""

        blocks = "".join(
            _energy_block(i * 1000, i * 2.0, -7.0e5 + i * 5.0e3, 300.0)
            for i in range(20)
        )
        evidence = assess_stage(
            _write_log(tmp_path / "production.log", blocks),
            "production",
            reference_temperature_k=300.0,
        )

        temperature = next(s for s in evidence.series if s.quantity == "temperature_k")
        assert temperature.verdict == VERDICT_CONVERGED
        assert evidence.verdict == VERDICT_DRIFTING


class TestArtifact:
    def test_energy_minimization_is_not_a_stage(self, tmp_path):
        """
        EM has no ensemble to converge to; its criterion is `emtol`,
        which DD-137 already captures. Asserting its "equilibration"
        would be a category error.
        """

        _steady_log(tmp_path / "em.log")
        _steady_log(tmp_path / "npt.log")

        artifact = build_equilibration_evidence(tmp_path, reference_temperature_k=300.0)

        assert [s["stage"] for s in artifact["stages"]] == ["npt"]

    def test_artifact_names_the_checklist_item_it_answers(self, tmp_path):
        _steady_log(tmp_path / "npt.log")
        artifact = build_equilibration_evidence(tmp_path, reference_temperature_k=300.0)

        assert artifact["answers_checklist_item"].startswith("1a")
        assert "method" in artifact

    def test_density_limitation_is_declared_not_hidden(self, tmp_path):
        """
        Density is unavailable from the `.log`. Saying so is the honest
        report; deriving one from box volume and a reconstructed mass
        would be inventing evidence.
        """

        evidence = assess_stage(
            _steady_log(tmp_path / "npt.log"), "npt", reference_temperature_k=300.0
        )

        assert any("Density is NOT assessed" in note for note in evidence.notes)

    def test_absent_logs_yield_an_empty_stage_list(self, tmp_path):
        artifact = build_equilibration_evidence(tmp_path, reference_temperature_k=300.0)
        assert artifact["stages"] == []


class TestProtonationCapture:
    """
    DD-150 item 2 -- checklist 4b. These fixtures reproduce `pdb2gmx`'s
    real annotation line, which is the authoritative record of what it
    built.
    """

    def _topology(self, path: Path, body: str) -> Path:
        path.write_text(
            '#include "amber14sb.ff/forcefield.itp"\n\n[ atoms ]\n' + body,
            encoding="utf-8",
        )
        return path

    def test_amber_histidine_variants_are_recovered(self, tmp_path):
        """
        The AMBER case that broke the first implementation: the residue
        NAME stays `HIS`, and only the building block reveals the
        tautomer. Reading names alone reported "all default" for
        VAL-005's zinc-triad histidines.
        """

        from dock2md.md_provenance_capture import parse_protonation_states

        top = self._topology(
            tmp_path / "receptor.top",
            "; residue   4 HIS rtp HIE  q  0.0\n"
            "; residue   5 HIS rtp HIP  q +1.0\n"
            "; residue   6 ILE rtp ILE  q  0.0\n",
        )
        result = parse_protonation_states(top)

        blocks = {e["building_block"] for e in result["non_default_residues"]}
        assert blocks == {"HIE", "HIP"}
        # A residue whose block matches its name is default, not reported.
        assert all(e["residue_name"] != "ILE" for e in result["non_default_residues"])

    def test_charmm_name_encoded_variants_are_recovered(self, tmp_path):
        """
        CHARMM puts the variant in the residue name, so block == name
        and a pure difference test finds nothing -- VAL-007 reported
        zero variants until this case was handled.
        """

        from dock2md.md_provenance_capture import parse_protonation_states

        top = self._topology(
            tmp_path / "receptor.top", "; residue  10 HSD rtp HSD  q  0.0\n"
        )
        result = parse_protonation_states(top)

        assert [e["building_block"] for e in result["non_default_residues"]] == ["HSD"]

    def test_termini_are_reported(self, tmp_path):
        from dock2md.md_provenance_capture import parse_protonation_states

        top = self._topology(
            tmp_path / "receptor.top",
            "; residue   1 PRO rtp NPRO q +1.0\n"
            "; residue  99 PHE rtp CPHE q -1.0\n",
        )
        result = parse_protonation_states(top)

        assert {e["building_block"] for e in result["non_default_residues"]} == {
            "NPRO", "CPHE",
        }

    def test_unannotated_topology_is_unknown_not_all_default(self, tmp_path):
        """
        The distinction that matters: a file that does not record
        protonation must not be reported as one where nothing was
        changed. Conflating them is how provenance starts asserting
        things it cannot support.
        """

        from dock2md.md_provenance_capture import parse_protonation_states

        top = tmp_path / "receptor.top"
        top.write_text("[ atoms ]\n     1  N3  4  HIS  N  1  0.1472  14.01\n", encoding="utf-8")

        assert parse_protonation_states(top) == {}

    def test_single_chain_topology_is_scanned_inline(self, tmp_path):
        """
        `pdb2gmx` only splits chains into separate `.itp` files for a
        multi-chain system; a single-chain receptor keeps its atoms
        inline. Scanning only the includes reported UNKNOWN for the
        simplest case (found on VAL-004).
        """

        from dock2md.md_provenance_capture import parse_protonation_states

        top = self._topology(
            tmp_path / "receptor.top", "; residue   1 MET rtp NMET q +1.0\n"
        )
        result = parse_protonation_states(top)

        assert result["non_default_residues"][0]["building_block"] == "NMET"


class TestPbcState:
    """DD-150 item 3 -- the output contract a consumer cannot check itself."""

    def test_declares_untreated_output_and_the_fix(self):
        from dock2md.md_provenance_capture import PBC_STATE_RAW_MDRUN

        assert "no PBC post-processing" in PBC_STATE_RAW_MDRUN["state"]
        # The remedy must be actionable, not merely a warning.
        assert "trjconv" in PBC_STATE_RAW_MDRUN["before_downstream_analysis"]
        assert "-pbc mol" in PBC_STATE_RAW_MDRUN["before_downstream_analysis"]
        assert PBC_STATE_RAW_MDRUN["implications"]
