"""
Unit tests for `redocking_validation.py` (DD-097).

The real docking-engine SUBPROCESS is the only thing stubbed here (via
a fake `DockingRunner` substituted for `get_docking_runner`, returning
the real, committed 9-pose `cid3152_docking.pdbqt` fixture as if a real
`vina` binary had just produced it) -- everything downstream (ligand
preparation, autobox computation, pose reconstruction, RMSD, report
writing) runs the real, unmocked chemistry, consistent with this
project's existing regression-test philosophy
(tests/regression/test_reconstruction_regression.py).
"""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import pytest

_FIXTURES_ROOT = Path(__file__).resolve().parents[1] / "fixtures"

from dock2md.constants import REDOCKING_RMSD_ACCEPTABLE_A, REDOCKING_RMSD_EXCELLENT_A
from dock2md.exceptions import ValidationError
from dock2md.models import Atom, Ligand
from dock2md.redocking_validation import (
    PoseValidationResult,
    RedockingValidator,
    ValidationConfig,
    _classify_status,
    _heavy_atom_rmsd,
    write_multi_pose_complex,
    write_validation_reports,
)
from dock2md.symmetry_rmsd import symmetry_rmsd_available


@pytest.fixture
def requires_spyrmsd():
    """
    Skip a test that needs the DD-214 symmetry-corrected RMSD path when
    the optional `docking` extra's `spyrmsd` dependency is absent.

    Needed in addition to `_run_validation`'s own guard because this
    module reaches the pipeline two ways: tests that go through the
    shared `_run_validation` helper, and tests that build their own
    `ValidationConfig` for a different input mode (`--complex`-only,
    automatic receptor extraction) where no shared helper applies and
    no other fixture can express the requirement.
    """

    if not symmetry_rmsd_available():
        pytest.skip(
            'spyrmsd is not installed -- install "dock2md[docking]" to '
            "run the end-to-end validation pipeline tests (DD-214 "
            "symmetry-corrected RMSD)."
        )


# ==========================================================
# Helpers
# ==========================================================


def _atom(index: int, element: str, x: float, y: float, z: float, name: str | None = None) -> Atom:
    return Atom(
        index=index, name=name or f"{element}{index}", element=element,
        residue_name="LIG", residue_index=1, chain_id="L", x=x, y=y, z=z,
    )


def _ligand(atoms: list[Atom]) -> Ligand:
    return Ligand(
        filename="test.sdf", name="test", rdkit_mol=None, atoms=atoms, bonds=[],
        heavy_atom_count=sum(1 for a in atoms if a.element != "H"),
        total_atom_count=len(atoms),
    )


def _run_validation(
    monkeypatch, tmp_path, *, cid3152_receptor, cid3152_docking, cid3152_ligand,
    require_spyrmsd=True, **config_kwargs,
):
    """
    Runs the real pipeline end to end, with only the docking-execution
    subprocess stubbed to return the already-committed 9-pose fixture.

    Skips -- rather than failing -- when `spyrmsd` (declared in the
    `docking` extra) is absent, following this project's established
    `real_*` fixture convention ("a real-binary/interpreter test runs by
    default and self-skips only when the thing it needs is absent", see
    tests/conftest.py's DD-211 note). The end-to-end assertions here are
    about the reconstructed complex and the written reports, which is
    only reachable once the DD-214 symmetry-corrected RMSD has been
    computed; the validator now correctly refuses to produce a verdict
    without it, so a minimal-install environment genuinely cannot run
    these -- and that is a skip, not a failure.
    """

    if require_spyrmsd and not symmetry_rmsd_available():
        pytest.skip(
            'spyrmsd is not installed -- install "dock2md[docking]" to '
            "run the end-to-end validation pipeline tests (DD-214 "
            "symmetry-corrected RMSD)."
        )

    class _FakePreparedReceptor:
        path = cid3152_receptor

    class _FakeRunner:
        def prepare_receptor(self, receptor_path, workspace, box, flexible_residues=()):
            return _FakePreparedReceptor()

        def prepare_ligand(self, prepared_ligand, workspace):
            return workspace / "ligand.pdbqt"

        def execute(self, receptor, ligand_path, box, workspace):
            return cid3152_docking

    monkeypatch.setattr(
        "dock2md.redocking_validation.get_docking_runner",
        lambda engine_name, **kwargs: _FakeRunner(),
    )

    # DD-118: figure generation defaults to True now -- off here unless
    # a test explicitly opts in via config_kwargs, so the ordinary fast
    # unit-test suite doesn't do a real PyMOL render on every single
    # end-to-end test.
    config_kwargs.setdefault("figure", False)
    config_kwargs.setdefault("check_spatial_alignment", False)

    config = ValidationConfig(
        receptor=cid3152_receptor,
        crystal_ligand=cid3152_ligand,
        dock_ligand=cid3152_ligand,
        output=tmp_path / "validation",
        **config_kwargs,
    )
    return RedockingValidator(config).run()


# ==========================================================
# RMSD math
# ==========================================================


class TestHeavyAtomRMSD:
    def test_identical_ligands_have_zero_rmsd(self):
        atoms = [_atom(1, "C", 0.0, 0.0, 0.0), _atom(2, "O", 1.0, 0.0, 0.0)]
        ligand = _ligand(atoms)
        assert _heavy_atom_rmsd(ligand, ligand) == pytest.approx(0.0, abs=1e-9)

    def test_known_offset_produces_expected_rmsd(self):
        reference = _ligand([_atom(1, "C", 0.0, 0.0, 0.0), _atom(2, "C", 0.0, 0.0, 0.0)])
        target = _ligand([_atom(1, "C", 3.0, 4.0, 0.0), _atom(2, "C", 0.0, 0.0, 0.0)])
        # sqrt(((3^2+4^2) + 0) / 2) = sqrt(25/2)
        assert _heavy_atom_rmsd(reference, target) == pytest.approx((25 / 2) ** 0.5)

    def test_hydrogens_excluded(self):
        reference = _ligand([_atom(1, "C", 0.0, 0.0, 0.0), _atom(2, "H", 0.0, 0.0, 0.0)])
        target = _ligand([_atom(1, "C", 0.0, 0.0, 0.0), _atom(2, "H", 99.0, 99.0, 99.0)])
        assert _heavy_atom_rmsd(reference, target) == pytest.approx(0.0, abs=1e-9)

    def test_mismatched_atom_counts_raise(self):
        reference = _ligand([_atom(1, "C", 0.0, 0.0, 0.0)])
        target = _ligand([_atom(1, "C", 0.0, 0.0, 0.0), _atom(2, "C", 1.0, 0.0, 0.0)])
        with pytest.raises(ValidationError):
            _heavy_atom_rmsd(reference, target)

    def test_reference_without_hydrogens_pairs_heavy_atoms_by_order(self):
        # Issue #582: the crystal reference carries no rebuilt hydrogens, the pose does.
        reference = _ligand([_atom(1, "C", 0.0, 0.0, 0.0), _atom(2, "O", 1.0, 0.0, 0.0)])
        target = _ligand([
            _atom(1, "C", 0.0, 0.0, 0.0), _atom(2, "O", 1.0, 0.0, 0.0),
            _atom(3, "H", 9.0, 9.0, 9.0),
        ])
        assert _heavy_atom_rmsd(reference, target) == pytest.approx(0.0, abs=1e-9)

    def test_pairing_of_unlike_elements_is_refused(self):
        # Pairing is by position; a reordered list must not yield a number (review of #594).
        reference = _ligand([_atom(1, "C", 0.0, 0.0, 0.0), _atom(2, "O", 1.0, 0.0, 0.0)])
        target = _ligand([_atom(1, "O", 1.0, 0.0, 0.0), _atom(2, "C", 0.0, 0.0, 0.0)])
        with pytest.raises(ValidationError, match="inconsistent"):
            _heavy_atom_rmsd(reference, target)

    def test_no_heavy_atoms_raise(self):
        reference = _ligand([_atom(1, "H", 0.0, 0.0, 0.0)])
        target = _ligand([_atom(1, "H", 0.0, 0.0, 0.0)])
        with pytest.raises(ValidationError):
            _heavy_atom_rmsd(reference, target)


# ==========================================================
# Status thresholds
# ==========================================================


class TestStatusThresholds:
    def test_excellent(self):
        assert _classify_status(REDOCKING_RMSD_EXCELLENT_A - 0.01) == "PASS (excellent)"

    def test_acceptable(self):
        midpoint = (REDOCKING_RMSD_EXCELLENT_A + REDOCKING_RMSD_ACCEPTABLE_A) / 2
        assert _classify_status(midpoint) == "PASS (acceptable)"

    def test_poor(self):
        assert _classify_status(REDOCKING_RMSD_ACCEPTABLE_A + 0.01) == "FAIL (poor)"

    def test_boundary_is_exclusive_upper(self):
        # exactly at the excellent boundary is NOT excellent (< not <=)
        assert _classify_status(REDOCKING_RMSD_EXCELLENT_A) == "PASS (acceptable)"
        assert _classify_status(REDOCKING_RMSD_ACCEPTABLE_A) == "FAIL (poor)"


# ==========================================================
# ValidationConfig
# ==========================================================


class TestValidationConfig:
    def test_rejects_non_executable_engine(self, tmp_path):
        with pytest.raises(ValidationError):
            ValidationConfig(
                receptor=tmp_path / "r.pdb", crystal_ligand=tmp_path / "c.sdf",
                dock_ligand=tmp_path / "d.sdf", engine="glide",
            )

    def test_accepts_executable_engine_and_normalizes_paths(self, tmp_path):
        config = ValidationConfig(
            receptor="r.pdb", crystal_ligand="c.sdf", dock_ligand="d.sdf", engine="VINA",
        )
        assert config.engine == "vina"
        assert isinstance(config.receptor, Path)
        assert isinstance(config.output, Path)

    def test_requires_one_input_form(self, tmp_path):
        with pytest.raises(ValidationError, match="Either --complex"):
            ValidationConfig(receptor=tmp_path / "r.pdb")

    def test_complex_form_rejects_crystal_ligand_combo(self, tmp_path):
        with pytest.raises(ValidationError, match="cannot be combined"):
            ValidationConfig(
                receptor=tmp_path / "r.pdb", complex=tmp_path / "c.pdb",
                reference_ligand=tmp_path / "ref.sdf", crystal_ligand=tmp_path / "c.sdf",
            )

    def test_complex_form_normalizes_paths(self, tmp_path):
        config = ValidationConfig(
            receptor="r.pdb", complex="c.pdb", reference_ligand="ref.sdf",
        )
        assert isinstance(config.complex, Path)
        assert isinstance(config.reference_ligand, Path)
        assert config.crystal_ligand is None
        assert config.dock_ligand is None

    def test_complex_alone_is_valid_automatic_mode(self, tmp_path):
        """
        DD-113: `--complex` alone (no --receptor, no --reference-ligand)
        is now a valid, minimal input -- construction succeeds; receptor
        and ligand chemistry are both resolved later, in `run()`, since
        that needs real filesystem/complex-detection work this
        constructor deliberately never does.
        """

        config = ValidationConfig(complex=tmp_path / "c.pdb")
        assert config.receptor is None
        assert config.reference_ligand is None
        assert isinstance(config.complex, Path)

    def test_complex_form_receptor_still_normalized_when_given(self, tmp_path):
        config = ValidationConfig(receptor="r.pdb", complex="c.pdb")
        assert isinstance(config.receptor, Path)

    def test_expert_form_requires_receptor(self, tmp_path):
        with pytest.raises(ValidationError, match="--receptor is required"):
            ValidationConfig(crystal_ligand=tmp_path / "c.sdf", dock_ligand=tmp_path / "d.sdf")


# ==========================================================
# End-to-end (real chemistry, stubbed docking subprocess)
# ==========================================================


class TestRedockingValidatorEndToEnd:
    def test_full_pipeline_produces_expected_outputs(
        self, monkeypatch, tmp_path, cid3152_receptor, cid3152_docking, cid3152_ligand,
    ):
        report = _run_validation(
            monkeypatch, tmp_path,
            cid3152_receptor=cid3152_receptor, cid3152_docking=cid3152_docking,
            cid3152_ligand=cid3152_ligand,
        )

        assert report.num_poses == 9
        assert [p.pose for p in report.poses] == list(range(1, 10))
        assert all(p.rmsd >= 0.0 for p in report.poses)
        assert all(p.rmsd == p.rmsd for p in report.poses)  # no NaN

        assert 1 <= report.top_scored_pose <= 9
        assert 1 <= report.best_rmsd_pose <= 9
        assert report.best_rmsd <= report.top_scored_rmsd + 1e-9
        assert report.status in ("PASS (excellent)", "PASS (acceptable)", "FAIL (poor)")

        output_dir = tmp_path / "validation"
        assert (output_dir / "docking_results.sdf").exists()
        assert (output_dir / "complex_all_poses.pdb").exists()
        assert (output_dir / "validation_report.txt").exists()
        assert (output_dir / "validation_report.json").exists()

    def test_per_pose_reconstruction_logging_is_deduplicated(
        self, monkeypatch, tmp_path, cid3152_receptor, cid3152_docking, cid3152_ligand, caplog,
    ):
        """
        DD-116: real user feedback -- a real 9-pose run repeated the
        SAME "Reading receptor.../Loaded receptor..." (`parser.py`) and
        the SAME `AtomMapper` naming-ambiguity WARNING (`chemistry.py`)
        9 times over, since `build_engine.reconstruct` re-parses the
        identical receptor/reference-ligand fresh for every pose.
        Exact-duplicate messages must appear at most once; the
        deduplicating filter must also be removed again once the loop
        exits (never leaking into logging outside validate-docking).
        """

        import logging

        with caplog.at_level(logging.INFO, logger="dock2md.parser"):
            _run_validation(
                monkeypatch, tmp_path,
                cid3152_receptor=cid3152_receptor, cid3152_docking=cid3152_docking,
                cid3152_ligand=cid3152_ligand,
            )

        receptor_load_messages = [
            r.getMessage() for r in caplog.records
            if r.name == "dock2md.parser" and "Loaded receptor" in r.getMessage()
        ]
        assert len(receptor_load_messages) == 1

        # The filter must not survive past the reconstruction loop:
        # it must have been removed (empty filters list), and a fresh
        # duplicate message pair logged afterward is NOT suppressed.
        parser_logger = logging.getLogger("dock2md.parser")
        assert parser_logger.filters == []

        caplog.clear()
        with caplog.at_level(logging.INFO, logger="dock2md.parser"):
            parser_logger.info("Loaded receptor 'x' (1 atoms)")
            parser_logger.info("Loaded receptor 'x' (1 atoms)")
        assert len(caplog.records) == 2

    def test_multi_pose_complex_has_unique_residue_names(
        self, monkeypatch, tmp_path, cid3152_receptor, cid3152_docking, cid3152_ligand,
    ):
        _run_validation(
            monkeypatch, tmp_path,
            cid3152_receptor=cid3152_receptor, cid3152_docking=cid3152_docking,
            cid3152_ligand=cid3152_ligand,
        )
        pdb_text = (tmp_path / "validation" / "complex_all_poses.pdb").read_text()
        assert " REF " in pdb_text or "REF " in pdb_text
        for pose in range(1, 10):
            assert f"P{pose:02d}" in pdb_text

    def test_multi_pose_complex_uses_distinct_chain_for_reference(
        self, monkeypatch, tmp_path, cid3152_receptor, cid3152_docking, cid3152_ligand,
    ):
        """
        DD-097 follow-up: the crystal ("REF") ligand and the docked
        poses must sit on DIFFERENT ligand chains, not just carry
        different residue names -- several common viewers' structure
        trees (e.g. Discovery Studio Visualizer) label each HETATM
        group by chain first, so same-chain poses were indistinguishable
        at a glance.
        """

        _run_validation(
            monkeypatch, tmp_path,
            cid3152_receptor=cid3152_receptor, cid3152_docking=cid3152_docking,
            cid3152_ligand=cid3152_ligand,
        )
        pdb_text = (tmp_path / "validation" / "complex_all_poses.pdb").read_text()

        ref_chains = {
            line[21] for line in pdb_text.splitlines()
            if line.startswith("HETATM") and line[17:20].strip() == "REF"
        }
        pose_chains = {
            line[21] for line in pdb_text.splitlines()
            if line.startswith("HETATM") and line[17:20].strip().startswith("P")
            and line[17:20].strip() != "REF"
        }

        assert len(ref_chains) == 1
        assert len(pose_chains) == 1
        assert ref_chains != pose_chains

    def test_keep_pose_complexes_writes_per_pose_files(
        self, monkeypatch, tmp_path, cid3152_receptor, cid3152_docking, cid3152_ligand,
    ):
        _run_validation(
            monkeypatch, tmp_path,
            cid3152_receptor=cid3152_receptor, cid3152_docking=cid3152_docking,
            cid3152_ligand=cid3152_ligand, keep_pose_complexes=True,
        )
        complexes_dir = tmp_path / "validation" / "complexes"
        assert complexes_dir.exists()
        assert len(list(complexes_dir.glob("*_complex.pdb"))) == 9

    def test_figure_is_on_by_default_and_writes_overlay_png(
        self, monkeypatch, tmp_path, cid3152_receptor, cid3152_docking, cid3152_ligand,
    ):
        """
        DD-118: figures are on by default -- no explicit figure=True
        needed. One PNG if the top-scored and best-RMSD poses are the
        same pose, two (clearly named) otherwise; either way, at least
        one real, non-empty PNG is written and listed in generated_files.
        """

        # DD-482: pytest.importorskip skips only when the package is absent, so a
        # PyMOL that is installed but cannot load (no libGL on a headless
        # machine) failed this test. The package's own check is the right guard:
        # it is what decides, at run time, whether a figure is attempted.
        from dock2md.docking_figure import is_pymol_available

        if not is_pymol_available():
            pytest.skip("PyMOL (pymol2) is not importable in this environment")
        report = _run_validation(
            monkeypatch, tmp_path,
            cid3152_receptor=cid3152_receptor, cid3152_docking=cid3152_docking,
            cid3152_ligand=cid3152_ligand, figure=True,
        )
        png_names = [f for f in report.generated_files if f.endswith(".png")]
        assert png_names, "expected at least one overlay PNG in generated_files"
        for name in png_names:
            png_path = tmp_path / "validation" / name
            assert png_path.exists()
            assert png_path.stat().st_size > 0

        if report.top_scored_pose == report.best_rmsd_pose:
            assert png_names == ["docking_validation_overlay.png"]
        else:
            assert set(png_names) == {
                "docking_validation_overlay_top_scored.png",
                "docking_validation_overlay_best_rmsd.png",
            }

    def test_figure_silently_skipped_without_pymol(
        self, monkeypatch, tmp_path, cid3152_receptor, cid3152_docking, cid3152_ligand,
    ):
        """
        DD-118: missing PyMOL must never crash a run -- figures are
        best-effort. The run completes normally, produces no PNGs, and
        logs one INFO line explaining why.
        """

        monkeypatch.setattr(
            "dock2md.redocking_validation.is_pymol_available", lambda: False,
        )
        report = _run_validation(
            monkeypatch, tmp_path,
            cid3152_receptor=cid3152_receptor, cid3152_docking=cid3152_docking,
            cid3152_ligand=cid3152_ligand, figure=True,
        )
        assert report.num_poses == 9
        assert not [f for f in report.generated_files if f.endswith(".png")]
        assert not list((tmp_path / "validation").glob("*.png"))

    def test_no_figure_skips_pymol_check_entirely(
        self, monkeypatch, tmp_path, cid3152_receptor, cid3152_docking, cid3152_ligand,
    ):
        """figure=False (--no-figure) must not even probe PyMOL availability."""

        def _fail_if_called():
            pytest.fail("is_pymol_available must not be called when figure=False")

        monkeypatch.setattr(
            "dock2md.redocking_validation.is_pymol_available", _fail_if_called,
        )
        report = _run_validation(
            monkeypatch, tmp_path,
            cid3152_receptor=cid3152_receptor, cid3152_docking=cid3152_docking,
            cid3152_ligand=cid3152_ligand, figure=False,
        )
        assert not [f for f in report.generated_files if f.endswith(".png")]


class TestComplexInputForm:
    """
    DD-106: `--complex`/`--reference-ligand` as an alternative to
    pre-preparing `--crystal-ligand` by hand -- the exact manual step
    (`restore_ligand_chemistry_from_complex` + writing an SDF) VAL-003's
    real validation otherwise required outside this command entirely.
    """

    def test_missing_complex_file_reports_suggested_fix_exactly_once(self, tmp_path):
        """
        Real bug, found via real usage: `detect_ligand_residue` wrapped
        the caught `DockingRunnerError` as
        `LigandDetectionError(str(exc), fix_suggestion=exc.fix_suggestion)`
        -- `str(exc)` already has `exc.fix_suggestion` appended as a
        "Suggested fix:" line by `Dock2MDError.__init__`, so passing
        BOTH `str(exc)` and `fix_suggestion=` duplicated that line
        verbatim in the final printed error. Must use `exc.message`
        (the raw text) instead.
        """

        from dock2md.ligand_chemistry_restoration import LigandDetectionError

        config = ValidationConfig(complex=tmp_path / "does_not_exist.pdb", output=tmp_path / "validation")
        with pytest.raises(LigandDetectionError) as exc:
            RedockingValidator(config).run()
        assert str(exc.value).count("Suggested fix:") == 1

    def test_full_pipeline_from_complex_produces_expected_outputs(
        self, monkeypatch, tmp_path, cid3152_receptor, cid3152_docking, cid3152_ligand,
        requires_spyrmsd,
    ):
        from tests.conftest import FIXTURES_DIR

        class _FakePreparedReceptor:
            path = cid3152_receptor

        class _FakeRunner:
            def prepare_receptor(self, receptor_path, workspace, box, flexible_residues=()):
                return _FakePreparedReceptor()

            def prepare_ligand(self, prepared_ligand, workspace):
                return workspace / "ligand.pdbqt"

            def execute(self, receptor, ligand_path, box, workspace):
                return cid3152_docking

        monkeypatch.setattr(
            "dock2md.redocking_validation.get_docking_runner",
            lambda engine_name, **kwargs: _FakeRunner(),
        )

        config = ValidationConfig(
            receptor=cid3152_receptor,
            complex=FIXTURES_DIR / "cid3152" / "expected_complex.pdb",
            reference_ligand=cid3152_ligand,
            output=tmp_path / "validation",
            figure=False,
        )
        report = RedockingValidator(config).run()

        assert report.num_poses == 9
        assert report.status in ("PASS (excellent)", "PASS (acceptable)", "FAIL (poor)")
        assert (tmp_path / "validation" / "validation_report.txt").exists()

    def test_ambiguous_complex_raises_actionable_error(
        self, tmp_path, cid3152_receptor, cid3152_ligand,
    ):
        from dock2md.ligand_chemistry_restoration import LigandDetectionError

        real_lines = (_FIXTURES_ROOT / "cid3152" / "expected_complex.pdb").read_text().splitlines(keepends=True)
        # ZZZ (not a real PDB ligand code / not in PLIP's biolip_list) --
        # a common crystallization additive like SO4 would be correctly
        # excluded by the DD-107 detector and defeat this test's purpose.
        extra_hetatm = "HETATM  200  C1  ZZZ A 301      30.000  30.000  30.000  1.00  0.00           C\n"
        end_index = next(i for i, line in enumerate(real_lines) if line.startswith("END"))
        real_lines.insert(end_index, extra_hetatm)
        ambiguous_complex = tmp_path / "ambiguous_complex.pdb"
        ambiguous_complex.write_text("".join(real_lines))

        config = ValidationConfig(
            receptor=cid3152_receptor,
            complex=ambiguous_complex,
            reference_ligand=cid3152_ligand,
            output=tmp_path / "validation",
        )
        with pytest.raises(LigandDetectionError, match="Multiple possible ligand candidates found"):
            RedockingValidator(config).run()

    def test_zero_candidates_hint_points_to_ligand_resname_not_autobox(
        self, tmp_path, cid3152_receptor,
    ):
        """
        DD-115: a real zero-survivors detection failure through
        `--complex` (e.g. every HETATM being a BioLiP-excluded
        crystallization artifact, confirmed against a real VAL-004/FOL
        run) must suggest --ligand-resname, NOT
        docking.box.autobox_receptor_ligand -- that override belongs
        to `--autobox-receptor`, a completely different command this
        function never even calls.
        """

        from dock2md.ligand_chemistry_restoration import LigandDetectionError

        real_lines = (_FIXTURES_ROOT / "cid3152" / "expected_complex.pdb").read_text().splitlines(keepends=True)
        # Drop the real ligand (resname LIG) entirely and replace it
        # with only a BioLiP-excluded crystallization artifact (SO4) --
        # every surviving HETATM candidate is then excluded, forcing
        # the zero-survivors path (not the ambiguity path above).
        filtered = [ln for ln in real_lines if not (ln.startswith("HETATM") and ln[17:20] == "LIG")]
        so4_hetatm = "HETATM  200  S   SO4 A 301      30.000  30.000  30.000  1.00  0.00           S\n"
        end_index = next(i for i, line in enumerate(filtered) if line.startswith("END"))
        filtered.insert(end_index, so4_hetatm)
        complex_path = tmp_path / "no_ligand_complex.pdb"
        complex_path.write_text("".join(filtered))

        config = ValidationConfig(
            receptor=cid3152_receptor, complex=complex_path, output=tmp_path / "validation",
        )
        with pytest.raises(LigandDetectionError, match="No automatic ligand candidate found") as exc:
            RedockingValidator(config).run()
        assert "--ligand-resname" in str(exc.value)
        assert "autobox_receptor_ligand" not in str(exc.value)

    def test_refuses_to_overwrite_without_flag(
        self, monkeypatch, tmp_path, cid3152_receptor, cid3152_docking, cid3152_ligand,
    ):
        _run_validation(
            monkeypatch, tmp_path,
            cid3152_receptor=cid3152_receptor, cid3152_docking=cid3152_docking,
            cid3152_ligand=cid3152_ligand,
        )
        with pytest.raises(ValidationError):
            _run_validation(
                monkeypatch, tmp_path,
                cid3152_receptor=cid3152_receptor, cid3152_docking=cid3152_docking,
                cid3152_ligand=cid3152_ligand,
            )

    def test_multiple_molecule_dock_ligand_rejected(
        self, monkeypatch, tmp_path, cid3152_receptor, cid3152_docking, cid3152_ligand,
    ):
        multi_record = (_FIXTURES_ROOT / "ligand_library/multi_record.mol2")
        monkeypatch.setattr(
            "dock2md.redocking_validation.get_docking_runner",
            lambda engine_name, **kwargs: pytest.fail("should fail before docking"),
        )
        config = ValidationConfig(
            receptor=cid3152_receptor, crystal_ligand=cid3152_ligand,
            dock_ligand=multi_record, output=tmp_path / "validation",
        )
        with pytest.raises(ValidationError):
            RedockingValidator(config).run()


class TestAutomaticInputMode:
    """
    DD-113: `--complex` alone (receptor extracted from the complex,
    ligand chemistry perceived from its own geometry via Open Babel --
    no `--reference-ligand` needed) and `--complex` + `--reference-
    ligand` with receptor still auto-extracted (previously the ONLY
    complex-based option required an explicit `--receptor` too).
    `--crystal-ligand`/`--dock-ligand`/`--receptor` (DD-097's original
    expert form) is unaffected -- see `TestRedockingValidatorEndToEnd`,
    entirely untouched by this class.
    """

    def _fake_runner(self, monkeypatch, cid3152_receptor, cid3152_docking):
        class _FakePreparedReceptor:
            path = cid3152_receptor

        class _FakeRunner:
            def prepare_receptor(self, receptor_path, workspace, box, flexible_residues=()):
                return _FakePreparedReceptor()

            def prepare_ligand(self, prepared_ligand, workspace):
                return workspace / "ligand.pdbqt"

            def execute(self, receptor, ligand_path, box, workspace):
                return cid3152_docking

        monkeypatch.setattr(
            "dock2md.redocking_validation.get_docking_runner",
            lambda engine_name, **kwargs: _FakeRunner(),
        )

    def test_automatic_mode_complex_only_produces_valid_output(
        self, monkeypatch, tmp_path, cid3152_receptor, cid3152_docking,
        requires_spyrmsd,
    ):
        """Mode 1: `--complex` is the ONLY input -- no --receptor, no --reference-ligand."""

        from tests.conftest import FIXTURES_DIR

        self._fake_runner(monkeypatch, cid3152_receptor, cid3152_docking)

        config = ValidationConfig(
            complex=FIXTURES_DIR / "cid3152" / "expected_complex.pdb",
            output=tmp_path / "validation",
            figure=False,
        )
        assert config.receptor is None  # not yet resolved at construction time

        report = RedockingValidator(config).run()

        assert report.num_poses == 9
        assert report.status in ("PASS (excellent)", "PASS (acceptable)", "FAIL (poor)")
        assert (tmp_path / "validation" / "validation_report.txt").exists()
        # A real receptor WAS derived -- config.receptor is mutated to
        # the derived path once `run()` has resolved it.
        assert config.receptor is not None
        assert config.receptor.exists()

    def test_automatic_mode_receptor_missing_element_columns_still_reconstructs(
        self, monkeypatch, tmp_path, cid3152_receptor, cid3152_docking,
        requires_spyrmsd,
    ):
        """
        DD-115: a complex whose protein ATOM records lack PDB element
        columns (Swiss-PdbViewer/Discovery Studio/GROMACS-minimized
        output -- confirmed against a real `Minimized_4ey7.pdb`) used
        to auto-extract a receptor that passed docking-prep fine (DD-093
        already normalizes THAT copy) but then failed
        `BuildEngine.reconstruct`'s own separate re-parse of
        `config.receptor` with "Missing element" on nearly every atom.
        `config.receptor` is now normalized once, itself, before either
        use -- this exercises that path end-to-end, not just the
        normalizer function in isolation.
        """

        from tests.conftest import FIXTURES_DIR

        self._fake_runner(monkeypatch, cid3152_receptor, cid3152_docking)

        real_lines = (FIXTURES_DIR / "cid3152" / "expected_complex.pdb").read_text().splitlines()
        stripped_lines = [
            line[:76] if line.startswith("ATOM") else line
            for line in real_lines
        ]
        complex_path = tmp_path / "complex_no_elements.pdb"
        complex_path.write_text("\n".join(stripped_lines) + "\n")

        config = ValidationConfig(complex=complex_path, output=tmp_path / "validation", figure=False)
        report = RedockingValidator(config).run()

        assert report.num_poses == 9
        assert (tmp_path / "validation" / "complex_all_poses.pdb").exists()

    def test_semi_automatic_mode_receptor_still_auto_extracted(
        self, monkeypatch, tmp_path, cid3152_receptor, cid3152_docking, cid3152_ligand,
        requires_spyrmsd,
    ):
        """Mode 2: `--complex` + `--reference-ligand`, but no `--receptor`."""

        from tests.conftest import FIXTURES_DIR

        self._fake_runner(monkeypatch, cid3152_receptor, cid3152_docking)

        config = ValidationConfig(
            complex=FIXTURES_DIR / "cid3152" / "expected_complex.pdb",
            reference_ligand=cid3152_ligand,
            output=tmp_path / "validation",
            figure=False,
        )
        report = RedockingValidator(config).run()

        assert report.num_poses == 9
        assert config.receptor is not None
        assert config.receptor.exists()

    def test_explicit_receptor_overrides_automatic_extraction(
        self, monkeypatch, tmp_path, cid3152_receptor, cid3152_docking,
        requires_spyrmsd,
    ):
        """
        CLI precedence: an explicit --receptor, given alongside
        --complex, always wins -- automatic receptor extraction must
        never even run.
        """

        from tests.conftest import FIXTURES_DIR

        self._fake_runner(monkeypatch, cid3152_receptor, cid3152_docking)

        def _fail_if_called(self, resname):
            pytest.fail("automatic receptor extraction must not run when --receptor is given")

        monkeypatch.setattr(
            "dock2md.redocking_validation.RedockingValidator._materialize_receptor_from_complex",
            _fail_if_called,
        )

        config = ValidationConfig(
            receptor=cid3152_receptor,
            complex=FIXTURES_DIR / "cid3152" / "expected_complex.pdb",
            output=tmp_path / "validation",
            figure=False,
        )
        RedockingValidator(config).run()
        assert config.receptor == cid3152_receptor

    def test_automatic_receptor_extraction_preserves_metal_ion(self, tmp_path):
        """
        DD-111 compatibility: a real metal ion in `--complex` survives
        automatic receptor extraction (same `derive_protein_only_
        receptor` policy `md run`'s complex mode already uses), while
        the detected ligand itself does not.
        """

        from dock2md.ligand_chemistry_restoration import resolve_ligand_resname

        real_lines = (_FIXTURES_ROOT / "cid3152/expected_complex.pdb").read_text().splitlines(keepends=True)
        zn_line = "HETATM  999 ZN    ZN A 900      10.000  10.000  10.000  1.00  0.00          ZN\n"
        end_index = next(i for i, line in enumerate(real_lines) if line.startswith("END"))
        real_lines.insert(end_index, zn_line)
        complex_with_metal = tmp_path / "complex_with_zn.pdb"
        complex_with_metal.write_text("".join(real_lines))

        config = ValidationConfig(complex=complex_with_metal, output=tmp_path / "validation")
        resname = resolve_ligand_resname(complex_with_metal, None)

        derived_receptor = RedockingValidator(config)._materialize_receptor_from_complex(resname, tmp_path / "derived_inputs")
        receptor_text = derived_receptor.read_text()

        assert "ZN" in receptor_text
        assert f" {resname} " not in receptor_text or resname == "ZN"

    def test_automatic_mode_geometry_perceived_chemistry_matches_known_ligand(self):
        """
        DD-113's core reliability claim, exercised directly (not just
        cited): for a real, well-resolved ligand pose, template-free
        Open Babel geometry perception recovers the SAME chemistry as
        the reference-ligand-guided path -- same heavy-atom count and
        canonical skeleton (donepezil/CID3152).
        """

        from dock2md.ligand_chemistry_restoration import (
            restore_ligand_chemistry_from_complex_via_geometry,
        )
        from rdkit import Chem

        complex_path = (_FIXTURES_ROOT / "cid3152/expected_complex.pdb")
        mol = restore_ligand_chemistry_from_complex_via_geometry(complex_path, "LIG")
        heavy = Chem.RemoveHs(mol)
        # Donepezil: C24H29NO3 -- 28 heavy atoms.
        assert heavy.GetNumAtoms() == 28


# ==========================================================
# Report writers
# ==========================================================


class TestReportWriters:
    def _report(self, tmp_path):
        from dock2md.redocking_validation import ValidationReport

        return ValidationReport(
            engine="vina", dock_ligand="d.sdf", crystal_ligand="c.sdf", receptor="r.pdb",
            autobox_center=(1.0, 2.0, 3.0), autobox_size=(20.0, 20.0, 20.0),
            num_poses=2,
            poses=[PoseValidationResult(1, -9.5, 0.5), PoseValidationResult(2, -8.0, 3.0)],
            top_scored_pose=1, top_scored_score=-9.5, top_scored_rmsd=0.5,
            best_rmsd=0.5, best_rmsd_pose=1, status="PASS (excellent)",
        )

    def test_writes_txt_and_json(self, tmp_path):
        output_dir = tmp_path / "out"
        output_dir.mkdir()
        report = self._report(tmp_path)
        txt_path, json_path = write_validation_reports(report, output_dir)

        assert txt_path.exists() and json_path.exists()
        text = txt_path.read_text()
        assert "PASS (excellent)" in text
        assert "Top-scored pose:   1" in text

        payload = json.loads(json_path.read_text())
        assert payload["best_score"] == -9.5
        assert payload["best_rmsd"] == 0.5
        assert payload["top_scored_pose"] == 1
        assert payload["poses"][0]["raw_rmsd"] == 0.5
        assert payload["poses"][0]["automorphism_count"] == 1
        assert payload["poses"][1]["rmsd"] == 3.0


class TestValidationGRemediations:
    """
    Validation G implementation audit remediations:
    - WR-G01: Symmetry-corrected RMSD governs status, both RMSDs recorded.
    - WR-G02: Coordinate-origin trap and spatial alignment sanity check.
    - WR-G03: Automorphism-dependent RMSD and alignment bypass.
    """

    def test_coordinate_origin_trap_raises_loud_validation_error(
        self, tmp_path, cid3152_receptor, cid3152_ligand,
    ):
        """
        WR-G02: When crystal ligand is centered at origin (0,0,0) and receptor is
        at its real crystallographic coordinates (> 15 A from origin),
        RedockingValidator loudly refuses with ValidationError.
        """
        config = ValidationConfig(
            receptor=cid3152_receptor,
            crystal_ligand=cid3152_ligand,
            dock_ligand=cid3152_ligand,
            output=tmp_path / "out",
            check_spatial_alignment=True,
        )
        validator = RedockingValidator(config)
        with pytest.raises(ValidationError) as exc_info:
            validator.run()
        msg = str(exc_info.value)
        assert "centered at the coordinate origin" in msg
        assert "unaligned reference template was passed" in msg

    def test_spatial_disjunction_raises_validation_error(
        self, tmp_path, cid3152_receptor,
    ):
        """
        WR-G02: When crystal ligand is more than 60 A away from receptor centroid,
        ValidationError is raised.
        """
        from rdkit import Chem
        from rdkit.Chem import AllChem
        from rdkit.Geometry import Point3D

        mol = Chem.MolFromSmiles("CC(=O)O")
        mol = Chem.AddHs(mol)
        AllChem.EmbedMolecule(mol)
        conf = mol.GetConformer()
        for i in range(mol.GetNumAtoms()):
            conf.SetAtomPosition(i, Point3D(200.0, 200.0, 200.0))
        lig_path = tmp_path / "far_ligand.sdf"
        writer = Chem.SDWriter(str(lig_path))
        writer.write(mol)
        writer.close()

        config = ValidationConfig(
            receptor=cid3152_receptor,
            crystal_ligand=lig_path,
            dock_ligand=lig_path,
            output=tmp_path / "out",
            check_spatial_alignment=True,
        )
        validator = RedockingValidator(config)
        with pytest.raises(ValidationError) as exc_info:
            validator.run()
        msg = str(exc_info.value)
        assert "exceeds the physical boundary" in msg

    def test_allow_unaligned_reference_bypasses_check(
        self, monkeypatch, tmp_path, cid3152_receptor, cid3152_docking, cid3152_ligand,
    ):
        """
        WR-G02: When check_spatial_alignment=False, the origin-check is bypassed.
        """
        report = _run_validation(
            monkeypatch, tmp_path,
            cid3152_receptor=cid3152_receptor, cid3152_docking=cid3152_docking,
            cid3152_ligand=cid3152_ligand,
            check_spatial_alignment=False,
        )
        assert report is not None
        assert report.status == "FAIL (poor)"

    def test_symmetry_corrected_rmsd_wired_into_report(
        self, tmp_path,
    ):
        """
        WR-G01: PoseValidationResult and ValidationReport record both symmetry_rmsd
        and raw_rmsd, and automorphism count is preserved.
        """
        from dock2md.redocking_validation import ValidationReport

        res = PoseValidationResult(
            pose=1, score=-10.0, rmsd=1.2, raw_rmsd=3.5, automorphism_count=4,
        )
        assert res.rmsd == 1.2
        assert res.raw_rmsd == 3.5
        assert res.automorphism_count == 4
        assert res.rmsd_basis == "symmetry_corrected"

        report = ValidationReport(
            engine="vina", dock_ligand="d.sdf", crystal_ligand="c.sdf", receptor="r.pdb",
            autobox_center=(1.0, 2.0, 3.0), autobox_size=(20.0, 20.0, 20.0),
            num_poses=1,
            poses=[res],
            top_scored_pose=1, top_scored_score=-10.0, top_scored_rmsd=1.2,
            best_rmsd=1.2, best_rmsd_pose=1, status="PASS (acceptable)",
            top_scored_raw_rmsd=3.5, automorphism_count=4,
        )
        d = report.to_dict()
        assert d["top_scored_rmsd"] == 1.2
        assert d["top_scored_raw_rmsd"] == 3.5
        assert d["automorphism_count"] == 4
        assert d["top_scored_rmsd_basis"] == "symmetry_corrected"
        assert d["poses"][0]["raw_rmsd"] == 3.5
        assert d["poses"][0]["automorphism_count"] == 4
        assert d["poses"][0]["rmsd_basis"] == "symmetry_corrected"

    def test_symmetric_ligand_automorphism_governs_verdict(self):
        """
        WR-G01 / DD-214: When a pose is identical up to a molecular automorphism
        (e.g. relabelled equivalent atoms), raw index-paired RMSD is large (> 2.0 A)
        while symmetry-corrected RMSD is <= 2.0 A.
        The pass/fail classification status MUST be evaluated on the symmetry-corrected RMSD.
        """
        from dock2md.redocking_validation import _classify_status

        raw_rmsd = 2.4
        sym_rmsd = 0.8

        status_sym = _classify_status(sym_rmsd)
        status_raw = _classify_status(raw_rmsd)

        assert status_sym == "PASS (excellent)"
        assert status_raw == "FAIL (poor)"

    def test_end_to_end_records_explicit_rmsd_basis_in_every_artifact(
        self, monkeypatch, tmp_path, cid3152_receptor, cid3152_docking, cid3152_ligand,
    ):
        """
        M4: every artifact that reports a pose RMSD also reports the basis
        that number was computed on (JSON per-pose + top-level, TXT column,
        SDF tag). The default end-to-end run is symmetry-corrected for all
        poses.
        """
        from rdkit import Chem

        report = _run_validation(
            monkeypatch, tmp_path,
            cid3152_receptor=cid3152_receptor, cid3152_docking=cid3152_docking,
            cid3152_ligand=cid3152_ligand,
        )

        assert all(p.rmsd_basis == "symmetry_corrected" for p in report.poses)
        assert report.top_scored_rmsd_basis == "symmetry_corrected"

        payload = json.loads(
            (tmp_path / "validation" / "validation_report.json").read_text(),
        )
        assert payload["top_scored_rmsd_basis"] == "symmetry_corrected"
        assert all(p["rmsd_basis"] == "symmetry_corrected" for p in payload["poses"])

        txt = (tmp_path / "validation" / "validation_report.txt").read_text()
        assert "RMSD basis" in txt
        assert "symmetry_corrected" in txt

        sdf_tags = [
            mol.GetProp("rmsd_basis")
            for mol in Chem.SDMolSupplier(
                str(tmp_path / "validation" / "docking_results.sdf"), removeHs=False,
            )
            if mol is not None
        ]
        assert sdf_tags
        assert all(tag == "symmetry_corrected" for tag in sdf_tags)

    def test_symmetry_rmsd_failure_is_hard_refusal_not_index_paired_fallback(
        self, monkeypatch, tmp_path, cid3152_receptor, cid3152_docking, cid3152_ligand,
    ):
        """
        M4: when the symmetry-corrected RMSD cannot be computed for a pose
        with RDKit mols available, the run refuses with a loud
        ValidationError -- it never silently falls back to index-paired
        RMSD with a warning (that would place values on silently
        different bases across poses and hand an unverifiable number to
        the PASS/FAIL verdict and the benchmark).
        """
        import dock2md.redocking_validation as rdv

        def _boom(*args, **kwargs):
            raise rdv.SymmetryRMSDError("species mismatch (synthetic M4 failure)")

        monkeypatch.setattr(rdv, "symmetry_corrected_rmsd", _boom)

        with pytest.raises(ValidationError, match="Symmetry-corrected RMSD failed"):
            _run_validation(
                monkeypatch, tmp_path,
                cid3152_receptor=cid3152_receptor, cid3152_docking=cid3152_docking,
                cid3152_ligand=cid3152_ligand,
            )

    def test_missing_spyrmsd_is_not_reported_as_a_per_pose_validation_failure(
        self, monkeypatch, tmp_path, cid3152_receptor, cid3152_docking, cid3152_ligand,
    ):
        """
        M4 follow-up (the regression that a green nightly would have
        caught): a missing optional dependency must NOT be reported as a
        per-pose `ValidationError`.

        These are two genuinely different conditions and collapsing them
        was a real defect. `spyrmsd` absent is an environment fact that
        refuses every pose in the run and whose remedy is a one-line
        install; a `SymmetryRMSDError` is a finding about one ligand
        pair. Reporting the first as "Symmetry-corrected RMSD failed for
        pose 1" told the user their DATA had a problem when what they
        actually had was a missing extra -- and, because it was raised
        per-pose, it also made the validator unusable in any environment
        without the extra rather than actionable.

        The distinct error is still a subclass of SymmetryRMSDError, so
        the refusal contract (never a silent index-paired fallback) is
        preserved for every existing catcher.
        """
        from dock2md.symmetry_rmsd import (
            SymmetryRMSDError,
            SymmetryRMSDUnavailableError,
        )
        import dock2md.redocking_validation as rdv

        assert issubclass(SymmetryRMSDUnavailableError, SymmetryRMSDError)

        def _unavailable(*args, **kwargs):
            raise SymmetryRMSDUnavailableError(
                "spyrmsd is not installed -- required for "
                "symmetry-corrected RMSD.",
                fix_suggestion='pip install "dock2md[docking]"',
            )

        monkeypatch.setattr(rdv, "symmetry_corrected_rmsd", _unavailable)

        with pytest.raises(SymmetryRMSDUnavailableError) as excinfo:
            _run_validation(
                monkeypatch, tmp_path,
                cid3152_receptor=cid3152_receptor, cid3152_docking=cid3152_docking,
                cid3152_ligand=cid3152_ligand,
                require_spyrmsd=False,
            )

        # NOT the per-pose chemistry refusal...
        assert not isinstance(excinfo.value, ValidationError)

        # ...and the message must be actionable and must disclaim the
        # per-pose reading, since "pose 1" is genuinely mentioned.
        rendered = str(excinfo.value)
        assert 'pip install "dock2md[docking]"' in rendered
        assert "affects every pose" in rendered
        assert "not a finding about" in rendered

    def test_index_paired_basis_only_for_coordinates_only_input(
        self, monkeypatch, tmp_path, cid3152_receptor, cid3152_docking, cid3152_ligand,
    ):
        """
        M4: the coordinates-only path (no RDKit mol) records its RMSD
        under an explicit `index_paired` basis instead of an implied
        symmetry-corrected one -- never an uncorrected number under a
        corrected name (DD-214 invariant).
        """
        import dock2md.redocking_validation as rdv
        from dock2md.engine import BuildEngine

        real_reconstruct = BuildEngine.reconstruct

        def _strip_rdkit_mol(self, pose):
            complex_obj = real_reconstruct(self, pose)
            object.__setattr__(complex_obj.ligand, "rdkit_mol", None)
            return complex_obj

        monkeypatch.setattr(BuildEngine, "reconstruct", _strip_rdkit_mol)

        report = _run_validation(
            monkeypatch, tmp_path,
            cid3152_receptor=cid3152_receptor, cid3152_docking=cid3152_docking,
            cid3152_ligand=cid3152_ligand,
        )

        assert report.num_poses == 9
        assert all(p.rmsd_basis == "index_paired" for p in report.poses)
        assert report.top_scored_rmsd_basis == "index_paired"

    def test_spatial_alignment_accepts_multimer_with_distant_centroid(self, tmp_path):
        """
        WR-G02: In large multimeric protein assemblies (e.g. 8CI0), a binding site
        on an outer chain may be > 60 A away from the global receptor centroid,
        while being < 5 A from the nearest receptor atom.
        The refined spatial gate must accept this as physically valid.
        """
        # Create a receptor with two distant domains: one at (0, 0, 0), one at (70, 0, 0)
        # Receptor centroid is at (35, 0, 0)
        rec_lines = [
            "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 20.00           N  \n",
            "ATOM      2  CA  ALA A   1       1.500   0.000   0.000  1.00 20.00           C  \n",
            "ATOM      3  N   ALA B   1      70.000   0.000   0.000  1.00 20.00           N  \n",
            "ATOM      4  CA  ALA B   1      71.500   0.000   0.000  1.00 20.00           C  \n",
            "TER                                                                             \n",
        ]
        rec_path = tmp_path / "multimer_receptor.pdb"
        rec_path.write_text("".join(rec_lines))

        # Ligand is bound near chain B at (72, 0, 0)
        # Distance to receptor centroid (35.75, 0, 0) is ~36.25 A
        # Now place second domain further: at (140, 0, 0), centroid is at 70, ligand at 142 (dist 72 A > 60 A)
        rec_lines_elongated = [
            "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 20.00           N  \n",
            "ATOM      2  CA  ALA A   1       1.500   0.000   0.000  1.00 20.00           C  \n",
            "ATOM      3  N   ALA B   1     140.000   0.000   0.000  1.00 20.00           N  \n",
            "ATOM      4  CA  ALA B   1     141.500   0.000   0.000  1.00 20.00           C  \n",
            "TER                                                                             \n",
        ]
        rec_path_elongated = tmp_path / "multimer_elongated.pdb"
        rec_path_elongated.write_text("".join(rec_lines_elongated))

        box_center = (142.0, 0.0, 0.0)  # 0.5 A from atom 4, but > 70 A from centroid
        lig_path = tmp_path / "lig.sdf"

        # Must not raise ValidationError because min_dist to atom 4 is 0.5 A (< 25 A)
        RedockingValidator._verify_crystal_ligand_spatial_alignment(
            box_center, rec_path_elongated, lig_path,
        )

    def test_materialize_receptor_strips_alkali_metals_while_preserving_divalent(self, tmp_path):
        """
        Receptor derivation for docking must strip monovalent alkali spectator ions
        (NA, K, LI, RB, CS) which Meeko/AutoDock cannot parameterize, while strictly
        preserving catalytic/structural divalent transition metals (ZN, MG, CA, MN, FE).
        """
        complex_lines = [
            "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 20.00           N  \n",
            "ATOM      2  CA  ALA A   1       1.500   0.000   0.000  1.00 20.00           C  \n",
            "HETATM    3  ZN   ZN A 100       5.000   5.000   5.000  1.00 20.00          ZN  \n",
            "HETATM    4  NA   NA A 200      15.000  15.000  15.000  1.00 20.00          NA  \n",
            "HETATM    5  K     K A 300      25.000  25.000  25.000  1.00 20.00           K  \n",
            "HETATM    6  C1  LIG A 400       2.000   2.000   2.000  1.00 20.00           C  \n",
            "TER                                                                             \n",
        ]
        complex_path = tmp_path / "complex.pdb"
        complex_path.write_text("".join(complex_lines))

        config = ValidationConfig(
            complex=complex_path,
            ligand_resname="LIG",
            output=tmp_path / "out",
        )
        validator = RedockingValidator(config)
        derived_rec = validator._materialize_receptor_from_complex("LIG", tmp_path / "derived_inputs")

        derived_text = derived_rec.read_text()
        assert "ZN" in derived_text, "Divalent catalytic Zn must be preserved"
        assert "NA" not in derived_text, "Alkali spectator Na must be stripped for docking"
        assert " K " not in derived_text, "Alkali spectator K must be stripped for docking"
        assert "LIG" not in derived_text, "Ligand must be stripped"

    def test_decoupled_status_1mrq_sampling_success_ranking_failure(self, tmp_path):
        """
        Validation G Stage 2 Decoupled Status:
        1MRQ scenario where Vina sampled a near-native pose (0.36 A, pose 2)
        but ranked a decoy first (-8.5 kcal/mol, 5.95 A, pose 1).

        Assert:
        - validation_status == "VALID"
        - sampling_status == "SUCCESS"
        - ranking_status == "FAILURE"
        - legacy status == "FAIL (poor)" (for backward compatibility)
        """
        import json
        from dock2md.redocking_validation import (
            PoseValidationResult,
            ValidationReport,
            _classify_ranking_status,
            _classify_sampling_status,
            _classify_status,
            write_validation_reports,
        )

        p1 = PoseValidationResult(pose=1, score=-8.5, rmsd=5.95, raw_rmsd=5.95, automorphism_count=1)
        p2 = PoseValidationResult(pose=2, score=-7.8, rmsd=0.36, raw_rmsd=0.36, automorphism_count=1)

        best_rmsd_result = p2
        top_scored_result = p1

        sampling_status = _classify_sampling_status(best_rmsd_result.rmsd)
        ranking_status = _classify_ranking_status(top_scored_result.rmsd)
        legacy_status = _classify_status(top_scored_result.rmsd)
        validation_status = "VALID"

        assert sampling_status == "SUCCESS"
        assert ranking_status == "FAILURE"
        assert legacy_status == "FAIL (poor)"

        report = ValidationReport(
            engine="vina",
            dock_ligand="1MRQ_dock.sdf",
            crystal_ligand="1MRQ_crystal.sdf",
            receptor="1MRQ_rec.pdb",
            autobox_center=(10.0, 15.0, 20.0),
            autobox_size=(22.0, 22.0, 22.0),
            num_poses=2,
            poses=[p1, p2],
            top_scored_pose=top_scored_result.pose,
            top_scored_score=top_scored_result.score,
            top_scored_rmsd=top_scored_result.rmsd,
            best_rmsd=best_rmsd_result.rmsd,
            best_rmsd_pose=best_rmsd_result.pose,
            status=legacy_status,
            top_scored_raw_rmsd=top_scored_result.raw_rmsd,
            automorphism_count=1,
            validation_status=validation_status,
            sampling_status=sampling_status,
            ranking_status=ranking_status,
        )

        assert report.validation_status == "VALID"
        assert report.sampling_status == "SUCCESS"
        assert report.ranking_status == "FAILURE"
        assert report.status == "FAIL (poor)"

        d = report.to_dict()
        assert d["validation_status"] == "VALID"
        assert d["sampling_status"] == "SUCCESS"
        assert d["ranking_status"] == "FAILURE"
        assert d["status"] == "FAIL (poor)"

        txt_path, json_path = write_validation_reports(report, tmp_path)
        txt_content = txt_path.read_text()
        assert "Validation status: VALID" in txt_content
        assert "Sampling status:   SUCCESS" in txt_content
        assert "Ranking status:    FAILURE" in txt_content
        assert "Legacy status:     FAIL (poor)" in txt_content

        with open(json_path) as f:
            j = json.load(f)
        assert j["validation_status"] == "VALID"
        assert j["sampling_status"] == "SUCCESS"
        assert j["ranking_status"] == "FAILURE"
        assert j["status"] == "FAIL (poor)"




# ------------------------------------------------------------------------------
# #177: derived inputs live with the outputs; scratch is removed
# ------------------------------------------------------------------------------

def test_a_refused_run_writes_no_derived_inputs(tmp_path):
    """The pre-existing-output check runs before anything is derived, so a
    run refused for existing outputs leaves the output directory untouched."""
    out = tmp_path / "validation"
    out.mkdir()
    (out / "validation_report.json").write_text("{}")
    config = ValidationConfig(
        complex=(_FIXTURES_ROOT / "cid3152/expected_complex.pdb"), output=out, figure=False,
    )
    with pytest.raises(ValidationError, match="already exist"):
        RedockingValidator(config).run()
    assert not (out / "derived_inputs").exists()


def test_automatic_mode_writes_the_derived_receptor_under_the_output(tmp_path):
    """The report names config.receptor; in automatic mode that file must be
    the one under <output>/derived_inputs, which outlives the run."""
    from dock2md.ligand_chemistry_restoration import resolve_ligand_resname

    complex_path = (_FIXTURES_ROOT / "cid3152/expected_complex.pdb")
    config = ValidationConfig(complex=complex_path, output=tmp_path / "validation")
    derived = tmp_path / "validation" / "derived_inputs"
    receptor = RedockingValidator(config)._materialize_receptor_from_complex(
        resolve_ligand_resname(complex_path, None), derived)
    assert receptor.parent == derived and receptor.exists()


def test_geometry_perception_leaves_no_scratch_directory(tmp_path, monkeypatch):
    import tempfile as _tempfile
    from dock2md.ligand_chemistry_restoration import (
        resolve_ligand_resname, restore_ligand_chemistry_from_complex_via_geometry,
    )

    monkeypatch.setattr(_tempfile, "tempdir", str(tmp_path))
    complex_path = (_FIXTURES_ROOT / "cid3152/expected_complex.pdb")
    restore_ligand_chemistry_from_complex_via_geometry(
        complex_path, resolve_ligand_resname(complex_path, None))
    assert not list(tmp_path.glob("dock2md_geometry_ligand_*"))


# ==========================================================
# DD-444: a pose that cannot be reconstructed does not void the redock
# ==========================================================


class TestPoseLeftOut:
    """
    Found on a fresh Colab T4 (2026-10-28): GNINA seed 5 on a propylphenol
    redock emitted a strained pose 3 (terminal methyl 2.36 A from a ring
    carbon), F-C1's hydrogen guard rightly refused it, and one refusal voided
    all nine poses, including the top-scored pose's verdict.
    """

    def test_sampling_status_failure_becomes_incomplete_when_a_pose_is_left_out(self):
        from dock2md.redocking_validation import _classify_sampling_status

        good, bad = REDOCKING_RMSD_ACCEPTABLE_A - 0.1, REDOCKING_RMSD_ACCEPTABLE_A + 0.1
        assert _classify_sampling_status(good) == "SUCCESS"
        assert _classify_sampling_status(bad) == "FAILURE"
        # a SUCCESS stands: a reconstructed pose is inside the cutoff
        assert _classify_sampling_status(good, poses_excluded=True) == "SUCCESS"
        # a FAILURE cannot be attested when a pose was left out
        assert _classify_sampling_status(bad, poses_excluded=True) == "INCOMPLETE"

    def _fail_pose(self, monkeypatch, pose_to_fail):
        from dock2md.chemistry import CoordinateTransferError
        from dock2md.redocking_validation import BuildEngine

        original = BuildEngine.reconstruct

        def _reconstruct(self, pose, *args, **kwargs):
            if pose == pose_to_fail:
                raise CoordinateTransferError("2 hydrogen(s) are misplaced (F-C1) [test]")
            return original(self, pose, *args, **kwargs)

        monkeypatch.setattr(BuildEngine, "reconstruct", _reconstruct)

    def test_a_non_top_pose_is_left_out_and_reported(
        self, monkeypatch, tmp_path, cid3152_receptor, cid3152_docking, cid3152_ligand,
    ):
        baseline = _run_validation(
            monkeypatch, tmp_path / "base",
            cid3152_receptor=cid3152_receptor, cid3152_docking=cid3152_docking,
            cid3152_ligand=cid3152_ligand,
        )
        assert baseline.failed_poses == []
        victim = next(p.pose for p in baseline.poses if p.pose != baseline.top_scored_pose)

        self._fail_pose(monkeypatch, victim)
        report = _run_validation(
            monkeypatch, tmp_path / "left_out",
            cid3152_receptor=cid3152_receptor, cid3152_docking=cid3152_docking,
            cid3152_ligand=cid3152_ligand,
        )

        assert [f.pose for f in report.failed_poses] == [victim]
        assert report.num_poses == baseline.num_poses - 1
        assert victim not in {p.pose for p in report.poses}
        # the top-scored pose's verdict is untouched
        assert report.top_scored_pose == baseline.top_scored_pose
        assert report.top_scored_rmsd == pytest.approx(baseline.top_scored_rmsd)
        assert report.status == baseline.status

        data = json.loads((tmp_path / "left_out" / "validation" / "validation_report.json").read_text())
        assert data["num_poses_docked"] == baseline.num_poses
        assert data["failed_poses"][0]["pose"] == victim
        assert "F-C1" in data["failed_poses"][0]["reason"]
        text = (tmp_path / "left_out" / "validation" / "validation_report.txt").read_text()
        assert "Poses left out" in text and f"pose {victim}" in text

    def test_a_failing_top_scored_pose_still_stops_the_run(
        self, monkeypatch, tmp_path, cid3152_receptor, cid3152_docking, cid3152_ligand,
    ):
        baseline = _run_validation(
            monkeypatch, tmp_path / "base",
            cid3152_receptor=cid3152_receptor, cid3152_docking=cid3152_docking,
            cid3152_ligand=cid3152_ligand,
        )
        self._fail_pose(monkeypatch, baseline.top_scored_pose)
        with pytest.raises(ValidationError, match=f"Reconstruction failed for pose {baseline.top_scored_pose}"):
            _run_validation(
                monkeypatch, tmp_path / "top",
                cid3152_receptor=cid3152_receptor, cid3152_docking=cid3152_docking,
                cid3152_ligand=cid3152_ligand,
            )


# ==========================================================
# Issue #582: the hydrogen guard on the CRYSTAL ligand, before docking
# ==========================================================


class TestCrystalLigandHydrogenRefusal:
    """
    `validate-docking` used to rebuild the hydrogens of the crystal ligand's own coordinates
    before it docked anything, and the F-C1 guard refused that rebuild for 2 of the 85 Astex
    systems (1S3V_TQD: the dock ligand's chemistry calls a planar atom sp3; 1XOQ_ROF: a distorted
    cyclopropyl in the crystal). The crystal reference is now heavy-atom only (it passes
    `rebuild_hydrogens=False`), so that guard no longer applies to it. A transfer for another
    reason (stereochemistry, an unmapped atom) is still refused, and the message must say it
    concerns the crystal ligand and that nothing had been docked.
    """

    def test_refusal_names_the_crystal_ligand_and_says_no_docking_ran(
        self, monkeypatch, tmp_path, cid3152_receptor, cid3152_ligand,
    ):
        from dock2md.exceptions import CoordinateTransferError

        created: list[str] = []

        class _RefusingTransfer:
            def __init__(self, reference, mapping, rebuild_hydrogens=True):
                # the crystal reference must be built without hydrogen rebuilding (#582)
                assert rebuild_hydrogens is False

            def transfer(self):
                raise CoordinateTransferError(
                    "Declared stereochemistry is contradicted by the pose at atom 7 (DD-242)."
                )

        def _no_runner(engine_name, **kwargs):
            created.append(engine_name)
            raise AssertionError("the docking runner must not be created after this refusal")

        monkeypatch.setattr("dock2md.redocking_validation.CoordinateTransfer", _RefusingTransfer)
        monkeypatch.setattr("dock2md.redocking_validation.get_docking_runner", _no_runner)
        config = ValidationConfig(
            receptor=cid3152_receptor, crystal_ligand=cid3152_ligand, dock_ligand=cid3152_ligand,
            output=tmp_path / "validation", figure=False, check_spatial_alignment=False,
        )
        with pytest.raises(ValidationError) as excinfo:
            RedockingValidator(config).run()

        message = str(excinfo.value)
        assert "crystal ligand" in message and "before docking" in message
        assert "DD-242" in message  # the original reason is kept
        assert excinfo.value.fix_suggestion and "No docking was run" in excinfo.value.fix_suggestion
        assert "not a docked pose" in excinfo.value.fix_suggestion
        assert created == []
