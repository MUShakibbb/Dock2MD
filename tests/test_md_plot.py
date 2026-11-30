#!/usr/bin/env python3
"""
Tests for `dock2md md plot` -- post-hoc comparison figures from existing
Dock2MD analysis CSVs (single-run or ad-hoc multi-file), reusing the same
`comparison_plots.py` engine `md batch`'s combined_results uses.
"""

from __future__ import annotations

import csv
from pathlib import Path

import pytest

from dock2md.md_plot import (
    METRIC_REGISTRY,
    MdPlotError,
    PlotSeriesSpec,
    _default_label,
    _read_metric_csv,
    _resolve_metric,
    detect_metric,
    load_config_spec,
    parse_series_args,
    run_md_plot,
)


def _write_rmsd_csv(path: Path, values) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["time_ps", "rmsd_nm"])
        for i, v in enumerate(values):
            writer.writerow([i * 10, v])


def _write_rmsf_csv(path: Path, values) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["residue_id", "rmsf_nm"])
        for i, v in enumerate(values, start=1):
            writer.writerow([i, v])


def _write_sasa_csv(path: Path, ligand_values) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["time_ps", "complex_sasa_nm2", "ligand_sasa_nm2"])
        for i, v in enumerate(ligand_values):
            writer.writerow([i * 10, 99.9, v])


# ---------------------------------------------------------------------------
# Metric detection
# ---------------------------------------------------------------------------

def test_detect_metric_recognizes_all_five_filenames():
    assert detect_metric(Path("x/rmsd.csv")) == "rmsd"
    assert detect_metric(Path("x/ligand_rmsd.csv")) == "ligand_rmsd"  # DD-313
    assert detect_metric(Path("x/rmsf.csv")) == "rmsf"
    assert detect_metric(Path("x/radius_of_gyration.csv")) == "radius_of_gyration"
    assert detect_metric(Path("x/sasa.csv")) == "sasa"


def test_detect_metric_is_case_insensitive():
    assert detect_metric(Path("x/RMSD.CSV")) == "rmsd"


def test_detect_metric_returns_none_for_unrecognized_filename():
    assert detect_metric(Path("x/result.csv")) is None


def test_detect_metric_does_not_substring_match():
    # "my_rmsd_backup.csv" contains "rmsd" but is not the recognized filename.
    assert detect_metric(Path("x/my_rmsd_backup.csv")) is None


def test_resolve_metric_infers_when_all_files_agree():
    specs = [PlotSeriesSpec(Path("A/rmsd.csv"), "A"), PlotSeriesSpec(Path("B/rmsd.csv"), "B")]
    assert _resolve_metric(specs, None) == "rmsd"


def test_resolve_metric_requires_explicit_metric_for_unrecognized_filename():
    specs = [PlotSeriesSpec(Path("A/result.csv"), "A")]
    with pytest.raises(MdPlotError, match="could not infer a metric"):
        _resolve_metric(specs, None)


def test_resolve_metric_rejects_mixed_metrics_without_override():
    specs = [PlotSeriesSpec(Path("A/rmsd.csv"), "A"), PlotSeriesSpec(Path("B/rmsf.csv"), "B")]
    with pytest.raises(MdPlotError, match="imply different metrics"):
        _resolve_metric(specs, None)


def test_resolve_metric_explicit_override_wins():
    specs = [PlotSeriesSpec(Path("A/result.csv"), "A")]
    assert _resolve_metric(specs, "rmsd") == "rmsd"


def test_resolve_metric_rejects_unknown_metric_name():
    specs = [PlotSeriesSpec(Path("A/rmsd.csv"), "A")]
    with pytest.raises(MdPlotError, match="unknown --metric"):
        _resolve_metric(specs, "not_a_metric")


# ---------------------------------------------------------------------------
# CSV schema validation
# ---------------------------------------------------------------------------

def test_read_metric_csv_reads_rmsd_and_converts_ps_to_ns(tmp_path):
    path = tmp_path / "rmsd.csv"
    _write_rmsd_csv(path, [0.1, 0.2, 0.3])
    xs, ys = _read_metric_csv(path, "rmsd")
    assert xs == [0.0, 0.01, 0.02]
    assert ys == [0.1, 0.2, 0.3]


def test_read_metric_csv_rmsf_uses_residue_number_unscaled(tmp_path):
    path = tmp_path / "rmsf.csv"
    _write_rmsf_csv(path, [0.05, 0.06, 0.07])
    xs, ys = _read_metric_csv(path, "rmsf")
    assert xs == [1, 2, 3]
    assert ys == [0.05, 0.06, 0.07]


def test_read_metric_csv_sasa_uses_ligand_column_not_complex(tmp_path):
    path = tmp_path / "sasa.csv"
    _write_sasa_csv(path, [1.1, 1.2])
    xs, ys = _read_metric_csv(path, "sasa")
    assert ys == [1.1, 1.2]  # ligand_sasa_nm2, not the 99.9 complex_sasa_nm2 column


def test_read_metric_csv_rejects_missing_columns(tmp_path):
    path = tmp_path / "rmsd.csv"
    path.write_text("wrong_col,other_col\n1,2\n", encoding="utf-8")
    with pytest.raises(MdPlotError, match="required columns"):
        _read_metric_csv(path, "rmsd")


def test_read_metric_csv_rejects_missing_file(tmp_path):
    with pytest.raises(MdPlotError, match="not found"):
        _read_metric_csv(tmp_path / "missing.csv", "rmsd")


def test_read_metric_csv_rejects_empty_file(tmp_path):
    path = tmp_path / "rmsd.csv"
    path.write_text("time_ps,rmsd_nm\n", encoding="utf-8")
    with pytest.raises(MdPlotError, match="no data rows"):
        _read_metric_csv(path, "rmsd")


def test_read_metric_csv_rejects_non_numeric_value(tmp_path):
    path = tmp_path / "rmsd.csv"
    path.write_text("time_ps,rmsd_nm\n0,0.12\n10,N/A\n", encoding="utf-8")
    with pytest.raises(MdPlotError, match=r"row 3, column 'rmsd_nm': 'N/A'"):
        _read_metric_csv(path, "rmsd")


# ---------------------------------------------------------------------------
# Series/label parsing
# ---------------------------------------------------------------------------

def test_default_label_uses_parent_dir_for_recognized_filename():
    assert _default_label(Path("results/JZ4/rmsd.csv")) == "JZ4"


def test_default_label_uses_stem_for_unrecognized_filename():
    assert _default_label(Path("results/my_result.csv")) == "my_result"


def test_parse_series_args_plain_files_get_parent_dir_labels():
    specs = parse_series_args(["A/rmsd.csv", "B/rmsd.csv"], [], None)
    assert [s.label for s in specs] == ["A", "B"]


def test_parse_series_args_series_flag_uses_equals_separator():
    specs = parse_series_args([], ["A/rmsd.csv=JZ4", "B/rmsd.csv=LIG2"], None)
    assert [(s.file.as_posix(), s.label) for s in specs] == [("A/rmsd.csv", "JZ4"), ("B/rmsd.csv", "LIG2")]


def test_parse_series_args_series_flag_tolerates_windows_drive_path():
    specs = parse_series_args([], [r"C:\Users\me\rmsd.csv=JZ4"], None)
    assert specs[0].label == "JZ4"
    assert str(specs[0].file) == r"C:\Users\me\rmsd.csv"


def test_parse_series_args_series_missing_equals_sign_rejected():
    with pytest.raises(MdPlotError, match="FILE=LABEL"):
        parse_series_args([], ["A/rmsd.csv"], None)


def test_parse_series_args_label_flag_applies_to_single_file():
    specs = parse_series_args(["A/rmsd.csv"], [], "MyLigand")
    assert specs[0].label == "MyLigand"


def test_parse_series_args_label_flag_rejected_for_multiple_files():
    with pytest.raises(MdPlotError, match="single input"):
        parse_series_args(["A/rmsd.csv", "B/rmsd.csv"], [], "MyLigand")


def test_parse_series_args_requires_at_least_one_input():
    with pytest.raises(MdPlotError, match="no input files"):
        parse_series_args([], [], None)


# ---------------------------------------------------------------------------
# --config YAML spec
# ---------------------------------------------------------------------------

def test_load_config_spec_parses_metric_and_plots(tmp_path):
    (tmp_path / "A").mkdir()
    spec_path = tmp_path / "plot_spec.yaml"
    spec_path.write_text(
        "metric: rmsd\n"
        "plots:\n"
        "  - label: JZ4\n"
        "    file: A/rmsd.csv\n",
        encoding="utf-8",
    )
    metric, specs = load_config_spec(spec_path)
    assert metric == "rmsd"
    assert specs[0].label == "JZ4"
    assert specs[0].file == tmp_path / "A" / "rmsd.csv"  # resolved relative to the YAML


def test_load_config_spec_rejects_empty_plots(tmp_path):
    spec_path = tmp_path / "plot_spec.yaml"
    spec_path.write_text("metric: rmsd\nplots: []\n", encoding="utf-8")
    with pytest.raises(MdPlotError, match="non-empty list"):
        load_config_spec(spec_path)


def test_load_config_spec_rejects_entry_missing_label_or_file(tmp_path):
    spec_path = tmp_path / "plot_spec.yaml"
    spec_path.write_text("plots:\n  - file: A/rmsd.csv\n", encoding="utf-8")
    with pytest.raises(MdPlotError, match="label.*file"):
        load_config_spec(spec_path)


def test_load_config_spec_does_not_accept_style_keys(tmp_path):
    # The YAML spec is data-only -- style keys are simply ignored, not an error,
    # but they must never reach the plotting engine's own style decisions.
    spec_path = tmp_path / "plot_spec.yaml"
    (tmp_path / "A").mkdir()
    spec_path.write_text(
        "metric: rmsd\n"
        "color: red\n"
        "plots:\n"
        "  - label: JZ4\n"
        "    file: A/rmsd.csv\n",
        encoding="utf-8",
    )
    metric, specs = load_config_spec(spec_path)
    assert metric == "rmsd"  # parsed fine; the stray 'color' key is simply unused


# ---------------------------------------------------------------------------
# End-to-end run_md_plot
# ---------------------------------------------------------------------------

def test_run_md_plot_single_file_writes_csv_and_tiff(tmp_path):
    src = tmp_path / "JZ4" / "rmsd.csv"
    _write_rmsd_csv(src, [0.1, 0.15, 0.2])
    out_dir = tmp_path / "out"
    run_md_plot(files=[str(src)], out_dir=out_dir, formats=("tiff",))
    assert (out_dir / "rmsd_comparison.csv").exists()
    assert (out_dir / "rmsd_comparison.tiff").exists()
    rows = (out_dir / "rmsd_comparison.csv").read_text().splitlines()
    assert rows[0] == "ligand,time,value"
    assert rows[1].startswith("JZ4,")  # parent-dir label, not "rmsd"


def test_run_md_plot_multiple_files_overlay_and_print_comparability_note(tmp_path, capsys):
    a = tmp_path / "A" / "rmsd.csv"
    b = tmp_path / "B" / "rmsd.csv"
    _write_rmsd_csv(a, [0.1, 0.2])
    _write_rmsd_csv(b, [0.3, 0.4])
    out_dir = tmp_path / "out"
    run_md_plot(files=[str(a), str(b)], out_dir=out_dir, formats=("svg",))
    csv_text = (out_dir / "rmsd_comparison.csv").read_text()
    assert "A," in csv_text and "B," in csv_text
    captured = capsys.readouterr()
    assert "does not check whether" in captured.out


def test_run_md_plot_single_file_no_comparability_note(tmp_path, capsys):
    src = tmp_path / "JZ4" / "rmsd.csv"
    _write_rmsd_csv(src, [0.1, 0.2])
    run_md_plot(files=[str(src)], out_dir=tmp_path / "out", formats=("svg",))
    captured = capsys.readouterr()
    assert "does not check whether" not in captured.out


def test_run_md_plot_via_config(tmp_path):
    (tmp_path / "A").mkdir()
    (tmp_path / "B").mkdir()
    _write_rmsd_csv(tmp_path / "A" / "rmsd.csv", [0.1, 0.2])
    _write_rmsd_csv(tmp_path / "B" / "rmsd.csv", [0.3, 0.4])
    spec_path = tmp_path / "plot_spec.yaml"
    spec_path.write_text(
        "metric: rmsd\n"
        "plots:\n"
        "  - label: JZ4\n"
        "    file: A/rmsd.csv\n"
        "  - label: LIG2\n"
        "    file: B/rmsd.csv\n",
        encoding="utf-8",
    )
    out_dir = tmp_path / "out"
    run_md_plot(config=spec_path, out_dir=out_dir, formats=("svg",))
    csv_text = (out_dir / "rmsd_comparison.csv").read_text()
    assert "JZ4," in csv_text and "LIG2," in csv_text


def test_run_md_plot_config_rejects_label_flag(tmp_path):
    (tmp_path / "A").mkdir()
    _write_rmsd_csv(tmp_path / "A" / "rmsd.csv", [0.1, 0.2])
    spec_path = tmp_path / "plot_spec.yaml"
    spec_path.write_text(
        "metric: rmsd\nplots:\n  - label: JZ4\n    file: A/rmsd.csv\n", encoding="utf-8",
    )
    with pytest.raises(MdPlotError, match="--label cannot be combined with --config"):
        run_md_plot(config=spec_path, label="Override", out_dir=tmp_path / "out", formats=("svg",))


def test_run_md_plot_config_cannot_combine_with_positional_files(tmp_path):
    spec_path = tmp_path / "plot_spec.yaml"
    spec_path.write_text("plots:\n  - {label: A, file: A/rmsd.csv}\n", encoding="utf-8")
    with pytest.raises(MdPlotError, match="cannot be combined"):
        run_md_plot(files=["A/rmsd.csv"], config=spec_path, out_dir=tmp_path / "out", formats=("svg",))


def test_run_md_plot_rejects_duplicate_labels(tmp_path):
    a = tmp_path / "A" / "rmsd.csv"
    _write_rmsd_csv(a, [0.1, 0.2])
    with pytest.raises(MdPlotError, match="duplicate label"):
        run_md_plot(files=[str(a)], series_args=[f"{a}=A"], out_dir=tmp_path / "out", formats=("svg",))


def test_run_md_plot_rmsf_uses_residue_axis(tmp_path):
    src = tmp_path / "JZ4" / "rmsf.csv"
    _write_rmsf_csv(src, [0.05, 0.06, 0.07])
    out_dir = tmp_path / "out"
    run_md_plot(files=[str(src)], out_dir=out_dir, formats=("svg",))
    rows = (out_dir / "rmsf_comparison.csv").read_text().splitlines()
    assert rows[0] == "ligand,residue,value"


def test_metric_registry_covers_the_overlayable_dock2md_analysis_outputs():
    # DD-313 added ligand_rmsd (the same two columns as rmsd.csv). pca, dssp and
    # interaction occupancy are drawn per run by `md run` but are deliberately not
    # overlaid here: a PCA basis is per-run, so two runs' projections share no axes.
    assert set(METRIC_REGISTRY) == {"rmsd", "ligand_rmsd", "radius_of_gyration", "sasa", "rmsf"}
