#!/usr/bin/env python3
"""
Dock2MD `md plot` -- publication-style comparison figures from EXISTING
analysis CSVs, for a single (non-batch) `dock2md md run` or any ad-hoc set
of Dock2MD analysis outputs the user wants to overlay.

This is the same `comparison_plots.py` engine `md batch`'s combined_results
uses -- a `dock2md md batch` figure and a `dock2md md plot` figure are
visually identical (same palette, typography, DPI, output naming). This
module owns none of the styling; it only turns user input (files, labels, a
metric) into the ``label -> (xs, ys)`` series dict the engine expects.

Deliberately scoped: `md plot` is a Dock2MD ANALYSIS-OUTPUT visualizer, not
a generic CSV plotting utility. It only accepts the five recognized Dock2MD
analysis CSV shapes (rmsd.csv / ligand_rmsd.csv / rmsf.csv /
radius_of_gyration.csv / sasa.csv, or any file when the caller states
--metric explicitly) and
refuses anything that doesn't match the expected column schema, with a
message telling the user exactly what was expected -- silently plotting an
unrelated CSV as if it were an RMSD trace would be a wrong figure, not a
missing feature.

Unlike `md batch`'s multiple_ligands (which can, for one specific input
shape, CONFIRM every item shares the same receptor before combining RMSF --
see `md_batch_orchestrator._detect_same_receptor`), `md plot`'s inputs are
files the user names directly with no batch provenance to check. It never
tries to infer or gate scientific comparability -- the user explicitly
chose these files to overlay; Dock2MD only warns, once, that it has not
verified they are comparable.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Optional, Sequence

import yaml

from .comparison_plots import (
    assign_styles,
    write_ligand_rmsd_comparison,
    write_radius_of_gyration_comparison,
    write_rmsd_comparison,
    write_rmsf_comparison,
    write_sasa_comparison,
)
from .exceptions import Dock2MDError


class MdPlotError(Dock2MDError, ValueError):
    """Raised when `md plot` input (files, YAML spec, CLI args) is invalid.

    A `Dock2MDError` so the CLI reports it as a typed refusal
    (`DOCK2MD_OUTCOME: typed_error`), not as an unexpected crash; still a
    `ValueError` so existing handlers and tests that catch that keep working
    (same pattern as `BatchConfigError`, DD-337).
    """


@dataclass(frozen=True)
class MetricSpec:
    filename: str            # the recognized Dock2MD analysis CSV name
    x_column: str
    y_column: str
    x_scale: Optional[float]  # None = no conversion (e.g. residue number)
    writer: object            # one of comparison_plots.write_*_comparison


# Column names as actually written by structural_analysis.py's
# write_rmsd_csv / write_rmsf_csv / write_radius_of_gyration_csv /
# write_sasa_csv -- this module reads exactly what `md run` produces, no
# second schema. SASA uses ligand_sasa_nm2 (the per-ligand column), matching
# md_batch_orchestrator's combined_results choice -- not complex_sasa_nm2,
# which is receptor-surface noise, not a per-ligand comparison.
METRIC_REGISTRY = {
    "rmsd": MetricSpec("rmsd.csv", "time_ps", "rmsd_nm", 0.001, write_rmsd_comparison),
    "ligand_rmsd": MetricSpec(
        "ligand_rmsd.csv", "time_ps", "rmsd_nm", 0.001, write_ligand_rmsd_comparison,
    ),
    "radius_of_gyration": MetricSpec(
        "radius_of_gyration.csv", "time_ps", "radius_of_gyration_nm", 0.001,
        write_radius_of_gyration_comparison,
    ),
    "sasa": MetricSpec("sasa.csv", "time_ps", "ligand_sasa_nm2", 0.001, write_sasa_comparison),
    "rmsf": MetricSpec("rmsf.csv", "residue_id", "rmsf_nm", None, write_rmsf_comparison),
}


@dataclass(frozen=True)
class PlotSeriesSpec:
    file: Path
    label: str


def detect_metric(path: Path) -> Optional[str]:
    """
    Infer a metric ONLY from a recognized Dock2MD output filename (exact
    basename match, case-insensitive) -- never a substring/fuzzy guess, so
    an unrelated file never silently becomes "close enough" to an RMSD
    trace. Returns None when the filename isn't recognized; the caller must
    then require --metric.
    """
    name = Path(path).name.lower()
    for metric, spec in METRIC_REGISTRY.items():
        if name == spec.filename:
            return metric
    return None


def _resolve_metric(specs: Sequence[PlotSeriesSpec], explicit_metric: Optional[str]) -> str:
    if explicit_metric is not None:
        metric = explicit_metric.strip().lower()
        if metric not in METRIC_REGISTRY:
            raise MdPlotError(
                f"unknown --metric {explicit_metric!r}; choose from {tuple(METRIC_REGISTRY)}"
            )
        return metric

    detected = {detect_metric(s.file) for s in specs}
    if None in detected:
        unrecognized = [str(s.file) for s in specs if detect_metric(s.file) is None]
        raise MdPlotError(
            "could not infer a metric from filename for: " + ", ".join(unrecognized) + ". "
            "Recognized Dock2MD output filenames are "
            f"{sorted(spec.filename for spec in METRIC_REGISTRY.values())}. "
            "Pass --metric explicitly (or set 'metric:' in --config) for files under a "
            "different name."
        )
    if len(detected) > 1:
        raise MdPlotError(
            f"input files imply different metrics ({sorted(detected)}); "
            "`md plot` produces one figure per invocation -- plot each metric separately, "
            "or pass --metric to force one interpretation for every file."
        )
    return detected.pop()


def _read_metric_csv(path: Path, metric: str) -> tuple:
    spec = METRIC_REGISTRY[metric]
    if not path.exists():
        raise MdPlotError(f"input file not found: {path}")
    with path.open("r", newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        fieldnames = reader.fieldnames or []
        if spec.x_column not in fieldnames or spec.y_column not in fieldnames:
            raise MdPlotError(
                f"cannot plot '{path}' as {metric.upper()}: required columns "
                f"'{spec.x_column}' and '{spec.y_column}' were not found "
                f"(file has: {fieldnames}). Use --metric only when the file follows the "
                f"Dock2MD {metric} output format ('{spec.filename}')."
            )
        xs, ys = [], []
        scale = spec.x_scale if spec.x_scale is not None else 1.0
        for row_num, row in enumerate(reader, start=2):  # row 1 is the header
            for column in (spec.x_column, spec.y_column):
                try:
                    float(row[column])
                except ValueError:
                    raise MdPlotError(
                        f"cannot plot '{path}' as {metric.upper()}: invalid numeric value "
                        f"in row {row_num}, column '{column}': {row[column]!r}"
                    ) from None
            xs.append(float(row[spec.x_column]) * scale)
            ys.append(float(row[spec.y_column]))
    if not xs:
        raise MdPlotError(f"'{path}' has no data rows")
    return xs, ys


def _default_label(path: Path) -> str:
    """
    Real Dock2MD analysis outputs are always named exactly `rmsd.csv`,
    `rmsf.csv`, etc. -- so a plain positional file's label defaults to its
    PARENT directory name (e.g. `JZ4/rmsd.csv` -> "JZ4") when the filename
    itself is one of the recognized metric filenames, since defaulting to
    the filename stem ("rmsd") would collide immediately across every
    realistic multi-file invocation. Anything else falls back to its own
    stem, same as before.
    """
    recognized = {spec.filename for spec in METRIC_REGISTRY.values()}
    if path.name.lower() in recognized and path.parent != Path("."):
        return path.parent.name
    return path.stem


def parse_series_args(
    files: Sequence[str],
    series_args: Sequence[str],
    label: Optional[str],
) -> list:
    """
    Builds the requested series from plain positional files and/or
    `--series FILE=LABEL` flags. `=` (not `:`) is the separator
    deliberately -- a Windows path (`C:\\...`) contains `:`, so a `:`
    separator would be ambiguous; `=` never appears in a valid path.

    A bare positional file's label defaults per `_default_label`; `--label`
    overrides that default but only applies when there is exactly one
    series total (it would be ambiguous against several files/labels).
    """
    if label is not None and (len(files) + len(series_args)) != 1:
        raise MdPlotError(
            "--label only applies to a single input file/series; use --series FILE=LABEL "
            "(or a --config YAML) to label multiple files"
        )

    specs = []
    for raw in files:
        path = Path(raw)
        specs.append(PlotSeriesSpec(path, label if label is not None else _default_label(path)))
    for raw in series_args:
        if "=" not in raw:
            raise MdPlotError(f"--series expects FILE=LABEL, got {raw!r}")
        file_part, label_part = raw.split("=", 1)
        file_part, label_part = file_part.strip(), label_part.strip()
        if not file_part or not label_part:
            raise MdPlotError(f"--series expects FILE=LABEL, got {raw!r}")
        specs.append(PlotSeriesSpec(Path(file_part), label_part))

    if not specs:
        raise MdPlotError("no input files given -- pass file paths, --series, or --config")
    return specs


def load_config_spec(path: Path) -> tuple:
    """
    Parses a `--config plot_spec.yaml` file:

        metric: rmsd
        plots:
          - label: JZ4
            file: JZ4/rmsd.csv
          - label: LIG2
            file: LIG2/rmsd.csv

    Deliberately data-only -- no color/line-style/font/DPI keys here; that
    is `comparison_plots.py`'s job, uniformly, for every Dock2MD figure.
    `file:` paths are resolved relative to the YAML's own directory (same
    convention as `md_batch.yaml`'s per-ligand file fields).
    """
    path = Path(path)
    if not path.exists():
        raise MdPlotError(f"Plot config '{path}' does not exist.")
    if path.is_dir():
        raise MdPlotError(f"Plot config '{path}' is a directory, not a YAML file.")
    try:
        with path.open("r", encoding="utf-8") as handle:
            document = yaml.safe_load(handle) or {}
    except (OSError, UnicodeDecodeError) as exc:
        raise MdPlotError(f"Could not read plot config '{path}': {exc}") from exc
    except yaml.YAMLError as exc:
        raise MdPlotError(f"Invalid YAML in plot config '{path}': {exc}") from exc
    if not isinstance(document, dict):
        raise MdPlotError(f"{path}: expected a YAML mapping at the top level")

    metric = document.get("metric")
    if metric is not None:
        metric = str(metric).strip().lower()

    raw_plots = document.get("plots")
    if not isinstance(raw_plots, list) or not raw_plots:
        raise MdPlotError(f"{path}: 'plots' must be a non-empty list of {{label, file}} entries")

    base_dir = path.parent
    specs = []
    for i, entry in enumerate(raw_plots):
        if not isinstance(entry, dict) or "file" not in entry or "label" not in entry:
            raise MdPlotError(f"{path}: plots[{i}] must have 'label' and 'file'")
        file_path = Path(entry["file"])
        if not file_path.is_absolute():
            file_path = base_dir / file_path
        specs.append(PlotSeriesSpec(file_path, str(entry["label"])))
    return metric, specs


COMPARABILITY_NOTE = (
    "note: `md plot` overlays exactly the files you named -- it does not check whether "
    "they are scientifically comparable (same receptor, same protocol, same length). "
    "That judgment is yours."
)


def run_md_plot(
    *,
    files: Sequence[str] = (),
    series_args: Sequence[str] = (),
    config: Optional[Path] = None,
    metric: Optional[str] = None,
    label: Optional[str] = None,
    out_dir: Path,
    formats: Sequence[str],
) -> Path:
    """
    Builds the series dict from whichever input form was given and writes
    one comparison figure via the same engine `md batch` uses. Returns the
    output directory. Prints `COMPARABILITY_NOTE` when more than one series
    is being overlaid (a single-series figure needs no such warning).
    """
    if config is not None:
        if files or series_args:
            raise MdPlotError("--config cannot be combined with positional files or --series")
        if label is not None:
            raise MdPlotError(
                "--label cannot be combined with --config -- labels come from the YAML's "
                "own 'plots: [{label, file}, ...]' entries"
            )
        config_metric, specs = load_config_spec(Path(config))
        if metric is None:
            metric = config_metric
    else:
        specs = parse_series_args(files, series_args, label)

    resolved_metric = _resolve_metric(specs, metric)
    spec_for_metric = METRIC_REGISTRY[resolved_metric]

    series = {}
    for item in specs:
        if item.label in series:
            raise MdPlotError(f"duplicate label {item.label!r} -- labels must be unique")
        series[item.label] = _read_metric_csv(item.file, resolved_metric)

    out_dir = Path(out_dir)
    style_map = assign_styles(list(series.keys()))
    spec_for_metric.writer(series, out_dir, formats=formats, style_map=style_map)

    if len(series) > 1:
        print(COMPARABILITY_NOTE)
    return out_dir
