"""
analysis_figures.py

DD-313: figures for ONE finished `md run`, drawn from the analysis CSVs that
`AnalysisEngine` already wrote into `<workspace>/analysis/`. Until now
`md run` produced tables and a Markdown report but no figure at all; the only
way to get one was the separate `dock2md md plot`, which overlays several runs
and accepts only four metrics.

This module owns no analysis. It reads the CSV a capability wrote, in the
exact column names `structural_analysis.py` / `trajectory_interactions.py`
write them, and draws it, in the same typography and palette as
`comparison_plots.py` so a `md run` figure and a `md plot` figure look like
one publication. It never smooths or alters the data. A CSV that is absent is
skipped silently (that capability was not requested); one that is present but
does not have the expected columns is reported in the returned failures, never
drawn as if it were something else.

Figures are PNG files in `<analysis>/figures/`. TIFF/SVG and multi-run
overlays remain `md plot`'s job.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Callable, Optional, Sequence

from .comparison_plots import DEFAULT_DPI, DEFAULT_FIGSIZE_IN, _LINE_WIDTH, _OKABE_ITO, _RC_PARAMS

FIGURES_DIRNAME = "figures"
_MAX_INTERACTION_BARS = 20
_LINE_COLOR = _OKABE_ITO[4]  # Okabe-Ito blue, the same first-choice single-series color as md plot


class FigureInputError(ValueError):
    """A CSV was present but did not have the columns the figure needs."""


def _read_columns(path: Path, columns: Sequence[str]) -> dict:
    with Path(path).open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        missing = [c for c in columns if c not in (reader.fieldnames or [])]
        if missing:
            raise FigureInputError(
                f"{Path(path).name} has columns {reader.fieldnames}, expected {list(columns)} "
                f"(missing {missing})"
            )
        data: dict = {c: [] for c in columns}
        for row in reader:
            for c in columns:
                data[c].append(row[c])
    if not data[columns[0]]:
        raise FigureInputError(f"{Path(path).name} has a header and no rows")
    return data


def _floats(values: Sequence[str]) -> list:
    return [float(v) for v in values]


def _new_axes(plt):
    fig, ax = plt.subplots(figsize=DEFAULT_FIGSIZE_IN, dpi=DEFAULT_DPI)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(False)
    ax.tick_params(labelsize=9)
    return fig, ax


def _save(fig, plt, path: Path) -> None:
    fig.tight_layout()
    fig.savefig(path, dpi=DEFAULT_DPI, format="png")
    plt.close(fig)


def _line(plt, csv_path: Path, out_path: Path, *, x: str, y: str, x_scale: Optional[float],
          title: str, x_label: str, y_label: str) -> None:
    data = _read_columns(csv_path, (x, y))
    xs = _floats(data[x])
    if x_scale is not None:
        xs = [v * x_scale for v in xs]
    fig, ax = _new_axes(plt)
    ax.plot(xs, _floats(data[y]), color=_LINE_COLOR, linewidth=_LINE_WIDTH)
    ax.set_xlabel(x_label, fontsize=11, fontweight="bold")
    ax.set_ylabel(y_label, fontsize=11, fontweight="bold")
    ax.set_title(title, fontsize=11, pad=8)
    _save(fig, plt, out_path)


def _pca(plt, analysis_dir: Path, out_path: Path) -> None:
    data = _read_columns(analysis_dir / "pca_projection.csv", ("time_ps", "PC1_nm", "PC2_nm"))
    times_ns = [v / 1000.0 for v in _floats(data["time_ps"])]
    x_label, y_label = "PC1 (nm)", "PC2 (nm)"
    variance_path = analysis_dir / "pca_variance.csv"
    if variance_path.exists():
        # Labels only: the fraction of variance each component carries, as the
        # variance file records it. A malformed variance file just leaves the
        # plain labels, since the projection itself is intact.
        try:
            cumulated = _floats(_read_columns(variance_path, ("component", "cumulated_variance"))["cumulated_variance"])
            if len(cumulated) >= 2:
                x_label = f"PC1 ({cumulated[0] * 100:.1f}% of variance)"
                y_label = f"PC2 ({(cumulated[1] - cumulated[0]) * 100:.1f}% of variance)"
        except (FigureInputError, ValueError):
            pass
    fig, ax = _new_axes(plt)
    points = ax.scatter(
        _floats(data["PC1_nm"]), _floats(data["PC2_nm"]), c=times_ns, cmap="viridis", s=14,
        edgecolors="none",
    )
    colorbar = fig.colorbar(points, ax=ax)
    colorbar.set_label("Time (ns)", fontsize=10)
    ax.set_xlabel(x_label, fontsize=11, fontweight="bold")
    ax.set_ylabel(y_label, fontsize=11, fontweight="bold")
    ax.set_title("Principal Component Projection", fontsize=11, pad=8)
    _save(fig, plt, out_path)


# DSSP's eight codes, grouped the usual three-state way. Anything else
# (turn T, bend S, coil '-', or a code a future DSSP adds) is "other".
_DSSP_HELIX = frozenset("HGI")
_DSSP_STRAND = frozenset("EB")


def _dssp(plt, csv_path: Path, out_path: Path) -> None:
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch

    with Path(csv_path).open(newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle)
        header = next(reader, None)
        rows = list(reader)
    if not header or header[0] != "time_ps" or len(header) < 2 or not rows:
        raise FigureInputError(
            f"{Path(csv_path).name} is not a per-frame DSSP table (expected a 'time_ps' column "
            "then one column per residue, and at least one frame)"
        )
    residues = header[1:]
    classes = [
        [1 if code in _DSSP_HELIX else 2 if code in _DSSP_STRAND else 0 for code in row[1:]]
        for row in rows
    ]
    times_ns = [float(row[0]) / 1000.0 for row in rows]
    other, helix, strand = "#DDDDDD", _OKABE_ITO[5], _OKABE_ITO[4]
    fig, ax = _new_axes(plt)
    ax.imshow(
        # residues on y, time on x
        list(map(list, zip(*classes))), aspect="auto", origin="lower", interpolation="nearest",
        cmap=ListedColormap([other, helix, strand]), vmin=0, vmax=2,
        extent=(times_ns[0], times_ns[-1] if times_ns[-1] > times_ns[0] else times_ns[0] + 1.0,
                float(residues[0]), float(residues[-1])),
    )
    ax.set_xlabel("Time (ns)", fontsize=11, fontweight="bold")
    ax.set_ylabel("Residue", fontsize=11, fontweight="bold")
    ax.set_title("Secondary Structure (DSSP)", fontsize=11, pad=8)
    ax.legend(
        handles=[Patch(color=helix, label="Helix (H, G, I)"),
                 Patch(color=strand, label="Strand (E, B)"),
                 Patch(color=other, label="Other")],
        frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=3,
    )
    _save(fig, plt, out_path)


def _interactions(plt, csv_path: Path, out_path: Path) -> None:
    data = _read_columns(csv_path, ("residue", "interaction_type", "occupancy_fraction"))
    entries = sorted(
        zip(data["residue"], data["interaction_type"], _floats(data["occupancy_fraction"])),
        key=lambda e: e[2], reverse=True,
    )[:_MAX_INTERACTION_BARS]
    labels = [f"{residue} ({kind.replace('_', ' ')})" for residue, kind, _ in entries]
    fig, ax = plt.subplots(
        figsize=(DEFAULT_FIGSIZE_IN[0], max(2.2, 0.28 * len(entries) + 1.2)), dpi=DEFAULT_DPI,
    )
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.barh(range(len(entries)), [e[2] * 100.0 for e in entries], color=_LINE_COLOR)
    ax.set_yticks(range(len(entries)))
    ax.set_yticklabels(labels, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel("Occupancy (% of frames)", fontsize=11, fontweight="bold")
    ax.set_title("Ligand-Protein Interaction Occupancy", fontsize=11, pad=8)
    _save(fig, plt, out_path)


def write_analysis_figures(analysis_dir: Path) -> tuple[dict, dict]:
    """
    Draw a figure for every recognised CSV in `analysis_dir`, into
    `analysis_dir/figures/`.

    Returns ``(written, failed)``: figure stem -> path, and figure stem ->
    why it could not be drawn. A CSV that does not exist is simply not
    drawn. Without matplotlib nothing is drawn and both are empty (it is an
    optional dependency of the MD extras, not of the analysis itself).
    """

    analysis_dir = Path(analysis_dir)
    try:
        import matplotlib
        matplotlib.use("Agg")  # headless: `md run` is routinely run on a server
        import matplotlib.pyplot as plt
    except ImportError:
        return {}, {}
    except Exception as exc:
        # F-K2: matplotlib is importable but its backend is not usable (a misconfigured `MPLBACKEND`, a
        # broken backend module). Figures are best-effort -- a finished simulation must not abort over
        # them -- but the failure is reported through `failed`, as every other undrawable figure is.
        return {}, {"figures": f"matplotlib is unusable ({type(exc).__name__}: {exc})"}

    out_dir = analysis_dir / FIGURES_DIRNAME
    time_scale = 0.001  # the CSVs record time in ps; figures are in ns

    def line(csv_name: str, stem: str, *, x: str, y: str, x_scale: Optional[float], title: str,
             x_label: str, y_label: str) -> tuple[str, Path, Callable[[Path], None]]:
        return stem, analysis_dir / csv_name, lambda out: _line(
            plt, analysis_dir / csv_name, out, x=x, y=y, x_scale=x_scale,
            title=title, x_label=x_label, y_label=y_label,
        )

    plan = [
        line("rmsd.csv", "rmsd", x="time_ps", y="rmsd_nm", x_scale=time_scale,
             title="RMSD", x_label="Time (ns)", y_label="RMSD (nm)"),
        line("ligand_rmsd.csv", "ligand_rmsd", x="time_ps", y="rmsd_nm", x_scale=time_scale,
             title="Ligand RMSD", x_label="Time (ns)", y_label="Ligand RMSD (nm)"),
        line("radius_of_gyration.csv", "radius_of_gyration", x="time_ps", y="radius_of_gyration_nm",
             x_scale=time_scale, title="Radius of Gyration", x_label="Time (ns)",
             y_label="Radius of gyration (nm)"),
        line("sasa.csv", "sasa", x="time_ps", y="ligand_sasa_nm2", x_scale=time_scale,
             title="Ligand SASA", x_label="Time (ns)", y_label="Ligand SASA (nm²)"),
        line("rmsf.csv", "rmsf", x="residue_id", y="rmsf_nm", x_scale=None,
             title="RMSF", x_label="Residue", y_label="RMSF (nm)"),
        ("pca", analysis_dir / "pca_projection.csv", lambda out: _pca(plt, analysis_dir, out)),
        ("dssp", analysis_dir / "dssp.csv", lambda out: _dssp(plt, analysis_dir / "dssp.csv", out)),
        ("interactions", analysis_dir / "interaction_occupancy.csv",
         lambda out: _interactions(plt, analysis_dir / "interaction_occupancy.csv", out)),
    ]

    written: dict = {}
    failed: dict = {}
    with matplotlib.rc_context(_RC_PARAMS):  # the typography `md plot` uses
        for stem, source, draw in plan:
            if not source.exists():
                continue
            out_dir.mkdir(parents=True, exist_ok=True)
            target = out_dir / f"{stem}.png"
            try:
                draw(target)
            except (FigureInputError, ValueError, OSError, KeyError) as exc:
                failed[stem] = f"{type(exc).__name__}: {exc}"
                plt.close("all")
                if target.exists():
                    target.unlink()  # never leave a half-drawn figure that reads as a result
            else:
                written[stem] = target
    return written, failed
