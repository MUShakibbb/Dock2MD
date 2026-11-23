#!/usr/bin/env python3
"""
Dock2MD comparison plots -- publication-oriented multi-ligand overlay figures.

Deliberately generic at its core: `_write_metric_figure` knows nothing about
batches, ligands, or MDWorkflowConfig -- only plain
``label -> (x values, y values)`` series, a stem, a title and axis labels.
It is used today by `md batch`'s `multiple_ligands` combined_results (one
line per ligand: RMSD/Rg/SASA vs time, RMSF vs residue), and is written to
be reusable later for a single-run comparison feature (e.g. replicas of one
`md run`) without change -- one plotting system, not a second one per entry
point.

`write_rmsd_comparison` / `write_radius_of_gyration_comparison` /
`write_sasa_comparison` / `write_rmsf_comparison` are the four
analysis-specific entry points (per-metric templates: stem, title, axis
labels, x-axis quantity), each a thin, named wrapper over the one shared
style engine -- so every figure this module ever produces looks like it
belongs to the same publication, not four ad-hoc plots.

Publication style, applied uniformly:
  * serif typography (Times New Roman where available, DejaVu Serif --
    bundled with Matplotlib, always available -- as the guaranteed
    fallback), bold axis labels, a small concise title (not a long
    "<METRIC> -- all ligands" banner),
  * the Okabe-Ito colorblind-safe 8-color palette (Okabe & Ito, 2008 --
    the standard reference palette for scientific figures) for up to 8
    series, each ALSO given a distinct line style (solid/dashed/dash-dot/
    dotted) so curves stay distinguishable in grayscale/print; beyond 8
    series a continuous, colorblind-safe colormap (viridis) takes over,
  * no gridlines, no top/right spines -- a clean axis box, not a
    Matplotlib-default diagnostic plot,
  * a frameless, small legend,
  * exported at 300 DPI as LZW-compressed TIFF (small file size at full
    resolution -- see comparison_plots' own history: ~7 MB uncompressed vs
    ~0.1 MB LZW for the same figure) and/or as vector SVG/PNG, per the
    caller's requested ``formats``.

Never smooths or otherwise alters the data it is given -- the long-form CSV
written alongside every figure is the exact same series, unmodified.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Mapping, Optional, Sequence

from .optional_imports import optional_dependency

DEFAULT_DPI = 300
DEFAULT_FIGSIZE_IN = (6.4, 4.0)
DEFAULT_FORMATS = ("tiff", "svg")
VALID_FORMATS = ("tiff", "svg", "png")

# Okabe-Ito colorblind-safe palette (Okabe & Ito, "Color Universal Design",
# 2008) -- the standard reference categorical palette for scientific
# figures, distinguishable under the common forms of color vision
# deficiency. Black is skipped as a data-line color (reserved visually for
# axes/text) except as a last resort.
#
# The reference palette's own 4th color (#F0E442, pure yellow) is too
# low-contrast against a white figure background, so it never appears in
# the common small-N case: pushed to slot 7 AND darkened to darkgoldenrod
# (#B8860B) there. Slot 4 (the position a 4-series figure actually uses)
# is the reddish-purple instead: maximally different in hue from the
# orange/blue/teal already ahead of it, unlike darkgoldenrod alone (a
# first attempt at this fix) which stayed in the same warm/orange family
# as slot 1 and still read as "the same color" at a glance (both
# confirmed directly -- Shakib review). Every other value is the
# unmodified reference Okabe-Ito set, only reordered.
_OKABE_ITO = [
    "#E69F00", "#56B4E9", "#009E73", "#CC79A7",
    "#0072B2", "#D55E00", "#B8860B", "#000000",
]
# Custom dash tuples, not the bare '--'/'-.'/':' named styles. A dotted
# pattern (any spacing) puts less ink on the page per unit length than
# solid/dashed/dash-dot, so it reads as visually lighter no matter how
# dense or how thick the line is -- confirmed directly (Shakib review: the
# 4th series still looked washed out after both the color fix and a denser
# dot spacing). Replaced with dash-dot-dot, whose ink coverage is
# comparable to dashed/dash-dot while staying clearly distinct from both.
_LINE_STYLES = (
    "-",                          # solid
    (0, (5, 2)),                  # dashed
    (0, (4, 1.2, 1, 1.2)),        # dash-dot
    (0, (4, 1, 1, 1, 1, 1)),      # dash-dot-dot -- same visual weight as the others
)
_LINE_WIDTH = 1.6  # thin enough for print, heavy enough for every style to read clearly
_MAX_STYLED_SERIES = len(_OKABE_ITO)  # beyond this, a continuous colormap takes over

_RC_PARAMS = {
    "font.family": "serif",
    "font.serif": ["Times New Roman", "Times", "Nimbus Roman", "DejaVu Serif", "serif"],
    "mathtext.fontset": "stix",  # a serif math face that pairs with Times/STIX
    "axes.linewidth": 0.8,
    "axes.edgecolor": "#333333",
    "font.size": 10,
}


def assign_styles(labels: Sequence[str]) -> dict:
    """
    Deterministic ``label -> (color, linestyle)`` assignment, so the SAME
    ligand keeps the SAME visual identity across every figure it appears
    in -- even when a given metric's series happens to be missing some
    labels (e.g. an item that disabled that particular ANALYSIS entry),
    which would otherwise shift everyone after it in that one figure's own
    positional order (Shakib review).

    Call this ONCE with the full, canonical label set (e.g. every
    completed batch item, in one fixed order) and reuse the returned
    mapping across every `write_*_comparison` call for that batch -- pass
    it as ``style_map``.
    """
    labels = list(labels)
    styles: dict = {}
    if len(labels) <= _MAX_STYLED_SERIES:
        for i, label in enumerate(labels):
            styles[label] = (_OKABE_ITO[i % len(_OKABE_ITO)], _LINE_STYLES[i % len(_LINE_STYLES)])
    else:
        with optional_dependency("matplotlib", needed_for="the comparison-figure colour assignment"):
            import matplotlib
        cmap = matplotlib.colormaps["viridis"]
        denom = max(len(labels) - 1, 1)
        for i, label in enumerate(labels):
            styles[label] = (cmap(i / denom), "-")
    return styles


def _validate_formats(formats: Sequence[str]) -> tuple:
    out = []
    for fmt in formats:
        fmt = str(fmt).lower()
        if fmt not in VALID_FORMATS:
            raise ValueError(f"unsupported figure format {fmt!r}; choose from {VALID_FORMATS}")
        out.append(fmt)
    if not out:
        raise ValueError("at least one figure format is required")
    return tuple(out)


def write_comparison_csv(
    series: Mapping[str, tuple[Sequence[float], Sequence[float]]],
    path: Path,
    *,
    label_name: str = "label",
    x_name: str = "x",
    y_name: str = "value",
) -> None:
    """Long-form CSV: one row per (series, point) -- unmodified, raw data."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow([label_name, x_name, y_name])
        for label, (xs, ys) in series.items():
            for x, y in zip(xs, ys):
                writer.writerow([label, x, y])


def _write_metric_figure(
    series: Mapping[str, tuple[Sequence[float], Sequence[float]]],
    out_dir: Path,
    *,
    stem: str,
    title: str,
    x_label: str,
    y_label: str,
    x_name: str,
    label_name: str = "ligand",
    formats: Sequence[str] = DEFAULT_FORMATS,
    dpi: int = DEFAULT_DPI,
    style_map: Optional[Mapping[str, tuple]] = None,
) -> None:
    """
    Shared style engine: writes ``<stem>.csv`` (long-form, untouched data)
    and ``<stem>.<fmt>`` for each requested format, in Dock2MD's
    publication style (see module docstring). Used only through the four
    named per-metric entry points below.

    ``style_map`` (from `assign_styles`) fixes each label's color/linestyle
    explicitly, so it stays identical across every figure the caller
    produces from the same label set -- even if THIS figure's own
    ``series`` is missing some of those labels. Without one, styles are
    assigned positionally from this call's own label order (fine for a
    single, one-off figure; not for a set of figures sharing labels).
    """
    with optional_dependency("matplotlib", needed_for="writing comparison figures"):
        import matplotlib
        matplotlib.use("Agg")  # headless: `md batch` never has a display
        import matplotlib.pyplot as plt

    formats = _validate_formats(formats)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    write_comparison_csv(
        series, out_dir / f"{stem}.csv",
        label_name=label_name, x_name=x_name, y_name="value",
    )

    labels = list(series.keys())
    styles = style_map if style_map is not None else assign_styles(labels)

    with matplotlib.rc_context(_RC_PARAMS):
        fig, ax = plt.subplots(figsize=DEFAULT_FIGSIZE_IN, dpi=dpi)
        for label in labels:
            xs, ys = series[label]
            color, linestyle = styles[label]
            ax.plot(xs, ys, label=label, color=color, linestyle=linestyle, linewidth=_LINE_WIDTH)

        ax.set_xlabel(x_label, fontsize=11, fontweight="bold")
        ax.set_ylabel(y_label, fontsize=11, fontweight="bold")
        if title:
            ax.set_title(title, fontsize=11, pad=8)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(False)
        ax.tick_params(labelsize=9)
        if labels:
            ax.legend(
                frameon=False, fontsize=9,
                ncol=1 if len(labels) <= 12 else 2, loc="best",
            )
        fig.tight_layout()

        for fmt in formats:
            path = out_dir / f"{stem}.{fmt}"
            if fmt == "tiff":
                fig.savefig(path, dpi=dpi, format="tiff", pil_kwargs={"compression": "tiff_lzw"})
            elif fmt == "svg":
                fig.savefig(path, format="svg")
            else:  # png
                fig.savefig(path, dpi=dpi, format="png")
        plt.close(fig)


# ---------------------------------------------------------------------------
# Per-metric templates -- the concrete vocabulary a Dock2MD figure uses.
# Each takes ``series`` already in DISPLAY units (time in ns, residue
# number) -- unit conversion from a raw per-frame CSV (time_ps) is the
# caller's job, since it is reading a specific analysis file, not this
# module's concern.
# ---------------------------------------------------------------------------
def write_rmsd_comparison(
    series, out_dir: Path, *,
    formats: Sequence[str] = DEFAULT_FORMATS, style_map: Optional[Mapping[str, tuple]] = None,
) -> None:
    _write_metric_figure(
        series, out_dir,
        stem="rmsd_comparison", title="RMSD Comparison",
        x_label="Time (ns)", y_label="RMSD (nm)", x_name="time",
        formats=formats, style_map=style_map,
    )


def write_ligand_rmsd_comparison(
    series, out_dir: Path, *,
    formats: Sequence[str] = DEFAULT_FORMATS, style_map: Optional[Mapping[str, tuple]] = None,
) -> None:
    _write_metric_figure(
        series, out_dir,
        stem="ligand_rmsd_comparison", title="Ligand RMSD Comparison",
        x_label="Time (ns)", y_label="Ligand RMSD (nm)", x_name="time",
        formats=formats, style_map=style_map,
    )


def write_radius_of_gyration_comparison(
    series, out_dir: Path, *,
    formats: Sequence[str] = DEFAULT_FORMATS, style_map: Optional[Mapping[str, tuple]] = None,
) -> None:
    _write_metric_figure(
        series, out_dir,
        stem="radius_of_gyration_comparison", title="Radius of Gyration Comparison",
        x_label="Time (ns)", y_label="Radius of Gyration (nm)", x_name="time",
        formats=formats, style_map=style_map,
    )


def write_sasa_comparison(
    series, out_dir: Path, *,
    formats: Sequence[str] = DEFAULT_FORMATS, style_map: Optional[Mapping[str, tuple]] = None,
) -> None:
    _write_metric_figure(
        series, out_dir,
        stem="sasa_comparison", title="SASA Comparison",
        x_label="Time (ns)", y_label="SASA (nm²)", x_name="time",
        formats=formats, style_map=style_map,
    )


def write_rmsf_comparison(
    series, out_dir: Path, *,
    formats: Sequence[str] = DEFAULT_FORMATS, style_map: Optional[Mapping[str, tuple]] = None,
) -> None:
    _write_metric_figure(
        series, out_dir,
        stem="rmsf_comparison", title="RMSF Comparison",
        x_label="Residue Number", y_label="RMSF (nm)", x_name="residue",
        formats=formats, style_map=style_map,
    )
