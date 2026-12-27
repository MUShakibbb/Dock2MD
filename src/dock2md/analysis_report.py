"""
analysis_report.py

DD-068: the separate report-rendering layer over `AnalysisEngine`'s
already-computed, structured `AnalysisResult` -- never recomputes or
re-derives anything from raw trajectory files itself. Mirrors DD-067's
own `RunManifest` (canonical data) / `publication_provenance.py`
(rendering) split: `AnalysisResult` (and the CSVs `AnalysisEngine`
already wrote) are the single source of truth; this module only
presents that data for a human reader.

Captioning invariant (DD-063D)
-------------------------------------------------------------
Every sentence here restates a quantity `AnalysisResult` already
computed (a mean, a minimum, a final-frame value) -- never introduces
an interpretation the data doesn't itself establish (e.g. this module
never asserts "binding is stable"; it reports the retention fraction
and lets the reader draw that conclusion).

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from pathlib import Path
from statistics import mean, pstdev
from typing import Sequence

from .analysis_engine import AnalysisResult

# DD-100: the stability heuristic's own explicit, stated cutoff -- not
# a scientific claim of equilibration, just a simple, disclosed rule
# for whether the second half of a series varies meaningfully less
# than the series' own full range. Changing this number changes the
# wording a report produces; it is not tuned against any dataset.
_STABILITY_CUTOFF_FRACTION = 0.25


def _fmt(value: float, digits: int = 3) -> str:
    return f"{value:.{digits}f}"


def _stability_note(label: str, values: tuple, unit: str, digits: int = 3) -> str:
    """
    Observational, not interpretive (DD-063D/DD-100): splits the series
    in half, compares the second half's own spread to the full series'
    range, and states both numbers plainly. Never asserts "equilibrated"
    or "converged" -- only "stabilized" or "did not show a clear
    plateau," each immediately followed by the numbers that produced
    that wording, per the explicit, disclosed `_STABILITY_CUTOFF_FRACTION`
    threshold above.
    """

    full_range = max(values) - min(values)
    half = len(values) // 2
    second_half = values[half:] if half > 0 else values
    second_half_std = pstdev(second_half) if len(second_half) > 1 else 0.0

    if full_range == 0.0 or second_half_std <= _STABILITY_CUTOFF_FRACTION * full_range:
        return (
            f"{label} stabilized in the second half of the trajectory "
            f"(second-half std {second_half_std:.{digits}f} {unit} vs. "
            f"full-range {full_range:.{digits}f} {unit})."
        )
    return (
        f"{label} did not show a clear plateau within the simulated "
        f"timeframe (second-half std {second_half_std:.{digits}f} {unit}, "
        f"comparable to full-range {full_range:.{digits}f} {unit})."
    )


def _render_observational_summary(result: AnalysisResult) -> list[str]:
    """
    A modular, observational summary -- every line restates a quantity
    computed elsewhere in this same `AnalysisResult` (DD-063D's
    captioning invariant). Omits a line entirely whenever its
    underlying capability wasn't run, rather than emitting a
    placeholder ("Ligand behavior: N/A") for something that isn't
    scientifically defined (e.g. apo trajectories have no ligand COM
    line at all).
    """

    lines: list[str] = []

    if result.rmsd is not None:
        lines.append(f"- {_stability_note('Protein RMSD', result.rmsd.values_nm, 'nm')}")

    if result.radius_of_gyration is not None:
        # Name the selection: the default is the ligand when there is one and
        # the protein otherwise (DD-070), so a bare "Radius of gyration" is
        # read as the whole system's.
        rg_label = f"Radius of gyration of `{result.radius_of_gyration.selection}`"
        lines.append(f"- {_stability_note(rg_label, result.radius_of_gyration.values_nm, 'nm')}")

    if result.thermodynamics is not None:
        for term in ("Temperature", "Pressure", "Density"):
            if term in result.thermodynamics.terms:
                values = result.thermodynamics.values[term]
                lines.append(f"- Average {term.lower()} was {_fmt(mean(values), 1)} (n={len(values)} frames).")

    if result.dssp is not None:
        code_counts: dict[str, int] = {}
        for frame_codes in result.dssp.codes:
            for code in frame_codes:
                code_counts[code] = code_counts.get(code, 0) + 1
        if code_counts:
            dominant_code, dominant_count = max(code_counts.items(), key=lambda kv: kv[1])
            total = sum(code_counts.values())
            lines.append(
                f"- The dominant DSSP code was {dominant_code!r} "
                f"({dominant_count / total * 100:.1f}% of all residue-frames analyzed).",
            )

    if result.clustering is not None and result.clustering.clusters:
        largest = result.clustering.clusters[0]
        lines.append(
            f"- The largest structural cluster (RMSD cutoff "
            f"{_fmt(result.clustering.rmsd_cutoff_nm)} nm) contained "
            f"{largest.population_fraction * 100:.1f}% of analyzed frames.",
        )

    if result.ligand_com is not None:
        values = result.ligand_com.displacement_nm
        lines.append(
            f"- Ligand center-of-mass displacement relative to the "
            f"aligned protein stayed within {_fmt(max(values))} nm "
            f"(mean {_fmt(mean(values))} nm) of the reference frame.",
        )

    if result.interactions is not None:
        ref = result.interactions.reference_frame
        fractions = [
            c.reference_retention_fraction for c in result.interactions.retention_by_frame.values()
            if c.reference_retention_fraction is not None
        ]
        if fractions:
            lines.append(
                f"- Mean reference-interaction retention was "
                f"{_fmt(mean(fractions))} relative to frame {ref}.",
            )

    if result.interaction_occupancy:
        top = result.interaction_occupancy[0]
        lines.append(
            f"- The most persistent interaction was {top.interaction_type} "
            f"with {top.residue} ({top.occupancy_fraction * 100:.1f}% of analyzed frames).",
        )

    if result.water_site is not None and result.water_site.times_ps:
        ws = result.water_site
        lines.append(
            f"- Structured water site (cutoff {_fmt(ws.cutoff_nm)} nm, "
            f"{ws.anchor_atom_count} anchor atom(s)) was occupied in "
            f"{ws.site_occupancy_fraction * 100:.1f}% of analyzed frames "
            f"(reference-water retention {ws.reference_retention_fraction * 100:.1f}%, "
            f"{ws.distinct_occupants} distinct occupant(s), "
            f"{ws.exchange_events} exchange event(s)).",
        )

    return lines


def render_analysis_report(result: AnalysisResult, figures: Sequence[str] = ()) -> str:
    lines: list[str] = []
    lines.append(f"# MD Trajectory Analysis: {result.identifier}")
    lines.append("")
    lines.append(f"- Structure: `{result.prepared_trajectory.structure_path}`")
    lines.append(f"- Trajectory: `{result.prepared_trajectory.trajectory_path}`")
    if result.prepared_trajectory.ligand_residue_name is not None:
        lines.append(
            f"- Ligand residue: `{result.prepared_trajectory.ligand_residue_name}` (the name inside the MD files; "
            "your input structure may call the ligand something else, for example its PDB three-letter code)",
        )
    else:
        lines.append("- System: protein-only (apo) -- no ligand")
    lines.append("")

    summary_lines = _render_observational_summary(result)
    if summary_lines:
        lines.append("## Summary")
        lines.append("")
        lines.extend(summary_lines)
        lines.append("")

    if result.rmsd is not None:
        values = result.rmsd.values_nm
        lines.append("## RMSD")
        lines.append("")
        lines.append(f"- Selection: `{result.rmsd.selection}`, reference frame {result.rmsd.reference_frame}")
        lines.append(
            f"- Mean {_fmt(mean(values))} nm, min {_fmt(min(values))} nm, "
            f"max {_fmt(max(values))} nm, final-frame {_fmt(values[-1])} nm "
            f"(n={len(values)} frames)",
        )
        lines.append("")

    if result.rmsf is not None:
        values = result.rmsf.values_nm
        top_indices = sorted(range(len(values)), key=lambda i: values[i], reverse=True)[:5]
        top_residues = ", ".join(
            f"residue {result.rmsf.residue_ids[i]} ({_fmt(values[i])} nm)" for i in top_indices
        )
        lines.append("## RMSF")
        lines.append("")
        lines.append(
            f"- Selection: `{result.rmsf.selection}`, aligned to frame "
            f"{result.rmsf.alignment_reference_frame} before fluctuation was computed",
        )
        lines.append(f"- Mean {_fmt(mean(values))} nm, max {_fmt(max(values))} nm (n={len(values)} residues)")
        lines.append(f"- Most mobile: {top_residues}")
        lines.append("")

    if result.radius_of_gyration is not None:
        values = result.radius_of_gyration.values_nm
        lines.append("## Radius of Gyration")
        lines.append("")
        lines.append(f"- Selection: `{result.radius_of_gyration.selection}`")
        lines.append(
            f"- Mean {_fmt(mean(values))} nm, min {_fmt(min(values))} nm, "
            f"max {_fmt(max(values))} nm, final-frame {_fmt(values[-1])} nm "
            f"(n={len(values)} frames)",
        )
        lines.append("")

    if result.pca is not None:
        pca = result.pca
        lines.append("## PCA (Essential Dynamics, DD-100)")
        lines.append("")
        lines.append(
            f"- Selection: `{pca.selection}`, aligned to frame "
            f"{pca.alignment_reference_frame} before PCA was computed",
        )
        top_variance = ", ".join(
            f"PC{i + 1} {pca.cumulated_variance[i] * 100:.1f}% cumulative"
            for i in range(pca.n_components_reported)
        )
        lines.append(f"- Variance explained: {top_variance}")
        lines.append("")

    if result.covariance is not None:
        cov = result.covariance
        diag = [cov.matrix_nm2[i][i] for i in range(len(cov.residue_ids))]
        max_idx = max(range(len(diag)), key=lambda i: diag[i])
        lines.append("## Residue Covariance (Ca, DD-100)")
        lines.append("")
        lines.append(
            f"- {len(cov.residue_ids)} residues (selection `{cov.selection}`); "
            f"highest self-variance: residue {cov.residue_ids[max_idx]} "
            f"({_fmt(diag[max_idx])} nm^2)",
        )
        lines.append("")

    if result.dccm is not None:
        dccm = result.dccm
        n = len(dccm.residue_ids)
        off_diagonal = [
            (dccm.residue_ids[i], dccm.residue_ids[j], dccm.matrix[i][j])
            for i in range(n) for j in range(i + 1, n)
        ]
        most_correlated = max(off_diagonal, key=lambda t: t[2]) if off_diagonal else None
        most_anticorrelated = min(off_diagonal, key=lambda t: t[2]) if off_diagonal else None
        lines.append("## Dynamic Cross-Correlation Matrix (DCCM, DD-100)")
        lines.append("")
        lines.append(f"- {n} residues (selection `{dccm.selection}`)")
        if most_correlated is not None:
            lines.append(
                f"- Most correlated pair: residues {most_correlated[0]}-{most_correlated[1]} "
                f"({_fmt(most_correlated[2])})",
            )
        if most_anticorrelated is not None:
            lines.append(
                f"- Most anti-correlated pair: residues {most_anticorrelated[0]}-{most_anticorrelated[1]} "
                f"({_fmt(most_anticorrelated[2])})",
            )
        lines.append("")

    if result.clustering is not None:
        clustering = result.clustering
        lines.append("## Hierarchical RMSD Clustering (DD-100)")
        lines.append("")
        lines.append(
            f"- Selection: `{clustering.selection}`, linkage `{clustering.linkage_method}`, "
            f"RMSD cutoff {_fmt(clustering.rmsd_cutoff_nm)} nm",
        )
        lines.append(f"- {len(clustering.clusters)} cluster(s) from {len(clustering.members)} frames")
        lines.append("")
        lines.append("| Cluster | Population | Representative frame |")
        lines.append("|---|---|---|")
        for cluster in clustering.clusters[:10]:
            lines.append(
                f"| {cluster.cluster_id} | {cluster.population_fraction * 100:.1f}% "
                f"({cluster.population} frame(s)) | {cluster.representative_frame_index} |",
            )
        lines.append("")

    if result.dssp is not None:
        dssp = result.dssp
        n_frames = len(dssp.times_ps)
        n_residues = len(dssp.residue_ids)
        code_counts: dict[str, int] = {}
        for frame_codes in dssp.codes:
            for code in frame_codes:
                code_counts[code] = code_counts.get(code, 0) + 1
        total = n_frames * n_residues
        composition = ", ".join(
            f"{code} {count / total * 100:.1f}%"
            for code, count in sorted(code_counts.items(), key=lambda kv: -kv[1])
        )
        lines.append("## DSSP Secondary Structure (DD-100)")
        lines.append("")
        lines.append(f"- Selection: `{dssp.selection}`, {n_residues} residues, {n_frames} frames analyzed")
        lines.append(f"- Overall composition: {composition}")
        lines.append("")

    if result.ligand_com is not None:
        com = result.ligand_com
        values = com.displacement_nm
        lines.append("## Ligand Center-of-Mass Displacement (DD-100)")
        lines.append("")
        lines.append(
            f"- Alignment: `{com.alignment_selection}`, reference frame "
            f"{com.alignment_reference_frame}",
        )
        lines.append(
            f"- Displacement from reference: mean {_fmt(mean(values))} nm, "
            f"max {_fmt(max(values))} nm, final-frame {_fmt(values[-1])} nm "
            f"(n={len(values)} frames)",
        )
        lines.append("")

    if result.sasa is not None:
        complex_values = result.sasa.surface_values_nm2
        ligand_values = result.sasa.output_values_nm2
        lines.append("## Solvent-Accessible Surface Area")
        lines.append("")
        lines.append(f"- Complex surface: `{result.sasa.surface_selection}`")
        lines.append(f"- Ligand subset: `{result.sasa.output_selection}`")
        lines.append(
            f"- Complex SASA: mean {_fmt(mean(complex_values), 1)} nm^2, "
            f"final-frame {_fmt(complex_values[-1], 1)} nm^2",
        )
        lines.append(
            f"- Ligand SASA: mean {_fmt(mean(ligand_values))} nm^2, "
            f"final-frame {_fmt(ligand_values[-1])} nm^2 (n={len(complex_values)} frames)",
        )
        # Review of 2026-11-12 (beginner): a mean of 0.000 read like an error.
        lines.append(
            "- SASA is the surface a water molecule can reach. The ligand figure counts only the "
            "ligand atoms that are still reachable while the ligand sits in the complex, so 0 "
            "means the ligand is completely buried by the protein.",
        )
        lines.append("")

    if result.thermodynamics is not None:
        thermo = result.thermodynamics
        lines.append("## Thermodynamics (GROMACS `.edr`, DD-100)")
        lines.append("")
        for term in thermo.terms:
            values = thermo.values[term]
            lines.append(
                f"- {term}: mean {_fmt(mean(values))}, min {_fmt(min(values))}, "
                f"max {_fmt(max(values))}, final-frame {_fmt(values[-1])} "
                f"(n={len(values)} frames)",
            )
        lines.append("")

    if result.interactions is not None:
        interactions = result.interactions
        ref = interactions.reference_frame
        ref_count = interactions.retention_by_frame[ref].reference_feature_count
        fractions = [
            c.reference_retention_fraction for c in interactions.retention_by_frame.values()
            if c.reference_retention_fraction is not None
        ]
        final_frame = interactions.frame_indices[-1]
        final_comparison = interactions.retention_by_frame[final_frame]
        lines.append("## Interaction Persistence (PLIP, per frame)")
        lines.append("")
        lines.append(
            f"- Reference frame {ref}: {ref_count} interaction feature(s) "
            f"({len(interactions.frame_indices)} frames analyzed)",
        )
        if fractions:
            lines.append(
                f"- Reference-retention fraction: mean {_fmt(mean(fractions))}, "
                f"final-frame {_fmt(final_comparison.reference_retention_fraction)} "
                f"({len(final_comparison.shared_features)}/{ref_count} reference features shared)",
            )
        lines.append("")

    if result.interaction_occupancy:
        lines.append("## Interaction Occupancy by Residue (DD-100 Tier B)")
        lines.append("")
        lines.append("| Residue | Interaction type | Occupancy |")
        lines.append("|---|---|---|")
        for entry in result.interaction_occupancy[:15]:
            lines.append(
                f"| {entry.residue} | {entry.interaction_type} | "
                f"{entry.occupancy_fraction * 100:.1f}% "
                f"({entry.frame_count} frame(s)) |",
            )
        lines.append("")

    if result.water_site is not None and result.water_site.times_ps:
        ws = result.water_site
        lines.append("## Structured Water Site (DD-224)")
        lines.append("")
        lines.append(
            f"- Anchor: {ws.anchor_atom_count} atom(s), occupancy cutoff "
            f"{_fmt(ws.cutoff_nm)} nm (n={len(ws.times_ps)} frames)",
        )
        lines.append(
            f"- Site occupancy (any water): {ws.site_occupancy_fraction * 100:.1f}% "
            f"({sum(ws.site_occupied)}/{len(ws.site_occupied)} frames)",
        )
        lines.append(
            f"- Reference-water retention: {ws.reference_retention_fraction * 100:.1f}% "
            f"({sum(ws.reference_present)}/{len(ws.reference_present)} frames)",
        )
        lines.append(
            f"- Distinct occupants: {ws.distinct_occupants}, "
            f"exchange events: {ws.exchange_events}",
        )
        lines.append(
            f"- Nearest-water distance to site centre: "
            f"mean {_fmt(mean(ws.occupant_distance_nm))} nm, "
            f"min {_fmt(min(ws.occupant_distance_nm))} nm, "
            f"max {_fmt(max(ws.occupant_distance_nm))} nm",
        )
        lines.append(
            f"- Reference-water distance to site centre: "
            f"mean {_fmt(mean(ws.reference_distance_nm))} nm, "
            f"min {_fmt(min(ws.reference_distance_nm))} nm, "
            f"max {_fmt(max(ws.reference_distance_nm))} nm",
        )
        lines.append("")

    if figures:
        # DD-313: names only, relative to this report. Each figure is drawn
        # from a CSV listed above, so this states where they are, never what
        # they show.
        lines.append("## Figures")
        lines.append("")
        for relative in figures:
            lines.append(f"- [{relative}]({relative})")
        lines.append("")

    return "\n".join(lines) + "\n"


def write_analysis_report_markdown(
    path: Path, result: AnalysisResult, figures: Sequence[str] = (),
) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(render_analysis_report(result, figures), encoding="utf-8")
