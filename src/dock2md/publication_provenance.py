"""
publication_provenance.py

DD-062B: two human-readable, publication-oriented artifacts generated
alongside `run_manifest.json` for the `run` command's master-workflow
path -- `PROVENANCE.md` (a methods-section-ready summary a researcher
can read and copy from directly) and `CITATION.txt` (a plain tool +
version + homepage-link list).

Deliberately NOT the same artifact as `run_manifest.json`: that file
remains the canonical MACHINE-readable provenance record (see
`run_manifest.py`'s own module docstring) -- a long, alphabetically-
sorted JSON document is technically complete but unpleasant for a
human to read before writing a paper, and a human-readable document is
correspondingly poor for a script to parse. Trying to serve both
audiences with one file usually serves neither (the project owner's
own explicit design principle for this checkpoint).

`CITATION.txt` deliberately contains NO bibliographic citation text
(no BibTeX, no formatted "Author et al., Year" strings) -- only a
tool name, its detected version, and a link to its own homepage/
citation guidance. Embedding an actual citation string here would mean
Dock2MD maintaining the accuracy of citations for software it does not
control (docking engines, PLIP, RDKit, ...); getting one wrong would be
worse than omitting it. A link is a stable fact Dock2MD can state
confidently; a citation format is not.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path
import re
from typing import Optional

from .run_manifest import RunManifest

# ==========================================================
# Tool identity
# ==========================================================

# Display name + stable homepage/citation-guidance link for every tool
# Dock2MD can detect in this run's provenance -- deliberately a small,
# fixed, hand-verified table (never a generic package-index lookup):
# getting a homepage URL wrong is a real, checkable mistake worth
# avoiding carefully, unlike a version string (which is read straight
# from the installed package/binary itself).
_ENGINE_DISPLAY_NAMES: dict[str, str] = {
    "vina": "AutoDock Vina",
    "smina": "Smina",
    "gnina": "GNINA",
    "autodock4": "AutoDock4",
    "rdock": "rDock",
    "glide": "Schrödinger Glide",
}

_ENGINE_HOMEPAGES: dict[str, str] = {
    "vina": "https://vina.scripps.edu/",
    "smina": "https://sourceforge.net/projects/smina/",
    "gnina": "https://github.com/gnina/gnina",
    "autodock4": "https://autodock.scripps.edu/",
    "rdock": "http://rdock.sourceforge.net/",
    "glide": "https://www.schrodinger.com/platform/products/glide/",
}

# DD-098 follow-up: the MD SIMULATION engine (GROMACS/OpenMM) is a
# separate axis from the docking engine above.
#
# DD-321: this block originally inferred the engine from the PRESENCE of
# `md_stage.gromacs_version`, on the premise that the field is populated
# for GROMACS only. It is not: `_build_openmm_stage_detail` fills it with the
# OpenMM version string ("openmm 8.5.2..."), so every OpenMM run's
# CITATION.txt, methods sentence and PROVENANCE.md named GROMACS. The
# manifest's own discriminator is `md_stage.execution["engine"]` (DD-261);
# the version string's `openmm` prefix covers manifests written before it.
_MD_ENGINE_HOMEPAGES: dict[str, str] = {
    "gromacs": "https://www.gromacs.org/",
    "openmm": "https://openmm.org/",
}

_MD_ENGINE_DISPLAY_NAMES: dict[str, str] = {
    "gromacs": "GROMACS",
    "openmm": "OpenMM",
}

_OPENMM_VERSION_PREFIX = "openmm"


def _md_engine_key(md_stage) -> str:
    """
    "gromacs" or "openmm": what the manifest says ran the MD stage.

    Order of evidence: the recorded `execution["engine"]` (DD-261), then the
    version string's `openmm` prefix (an OpenMM run recorded before DD-261),
    then a bare truthy version string (GROMACS, whose probe records a version
    or the word "unknown"). With nothing recorded at all the answer stays
    OpenMM, as before DD-321: a stage with no version is the OpenMM path.
    """
    execution = getattr(md_stage, "execution", None)
    recorded = execution.get("engine") if isinstance(execution, dict) else None
    if isinstance(recorded, str) and recorded.strip().lower() in _MD_ENGINE_DISPLAY_NAMES:
        return recorded.strip().lower()
    version = md_stage.gromacs_version
    if isinstance(version, str) and version.strip().lower().startswith(_OPENMM_VERSION_PREFIX):
        return "openmm"
    return "gromacs" if version else "openmm"


def _md_engine_identity(md_stage) -> tuple[str, str]:
    """Returns (display_name, homepage_key) for the MD stage's simulation engine."""
    key = _md_engine_key(md_stage)
    return _MD_ENGINE_DISPLAY_NAMES[key], key


def _openmm_realization_line(md_stage) -> Optional[str]:
    """
    DD-322: what OpenMM used for temperature and pressure coupling and for minimisation, read from the
    manifest. It reads none of the GROMACS coupling keys, so the protocol's `tcoupl`, `pcoupl` and
    `pcoupltype` are not restated for it as "preserved". `None` for GROMACS and for a manifest
    written before the record existed.
    """

    execution = getattr(md_stage, "execution", None)
    realization = execution.get("realization") if isinstance(execution, dict) else None
    if not isinstance(realization, dict):
        return None
    friction = realization.get("friction_per_ps")
    frequency = realization.get("barostat_frequency_steps")
    return (
        f"- Coupling (OpenMM): {realization.get('thermostat', 'unknown thermostat')}"
        + (f", friction {friction} /ps" if friction is not None else "")
        + f"; {realization.get('barostat', 'unknown barostat')}"
        + (f", a move every {frequency} steps" if frequency is not None else "")
        + f"; energy minimisation with {realization.get('minimizer', 'unknown minimiser')}. "
        "The GROMACS coupling keys of the protocol (`tcoupl`, `pcoupl`, `pcoupltype`, `tau_t_ps`, `tau_p_ps`, "
        "`compressibility_bar`) are not used by this engine."
    )


def _openmm_nonbonded_line(md_stage) -> Optional[str]:
    """
    DD-330: the non-bonded cutoff an OpenMM system was built with, and where it came from (the declared
    `protocol.advanced.cutoff_nm` or the force field's own value). `None` for GROMACS, whose cutoff is in
    the effective `.mdp` table, and for a manifest written before the record existed.
    """

    execution = getattr(md_stage, "execution", None)
    realization = execution.get("realization") if isinstance(execution, dict) else None
    cutoff = realization.get("nonbonded_cutoff_nm") if isinstance(realization, dict) else None
    if cutoff is None:
        return None
    source = realization.get("nonbonded_cutoff_source")
    return f"- Non-bonded (OpenMM): PME, cutoff {cutoff} nm" + (f" (from {source})" if source else "") + "."


def _md_engine_version(md_stage) -> Optional[str]:
    """
    The engine's bare version, or None. `gromacs_version` holds the OpenMM
    backend's "openmm <x.y.z>" string for an OpenMM run (DD-079); the engine
    name is rendered separately, so the prefix is dropped rather than printed
    twice ("OpenMM openmm 8.5.2").
    """
    version = _real_value(md_stage.gromacs_version)
    if not version:
        return None
    if _md_engine_key(md_stage) == "openmm" and isinstance(version, str):
        stripped = version.strip()
        if stripped.lower().startswith(_OPENMM_VERSION_PREFIX):
            stripped = stripped[len(_OPENMM_VERSION_PREFIX):].strip()
        return _real_value(stripped)
    return version


def _resume_record(md_stage) -> Optional[dict]:
    """The DD-327 (b) record of a resumed `md run`, or None for a run that was not resumed."""

    record = getattr(md_stage, "resume", None)
    return record if isinstance(record, dict) and record.get("resumed") else None


def _replica_resume_records(md_stage) -> list[tuple[str, Optional[dict]]]:
    """(label, resume record or None) for each replica in the manifest's replica table (empty for one replica)."""

    rows: list[tuple[str, Optional[dict]]] = []
    for entry in getattr(md_stage, "replicas", None) or []:
        if isinstance(entry, dict):
            record = entry.get("resume")
            rows.append((
                str(entry.get("label") or "replica"),
                record if isinstance(record, dict) and record.get("resumed") else None,
            ))
    return rows


def _resumed_replicas(md_stage) -> Optional[list[tuple[str, Optional[dict]]]]:
    """The per-replica records when a multi-replica run was resumed in at least one replica, else None."""

    rows = _replica_resume_records(md_stage)
    return rows if len(rows) > 1 and any(record is not None for _, record in rows) else None


def _stage_list(stages) -> str:
    stages = list(stages or ())
    return ", ".join(stages) if stages else "none"


def _interrupted_note(record: dict) -> str:
    """
    Whether an interrupted stage was really CONTINUED from a checkpoint is a separate fact
    (`stages_continued`, from `continued_stages`); without a usable checkpoint the stage is run
    again from its start, and saying "continuing" would claim a continuous run.
    """

    interrupted = record.get("interrupted_stage")
    if not interrupted:
        return ""
    if interrupted in (record.get("stages_continued") or ()):
        return f" (the interrupted stage `{interrupted}` was continued from its checkpoint)"
    return f" (the interrupted stage `{interrupted}` was run again from its start)"


def _what_a_resume_did(record: dict) -> str:
    return (
        f"the stage(s) {_stage_list(record.get('stages_reused'))} were completed by an earlier invocation and "
        f"were not run again; this invocation executed: {_stage_list(record.get('stages_executed'))}"
        + _interrupted_note(record)
    )


def _coverage_sentence(record: dict, subject: Optional[str] = None) -> str:
    """
    What the per-stage detail of the document covers after a resume. `subject` names the replica
    whose detail the document shows, or is None for a single run.

    DD-327 (a): the stages a resume reused are described from the record each one wrote when it
    ran (`stage_records/`), so the tables include them; only a stage with no such record (a run
    made before the records existed, or an engine that does not write them) is left out. A record
    without the `stages_restored` key is DD-327 (b)'s form (nothing was restored), whose wording
    is unchanged.
    """

    executed = _stage_list(record.get("stages_executed"))
    if "stages_restored" not in record:
        who = "this invocation executed" if subject is None else f"{subject} executed in this invocation ({executed})"
        return (
            "The effective-parameters table, the commands table, the stage wall times and the equilibration "
            f"evidence in this document are captured while a stage runs, so they cover only the stage(s) {who}; "
            "for the others they are absent, not unknown to the run."
        ) if subject is None else (
            "the effective-parameters table, the commands table, the stage wall times and the equilibration evidence "
            f"cover only the stage(s) {who}; for the others they are absent, not unknown to the run."
        )
    who = f"this invocation executed ({executed})" if subject is None else f"{subject} executed in this invocation ({executed})"
    restored, missing = record.get("stages_restored") or [], record.get("stages_not_restored") or []
    parts = []
    if restored:
        also = "" if not record.get("stages_executed") else f" as well as the stage(s) {who}"
        parts.append(
            f"The stage(s) {_stage_list(restored)}, completed by an earlier invocation, are described from the "
            "records written when they ran (`stage_records/`), so the effective-parameters table, the commands "
            f"table, the stage wall times and the equilibration evidence cover them{also}."
        )
    if missing:
        parts.append(
            f"For the stage(s) {_stage_list(missing)} no usable record exists (it was never written, could not be "
            "written, is damaged or belongs to another run, or the stage was finished by a continuation from a "
            "checkpoint, which captures no parameters of its own), so these four items do not cover them: they "
            "are absent, not unknown to the run."
        )
    return " ".join(parts)


_RESUME_OVERWRITE_NOTE = (
    "The earlier invocation's `PROVENANCE.md` and `run_manifest.json` were overwritten by this one."
)


def _resumed_run_lines(record: dict) -> list[str]:
    """
    DD-327 (b): the section that stops a partial document from being read as the whole run.

    The effective-parameter table, the commands table, the stage wall times and the
    equilibration evidence are captured while a stage runs, so after `--resume` they
    cover only what that invocation ran.
    """

    return [
        "### Resumed run",
        "",
        f"This run was resumed (`md run --resume`). {_what_a_resume_did(record)[0].upper()}"
        f"{_what_a_resume_did(record)[1:]}.",
        "",
        f"{_coverage_sentence(record)} {_RESUME_OVERWRITE_NOTE}",
        "",
    ]


def _resumed_replicas_lines(rows: list[tuple[str, Optional[dict]]]) -> list[str]:
    """
    The same disclosure for a multi-replica run. Each replica has its own record, and the per-stage
    detail of this document is the FIRST replica's, so the coverage sentence is about that replica.
    """

    lines = ["### Resumed run", "", "This run was resumed (`md run --resume`); each replica has its own record:", ""]
    for label, record in rows:
        if record is None:
            lines.append(f"- {label}: not resumed; this invocation ran every stage.")
        else:
            text = _what_a_resume_did(record)
            lines.append(f"- {label}: {text[0].upper()}{text[1:]}.")
    first_label, first_record = rows[0]
    lines.append("")
    if first_record is None:
        coverage = (
            f"The per-stage detail in this document is that of the first replica ({first_label}), which was not "
            "resumed, so its tables cover all of its stages; the replicas that were resumed are described above."
        )
    else:
        lead = f"The per-stage detail in this document is that of the first replica ({first_label})"
        coverage = (
            f"{lead}, so {_coverage_sentence(first_record, subject=first_label)}"
            if "stages_restored" not in first_record
            else f"{lead}. {_coverage_sentence(first_record, subject=first_label)}"
        )
    lines.extend([f"{coverage} {_RESUME_OVERWRITE_NOTE}", ""])
    return lines


def _resume_section_lines(md_stage) -> list[str]:
    rows = _resumed_replicas(md_stage)
    if rows is not None:
        return _resumed_replicas_lines(rows)
    record = _resume_record(md_stage)
    return _resumed_run_lines(record) if record is not None else []


def _resumed_methods_sentence(md_stage) -> Optional[str]:
    rows = _resumed_replicas(md_stage)
    if rows is not None:
        parts = [
            f"{label}: not resumed" if record is None
            else f"{label}: after the stage(s) {_stage_list(record.get('stages_reused'))}"
            for label, record in rows
        ]
        resumed = [record for _, record in rows if record is not None]
        if resumed and all("stages_restored" in r and not r.get("stages_not_restored") for r in resumed):
            return (
                "This simulation was resumed from earlier invocations (" + "; ".join(parts) + "); the settings of "
                "the stages those invocations completed are taken from the records written when they ran."
            )
        return (
            "This simulation was resumed from earlier invocations (" + "; ".join(parts) + "); the settings of "
            "the stages those invocations completed are not restated here."
        )
    record = _resume_record(md_stage)
    if record is None:
        return None
    if "stages_restored" in record and not record.get("stages_not_restored"):
        return (
            f"This simulation was resumed after the stage(s) {_stage_list(record.get('stages_reused'))} had been "
            "completed by an earlier invocation; the settings of those stages are taken from the records written "
            "when they ran."
        )
    return (
        f"This simulation was resumed after the stage(s) {_stage_list(record.get('stages_reused'))} had been "
        "completed by an earlier invocation; the settings of those stages are not restated here."
    )


def _format_ext_ns(value) -> str:
    try:
        text = f"{float(value):.6f}".rstrip("0").rstrip(".")
        return text if text and text != "-0" else "0"
    except (TypeError, ValueError):
        return str(value)


def _escape_md_cell(value) -> str:
    return str(value).replace("|", "\\|").replace("\n", " ")


def _extensions_section_lines(md_stage) -> list[str]:
    """
    DD-512: disclose trajectory continuation legs recorded by `dock2md md extend`.
    Empty list for every unextended run so pre-existing PROVENANCE.md files stay
    byte-identical.
    """

    replicas = getattr(md_stage, "replicas", None) or []
    replica_ext_rows = [
        (r.get("label", f"replica_{r.get('index')}"), r.get("extensions"))
        for r in replicas
        if isinstance(r, dict) and r.get("extensions")
    ]
    top_legs = getattr(md_stage, "extensions", None) or []

    if not top_legs and not replica_ext_rows:
        return []

    lines: list[str] = ["### Extended run", ""]
    lines.append(
        "This trajectory was extended after initial production completion using "
        "`dock2md md extend`. The original protocol files (`sim/<stage>.mdp` and "
        "`md.ledger.run_provenance.json`) and initial stage records remain unmodified; "
        "full continuation lineage is recorded in `md.extensions.json`."
    )
    lines.append("")

    stale_analysis = False
    if replica_ext_rows:
        lines.append("| Replica | Leg | Stage | From (ns) | To (ns) | Continuation mode | Dock2MD version | Analysis | Status |")
        lines.append("|---|---|---|---|---|---|---|---|---|")
        for label, legs in replica_ext_rows:
            for leg in legs:
                if not isinstance(leg, dict):
                    continue
                an_cur = leg.get("analysis_current")
                an_label = "current" if an_cur is True else ("stale (`--no-analyze`)" if an_cur is False else "unknown")
                if an_cur is False:
                    stale_analysis = True
                lines.append(
                    f"| {_escape_md_cell(label)} | {_escape_md_cell(leg.get('ext_index', ''))} | "
                    f"`{_escape_md_cell(leg.get('stage', ''))}` | "
                    f"{_format_ext_ns(leg.get('from_ns'))} | {_format_ext_ns(leg.get('to_ns'))} | "
                    f"`{_escape_md_cell(leg.get('continuation_mode') or 'unknown')}` | "
                    f"{_escape_md_cell(leg.get('dock2md_version') or 'unknown')} | "
                    f"{an_label} | {_escape_md_cell(leg.get('status') or 'unknown')} |"
                )
        lines.append("")
    else:
        lines.append("| Leg | Stage | From (ns) | To (ns) | Continuation mode | Dock2MD version | Analysis | Status |")
        lines.append("|---|---|---|---|---|---|---|---|")
        for leg in top_legs:
            if not isinstance(leg, dict):
                continue
            an_cur = leg.get("analysis_current")
            an_label = "current" if an_cur is True else ("stale (`--no-analyze`)" if an_cur is False else "unknown")
            if an_cur is False:
                stale_analysis = True
            lines.append(
                f"| {_escape_md_cell(leg.get('ext_index', ''))} | "
                f"`{_escape_md_cell(leg.get('stage', ''))}` | "
                f"{_format_ext_ns(leg.get('from_ns'))} | {_format_ext_ns(leg.get('to_ns'))} | "
                f"`{_escape_md_cell(leg.get('continuation_mode') or 'unknown')}` | "
                f"{_escape_md_cell(leg.get('dock2md_version') or 'unknown')} | "
                f"{an_label} | {_escape_md_cell(leg.get('status') or 'unknown')} |"
            )
        lines.append("")

    if stale_analysis:
        lines.append(
            "Note: one or more extension legs were run with `--no-analyze` (or analysis has not yet "
            "been re-run); run `dock2md md extend --analyze-only <workspace>` to refresh `analysis/` "
            "and `report.md` on the extended trajectory."
        )
        lines.append("")
    return lines


def _extended_methods_sentence(md_stage) -> Optional[str]:
    """DD-512: one concise Methods sentence disclosing continuation legs when present."""

    replicas = getattr(md_stage, "replicas", None) or []
    replica_ext = [
        (r.get("label", f"replica_{r.get('index')}"), [l for l in (r.get("extensions") or []) if isinstance(l, dict) and l.get("status") == "completed"])
        for r in replicas
        if isinstance(r, dict) and r.get("extensions")
    ]
    replica_ext = [(lbl, legs) for lbl, legs in replica_ext if legs]
    if replica_ext:
        parts = [
            f"{lbl}: {_format_ext_ns(legs[0].get('from_ns'))} to {_format_ext_ns(legs[-1].get('to_ns'))} ns "
            f"({len(legs)} leg{'s' if len(legs) != 1 else ''})"
            for lbl, legs in replica_ext
        ]
        stale = any(legs[-1].get("analysis_current") is False for _, legs in replica_ext)
        stale_note = " Trajectory analysis has not yet been re-run on every extended replica." if stale else ""
        return (
            "Production sampling was subsequently extended via checkpoint continuation ("
            + "; ".join(parts)
            + ")." + stale_note
        )

    top_legs = [
        l for l in (getattr(md_stage, "extensions", None) or [])
        if isinstance(l, dict) and l.get("status") == "completed"
    ]
    if not top_legs:
        return None
    modes = sorted({str(l.get("continuation_mode")) for l in top_legs if l.get("continuation_mode")})
    mode_text = f" via {', '.join(modes)}" if modes else ""
    stale_note = (
        " Trajectory analysis has not yet been re-run on the extended trajectory."
        if top_legs[-1].get("analysis_current") is False
        else ""
    )
    return (
        f"Production sampling was subsequently extended in {len(top_legs)} continuation "
        f"leg{'s' if len(top_legs) != 1 else ''} from {_format_ext_ns(top_legs[0].get('from_ns'))} ns "
        f"to {_format_ext_ns(top_legs[-1].get('to_ns'))} ns total{mode_text}.{stale_note}"
    )


# DD-172: `md_stage.ligand_parameterization.backend_identity` is real
# per-run execution evidence -- `NativeLigandParameters` is only ever
# populated by whichever parameterization backend actually ran
# (`AcpypeBackend`/`CGenFFBackend`, DD-067/DD-140) -- but it was never
# rendered into `CITATION.txt` before this checkpoint, so a run that
# genuinely called ACPYPE never cited it. Keyed by `backend_identity`
# exactly as `acpype_backend.py`/`cgenff_backend.py` set it.
_LIGAND_PARAMETERIZATION_DISPLAY_NAMES: dict[str, str] = {
    "acpype_gaff2": "ACPYPE",
    "cgenff_charmm36": "CGenFF (cgenff_charmm2gmx)",
}

_LIGAND_PARAMETERIZATION_HOMEPAGES: dict[str, str] = {
    "acpype_gaff2": "https://github.com/alanwilter/acpype",
    "cgenff_charmm36": "https://cgenff.umaryland.edu/",
}

AMBERTOOLS_HOMEPAGE = "https://ambermd.org/AmberTools.php"

_ACPYPE_AMBERTOOLS_VERSION_RE = re.compile(r"^(\S+)\s+\(AmberTools\s+([^)]+)\)$")
_AMBERTOOLS_ONLY_VERSION_RE = re.compile(r"^AmberTools\s+(.+)$")


def _split_acpype_tool_version(raw_version: Optional[str]) -> tuple[Optional[str], Optional[str]]:
    """
    Split `ACPYPEBackend.backend_tool_version` (e.g. `'2023.10.27 (AmberTools 24.8)'`
    or `'AmberTools 24.8'`) into `(acpype_version, ambertools_version)` (DD-496 / issue #602).

    Single-token strings without `(AmberTools ...)` or a leading `AmberTools `
    prefix map to `(token, None)` under `ACPYPE`; pre-DD-496 manifests storing
    bare AmberTools `'24.8'` therefore cannot be distinguished from standalone
    ACPYPE versions and still render under `ACPYPE`.
    """

    value = _real_value(raw_version)
    if value is None:
        return None, None
    text = str(value).strip()
    both = _ACPYPE_AMBERTOOLS_VERSION_RE.match(text)
    if both:
        return _real_value(both.group(1)), _real_value(both.group(2))
    amber_only = _AMBERTOOLS_ONLY_VERSION_RE.match(text)
    if amber_only:
        return None, _real_value(amber_only.group(1))
    return text, None


def _ligand_parameterization_citation_entries(
    lig_param: dict,
) -> list[tuple[str, Optional[str], Optional[str]]]:
    """
    Return `(display_name, version, homepage)` tuples for `md_stage.ligand_parameterization`
    so `CITATION.txt` and `format_dependency_summary_lines` render identical entries.
    """

    backend_identity = lig_param.get("backend_identity")
    backend_display = _LIGAND_PARAMETERIZATION_DISPLAY_NAMES.get(
        backend_identity, backend_identity,
    )
    if not backend_display:
        return []
    homepage = _LIGAND_PARAMETERIZATION_HOMEPAGES.get(backend_identity)
    raw_version = lig_param.get("backend_tool_version")
    if backend_identity == "acpype_gaff2":
        acpype_ver, ambertools_ver = _split_acpype_tool_version(raw_version)
        entries: list[tuple[str, Optional[str], Optional[str]]] = [
            (backend_display, acpype_ver, homepage),
        ]
        if ambertools_ver is not None:
            entries.append(("AmberTools", ambertools_ver, AMBERTOOLS_HOMEPAGE))
        return entries
    return [(backend_display, _real_value(raw_version), homepage)]

_DEPENDENCY_DISPLAY_NAMES: dict[str, str] = {
    "rdkit": "RDKit",
    "plip": "PLIP",
    "openbabel": "Open Babel",
    "plip_openbabel_backend": "Open Babel (PLIP backend)",
    "meeko": "Meeko",
    "admet-ai": "ADMET-AI",
    "mdanalysis": "MDAnalysis",
}

_DEPENDENCY_HOMEPAGES: dict[str, str] = {
    "rdkit": "https://www.rdkit.org/",
    "plip": "https://github.com/pharmai/plip",
    "openbabel": "http://openbabel.org/",
    "plip_openbabel_backend": "http://openbabel.org/",
    "meeko": "https://github.com/forlilab/Meeko",
    "admet-ai": "https://github.com/swansonk14/admet_ai",
    "mdanalysis": "https://www.mdanalysis.org/",
}

# Logical (not alphabetical) rendering order for both CITATION.txt and
# PROVENANCE.md -- Dock2MD and the docking engine are always handled
# first/separately (they're not in `dependency_versions` at all); this
# is the order the REMAINING detected dependencies render in. A key
# present in `dependency_versions` but absent from this tuple (a future
# dependency this list hasn't been updated for yet) is never silently
# dropped -- it's still shown, appended after these in alphabetical
# order, so nothing detected is ever hidden.
_DEPENDENCY_RENDER_ORDER: tuple[str, ...] = (
    "rdkit", "plip", "plip_openbabel_backend", "openbabel", "meeko", "admet-ai", "mdanalysis",
)

DOCK2MD_HOMEPAGE = "https://github.com/MUShakibbb/Dock2MD"


def _ordered_dependency_items(dependency_versions: dict) -> list[tuple[str, str]]:
    """
    `dependency_versions.items()` in `_DEPENDENCY_RENDER_ORDER`'s fixed,
    logical order, with any unrecognized extra key appended afterward
    in alphabetical order -- never dropped, never reordered by
    coincidence of dict/JSON key order.
    """

    ordered = [
        (key, dependency_versions[key])
        for key in _DEPENDENCY_RENDER_ORDER
        if key in dependency_versions
    ]
    extra = sorted(k for k in dependency_versions if k not in _DEPENDENCY_RENDER_ORDER)
    ordered.extend((key, dependency_versions[key]) for key in extra)
    return ordered


def _engine_display_name(engine: Optional[str]) -> str:
    if not engine:
        return "Unknown engine"
    return _ENGINE_DISPLAY_NAMES.get(engine, engine)


def _equilibration_production_summary(md_stage) -> list[str]:
    """
    DD-137: states the equilibration/production split in one place.

    Every value is read from `derived_parameters`, which already
    recorded them per stage -- nothing new is measured. The frame count
    is the one computed value, and it is derived from the two declared
    numbers that determine it rather than by counting a trajectory,
    keeping this function free of file access like the rest of the
    renderer.
    """

    # DD-328: `MDStageDetailV2` has no `derived_parameters` by design --
    # v2 records its own per-stage facts (`restraint_k_per_stage`,
    # `define_per_stage`, ...) instead of v1's user-declared/derived
    # split. Read it tolerantly the way `execution` is read above: a v2
    # run then renders every section it can fill and omits the
    # v1-shaped ones, instead of raising an AttributeError that the
    # orchestrator's best-effort write turned into no PROVENANCE.md.
    derived = getattr(md_stage, "derived_parameters", None) or {}

    def declared(stage: str, key: str):
        return (derived.get(stage, {}).get("user_declared") or {}).get(key)

    lines: list[str] = []
    em_nsteps = declared("em", "em_nsteps")
    if em_nsteps is not None:
        lines.append(
            f"- Energy minimization: steepest descent, up to {em_nsteps} steps "
            "(stops earlier on force convergence)"
        )
    nvt_ps = declared("nvt", "nvt_length_ps")
    if nvt_ps is not None:
        lines.append(f"- NVT equilibration: {nvt_ps} ps")
    npt_ps = declared("npt", "npt_length_ps")
    if npt_ps is not None:
        lines.append(f"- NPT equilibration: {npt_ps} ps")

    prod_ns = declared("production", "production_length_ns")
    interval_ps = declared("production", "trajectory_interval_ps")
    if prod_ns is not None:
        production_line = f"- Production: {prod_ns} ns"
        if interval_ps:
            frames = int(round(prod_ns * 1000.0 / interval_ps)) + 1
            production_line += (
                f", frames written every {interval_ps} ps ({frames} frames, "
                "including the t=0 frame)"
            )
        lines.append(production_line)
        if nvt_ps is not None or npt_ps is not None:
            lines.append(
                "- Analysis is performed on the production trajectory only; "
                "the equilibration stages above are not included."
            )
    return lines


def _real_value(value):
    """
    DD-140 addendum: treats the literal string `"unknown"` as absent.

    `NativeLigandParameters.backend_tool_version` is typed `str`, not
    `Optional[str]`, so a failed version probe records the WORD
    "unknown" rather than `None`. Every truthiness check downstream
    therefore passed, and a real run rendered "acpype_gaff2 (vunknown)"
    into its Methods section -- a string that looks like a version and
    is not one. Found in real corpus output, not by any test, because
    every fixture happened to carry a genuine version.
    """

    if value is None:
        return None
    if isinstance(value, str) and value.strip().lower() in ("", "unknown", "none"):
        return None
    return value


def _md_methods_sentence(md_stage) -> str:
    """
    A manuscript-draftable MD methods sentence, built ONLY from fields
    `md_stage` already carries (never a new capture step) -- mirrors
    the docking sentence's own "edit this paragraph" contract. Every
    piece is independently optional: a missing value is omitted from
    the sentence rather than rendered as a placeholder, since
    `derived_parameters` is genuinely `None` for the OpenMM backend
    today (see `_build_openmm_stage_detail`'s own docstring) and any
    individual field can be absent for other real reasons (apo mode,
    a partially-completed run, ...).
    """

    engine_display, _ = _md_engine_identity(md_stage)
    engine_version = _md_engine_version(md_stage)
    engine_bit = f"{engine_display} {engine_version}" if engine_version else engine_display

    ff = md_stage.force_field_family
    ff_bit = f" using the {ff} force field" if ff else ""

    lig_bit = ""
    lig_param = md_stage.ligand_parameterization
    if lig_param:
        backend = _real_value(lig_param.get("backend_identity"))
        tool_version = _real_value(lig_param.get("backend_tool_version"))
        charge_method = _real_value(lig_param.get("charge_method"))
        if backend:
            if tool_version and str(tool_version).startswith("AmberTools "):
                backend_bit = f"{backend} ({tool_version})"
            elif tool_version:
                backend_bit = f"{backend} (v{tool_version})"
            else:
                backend_bit = f"{backend}"
            charge_bit = f" using {charge_method} charges" if charge_method else ""
            lig_bit = f" Ligand parameters were derived with {backend_bit}{charge_bit}."

    solv_bit = ""
    solvation = md_stage.solvation
    if solvation:
        box_type = solvation.get("box_type")
        water_model = solvation.get("water_model")
        if box_type or water_model:
            box_part = f"a {box_type} box" if box_type else "a solvation box"
            distance = solvation.get("box_distance_nm")
            distance_bit = f" ({distance} nm solute-to-edge margin)" if distance is not None else ""
            water_bit = f" with {water_model} water" if water_model else ""
            ion_conc = solvation.get("ion_concentration_m")
            ion_bit = f" and neutralized at {ion_conc} M ionic strength" if ion_conc is not None else ""
            solv_bit = f" The system was solvated in {box_part}{distance_bit}{water_bit}{ion_bit}."

    protocol_bit = ""
    production = (getattr(md_stage, "derived_parameters", None) or {}).get(
        "production", {}
    ).get("user_declared", {})
    if production:
        parts = []
        length = production.get("production_length_ns")
        if length is not None:
            parts.append(f"{length} ns of production MD")
        dt = production.get("timestep_fs")
        if dt is not None:
            parts.append(f"a {dt} fs timestep")
        temp = production.get("temperature_k")
        if temp is not None:
            tcoupl = production.get("tcoupl")
            parts.append(f"{temp} K" + (f" ({tcoupl} thermostat)" if tcoupl else ""))
        pressure = production.get("pressure_bar")
        if pressure is not None:
            pcoupl = production.get("pcoupl")
            parts.append(f"{pressure} bar" + (f" ({pcoupl} barostat)" if pcoupl else ""))
        if parts:
            protocol_bit = " Production simulations were run for " + ", ".join(parts) + "."

    return (
        f"Molecular dynamics simulations were performed with "
        f"{engine_bit}{ff_bit}.{lig_bit}{solv_bit}{protocol_bit}"
    )


def _md_methods_paragraph(md_stage) -> str:
    """
    DD-140: the full Methods section, assembled from the provenance
    DD-136/137/138/139 made available.

    `_md_methods_sentence` above remains the fallback and is still what
    an OpenMM run gets, because that backend captures neither the
    system composition nor the effective `.mdp` values. This function
    is not a longer version of it -- it is the paragraph a reviewer's
    checklist asks for, and it exists only because the values it needs
    are finally recorded. Before DD-137 most of these sentences could
    not have been written at any length.

    Two rules govern every clause. A value that was not captured is
    OMITTED, never rendered as "unknown" or a plausible default: a
    Methods section is a factual claim about what was run, and a
    confident-sounding placeholder is worse than a shorter paragraph.
    And nothing here is computed from anything except recorded fields --
    no re-derivation, no inference about what "probably" happened.
    """

    effective = md_stage.effective_mdp or {}
    production_mdp = effective.get("production", {})
    # DD-328: same tolerant read as `_equilibration_production_summary`
    # (`MDStageDetailV2` has no `derived_parameters`).
    derived = getattr(md_stage, "derived_parameters", None) or {}

    # The paragraph exists because DD-137 capture exists. A run with
    # neither the effective `.mdp` nor the system composition -- an
    # OpenMM run today, or any run recorded before DD-137 -- cannot
    # populate most of the clauses below, and a paragraph missing its
    # middle reads worse than the single sentence it replaced. Falling
    # back on the CAPTURE MARKERS rather than on "did any clause
    # succeed" is what makes this predictable: one stray force-field
    # clause must not be enough to suppress the fallback.
    if not effective and not md_stage.system_composition:
        return _md_methods_sentence(md_stage)

    def declared(stage, key):
        return (derived.get(stage, {}).get("user_declared") or {}).get(key)

    def derived_value(stage, key):
        return (derived.get(stage, {}).get("dock2md_derived") or {}).get(key)

    sentences: list[str] = []

    # --- system construction ---
    composition = md_stage.system_composition or {}
    solvation = md_stage.solvation or {}
    system_parts: list[str] = []
    box_type = solvation.get("box_type")
    margin = solvation.get("box_distance_nm")
    if box_type:
        margin_bit = f" with a {margin} nm solute-to-edge margin" if margin is not None else ""
        system_parts.append(f"solvated in a {box_type} box{margin_bit}")
    water_model = solvation.get("water_model")
    waters = composition.get("water_molecules")
    if water_model and waters:
        system_parts.append(f"containing {waters} {water_model.upper()} water molecules")
    elif water_model:
        system_parts.append(f"using the {water_model.upper()} water model")
    ions_added = solvation.get("ions_added") or {}
    ion_text = ", ".join(
        f"{count} {ion} ion" + ("s" if count != 1 else "")
        for ion, count in ions_added.items() if count
    )
    if ion_text:
        conc = solvation.get("ion_concentration_m")
        conc_bit = f" at {conc} M ionic strength" if conc else ""
        system_parts.append(f"neutralized with {ion_text}{conc_bit}")
    if system_parts:
        total_atoms = composition.get("total_atoms")
        volume = composition.get("box_volume_nm3")
        tail = ""
        if total_atoms and volume:
            tail = f", giving {total_atoms} atoms in a {volume:.1f} nm³ box"
        elif total_atoms:
            tail = f", giving {total_atoms} atoms"
        sentences.append("The system was " + ", ".join(system_parts) + tail + ".")

    # --- force field ---
    ff = md_stage.force_field_family
    receptor_ff = (md_stage.input_provenance or {}).get("receptor_force_field")
    if ff or receptor_ff:
        # A protein-only (apo) run has no ligand parameterization; its
        # `force_field_family` is only the configured ligand family, so the
        # "and the ligand by ..." clause would name a ligand that is not there.
        has_ligand = bool(md_stage.ligand_parameterization)
        if has_ligand and receptor_ff and ff and receptor_ff.lower() not in ff.lower():
            ff_sentence = (
                f"The protein was described by the {receptor_ff} force field and the "
                f"ligand by {ff}"
            )
        else:
            ff_sentence = f"The system was described by the {receptor_ff or ff} force field"
        lig_param = md_stage.ligand_parameterization or {}
        backend = _real_value(lig_param.get("backend_identity"))
        if backend:
            version = _real_value(lig_param.get("backend_tool_version"))
            charges = _real_value(lig_param.get("charge_method"))
            if version and str(version).startswith("AmberTools "):
                version_bit = f" ({version})"
            elif version:
                version_bit = f" v{version}"
            else:
                version_bit = ""
            charge_bit = f" with {charges} partial charges" if charges else ""
            ff_sentence += f", with ligand parameters generated by {backend}{version_bit}{charge_bit}"
        sentences.append(ff_sentence + ".")

    # --- non-bonded treatment ---
    nb_parts: list[str] = []
    if production_mdp.get("coulombtype", "").upper() == "PME":
        rcoulomb = production_mdp.get("rcoulomb")
        pme_bits = []
        if production_mdp.get("fourierspacing"):
            pme_bits.append(f"{production_mdp['fourierspacing']} nm grid spacing")
        if production_mdp.get("pme-order"):
            pme_bits.append(f"order {production_mdp['pme-order']}")
        pme_detail = f" ({', '.join(pme_bits)})" if pme_bits else ""
        cut_bit = f" with a {rcoulomb} nm real-space cutoff" if rcoulomb else ""
        nb_parts.append(f"long-range electrostatics were treated with PME{cut_bit}{pme_detail}")
    rvdw = production_mdp.get("rvdw")
    if rvdw:
        modifier = production_mdp.get("vdw-modifier")
        switch = production_mdp.get("rvdw-switch")
        vdw_bit = f"van der Waals interactions used a {rvdw} nm cutoff"
        if modifier and modifier.lower() not in ("none", "potential-shift-verlet"):
            vdw_bit += f" with a {modifier.lower()} modifier"
            if switch:
                vdw_bit += f" from {switch} nm"
        dispcorr = production_mdp.get("DispCorr")
        if dispcorr and dispcorr.lower() != "no":
            vdw_bit += f", with a long-range dispersion correction ({dispcorr})"
        nb_parts.append(vdw_bit)
    if nb_parts:
        sentences.append(_capitalize_first("; ".join(nb_parts)) + ".")

    # --- constraints ---
    constraints = declared("production", "constraints") or production_mdp.get("constraints")
    if constraints:
        # GROMACS echoes `Lincs` in `mdout.mdp`; the algorithm's own
        # published name is LINCS, which is what a Methods section says.
        algorithm = production_mdp.get("constraint-algorithm", "LINCS")
        if algorithm.lower() == "lincs":
            algorithm = "LINCS"
        order = production_mdp.get("lincs-order")
        iterations = production_mdp.get("lincs-iter")
        detail = ""
        if order and iterations:
            plural = "" if str(iterations).strip() == "1" else "s"
            detail = f" (expansion order {order}, {iterations} iteration{plural})"
        sentences.append(
            f"Bonds involving hydrogen were constrained using {algorithm}{detail}."
            if constraints == "h-bonds"
            else f"Constraints were applied to {constraints} using {algorithm}{detail}."
        )

    # --- equilibration and production ---
    protocol_parts: list[str] = []
    em_steps = declared("em", "em_nsteps")
    emtol = declared("em", "emtol") or (effective.get("em", {}) or {}).get("emtol")
    if em_steps:
        emtol_bit = f" until the maximum force fell below {emtol} kJ mol⁻¹ nm⁻¹" if emtol else ""
        protocol_parts.append(
            f"energy-minimized by steepest descent for at most {em_steps} steps{emtol_bit}"
        )
    nvt_ps = declared("nvt", "nvt_length_ps")
    npt_ps = declared("npt", "npt_length_ps")
    if nvt_ps and npt_ps:
        protocol_parts.append(
            f"equilibrated for {nvt_ps} ps in the NVT ensemble followed by {npt_ps} ps in NPT"
        )
    elif nvt_ps:
        protocol_parts.append(f"equilibrated for {nvt_ps} ps in the NVT ensemble")
    if protocol_parts:
        sentences.append("The system was " + ", then ".join(protocol_parts) + ".")

    # --- production conditions ---
    prod_ns = declared("production", "production_length_ns")
    if prod_ns:
        conditions: list[str] = []
        timestep = declared("production", "timestep_fs")
        if timestep:
            conditions.append(f"a {timestep} fs timestep")
        temperature = declared("production", "temperature_k")
        if temperature:
            thermostat = declared("production", "tcoupl")
            tau_t = declared("production", "tau_t_ps")
            groups = production_mdp.get("tc-grps")
            bits = f"{temperature} K"
            if thermostat:
                bits += f", maintained by the {thermostat} thermostat"
                if tau_t:
                    bits += f" (coupling constant {tau_t} ps)"
                if groups:
                    bits += f" applied separately to the {groups.replace(' ', ' and ')} groups"
            conditions.append(bits)
        pressure = declared("production", "pressure_bar")
        if pressure:
            barostat = declared("production", "pcoupl")
            tau_p = declared("production", "tau_p_ps")
            bits = f"{pressure} bar"
            if barostat:
                bits += f", maintained by the {barostat} barostat"
                if tau_p:
                    bits += f" (coupling constant {tau_p} ps)"
            conditions.append(bits)
        condition_text = f" at {' and '.join(conditions[1:])}" if len(conditions) > 1 else ""
        timestep_text = f" using {conditions[0]}" if conditions else ""
        replicas = md_stage.replicas or []
        if replicas:
            seeds = ", ".join(str(r.get("seed")) for r in replicas)
            sentences.append(
                f"{len(replicas)} independent production simulations of {prod_ns} ns each "
                f"were run{timestep_text}{condition_text}, differing only in their initial "
                f"velocities, which were generated from random seeds {seeds}."
            )
        else:
            sentences.append(
                f"Production molecular dynamics was run for {prod_ns} ns"
                f"{timestep_text}{condition_text}."
            )
        interval = declared("production", "trajectory_interval_ps")
        if interval:
            frames = int(round(prod_ns * 1000.0 / interval)) + 1
            sentences.append(
                f"Coordinates were saved every {interval} ps, giving {frames} frames "
                "per production trajectory for analysis."
            )

    # --- software ---
    engine_display, _ = _md_engine_identity(md_stage)
    engine_version = _md_engine_version(md_stage)
    if engine_version:
        sentences.append(
            f"All simulations were performed with {engine_display} {engine_version}."
        )

    if not sentences:
        return _md_methods_sentence(md_stage)
    return " ".join(sentences)


def _capitalize_first(text: str) -> str:
    return text[:1].upper() + text[1:] if text else text


# ==========================================================
# CITATION.txt
# ==========================================================


def write_citation_file(path: Path, manifest: RunManifest) -> None:
    """
    Write a plain tool + version + homepage-link list -- never a
    formatted citation string (see module docstring for why).
    """

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    lines: list[str] = [
        "Dock2MD run -- software used",
        "=============================",
        "",
        "This run used the following software. Dock2MD does not bundle",
        "citation text for third-party tools -- please review each",
        "project's own homepage for its preferred citation.",
        "",
    ]

    dock2md_version = manifest.dock2md_version or "unknown version"
    lines.append(f"Dock2MD {dock2md_version}")
    lines.append(f"  {DOCK2MD_HOMEPAGE}")
    lines.append("")

    run_stage = manifest.run_stage
    if run_stage is not None and run_stage.engine:
        engine_name = run_stage.engine
        engine_display = _engine_display_name(engine_name)
        run_engine_version = _real_value(run_stage.engine_version)
        version_suffix = f" -- {run_engine_version}" if run_engine_version else ""
        lines.append(f"{engine_display}{version_suffix}")
        homepage = _ENGINE_HOMEPAGES.get(engine_name)
        if homepage:
            lines.append(f"  {homepage}")
        lines.append("")

    md_stage = manifest.md_stage
    if md_stage is not None:
        md_engine_display, md_engine_key = _md_engine_identity(md_stage)
        md_engine_version = _md_engine_version(md_stage)
        version_suffix = f" {md_engine_version}" if md_engine_version else ""
        lines.append(f"{md_engine_display}{version_suffix}")
        homepage = _MD_ENGINE_HOMEPAGES.get(md_engine_key)
        if homepage:
            lines.append(f"  {homepage}")
        lines.append("")

        # DD-172 / DD-496: ligand parameterization backend actually invoked for
        # this run (ACPYPE + AmberTools, or CGenFF).
        lig_param = md_stage.ligand_parameterization
        if lig_param:
            for display, version, homepage in _ligand_parameterization_citation_entries(lig_param):
                version_bit = f" -- {version}" if version else ""
                lines.append(f"{display}{version_bit}")
                if homepage:
                    lines.append(f"  {homepage}")
                lines.append("")

    dependency_versions = (
        manifest.provenance.dependency_versions if manifest.provenance is not None else None
    ) or {}
    for key, version in _ordered_dependency_items(dependency_versions):
        display = _DEPENDENCY_DISPLAY_NAMES.get(key, key)
        # DD-172 section 5: this run DID use `key` (that's the only way
        # it reached `dependency_versions` at all -- see
        # `run_manifest._detect_dependency_versions`) -- a missing
        # version is a citation-metadata gap, not grounds to omit the
        # dependency itself.
        version_bit = f" {version}" if _real_value(version) else " (version unknown)"
        lines.append(f"{display}{version_bit}")
        homepage = _DEPENDENCY_HOMEPAGES.get(key)
        if homepage:
            lines.append(f"  {homepage}")
        lines.append("")

    path.write_text("\n".join(lines).rstrip() + "\n", encoding="utf-8")


def format_dependency_summary_lines(manifest: RunManifest) -> list[str]:
    """
    DD-172 sections 7/8: the short, one-line-per-tool CLI summary --
    "Dependencies used: GROMACS 2026.3, ACPYPE 2024.1.1, ..." -- built
    from EXACTLY the same fields `write_citation_file` renders, so the
    two can never disagree (DD-172 section 9). No homepages, no blank
    lines: this is a terminal summary, not the full citation list.
    """

    entries: list[str] = []

    run_stage = manifest.run_stage
    if run_stage is not None and run_stage.engine:
        run_engine_version = _real_value(run_stage.engine_version)
        version_suffix = f" {run_engine_version}" if run_engine_version else ""
        entries.append(f"{_engine_display_name(run_stage.engine)}{version_suffix}")

    md_stage = manifest.md_stage
    if md_stage is not None:
        md_engine_display, _ = _md_engine_identity(md_stage)
        md_engine_version = _md_engine_version(md_stage)
        version_suffix = f" {md_engine_version}" if md_engine_version else ""
        entries.append(f"{md_engine_display}{version_suffix}")

        lig_param = md_stage.ligand_parameterization
        if lig_param:
            for display, version, _homepage in _ligand_parameterization_citation_entries(lig_param):
                entries.append(f"{display}{f' {version}' if version else ''}")

    dependency_versions = (
        manifest.provenance.dependency_versions if manifest.provenance is not None else None
    ) or {}
    for key, version in _ordered_dependency_items(dependency_versions):
        display = _DEPENDENCY_DISPLAY_NAMES.get(key, key)
        entries.append(f"{display}{f' {version}' if _real_value(version) else ' (version unknown)'}")

    return entries


# ==========================================================
# PROVENANCE.md
# ==========================================================


def write_provenance_markdown(
    path: Path,
    manifest: RunManifest,
    *,
    receptor: Optional[Path] = None,
    ligands: Optional[str] = None,
    identifier: Optional[str] = None,
    system_description: Optional[str] = None,
    citation_path: Path,
    run_manifest_path: Path,
) -> None:
    """
    Write a human-readable, methods-section-ready run summary. Every
    value shown here is read directly from `manifest` (the same data
    already written to `run_manifest.json`) -- this file never computes
    or asserts anything the JSON manifest doesn't already contain,
    it only presents it for a human instead of a parser.

    Shared by BOTH `dock2md run` (docking master workflow, `receptor`/
    `ligands` given -- unchanged behavior/rendering from before DD-098)
    and `dock2md md run` (`identifier`/`system_description` given
    instead -- DD-098's own MD-side wiring). `receptor is not None` is
    the discriminator for which "## Run" shape to render, since every
    docking caller always supplies a real receptor path and no MD
    caller does.
    """

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    run_stage = manifest.run_stage
    md_stage = manifest.md_stage
    provenance = manifest.provenance
    funnel = manifest.funnel

    engine_name = run_stage.engine if run_stage is not None else None
    engine_display = _engine_display_name(engine_name)
    engine_version = _real_value(run_stage.engine_version) if run_stage is not None else None

    # DD-494: a run that stopped after docking reconstructed no complex and
    # ran no PLIP. Three independent signals, so a manifest written by any
    # entry point (flags-only `dock`, `dock --config`, `interactions.enabled:
    # false`) is recognised, and an older one that records none of them is
    # still read as the full run it always was.
    effective = (run_stage.effective_configuration or {}) if run_stage is not None else {}
    is_dock_only = (
        bool(getattr(run_stage, "dock_only", False))
        or manifest.command == "dock"
        or (run_stage is not None and effective.get("interactions_enabled") is False)
    )

    dependency_versions = provenance.dependency_versions if provenance is not None else None
    dependency_versions = dependency_versions or {}

    lines: list[str] = []
    lines.append("# Dock2MD Run Summary")
    lines.append("")
    lines.append(
        f"Generated {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')}."
    )
    lines.append("")

    lines.append("## Run")
    lines.append("")
    lines.append(f"- Dock2MD version: {manifest.dock2md_version or 'unknown'}")
    if receptor is not None:
        lines.append(f"- Docking engine: {engine_display}" + (f" ({engine_version})" if engine_version else ""))
        lines.append(f"- Receptor: `{receptor}`")
        lines.append(f"- Ligands: `{ligands}`")
        run_inputs = (
            (getattr(run_stage, "input_provenance", None) or {}).get("user_inputs")
            if run_stage is not None else None
        )
        if isinstance(run_inputs, dict):
            for role, record in run_inputs.items():
                if not isinstance(record, dict) or not record.get("sha256"):
                    continue
                label = role.replace("_", " ")
                if "inline_smiles" in record:
                    lines.append(
                        f"- Input ({label}, inline SMILES): `{record['inline_smiles']}`, "
                        f"SHA-256 `{record['sha256']}`"
                    )
                elif record.get("kind") == "directory":
                    lines.append(
                        f"- Input directory ({label}, {record.get('file_count', 0)} files): "
                        f"`{record.get('path', 'unknown')}`, SHA-256 `{record['sha256']}`"
                    )
                else:
                    lines.append(
                        f"- Input file ({label}): `{record.get('path', 'unknown')}`, "
                        f"SHA-256 `{record['sha256']}`"
                    )
        if funnel.discovered_compound_count is not None:
            lines.append(f"- Compounds discovered: {funnel.discovered_compound_count}")
        if funnel.selected_compound_count is not None:
            lines.append(f"- Compounds selected for docking: {funnel.selected_compound_count}")
        if funnel.reconstruction_success_count is not None and not is_dock_only:
            lines.append(f"- Complexes reconstructed successfully: {funnel.reconstruction_success_count}")
        if run_stage is not None and run_stage.resume_used:
            lines.append(
                f"- Resumed run: yes ({run_stage.resumed_compound_count or 0} compound(s) "
                "completed by an earlier invocation)"
            )
    elif md_stage is not None:
        md_engine_display, _ = _md_engine_identity(md_stage)
        engine_version = _md_engine_version(md_stage)
        md_engine_version = f" ({engine_version})" if engine_version else ""
        lines.append(f"- MD engine: {md_engine_display}{md_engine_version}")
        for realization_line in (_openmm_nonbonded_line(md_stage), _openmm_realization_line(md_stage)):
            if realization_line:
                lines.append(realization_line)
        if identifier:
            lines.append(f"- Identifier: {identifier}")
        if system_description:
            lines.append(f"- System: {system_description}")
    lines.append("")

    lines.append("## Environment")
    lines.append("")
    lines.append(
        "Dependencies Dock2MD actually invoked during this run (DD-172) -- "
        "not every dependency installed in the environment, only the ones "
        "this run's own execution path used. A tool absent below was "
        "genuinely not called for this run's configuration."
    )
    lines.append("")
    if provenance is not None:
        lines.append(f"- Operating system: {provenance.platform or 'unknown'}")
        lines.append(f"- Python: {provenance.python_version or 'unknown'}")
        lines.append(
            "- Dock2MD git commit: "
            + (provenance.dock2md_git_commit or "Not available (installed package or non-Git source)")
        )
    for key, version in _ordered_dependency_items(dependency_versions):
        version_text = version if _real_value(version) else "used, version unknown"
        lines.append(f"- {_DEPENDENCY_DISPLAY_NAMES.get(key, key)}: {version_text}")
    lines.append("")

    lines.append("## Command")
    lines.append("")
    if provenance is not None and provenance.command_line:
        lines.append("```")
        lines.append(provenance.command_line)
        lines.append("```")
    if provenance is not None and provenance.working_directory:
        lines.append(f"Working directory: `{provenance.working_directory}`")
    lines.append("")

    lines.append("## Configuration")
    lines.append("")
    if run_stage is not None:
        if run_stage.box_center is not None and run_stage.box_size is not None:
            lines.append(f"- Docking box center: {run_stage.box_center}")
            lines.append(f"- Docking box size: {run_stage.box_size}")
        if run_stage.ranking_strategy:
            lines.append(f"- Ranking strategy: {run_stage.ranking_strategy}")
        if effective.get("embedding_seed") is not None:
            lines.append(f"- Ligand-embedding random seed: {effective['embedding_seed']}")
        if effective.get("score_threshold") is not None:
            lines.append(f"- Docking score threshold: {effective['score_threshold']}")
        # DD-494: the engine's own seed and search effort decide whether two
        # runs can be compared, and were recorded in the manifest only.
        runner_kwargs = effective.get("runner_kwargs")
        exec_params = (run_stage.execution_parameters or {}) or (
            runner_kwargs if isinstance(runner_kwargs, dict) else {}
        )
        if exec_params.get("seed") is not None:
            lines.append(f"- Docking random seed: {exec_params['seed']}")
        if exec_params.get("exhaustiveness") is not None:
            lines.append(f"- Docking exhaustiveness: {exec_params['exhaustiveness']}")
        if not is_dock_only and effective.get("poses_per_compound") is not None:
            lines.append(f"- Poses analyzed per compound: {effective['poses_per_compound']}")
    elif md_stage is not None:
        # F-V1: an MD run has no docking configuration, and this heading used to
        # be left empty. Say where the MD run's configuration is recorded.
        lines.append(
            "- MD protocol: the effective `.mdp` values of each stage are in the "
            "Molecular Dynamics section below."
        )
        lines.append(
            "- The configuration the run was started with (input files, force "
            "field, protocol, solvation, analysis) is recorded in "
            "`md.ledger.run_provenance.json` in the workspace."
        )
    if lines[-1] == "":
        lines.append("Not recorded for this run.")
    lines.append("")

    if md_stage is not None:
        lines.append("## Molecular Dynamics")
        lines.append("")
        lines.append(
            "Every value below is read directly from `md_stage` in "
            f"`{run_manifest_path.name}` -- this section never computes "
            "or asserts anything the JSON manifest doesn't already contain."
        )
        lines.append("")
        lines.append(f"- Force-field family: {md_stage.force_field_family or 'unknown'}")
        md_engine_display, _ = _md_engine_identity(md_stage)
        lines.append(f"- {md_engine_display} version: {_md_engine_version(md_stage) or 'unknown'}")
        if md_stage.declared_net_charge is not None or md_stage.actual_net_charge is not None:
            declared_text = (
                "not recorded"
                if md_stage.declared_net_charge is None
                else str(md_stage.declared_net_charge)
            )
            actual_text = (
                "not recorded"
                if md_stage.actual_net_charge is None
                else str(md_stage.actual_net_charge)
            )
            lines.append(
                f"- Net charge: declared {declared_text}, "
                f"actual {actual_text} (after neutralization)"
            )
        lig_param = md_stage.ligand_parameterization
        if lig_param is not None:
            backend_id = _real_value(lig_param.get("backend_identity"))
            tool_ver = _real_value(lig_param.get("backend_tool_version"))
            ff_ver = _real_value(lig_param.get("force_field_version"))
            charge = _real_value(lig_param.get("charge_method"))
            src = _real_value(lig_param.get("source"))
            lig_parts: list[str] = []
            if backend_id and tool_ver:
                lig_parts.append(f"{backend_id} (tool version {tool_ver})")
            elif backend_id:
                lig_parts.append(backend_id)
            elif tool_ver:
                lig_parts.append(f"tool version {tool_ver}")
            if ff_ver:
                lig_parts.append(f"force-field data version {ff_ver}")
            if charge:
                lig_parts.append(f"{charge} charges")
            if src:
                lig_parts.append(f"source: {src}")
            if lig_parts:
                lines.append(f"- Ligand parameterization: {', '.join(lig_parts)}")
        solvation = md_stage.solvation
        if solvation is not None:
            ions_added = solvation.get("ions_added", {})
            ions_text = ", ".join(f"{count} {ion}" for ion, count in ions_added.items()) or "none"
            lines.append(
                f"- Solvation: {solvation.get('box_type', 'unknown')} box, "
                f"{solvation.get('box_distance_nm', 'unknown')} nm solute-to-edge margin, "
                f"{solvation.get('water_model', 'unknown')} water, "
                f"{solvation.get('ion_concentration_m', 'unknown')} M "
                f"{solvation.get('ion_positive', '?')}/{solvation.get('ion_negative', '?')} "
                f"(added: {ions_text})"
            )
        lines.append("")

        lines.extend(_resume_section_lines(md_stage))
        lines.extend(_extensions_section_lines(md_stage))

        replicas = md_stage.replicas
        if replicas:
            # DD-139: present only for a multi-replica run. The seed
            # column is the point of the table -- JCIM asks for replicas
            # AND for the seeds to be disclosed, and a set of replicas
            # whose seeds nobody recorded is not reproducible.
            lines.append("### Replicas")
            lines.append("")
            lines.append(
                f"{len(replicas)} independent simulations were run from the same "
                "prepared system, differing in their initial velocities, which "
                "were generated from the per-replica seeds below."
            )
            lines.append("")
            lines.append("| Replica | Seed | Stages completed | Workspace |")
            lines.append("|---|---|---|---|")
            for replica in replicas:
                status = replica.get("stage_status") or {}
                completed = sum(1 for value in status.values() if value == "completed")
                lines.append(
                    f"| {replica.get('label', replica.get('index'))} | "
                    f"{replica.get('seed')} | {completed}/{len(status) or 4} | "
                    f"`{replica.get('workspace', '')}` |"
                )
            lines.append("")
            lines.append(
                "The per-stage detail below is that of the first replica. Each "
                "replica's own analysis report lives in its workspace."
            )
            lines.append("")

        inputs = md_stage.input_provenance
        if inputs:
            lines.append("### Starting structure")
            lines.append("")
            if inputs.get("receptor_source_path"):
                lines.append(
                    f"- Receptor source: `{inputs['receptor_source_path']}`"
                )
            if inputs.get("receptor_source_sha256"):
                lines.append(
                    f"- Receptor SHA-256: `{inputs['receptor_source_sha256']}`"
                )
            if inputs.get("receptor_force_field"):
                lines.append(
                    f"- Receptor force field: {inputs['receptor_force_field']}"
                )
            for role, record in (inputs.get("user_inputs") or {}).items():
                lines.append(
                    f"- Input file ({role.replace('_', ' ')}): `{record.get('path', 'unknown')}`, "
                    f"SHA-256 `{record.get('sha256', 'unknown')}`"
                )
            lines.append("")

        composition = md_stage.system_composition
        if composition:
            # DD-137: presented as a table because the reproducibility
            # checklists ask for it in that form specifically -- a
            # reviewer comparing two systems reads down a column.
            lines.append("### System composition")
            lines.append("")
            lines.append(
                "The system as actually built and simulated, read from the "
                "solvated topology and coordinate files -- measured, never "
                "recomputed from the requested configuration."
            )
            lines.append("")
            lines.append("| Quantity | Value |")
            lines.append("|---|---|")
            lines.append(f"| Total atoms | {composition.get('total_atoms', 'unknown')} |")
            box = composition.get("box_vectors_nm")
            if box:
                box_text = " x ".join(f"{v:.3f}" for v in box)
                shape = "triclinic" if composition.get("box_is_triclinic") else "rectangular"
                lines.append(f"| Box vectors (nm) | {box_text} ({shape}) |")
            volume = composition.get("box_volume_nm3")
            if volume is not None:
                lines.append(f"| Box volume (nm³) | {volume:.2f} |")
            lines.append(f"| Water molecules | {composition.get('water_molecules', 'unknown')} |")
            for name, count in (composition.get("solute_molecules") or {}).items():
                lines.append(f"| {name} | {count} |")
            lines.append("")

        triage = getattr(md_stage, "structure_triage", None)
        if triage:
            # DD-210: what was removed from, kept in, or overridden on the
            # INPUT structure. The section above reports the system that was
            # built; this reports the decisions taken to get there, which a
            # reader otherwise cannot recover from the built system at all --
            # a stripped cofactor leaves no trace in the solvated topology.
            lines.append("### Input structure triage")
            lines.append("")
            lines.append(
                "Decisions taken on the supplied structure before the system "
                "was built. Dock2MD derives a protein-only receptor, so "
                "crystallographic heteroatoms are removed; this records which."
            )
            lines.append("")

            counts = triage.get("heteroatoms_stripped_counts") or {}
            stripped = triage.get("heteroatoms_stripped") or []
            preserved = triage.get("metals_preserved") or []
            dropped = triage.get("metals_dropped_unsupported") or []
            sites = triage.get("coordination_sites_acknowledged") or []

            lines.append("| Decision | Count |")
            lines.append("|---|---|")
            lines.append(f"| Metal ions preserved | {len(preserved)} |")
            lines.append(f"| Metal ions dropped (not force-field-supported) | {len(dropped)} |")
            lines.append(f"| Crystallographic waters stripped | {counts.get('water', 0)} |")
            lines.append(f"| Recognized cofactors stripped | {counts.get('cofactor', 0)} |")
            lines.append(f"| Other heteroatoms stripped | {counts.get('other', 0)} |")
            lines.append("")

            for entry in preserved:
                label = f"{entry['residue']} {entry['chain']}:{entry['resnum']}"
                near = ", ".join(entry.get("nearby_residues") or []) or "none within cutoff"
                lines.append(f"- Preserved metal ion **{label}** -- putative coordinating residues: {near}.")
            for entry in dropped:
                label = f"{entry['residue']} {entry['chain']}:{entry['resnum']}"
                lines.append(
                    f"- **Dropped** metal ion {label} (element {entry['element']}) -- not "
                    "force-field-supported; the simulated system does not contain it."
                )
            for entry in stripped:
                if entry["classification"] != "cofactor":
                    continue
                label = f"{entry['residue']} {entry['chain']}:{entry['resnum']}"
                lines.append(
                    f"- **Stripped cofactor** {label} ({entry['atom_count']} atoms) -- "
                    "Dock2MD does not parameterize cofactors, so this system does NOT "
                    "represent the holo form."
                )
            if preserved or dropped or any(e["classification"] == "cofactor" for e in stripped):
                lines.append("")

            policy = triage.get("metal_site_policy")
            if sites:
                lines.append(
                    f"**Coordination gate overridden** (DD-201, `metal_site_policy: "
                    f"{policy}`). {len(sites)} ligand-coordinating metal site(s) were "
                    "detected and the run proceeded anyway:"
                )
                lines.append("")
                for site in sites:
                    label = f"{site['residue']} {site['chain']}:{site['resnum']}"
                    link = ", depositor-annotated LINK" if site.get("link_declared") else ""
                    lines.append(
                        f"- {label} -- {site['ligand_donor_count']} ligand donor atom(s)"
                        f"{link}."
                    )
                lines.append("")
                lines.append(
                    "A classical non-bonded ion model cannot represent ligand-metal "
                    "coordination. Results for the coordination itself are not "
                    "interpretable under this model."
                )
                lines.append("")
            elif policy:
                lines.append(
                    f"No ligand-coordinating metal site was detected "
                    f"(`metal_site_policy: {policy}`)."
                )
                lines.append("")

        if md_stage.stage_status:
            lines.append("### Stage status")
            lines.append("")
            for stage, status in md_stage.stage_status.items():
                wall = (md_stage.stage_wall_seconds or {}).get(stage)
                wall_text = f" ({wall:.1f}s)" if wall is not None else ""
                lines.append(f"- {stage}: {status}{wall_text}")
            lines.append("")

        protocol_summary = _equilibration_production_summary(md_stage)
        if protocol_summary:
            # DD-137: the checklists ask specifically how a run was split
            # into equilibration and production, and how much of the
            # production data was analyzed. Those numbers were spread
            # across per-stage parameter blocks; stating them together
            # is what makes the split reportable.
            lines.append("### Equilibration and production")
            lines.append("")
            lines.extend(protocol_summary)
            lines.append("")

        # DD-328: tolerant read -- absent (not just empty) for
        # `MDStageDetailV2`, so the section is skipped for a v2 run.
        derived_parameters = getattr(md_stage, "derived_parameters", None)
        if derived_parameters:
            lines.append("### User-specified vs. Dock2MD-derived parameters")
            lines.append("")
            lines.append(
                "Separated per DD-063C's authorship split -- what the "
                "scientist declared vs. what Dock2MD selected from the "
                "ligand's force-field family."
            )
            lines.append("")
            for stage, split in derived_parameters.items():
                lines.append(f"**{stage}**")
                user_declared = split.get("user_declared") or {}
                dock2md_derived = split.get("dock2md_derived") or {}
                if user_declared:
                    lines.append("- User-specified: " + ", ".join(
                        f"{k}={v}" for k, v in sorted(user_declared.items())
                    ))
                if dock2md_derived:
                    lines.append("- Dock2MD-derived: " + ", ".join(
                        f"{k}={v}" for k, v in sorted(dock2md_derived.items())
                    ))
                lines.append("")

        if md_stage.effective_mdp:
            lines.append("### Effective simulation parameters")
            lines.append("")
            lines.append(
                "Every setting actually in force, as reported by `gmx grompp` "
                "itself (`mdout.mdp`). This includes the GROMACS defaults "
                "Dock2MD's generated `.mdp` never states explicitly -- PME "
                "grid spacing and order, LINCS order and iterations, "
                "centre-of-mass motion removal, and energy/log output "
                "frequencies among them -- which are applied to every run "
                "and are standard Methods-section content."
            )
            lines.append("")
            stages = list(md_stage.effective_mdp)
            lines.append("| Parameter | " + " | ".join(stages) + " |")
            lines.append("|---" * (len(stages) + 1) + "|")
            # Union of keys, ordered by first appearance, so a key that
            # only exists for some stages (pressure coupling at NPT and
            # production; `emtol` at EM) still appears, blank elsewhere,
            # rather than being dropped for not being universal.
            seen: list[str] = []
            for stage_values in md_stage.effective_mdp.values():
                for key in stage_values:
                    if key not in seen:
                        seen.append(key)
            for key in seen:
                row = [str(md_stage.effective_mdp[s].get(key, "")) for s in stages]
                lines.append(f"| `{key}` | " + " | ".join(row) + " |")
            lines.append("")

        if md_stage.protonation_states:
            lines.append("### Protonation and terminus assignment")
            lines.append("")
            lines.append(
                "The building block `gmx pdb2gmx` selected for every residue "
                "whose assignment is not the plain default -- histidine "
                "tautomers, protonated acids, and chain termini. Checklist "
                "item 4b asks for the protonation state explicitly; it was "
                "determined on every run this project has performed and "
                "reported on none of them."
            )
            lines.append("")
            residues = md_stage.protonation_states.get("non_default_residues", [])
            if residues:
                lines.append("| Residue | Number | Building block | Charge | Meaning | Chain topology |")
                lines.append("|---|---|---|---|---|---|")
                for entry in residues:
                    lines.append(
                        f"| {entry.get('residue_name', '')} "
                        f"| {entry.get('residue_number', '')} "
                        f"| `{entry.get('building_block', '')}` "
                        f"| {entry.get('charge', '')} "
                        f"| {entry.get('meaning', '')} "
                        f"| {entry.get('chain_topology', '')} |"
                    )
            else:
                lines.append(
                    "Every residue took its force field's default assignment."
                )
            lines.append("")
            lines.append(f"Source: {md_stage.protonation_states.get('source', '')}")
            lines.append("")

        if md_stage.pbc_state:
            lines.append("### Trajectory periodic-boundary state")
            lines.append("")
            lines.append(f"**{md_stage.pbc_state.get('state', '')}**")
            lines.append("")
            for implication in md_stage.pbc_state.get("implications", []):
                lines.append(f"- {implication}")
            lines.append("")
            before = md_stage.pbc_state.get("before_downstream_analysis")
            if before:
                lines.append(f"**Before downstream analysis.** {before}")
                lines.append("")
            why = md_stage.pbc_state.get("why_recorded")
            if why:
                lines.append(f"*Why this is recorded:* {why}")
                lines.append("")

        if md_stage.equilibration_evidence:
            lines.append("### Equilibration evidence")
            lines.append("")
            lines.append(
                "Whether each stage actually equilibrated -- a different claim "
                "from the protocol record above, and the one a reviewer asks "
                "for first (item 1a of the reproducibility checklist in "
                "*Commun Biol* **6** (2023), which asks for \"an evaluation "
                "... to show that the property being measured has equilibrated"
                "\"). A quantity is judged converged when the mean of its "
                "second half differs from its first half by no more than one "
                "of its own standard deviations."
            )
            lines.append("")
            lines.append(
                "A `not assessed` verdict is not a failure: it marks a "
                "quantity the stage is not accountable for. NVT's potential "
                "energy is still climbing by design -- heating a minimized "
                "system is what NVT is for -- and pressure fluctuates far too "
                "widely for a convergence test to mean anything. Both are "
                "still measured and reported below; only the pass/fail claim "
                "is withheld."
            )
            lines.append("")
            lines.append("| Stage | Verdict | Quantity | Second-half mean | Drift (sigma) | Note |")
            lines.append("|---|---|---|---|---|---|")
            for stage_name, evidence in md_stage.equilibration_evidence.items():
                for entry in evidence.get("series", []):
                    mean = entry.get("second_half_mean")
                    drift = entry.get("drift_in_sigma")
                    lines.append(
                        f"| {stage_name} | {evidence.get('verdict', '')} | "
                        f"`{entry.get('quantity', '')}` | "
                        f"{'' if mean is None else f'{mean:.4g}'} | "
                        f"{'' if drift is None else f'{drift:.2f}'} | "
                        f"{entry.get('note', '')} |"
                    )
            lines.append("")
            lines.append(
                "**Not covered:** density. It is absent from the GROMACS "
                "`.log` energy table and lives only in the `.edr`, which "
                "would require running `gmx energy`. Density equilibration is "
                "therefore not evidenced here rather than being inferred."
            )
            lines.append("")

        if md_stage.validation_history:
            lines.append("### Validation history")
            lines.append("")
            lines.append(
                "Every DD-063C Type A/B/C/D validation outcome actually "
                "checked -- not merely \"validation passed\"."
            )
            lines.append("")
            for outcome in md_stage.validation_history:
                citation = f" (citation: {outcome['citation']})" if outcome.get("citation") else ""
                lines.append(
                    f"- [Type {outcome['validation_type']}] {outcome['stage']}/"
                    f"{outcome['field_name']}: {outcome['message']}{citation}"
                )
            lines.append("")

        if md_stage.commands_executed:
            lines.append("### Commands executed")
            lines.append("")
            lines.append("| Stage | Command | Exit code | Wall time (s) |")
            lines.append("|---|---|---|---|")
            for cmd in md_stage.commands_executed:
                lines.append(
                    f"| {cmd['stage']} | `{cmd['label']}` | {cmd['exit_code']} | "
                    f"{cmd['wall_seconds']:.2f} |"
                )
            lines.append("")

    lines.append("## Citation guidance")
    lines.append("")
    lines.append(
        f"See `{citation_path.name}` for the full list of software and versions "
        "used in this run, with links to each project's own citation guidance."
    )
    lines.append("")

    lines.append("## Files generated")
    lines.append("")
    # `output_paths` already includes "run_manifest" (this same file) --
    # only "citation list" is genuinely new here, not already covered.
    output_paths = run_stage.output_paths if run_stage is not None else None
    output_paths = output_paths or {}
    for label, value in sorted(output_paths.items()):
        if value:
            lines.append(f"- {label}: `{value}`")
    if "run_manifest" not in output_paths:
        lines.append(f"- run_manifest: `{run_manifest_path}`")
    lines.append(f"- citation list: `{citation_path}`")
    lines.append("")

    lines.append("## Methods summary")
    lines.append("")

    summary_parts: list[str] = []

    if run_stage is not None:
        box_sentence = ""
        if run_stage.box_center is not None and run_stage.box_size is not None:
            box_sentence = (
                f" using a docking box centered at {run_stage.box_center} "
                f"with dimensions {run_stage.box_size} Å"
            )
        if is_dock_only:
            # DD-494: no reconstruction and no PLIP ran, so the paragraph a
            # reader may paste into a methods section must not claim either.
            summary_parts.append(
                f"Compounds were docked against the supplied receptor with "
                f"{engine_display}{f' ({engine_version})' if engine_version else ''}{box_sentence} "
                f"using Dock2MD {manifest.dock2md_version or ''}."
            )
        else:
            summary_parts.append(
                f"Compounds were docked against the supplied receptor with "
                f"{engine_display}{f' ({engine_version})' if engine_version else ''}{box_sentence}, "
                f"reconstructed into MD-ready protein-ligand complexes with Dock2MD "
                f"{manifest.dock2md_version or ''}, and analyzed for protein-ligand "
                "interactions with PLIP."
            )
        if run_stage.resume_used:
            summary_parts.append(
                "The run was resumed from an interrupted checkpoint "
                f"({run_stage.resumed_compound_count or 0} compound(s) completed in an earlier "
                "invocation were reused without reprocessing)."
            )

    if md_stage is not None:
        # DD-140: the full paragraph when the run captured enough to
        # write one, falling back to the original single sentence
        # otherwise -- an OpenMM run records neither the system
        # composition nor the effective `.mdp`, and a paragraph with
        # half its clauses missing reads worse than the sentence it
        # replaced.
        summary_parts.append(_md_methods_paragraph(md_stage))
        resumed_sentence = _resumed_methods_sentence(md_stage)
        if resumed_sentence is not None:
            summary_parts.append(resumed_sentence)
        extended_sentence = _extended_methods_sentence(md_stage)
        if extended_sentence is not None:
            summary_parts.append(extended_sentence)

    if not summary_parts:
        summary_parts.append(
            f"This Dock2MD {manifest.dock2md_version or ''} run's exact "
            "configuration is recorded in the accompanying "
            f"`{run_manifest_path.name}`."
        )

    lines.append(
        " ".join(summary_parts) + " Exact parameters and software versions are "
        f"recorded in `{run_manifest_path.name}`; edit this paragraph as needed "
        "for a manuscript's methods section."
    )
    lines.append("")

    path.write_text("\n".join(lines), encoding="utf-8")
