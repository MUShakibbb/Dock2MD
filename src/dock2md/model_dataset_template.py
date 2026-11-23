"""
model_dataset_template.py

DD-404: `model_dataset.yaml`, one dedicated template from the input files to
the model-ready dataset, run with

    dock2md export-dataset --config model_dataset.yaml

Three steps, each a set of options with `enabled:` (the `md_batch.yaml`
shape):

* `docking` (exactly one): `basic_settings` (receptor, ligands, engine, box
  in this file), `workflow_template` (a workflow YAML of the user's own,
  used as it is), or `finished_run` (an interactions.csv already written;
  nothing is docked);
* `md_simulation` (at most one): `simulate` (MD on pose 1 of the
  top-ranked compounds through `md batch`, with an MD template) or
  `finished_runs` (runs made elsewhere);
* `dataset` -- the `export-dataset` options (DD-362, DD-385).

The workflow templates are not touched. Docking runs through a workflow
document built from `basic_settings`, or the user's own workflow with only
what this dataset needs added: its outputs in `output`, and with MD the
files MD starts from kept and a docking-score ranking when it has no
ranking section. Each addition is printed. That document is written to
`<output>/docking_workflow.yaml` and loaded by the same
`load_workflow_config` as `dock2md run`, so it is checked by the same rules
and can be re-run by hand.

The same split as `md_batch.yaml`: this file decides WHICH MD runs happen
(`top`, `replicas`), the MD template decides the science (force field,
protocol, production length).

Pose 1 is simulated because pose 1 is the pose the dataset's pharmacophore
is built from (`model_dataset.export_model_dataset`); MD on any other pose
would annotate features the query never uses.

Running the same command again carries on where it stopped: docking that
finished with this exact workflow document is not repeated, finished MD
runs made with the same MD settings are skipped, and the dataset is
rewritten from what is on disk. Anything that would mix outputs of two
configurations is refused instead.

DD-403 first put these steps into the workflow YAML itself; its execution
code moved here, its interface was withdrawn (DD-404).

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import copy
import csv
import hashlib
import importlib.resources
import json
import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Optional

from .exceptions import EndToEndError, ModelDatasetError
from .template_placeholders import reject_placeholders

logger = logging.getLogger(__name__)

SECTION = "model_dataset"
VERSION = 2                          # version 1 is the DD-402 `export_dataset:` file
TOP_KEYS = ("output", "docking", "md_simulation", "dataset")
DOCKING_OPTIONS = {
    "basic_settings": ("enabled", "receptor", "ligands", "engine", "exhaustiveness",
                       "num_modes", "box", "workers"),
    "workflow_template": ("enabled", "file"),
    "finished_run": ("enabled", "interactions"),
}
MD_OPTIONS = {
    "simulate": ("enabled", "md_setup", "top", "replicas", "on_failure"),
    "finished_runs": ("enabled", "runs"),
}
# The export-dataset flags, less what the other two steps name: the
# interactions file comes from `docking`, the MD runs from `md_simulation`,
# and the bundle goes to `<output>/model_dataset`.
DATASET_KEYS = ("actives", "inactives", "label_id_column", "feature_schema_input",
                "pharmacophore", "pharmacophore_min_support", "pharmacophore_max_enabled")

STATE_FILE = "end_to_end_state.json"
MD_STATE_FILE = "md_state.json"
WORKFLOW_FILE = "docking_workflow.yaml"
DATASET_DIR = "model_dataset"
MD_DIR = "md"

# The workflow_standard.yaml starter's ranking (DD-241): docking score alone,
# no fusion recipe applied silently.
DEFAULT_RANKING = {
    "enabled": True, "strategy": "single", "primary_metric": "docking_score",
    "metrics": {"docking_score": None},
}


@dataclass(frozen=True)
class MDSimulationSpec:
    top: int
    replicas: int
    md_setup: Path                    # the MD template every run starts from
    output: Path
    on_failure: str
    shipped: bool = False             # md_setup is the package's own template


@dataclass(frozen=True)
class ModelDatasetPlan:
    source: Path                      # the model_dataset.yaml
    output: Path
    docking_option: str
    workflow_document: Optional[dict]  # basic_settings / workflow_template: what docks
    workflow_source: Optional[Path]   # workflow_template -- the user's file
    notes: tuple                      # what was added or replaced, printed before running
    finished_run: Optional[Path]      # finished_run -- interactions.csv
    md: Optional[MDSimulationSpec]
    md_runs: Optional[Path]           # md_simulation.finished_runs
    dataset_options: dict = field(default_factory=dict)

    @property
    def dataset_output(self) -> Path:
        return self.output / DATASET_DIR


# ---------------------------------------------------------------------------
# Reading the template
# ---------------------------------------------------------------------------

def is_model_dataset_document(document: Any) -> bool:
    return isinstance(document, dict) and SECTION in document


def _block(where: str, parent: dict, key: str, keys) -> dict:
    block = parent.get(key)
    if block is None:
        return {}
    if not isinstance(block, dict):
        raise ModelDatasetError(f"{where}: '{key}' must be a mapping.")
    unknown = sorted(set(block) - set(keys))
    if unknown:
        raise ModelDatasetError(f"{where}: unknown key(s) {unknown} in '{key}'.",
                                expected=", ".join(keys))
    return block


def _enabled_option(where: str, step: str, block: dict, options: dict, *, required: bool):
    """The one option of `step` with `enabled: true`, and its block."""

    chosen = []
    for name, keys in options.items():
        option = _block(where, block, name, keys)
        enabled = option.get("enabled", False)
        if not isinstance(enabled, bool):
            raise ModelDatasetError(f"{where}: {step}.{name}.enabled must be true or false.")
        if enabled:
            chosen.append((name, option))
    names = " / ".join(options)
    if len(chosen) > 1:
        raise ModelDatasetError(
            f"{where}: {step} has {[name for name, _ in chosen]} enabled; enable only one of {names}.")
    if not chosen:
        if required:
            raise ModelDatasetError(f"{where}: {step} needs one of {names} enabled.")
        return None, {}
    return chosen[0]


def _file(where: str, raw: Any, name: str, base_dir: Path, *, directory_ok: bool = False) -> Path:
    if not isinstance(raw, str) or not raw.strip():
        raise ModelDatasetError(f"{where}: {name} must be a path, got {raw!r}.")
    path = Path(raw).expanduser()
    path = path if path.is_absolute() else base_dir / path
    if not (path.is_file() or (directory_ok and path.is_dir())):
        raise ModelDatasetError(f"{where}: {name} '{path}' does not exist.")
    return path


def _positive_int(where: str, name: str, value: Any, default: int) -> int:
    if value is None:
        return default
    if isinstance(value, bool) or not isinstance(value, int) or value < 1:
        raise ModelDatasetError(f"{where}: {name} must be a whole number of at least 1, got {value!r}.")
    return value


def _shipped_template(name: str) -> Optional[Path]:
    resource = importlib.resources.files("dock2md").joinpath("templates", name)
    return Path(str(resource)) if resource.is_file() else None


def _md_template(where: str, raw: Any, base_dir: Path) -> tuple[Path, bool]:
    """An MD template next to this file, or, for a bare shipped name such as
    `md_standard.yaml` with no copy here, the shipped one."""

    if not isinstance(raw, str) or not raw.strip():
        raise ModelDatasetError(f"{where}: md_simulation.simulate.md_setup must be an MD template file.")
    local = Path(raw).expanduser()
    local = local if local.is_absolute() else base_dir / local
    if local.is_file():
        return local, False
    if Path(raw).name == raw and raw.startswith("md_"):
        shipped = _shipped_template(raw)
        if shipped is not None:
            return shipped, True
    raise ModelDatasetError(
        f"{where}: md_simulation.simulate.md_setup '{local}' does not exist, and '{raw}' is not "
        "one of the shipped MD templates.",
        fix_suggestion="Name a shipped template (md_standard.yaml, md_charmm.yaml) or your own copy.",
    )


def _settings_document(where: str, settings: dict, base_dir: Path) -> dict:
    """The workflow document `basic_settings` stands for, in the shape of
    workflow_standard.yaml."""

    for key in ("receptor", "ligands", "box"):
        if settings.get(key) is None:
            raise ModelDatasetError(f"{where}: docking.basic_settings.{key} is required.")
    box = copy.deepcopy(settings["box"])
    if not isinstance(box, dict):
        raise ModelDatasetError(f"{where}: docking.basic_settings.box must be a mapping.")
    autobox = box.get("autobox_ligand")
    if isinstance(autobox, dict) and isinstance(autobox.get("file"), str):
        autobox["file"] = str(_file(where, autobox["file"],
                                    "docking.basic_settings.box.autobox_ligand.file", base_dir))
    docking = {"engine": settings.get("engine") or "vina", "box": box}
    for key in ("exhaustiveness", "num_modes"):
        if settings.get(key) is not None:
            docking[key] = settings[key]
    document = {
        "meta": {"schema_version": 2},
        "receptor": str(_file(where, settings["receptor"], "docking.basic_settings.receptor", base_dir)),
        "ligands": str(_file(where, settings["ligands"], "docking.basic_settings.ligands", base_dir,
                             directory_ok=True)),
        "output": {},
        "docking": docking,
        "ranking": copy.deepcopy(DEFAULT_RANKING),
    }
    if settings.get("workers") is not None:
        document["execution"] = {"workers": settings["workers"]}
    return document


def _workflow_document(where: str, path: Path) -> dict:
    import yaml

    try:
        document = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError as error:
        raise ModelDatasetError(
            f"{where}: docking.workflow_template.file '{path}' is not valid YAML: {error}") from None
    if not isinstance(document, dict):
        raise ModelDatasetError(
            f"{where}: docking.workflow_template.file '{path}' is not a workflow YAML mapping.")
    return document


def _fit_for_dataset(document: dict, output: Path, with_md: bool, simulate: bool, notes: list) -> dict:
    """Add to a workflow document what this dataset needs, and nothing else,
    recording each change in `notes`. Only file retention and output
    locations are changed; a setting that changes the science (a ranking
    switched off) is refused rather than overridden."""

    document = copy.deepcopy(document)
    out = document.get("output") or {}
    if not isinstance(out, dict):
        raise ModelDatasetError("docking.workflow_template: the workflow's 'output' must be a mapping.")
    out = dict(out)
    placed = {
        "interactions_csv": output / "interactions.csv",
        "run_manifest": output / "run_manifest.json",
    }
    ranking = document.get("ranking")
    if simulate:
        if ranking is None:
            document["ranking"] = copy.deepcopy(DEFAULT_RANKING)
            notes.append("the workflow has no ranking section, so the compounds to simulate "
                         "are ranked by docking score")
        elif not isinstance(ranking, dict) or ranking.get("enabled", True) is False:
            raise ModelDatasetError(
                "docking.workflow_template: the workflow switches ranking off, and "
                "md_simulation.simulate picks the top-ranked compounds.",
                fix_suggestion="Enable its ranking, or remove the ranking section to rank by docking score.",
            )
    ranking = document.get("ranking")
    if isinstance(ranking, dict) and ranking.get("enabled", True) is not False:
        placed["final_ranking_csv"] = output / "final_ranking.csv"
    moved = [key for key, path in placed.items() if out.get(key) not in (None, str(path))]
    if moved:
        notes.append(f"{', '.join('output.' + key for key in moved)} now go to '{output}'")
    out.update({key: str(path) for key, path in placed.items()})

    # MD starts from the kept pose-1 complex and the compound's 3-D
    # structure, and the dataset finds MD runs through those complexes
    # (DD-401), next to interactions.csv. Keeping files changes no result,
    # so they are switched on, never refused. The structures are kept in any
    # case when unset: the dataset's SMILES fallback reads them (DD-385).
    for key in ("keep_complexes", "keep_ligand_structures"):
        value = out.get(key)
        if with_md and value is not True:
            if value is not None:
                notes.append(f"output.{key}: {value!r} is now true, next to interactions.csv "
                             "(the MD step starts from these files)")
            out[key] = True
        elif value is None and key == "keep_ligand_structures":
            out[key] = True
    document["output"] = out
    return document


def load_model_dataset_config(path: Path, document: Optional[dict] = None) -> ModelDatasetPlan:
    """Check `model_dataset.yaml` and return what it asks for. Nothing runs
    and nothing is written."""

    import yaml

    from .export_dataset_config import parse_block

    path = Path(path)
    where = f"'{path}'"
    if document is None:
        if path.is_dir():
            raise ModelDatasetError(f"Config path '{path}' is a directory, not a YAML file.")
        if not path.is_file():
            raise ModelDatasetError(f"Config file '{path}' does not exist.")
        try:
            document = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
        except (OSError, UnicodeDecodeError) as error:
            raise ModelDatasetError(f"Could not read '{path}': {error}") from None
        except yaml.YAMLError as error:
            raise ModelDatasetError(f"{where} is not valid YAML: {error}") from None
    if not is_model_dataset_document(document):
        raise ModelDatasetError(f"{where} needs a '{SECTION}:' mapping.")
    unknown = sorted(set(document) - {"meta", SECTION})
    if unknown:
        raise ModelDatasetError(f"{where} has unknown top-level key(s) {unknown}.",
                                expected=f"meta, {SECTION}")
    meta = document.get("meta") or {}
    if not isinstance(meta, dict) or meta.get("version") != VERSION:
        raise ModelDatasetError(f"{where}: meta.version must be {VERSION}.")
    reject_placeholders(document, source=str(path))
    base_dir = path.resolve().parent
    body = _block(where, document, SECTION, TOP_KEYS)

    raw_output = body.get("output", "output")
    if not isinstance(raw_output, str) or not raw_output.strip():
        raise ModelDatasetError(f"{where}: {SECTION}.output must be a folder, got {raw_output!r}.")
    output = Path(raw_output).expanduser()
    output = output if output.is_absolute() else base_dir / output

    docking = _block(where, body, "docking", DOCKING_OPTIONS)
    docking_option, docking_block = _enabled_option(where, "docking", docking, DOCKING_OPTIONS,
                                                    required=True)
    md_block = _block(where, body, "md_simulation", MD_OPTIONS)
    md_option, md_settings = _enabled_option(where, "md_simulation", md_block, MD_OPTIONS,
                                             required=False)
    dataset = _block(where, body, "dataset", DATASET_KEYS)

    if docking_option == "finished_run" and md_option == "simulate":
        raise ModelDatasetError(
            f"{where}: md_simulation.simulate starts from the poses this file docks, and "
            "docking.finished_run docks nothing.",
            fix_suggestion=("Simulate that run's complexes with `dock2md md batch` and enable "
                            "md_simulation.finished_runs, or dock here."),
        )

    notes: list = []
    md = md_runs = None
    if md_option == "simulate":
        md_setup, shipped = _md_template(where, md_settings.get("md_setup", "md_standard.yaml"), base_dir)
        on_failure = md_settings.get("on_failure", "continue")
        if on_failure not in ("stop", "continue"):
            raise ModelDatasetError(
                f"{where}: md_simulation.simulate.on_failure must be stop or continue, got {on_failure!r}.")
        md = MDSimulationSpec(
            top=_positive_int(where, "md_simulation.simulate.top", md_settings.get("top"), 3),
            replicas=_positive_int(where, "md_simulation.simulate.replicas",
                                   md_settings.get("replicas"), 3),
            md_setup=md_setup, output=output / MD_DIR, on_failure=on_failure, shipped=shipped,
        )
        notes.extend(_md_setup_notes(md))
    elif md_option == "finished_runs":
        if md_settings.get("runs") is None:
            raise ModelDatasetError(f"{where}: md_simulation.finished_runs.runs is not set.")
        md_runs = _file(where, md_settings["runs"], "md_simulation.finished_runs.runs", base_dir,
                        directory_ok=True)

    workflow_document = workflow_source = finished_run = None
    with_md = md_option is not None
    if docking_option == "basic_settings":
        workflow_document = _fit_for_dataset(
            _settings_document(where, docking_block, base_dir), output, with_md,
            md_option == "simulate", [])
    elif docking_option == "workflow_template":
        if docking_block.get("file") is None:
            raise ModelDatasetError(f"{where}: docking.workflow_template.file is not set.")
        workflow_source = _file(where, docking_block["file"], "docking.workflow_template.file", base_dir)
        workflow_notes: list = []
        workflow_document = _fit_for_dataset(
            _workflow_document(where, workflow_source), output, with_md,
            md_option == "simulate", workflow_notes)
        if Path.cwd().resolve() != workflow_source.resolve().parent:
            workflow_notes.insert(0, f"its relative paths are read from the folder you run in, "
                                     f"'{Path.cwd()}', as `dock2md run` reads them, not from "
                                     f"'{workflow_source.parent}'")
        notes[:0] = [f"docking.workflow_template '{workflow_source.name}': {note}"
                     for note in workflow_notes]
    else:
        if docking_block.get("interactions") is None:
            raise ModelDatasetError(f"{where}: docking.finished_run.interactions is not set.")
        finished_run = _file(where, docking_block["interactions"], "docking.finished_run.interactions",
                             base_dir)

    options = parse_block(dataset, where=where, section="dataset", keys=DATASET_KEYS, base_dir=base_dir)
    if options.get("label_id_column") is not None and options.get("actives") is None and options.get("inactives") is None:
        raise ModelDatasetError(
            f"{where}: dataset.label_id_column requires dataset.actives and/or dataset.inactives."
        )
    for key in ("actives", "inactives", "feature_schema_input"):
        if options.get(key) is not None:
            options[key] = _file(where, dataset[key], f"dataset.{key}", base_dir)
    if options.get("actives") is not None or options.get("inactives") is not None:
        from .model_dataset import read_activity_labels

        read_activity_labels(
            options.get("actives"),
            options.get("inactives"),
            label_id_column=options.get("label_id_column"),
        )
    if options.get("feature_schema_input") is not None:
        from .fingerprint_dataset import read_feature_schema_csv

        read_feature_schema_csv(options["feature_schema_input"])
    return ModelDatasetPlan(
        source=path, output=output, docking_option=docking_option,
        workflow_document=workflow_document, workflow_source=workflow_source, notes=tuple(notes),
        finished_run=finished_run, md=md, md_runs=md_runs, dataset_options=options,
    )


# ---------------------------------------------------------------------------
# Execution
# ---------------------------------------------------------------------------

def docking_digest(document: dict) -> str:
    """SHA-256 of the workflow document docking ran from: everything that
    decides the docking and the ranking."""

    text = json.dumps(document, sort_keys=True, default=str)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _state_path(interactions_csv: Path) -> Path:
    return Path(interactions_csv).parent / STATE_FILE


def _docking_already_done(workflow, digest: str, overwrite: bool) -> bool:
    """True when the docking outputs on disk finished under this very
    workflow document, so this invocation goes straight to MD and export."""

    from . import __version__
    from .resume import RunProvenance, run_provenance_path

    run_config = workflow.run_config
    provenance_path = run_provenance_path(run_config.csv_output)
    if overwrite or not provenance_path.is_file():
        return False
    provenance = RunProvenance.read(provenance_path)
    if not provenance.completed_at:
        return False                  # interrupted: RunEngine resumes it
    state_path = _state_path(run_config.csv_output)
    recorded = None
    if state_path.is_file():
        recorded = json.loads(state_path.read_text(encoding="utf-8")).get("docking_digest")
    if recorded != digest:
        raise EndToEndError(
            f"The docking outputs next to '{run_config.csv_output}' finished under a "
            "different docking configuration"
            + ("" if recorded else ", or under one this file did not record")
            + ", so MD and the dataset would describe another run.",
            fix_suggestion=(
                "Set model_dataset.output to a new folder, or pass --overwrite to dock again. "
                "To build a dataset from those outputs as they are, enable docking.finished_run."
            ),
        )
    provenance.check_compatible(run_config, __version__)
    return True


def _write_state(interactions_csv: Path, digest: str) -> None:
    _state_path(interactions_csv).write_text(
        json.dumps({"docking_digest": digest}, indent=2) + "\n", encoding="utf-8",
    )


def select_top_compounds(final_ranking_csv: Path, top: int,
                         among: Optional[set] = None) -> list[dict]:
    """The first `top` ranked rows (final_rank 1 is best). Unranked rows,
    which failed eligibility, and the reference compound are left out.
    With `among`, only those identifiers are candidates."""

    with Path(final_ranking_csv).open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    ranked = [
        row for row in rows
        if str(row.get("final_rank") or "").strip()
        and str(row.get("is_reference_compound", "false")).lower() != "true"
        and (among is None or row.get("compound_id") in among)
    ]
    ranked.sort(key=lambda row: int(float(row["final_rank"])))
    return ranked[:top]


def _pose1_files(run_config, identifiers: list[str]) -> dict[str, tuple[Path, Path]]:
    """identifier -> (pose-1 complex, 3-D ligand structure), as the docking run kept them."""

    from .fingerprint_dataset import read_summary_rows
    from .interaction_dataset import InteractionDatasetWriter
    from .md_runs_discovery import _COMPLEX_NAME, _identifier_for_stem

    summary_rows = read_summary_rows(InteractionDatasetWriter.derive_summary_path(run_config.csv_output))
    complexes_dir = Path(run_config.keep_complexes)
    ligands_dir = Path(run_config.keep_ligand_structures)
    found: dict[str, tuple[Path, Path]] = {}
    for path in sorted(complexes_dir.glob("*_pose1_complex.pdb")):
        match = _COMPLEX_NAME.match(path.name)
        if not match:
            continue
        for identifier in _identifier_for_stem(match["stem"], summary_rows):
            found.setdefault(identifier, (path, ligands_dir / f"{match['stem']}.sdf"))
    missing = []
    for identifier in identifiers:
        files = found.get(identifier)
        if files is None or not files[1].is_file():
            missing.append(identifier)
    if missing:
        raise EndToEndError(
            f"Top-ranked compound(s) {missing} have no kept pose-1 complex and 3-D "
            f"structure under '{complexes_dir}' and '{ligands_dir}', so they cannot be "
            "simulated.",
            fix_suggestion=(
                "Pose 1 is kept when interactions.poses_per_compound analyses it; check "
                "interactions.summary.csv for why that pose failed."
            ),
        )
    return {identifier: found[identifier] for identifier in identifiers}


_MAX_SEED = 2**31 - 1                # `gen-seed` is a signed 32-bit integer (md_replicas)


def _md_setup_document(md: MDSimulationSpec, system: Optional[tuple[str, Path, Path]] = None,
                       seed: Optional[int] = None) -> dict:
    """The MD settings of one run: the MD template, with everything but the
    system and the replica bookkeeping as the template states it --
    production length included.

    Each replica is its own `md run` (DD-406), so `execution.replicas` is 1
    and `protocol.seed` is that replica's seed. Without `system` and `seed`
    this is the settings every run shares, which the MD-settings digest
    covers.

    The systems are the docked complexes, so the template's `input:` is
    replaced by `complex` mode naming `system` (identifier, complex,
    structure)."""

    import yaml

    from .md_batch_config import _resolve_document_paths

    try:
        document = yaml.safe_load(md.md_setup.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError as error:
        raise ModelDatasetError(f"MD template '{md.md_setup}' is not valid YAML: {error}") from None
    if (not isinstance(document, dict) or not isinstance(document.get("execution") or {}, dict)
            or not isinstance(document.get("protocol") or {}, dict)):
        raise ModelDatasetError(f"MD template '{md.md_setup}' is not an MD setup mapping.")
    if not md.shipped:
        document = _resolve_document_paths(document, md.md_setup.resolve().parent)
    document = copy.deepcopy(document)
    document["execution"] = dict(document.get("execution") or {}, replicas=1)
    if seed is not None:
        document["protocol"] = dict(document.get("protocol") or {}, seed=seed)
    document.pop("input", None)
    if system is not None:
        identifier, complex_file, structure = system
        document["input"] = {"complex": {
            "enabled": True, "file": str(Path(complex_file).resolve()),
            "reference": str(Path(structure).resolve()), "resname": None, "identifier": identifier,
        }}
    return document


def _declared_seed(md: MDSimulationSpec) -> Optional[int]:
    """The MD template's own `protocol.seed`, or None. -1 is GROMACS's
    "randomize" value, not a declared seed, so it is None too and the seeds
    are drawn and recorded."""

    seed = (_md_setup_document(md).get("protocol") or {}).get("seed")
    if seed is None or seed == -1:
        return None
    if isinstance(seed, bool) or not isinstance(seed, int) or seed < 0:
        raise ModelDatasetError(
            f"MD template '{md.md_setup}': protocol.seed must be a non-negative integer, got {seed!r}.")
    if seed + md.replicas - 1 >= _MAX_SEED:
        raise ModelDatasetError(
            f"MD template '{md.md_setup}': protocol.seed {seed} gives replica {md.replicas} the seed "
            f"{seed + md.replicas - 1}, above GROMACS's limit of {_MAX_SEED - 1}.")
    return seed


def _md_setup_notes(md: MDSimulationSpec) -> list:
    """What the run will print about the MD template; reads it now, so a
    broken template is reported before any docking."""

    import yaml

    _declared_seed(md)
    notes = []
    if md.shipped:
        notes.append(f"md_simulation.simulate.md_setup: no '{md.md_setup.name}' next to this file, "
                     f"so the shipped {md.md_setup.name} is used")
    stated = (yaml.safe_load(md.md_setup.read_text(encoding="utf-8")).get("execution") or {}).get("replicas")
    if stated is not None and stated != md.replicas:
        notes.append(f"md_simulation.simulate.replicas: {md.replicas} runs per compound replace the "
                     f"MD template's execution.replicas: {stated}")
    return notes


def md_settings_digest(md: MDSimulationSpec) -> str:
    """SHA-256 of the MD settings every run shares: no system, no seed, and
    not the replica count, so more replicas add runs (DD-406)."""

    text = json.dumps(_md_setup_document(md), sort_keys=True, default=str)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def replica_seeds(md: MDSimulationSpec, identifiers: list[str], recorded: dict) -> dict[str, list[int]]:
    """identifier -> one seed per replica. A seed the MD template declares
    gives replica k `seed + k - 1`, DD-139's rule. Otherwise the seeds
    already recorded for finished runs are kept, and each new replica gets
    a fresh seed distinct from that compound's others."""

    import random

    declared = _declared_seed(md)
    if declared is not None:
        return {identifier: [declared + k for k in range(md.replicas)] for identifier in identifiers}
    rng = random.SystemRandom()
    seeds: dict[str, list[int]] = {}
    for identifier in identifiers:
        own = [int(seed) for seed in recorded.get(identifier, [])][: md.replicas]
        while len(own) < md.replicas:
            candidate = rng.randrange(1, _MAX_SEED)
            if candidate not in own:
                own.append(candidate)
        seeds[identifier] = own
    return seeds


def _run_name(identifier: str, replica: int) -> str:
    return f"{identifier}_replica_{replica:02d}"


def _run_order(chosen: list[dict], replicas: int) -> list[tuple[str, int]]:
    """Replica-major (replica 1 of every compound, then replica 2...), so
    raising `replicas` only appends runs: batch items resume by position."""

    return [(row["compound_id"], k) for k in range(1, replicas + 1) for row in chosen]


def _setup_file(md: MDSimulationSpec, position: int) -> Path:
    """Run `position`'s setup file. Named by position, not by compound id: an
    id can hold `/`, or differ from another only in case, which collides on a
    case-insensitive (Windows-side) output folder. Replica-major order keeps
    a finished run's position, so its file never changes."""

    return md.output / "setups" / f"run_{position:03d}.yaml"


def _batch_document(md: MDSimulationSpec, runs: list[tuple[str, int]], setups: dict) -> dict:
    return {
        "multiple_simulations": {
            "enabled": True,
            "simulations": [
                {"name": _run_name(identifier, k), "enabled": True,
                 "md_setup": str(setups[(identifier, k)].resolve())}
                for identifier, k in runs
            ],
        },
        "on_failure": md.on_failure,
        "resume": True,
        "workspace_root": str((md.output / "runs").resolve()),
    }


def run_md_on_top_compounds(workflow, md: MDSimulationSpec, actives: Optional[set] = None) -> Path:
    """Write one MD setup per (compound, replica) under `md.output/setups`,
    `md_batch.yaml` running them, and run it. Returns the folder that
    holds the runs.

    Each replica is its own run with its own recorded seed (DD-406), so a
    larger `replicas` adds runs and keeps the finished ones. Re-running
    with any other MD setting changed, fewer replicas, or other compounds
    is refused rather than mixed.

    With activity labels the pharmacophore is built from the actives, so
    `actives` restricts the top-N to them: MD then annotates the features
    the query is made of, not those of a well-docked inactive (DD-404)."""

    import yaml

    from .md_batch_config import load_batch_spec
    from .md_batch_orchestrator import run_md_batch

    chosen = select_top_compounds(workflow.final_ranking_csv, md.top, among=actives)
    if not chosen:
        raise EndToEndError(
            f"'{workflow.final_ranking_csv}' ranks no compound"
            + (" labelled active" if actives is not None else "")
            + ", so there is nothing to simulate.",
            fix_suggestion=("Check that the actives file names the docked compounds (compound identifiers)."
                            if actives is not None else
                            "Check interactions.summary.csv and binding_requirements."),
        )
    if actives is not None and len(chosen) < md.top:
        print(f"Only {len(chosen)} ranked compound(s) are labelled active, so {len(chosen)} "
              f"rather than {md.top} are simulated.")
    for row in chosen:
        if str(row.get("representative_pose", "1")).strip() not in ("", "1"):
            logger.warning(
                "%s ranks on pose %s, but pose 1 is simulated: pose 1 is the pose the "
                "dataset's pharmacophore is built from.", row["compound_id"], row["representative_pose"],
            )
    identifiers = [row["compound_id"] for row in chosen]
    files = _pose1_files(workflow.run_config, identifiers)
    runs = _run_order(chosen, md.replicas)

    md.output.mkdir(parents=True, exist_ok=True)
    batch_path = md.output / "md_batch.yaml"
    state_path = md.output / MD_STATE_FILE
    digest = md_settings_digest(md)
    recorded_seeds: dict = {}
    finished = sorted((md.output / "runs").glob("item_*"))
    if not batch_path.is_file() and finished:
        raise EndToEndError(
            f"'{md.output}' holds {len(finished)} MD run folder(s) but no md_batch.yaml, so which "
            "compound, replica and settings each one ran is unknown, and they would be resumed "
            "by position under new ones.",
            fix_suggestion=f"Move '{md.output}' aside, or set model_dataset.output to a new folder.",
        )
    if batch_path.is_file():
        previous = yaml.safe_load(batch_path.read_text(encoding="utf-8")) or {}
        block = previous.get("multiple_simulations")
        state = json.loads(state_path.read_text(encoding="utf-8")) if state_path.is_file() else {}
        if not isinstance(block, dict):
            raise EndToEndError(
                f"'{md.output}' holds MD runs in the layout of an earlier Dock2MD (all replicas "
                "of a compound in one run), which this version cannot add to.",
                fix_suggestion=f"Move '{md.output}' aside, or set model_dataset.output to a new folder.",
            )
        if "seeds" not in state:
            raise EndToEndError(
                f"'{md.output}' holds MD runs without the record of their settings and seeds "
                f"('{state_path.name}' is missing or incomplete), so they cannot be checked or added to.",
                fix_suggestion=f"Move '{md.output}' aside, or set model_dataset.output to a new folder.",
            )
        before = [entry.get("name") for entry in block.get("simulations") or []]
        now = [_run_name(identifier, k) for identifier, k in runs]
        before_compounds = {name.rsplit("_replica_", 1)[0] for name in before}
        if before_compounds != set(identifiers):
            raise EndToEndError(
                f"'{md.output}' holds MD runs for a different set of top-ranked compounds, "
                "and runs resume by position, so they would be mixed up.",
                fix_suggestion=f"Move '{md.output}' aside, or set model_dataset.output to a new folder.",
            )
        if now[: len(before)] != before:
            raise EndToEndError(
                f"'{md.output}' holds {len(before)} MD run(s) and this file asks for {len(now)}: "
                "fewer replicas than the runs on disk, or the same compounds in another order. "
                "The dataset reads every run in the folder, so they would be mixed in.",
                fix_suggestion=(f"Set md_simulation.simulate.replicas back, or move '{md.output}' "
                                "aside or set model_dataset.output to a new folder."),
            )
        # Finished runs are skipped on resume, so runs made with other MD
        # settings (a longer production, another force field) would be
        # reused silently under this file's settings.
        if state.get("md_settings_digest") != digest:
            raise EndToEndError(
                f"'{md.output}' holds MD runs made with other MD settings, and finished runs "
                "would be reused under the new ones.",
                fix_suggestion=(f"Move '{md.output}' aside, or set model_dataset.output to a new "
                                f"folder. The settings those runs used are in '{md.output / 'md_setup.yaml'}'."),
            )
        recorded_seeds = state["seeds"]
        added = len(now) - len(before)
        if added:
            print(f"Adding {added} MD run(s) to the {len(before)} in '{md.output}' "
                  f"({md.replicas} replica(s) per compound).")
    seeds = replica_seeds(md, identifiers, recorded_seeds)

    (md.output / "setups").mkdir(exist_ok=True)
    setups: dict = {}
    for position, (identifier, k) in enumerate(runs, start=1):
        target = _setup_file(md, position)
        target.write_text(
            f"# Written by `dock2md export-dataset` (DD-406): {identifier}, replica {k}, "
            f"seed {seeds[identifier][k - 1]}.\n"
            + yaml.safe_dump(_md_setup_document(md, (identifier, *files[identifier]),
                                                seeds[identifier][k - 1]), sort_keys=False),
            encoding="utf-8",
        )
        setups[(identifier, k)] = target
    (md.output / "md_setup.yaml").write_text(
        "# Written by `dock2md export-dataset` from model_dataset.yaml (DD-404, DD-406): the MD\n"
        "# settings every run shares. Each run's own file, with its system and seed, is in setups/.\n"
        + yaml.safe_dump(_md_setup_document(md), sort_keys=False), encoding="utf-8",
    )
    state_path.write_text(json.dumps({"md_settings_digest": digest, "seeds": seeds},
                                     indent=2) + "\n", encoding="utf-8")
    batch_path.write_text(
        "# Written by `dock2md export-dataset` (DD-404, DD-406): pose 1 of the top-ranked\n"
        "# compounds, one run per replica, replica-major so more replicas only append.\n"
        + yaml.safe_dump(_batch_document(md, runs, setups), sort_keys=False), encoding="utf-8",
    )
    print(f"MD on pose 1 of {len(chosen)} top-ranked {'active' if actives is not None else 'compound'}(s), "
          f"{md.replicas} replica(s) each: {', '.join(identifiers)}")
    run_md_batch(load_batch_spec(batch_path))
    return md.output / "runs"


def _actives(plan: ModelDatasetPlan) -> Optional[set]:
    """Identifiers labelled active, or None when no actives file is given."""

    from .model_dataset import ACTIVE, read_activity_labels

    options = plan.dataset_options
    if options.get("actives") is None:
        return None
    labels = read_activity_labels(
        options["actives"],
        options.get("inactives"),
        label_id_column=options.get("label_id_column"),
    )
    return {identifier for identifier, label in labels.items() if label.activity_class == ACTIVE}


def _write_workflow(plan: ModelDatasetPlan) -> Path:
    import yaml

    plan.output.mkdir(parents=True, exist_ok=True)
    target = plan.output / WORKFLOW_FILE
    origin = (f"from '{plan.workflow_source}'" if plan.workflow_source is not None
              else "from docking.basic_settings")
    target.write_text(
        f"# Written by `dock2md export-dataset --config {plan.source.name}` {origin} (DD-404).\n"
        "# The docking it describes; `dock2md run --config` this file to dock by hand.\n"
        + yaml.safe_dump(plan.workflow_document, sort_keys=False), encoding="utf-8",
    )
    return target


def _dock(plan: ModelDatasetPlan, overwrite: bool, run_docking: Optional[Callable]):
    """Dock unless this exact workflow document already finished. Returns
    the loaded workflow."""

    from .workflow_config import WorkflowConfigError, load_workflow_config

    workflow_path = _write_workflow(plan)
    try:
        workflow = load_workflow_config(workflow_path, cli_overrides={"overwrite": overwrite})
    except WorkflowConfigError as error:
        source = plan.workflow_source or f"docking.basic_settings in '{plan.source}'"
        raise ModelDatasetError(
            f"The docking settings are not valid ({source}; as written to '{workflow_path}'): {error}"
        ) from None
    for warning in workflow.deprecation_warnings:
        print(f"Warning: {warning}")
    digest = docking_digest(plan.workflow_document)
    if _docking_already_done(workflow, digest, overwrite):
        print(f"Docking already finished with this configuration ({workflow.run_config.csv_output}); "
              "carrying on.")
        return workflow
    if plan.md is not None and (plan.md.output / "md_batch.yaml").is_file():
        raise EndToEndError(
            f"'{plan.md.output}' holds MD runs from an earlier docking, and docking "
            "is about to run again, so they would no longer match its poses.",
            fix_suggestion=f"Move '{plan.md.output}' aside, or set model_dataset.output to a new folder.",
        )
    if run_docking is None:
        from .run_engine import RunEngine

        RunEngine(workflow.run_config, workflow=workflow).run()
    else:
        run_docking(workflow)
    _write_state(workflow.run_config.csv_output, digest)
    return workflow


def run_model_dataset(plan: ModelDatasetPlan, *, overwrite: bool = False,
                      run_docking: Optional[Callable] = None):
    """`dock2md export-dataset --config model_dataset.yaml`: docking, MD,
    dataset, each as its enabled option says. `run_docking(workflow)` replaces the
    docking engine (tests)."""

    from .model_dataset import export_model_dataset

    for note in plan.notes:
        print(f"Note: {note}.")
    md_runs = plan.md_runs
    md_selection = None
    if plan.docking_option == "finished_run":
        interactions = plan.finished_run
    else:
        workflow = _dock(plan, overwrite, run_docking)
        interactions = workflow.run_config.csv_output
        if plan.md is not None:
            actives = _actives(plan)
            md_runs = run_md_on_top_compounds(workflow, plan.md, actives)
            md_selection = (f"pose 1 of the {plan.md.top} top-ranked "
                            + ("compounds labelled active" if actives is not None else "compounds")
                            + " (model_dataset.yaml)")
    options = plan.dataset_options
    return export_model_dataset(
        interactions, plan.dataset_output,
        actives=options.get("actives"), inactives=options.get("inactives"),
        label_id_column=options.get("label_id_column"),
        feature_schema_input=options.get("feature_schema_input"),
        overwrite=True,                   # derived from the run, rewritten each time
        md_runs=md_runs,
        pharmacophore=bool(options.get("pharmacophore", False)),
        pharmacophore_min_support=options.get("pharmacophore_min_support", 0.5),
        pharmacophore_max_enabled=options.get("pharmacophore_max_enabled", 5),
        config_file=plan.source,
        md_selection=md_selection,
    )
