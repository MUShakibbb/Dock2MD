"""
project_init.py

`dock2md init` -- project scaffolding (DD-052A).

Creates a self-contained Dock2MD project skeleton (workflow.yaml,
receptor/, ligands/, output/, README.md) from one of two shipped
workflow templates. Performs no docking, reconstruction, or analysis
-- this module only writes files/directories.

Templates (`workflow_minimal.yaml`/`workflow_standard.yaml`) and the project README are real,
version-controlled package resources under
`src/dock2md/templates/`, read at runtime via `importlib.resources`
-- never hardcoded into this module (see DD-052 §7/§8).

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import importlib.resources
from dataclasses import dataclass
from pathlib import Path

from .exceptions import ProjectInitializationError

TEMPLATE_MINIMAL = "minimal"
TEMPLATE_STANDARD = "standard"

TEMPLATE_NAMES: tuple[str, ...] = (TEMPLATE_MINIMAL, TEMPLATE_STANDARD)

# The former "advanced" template was renamed "standard" (the full, every-option
# file) and the earlier, shorter "standard" was retired. Refuse the old name with
# a pointer rather than a bare "invalid choice".
RETIRED_TEMPLATE_NAMES: dict[str, str] = {
    "advanced": (
        "the 'advanced' template was renamed 'standard' (it is the full, "
        "every-option workflow); use --template standard"
    ),
}
DEFAULT_TEMPLATE = TEMPLATE_MINIMAL

_TEMPLATE_RESOURCE_NAMES: dict[str, str] = {
    TEMPLATE_MINIMAL: "workflow_minimal.yaml",
    TEMPLATE_STANDARD: "workflow_standard.yaml",
}

_README_RESOURCE_NAME = "README.md"

# Sub-directories created inside every scaffolded project, regardless
# of template -- none of these are ever removed or have their
# contents touched if they already exist (see ProjectInitializer.run).
_PROJECT_SUBDIRECTORIES: tuple[str, ...] = ("receptor", "ligands", "output")

_WORKFLOW_FILENAME = "workflow.yaml"
_README_FILENAME = "README.md"


def _read_template_resource(filename: str) -> str:
    """
    Read one shipped file from the `dock2md.templates` package
    resource directory. Raises `ProjectInitializationError` (never a
    bare `FileNotFoundError`/`ModuleNotFoundError`) if this install is
    missing a resource that should always be present -- e.g. a
    packaging defect, not a user input error.
    """

    try:
        resource = importlib.resources.files("dock2md").joinpath(
            "templates", filename
        )
        return resource.read_text(encoding="utf-8")
    except (FileNotFoundError, ModuleNotFoundError, OSError) as exc:
        raise ProjectInitializationError(
            f"Missing package resource 'dock2md/templates/{filename}' -- "
            "this Dock2MD installation appears incomplete or corrupted.",
            fix_suggestion=(
                "Reinstall Dock2MD (`pip install -e . --no-deps`, see "
                "docs/INSTALL.md), then retry `dock2md init`."
            ),
        ) from exc


@dataclass(slots=True)
class ProjectInitConfig:
    """
    Configuration passed to `ProjectInitializer`.
    """

    directory: Path = Path(".")
    template: str = DEFAULT_TEMPLATE
    overwrite: bool = False

    def __post_init__(self) -> None:
        self.directory = Path(self.directory)

        if self.template in RETIRED_TEMPLATE_NAMES:
            raise ValueError(RETIRED_TEMPLATE_NAMES[self.template])
        if self.template not in TEMPLATE_NAMES:
            raise ValueError(
                f"template must be one of {TEMPLATE_NAMES}, got "
                f"'{self.template}'."
            )


@dataclass(slots=True, frozen=True)
class ProjectInitResult:
    """
    Paths written by one `ProjectInitializer.run()` call, for the CLI
    (or any other caller) to report back to the user.
    """

    directory: Path
    template: str
    workflow_yaml: Path
    readme: Path
    receptor_dir: Path
    ligands_dir: Path
    output_dir: Path


class ProjectInitializer:
    """
    Scaffolds a new Dock2MD project from a shipped template. See
    DD-052/DD-052A for the frozen project-structure/overwrite design.
    """

    def __init__(self, config: ProjectInitConfig):
        self.config = config

    def run(self) -> ProjectInitResult:
        directory = self.config.directory
        template = self.config.template

        workflow_text = _read_template_resource(
            _TEMPLATE_RESOURCE_NAMES[template]
        )
        readme_text = _read_template_resource(_README_RESOURCE_NAME)

        subdirectories = {
            name: directory / name for name in _PROJECT_SUBDIRECTORIES
        }
        files = {
            _WORKFLOW_FILENAME: directory / _WORKFLOW_FILENAME,
            _README_FILENAME: directory / _README_FILENAME,
        }

        self._check_structural_conflicts(subdirectories)
        self._check_existing_files(files)
        self._write(directory, subdirectories, files, workflow_text, readme_text)

        return ProjectInitResult(
            directory=directory,
            template=template,
            workflow_yaml=files[_WORKFLOW_FILENAME],
            readme=files[_README_FILENAME],
            receptor_dir=subdirectories["receptor"],
            ligands_dir=subdirectories["ligands"],
            output_dir=subdirectories["output"],
        )

    @staticmethod
    def _check_structural_conflicts(subdirectories: dict[str, Path]) -> None:
        """
        A planned sub-directory path that already exists as a
        non-directory (a plain file, a symlink to one, etc.) can never
        be resolved by `--overwrite` -- `mkdir` cannot turn a file into
        a directory. Checked unconditionally, mirroring
        `output_preflight.check_output_collisions`'s "always runs,
        independent of --overwrite" precedent for structural conflicts.
        """

        conflicts = {
            name: path
            for name, path in subdirectories.items()
            if path.exists() and not path.is_dir()
        }

        if conflicts:
            details = "; ".join(
                f"{name}/ -> '{path}' (exists, not a directory)"
                for name, path in conflicts.items()
            )
            raise ProjectInitializationError(
                f"Cannot create project sub-directories: {details}.",
                fix_suggestion=(
                    "Remove or rename the conflicting path(s) above, "
                    "then re-run dock2md init."
                ),
            )

    def _check_existing_files(self, files: dict[str, Path]) -> None:
        """
        `workflow.yaml`/`README.md` are the only things `dock2md init`
        ever overwrites -- the receptor/ligands/output/ directories are
        always created with `exist_ok=True` and their contents are
        never touched, so a user's already-placed input files are safe
        to re-run `init` over. Gated by `--overwrite`, exactly like
        `output_preflight.check_existing_outputs`.
        """

        if self.config.overwrite:
            return

        existing = {name: path for name, path in files.items() if path.exists()}

        if existing:
            details = "; ".join(
                f"{name} -> '{path}'" for name, path in existing.items()
            )
            raise ProjectInitializationError(
                f"Project file(s) already exist: {details}.",
                fix_suggestion=(
                    "Pass --overwrite to replace existing project files, "
                    "or run dock2md init in an empty directory."
                ),
            )

    @staticmethod
    def _write(
        directory: Path,
        subdirectories: dict[str, Path],
        files: dict[str, Path],
        workflow_text: str,
        readme_text: str,
    ) -> None:
        try:
            directory.mkdir(parents=True, exist_ok=True)

            for path in subdirectories.values():
                path.mkdir(parents=True, exist_ok=True)

            files[_WORKFLOW_FILENAME].write_text(workflow_text, encoding="utf-8")
            files[_README_FILENAME].write_text(readme_text, encoding="utf-8")

        except PermissionError as exc:
            raise ProjectInitializationError(
                f"Permission denied while creating project at '{directory}': {exc}",
                fix_suggestion=(
                    "Choose a directory you have write access to, or fix "
                    "its permissions, then retry."
                ),
            ) from exc
        except OSError as exc:
            raise ProjectInitializationError(
                f"Failed to create project at '{directory}': {exc}"
            ) from exc
