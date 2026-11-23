"""
md_project_init.py

`dock2md md init` -- copies one of the three shipped, real MD workflow
templates (`md_standard.yaml`/`md_apo.yaml`/`md_charmm.yaml`,
`src/dock2md/templates/`) into a real directory, so a new user has a
runnable starting point without hunting through the installed package
for these files by hand. Read at runtime via `importlib.resources`,
mirroring `project_init.py`'s own established resource-loading pattern.

DD-177: `md_basic.yaml`/`md_quick_check.yaml` were removed. The former
`md_advanced.yaml` (renamed `md_standard.yaml` the same DD) is now the
default AND the normal, standard-MD starting point (sensible GAFF2/
OpenFF defaults, production duration the one setting most users
actually change) -- it no longer needs a separate, smaller "basic"
sibling, and "advanced" no longer described its role once it became
the default. A fast install/environment sanity check belongs to the
project's own validation tooling, not a second user-facing MD template
competing with `md_standard.yaml`.

Deliberately NOT folded into `project_init.py`'s `ProjectInitializer`:
that scaffolds a full DOCKING project (`workflow.yaml` + receptor/
ligands/output/ directories + a project README) -- a genuinely
different, heavier real product. An MD template is one self-contained,
already-fully-documented YAML file (every key commented with its real
default) needing no directory scaffold of its own.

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

MD_TEMPLATE_STANDARD = "standard"
MD_TEMPLATE_APO = "apo"
MD_TEMPLATE_CHARMM = "charmm"

MD_TEMPLATE_NAMES: tuple[str, ...] = (MD_TEMPLATE_STANDARD, MD_TEMPLATE_APO, MD_TEMPLATE_CHARMM)
DEFAULT_MD_TEMPLATE = MD_TEMPLATE_STANDARD

_MD_TEMPLATE_RESOURCE_NAMES: dict[str, str] = {
    MD_TEMPLATE_STANDARD: "md_standard.yaml",
    MD_TEMPLATE_APO: "md_apo.yaml",
    MD_TEMPLATE_CHARMM: "md_charmm.yaml",
}


def _read_md_template_resource(filename: str) -> str:
    """Mirrors `project_init._read_template_resource` exactly -- a missing shipped resource is a packaging defect, never a bare traceback."""

    try:
        resource = importlib.resources.files("dock2md").joinpath("templates", filename)
        return resource.read_text(encoding="utf-8")
    except (FileNotFoundError, ModuleNotFoundError, OSError) as exc:
        raise ProjectInitializationError(
            f"Missing package resource 'dock2md/templates/{filename}' -- "
            "this Dock2MD installation appears incomplete or corrupted.",
            fix_suggestion=(
                "Reinstall Dock2MD (`pip install -e . --no-deps`, see "
                "docs/INSTALL.md), then retry `dock2md md init`."
            ),
        ) from exc


@dataclass(slots=True)
class MDProjectInitConfig:
    """Configuration passed to `MDProjectInitializer`."""

    directory: Path = Path(".")
    template: str = DEFAULT_MD_TEMPLATE
    overwrite: bool = False

    def __post_init__(self) -> None:
        self.directory = Path(self.directory)
        if self.template not in MD_TEMPLATE_NAMES:
            raise ValueError(f"template must be one of {MD_TEMPLATE_NAMES}, got '{self.template}'.")


@dataclass(slots=True, frozen=True)
class MDProjectInitResult:
    """The path written by one `MDProjectInitializer.run()` call, for the CLI to report back to the user."""

    directory: Path
    template: str
    workflow_yaml: Path


class MDProjectInitializer:
    """Copies one shipped MD workflow template into a real directory."""

    def __init__(self, config: MDProjectInitConfig):
        self.config = config

    def run(self) -> MDProjectInitResult:
        directory = self.config.directory
        template = self.config.template
        resource_name = _MD_TEMPLATE_RESOURCE_NAMES[template]
        text = _read_md_template_resource(resource_name)

        output_path = directory / resource_name
        if output_path.exists() and not self.config.overwrite:
            raise ProjectInitializationError(
                f"'{output_path}' already exists.",
                fix_suggestion=(
                    "Pass --overwrite to replace it, or run `dock2md md "
                    "init` in a different directory."
                ),
            )

        try:
            directory.mkdir(parents=True, exist_ok=True)
            output_path.write_text(text, encoding="utf-8")
        except PermissionError as exc:
            raise ProjectInitializationError(
                f"Permission denied while writing '{output_path}': {exc}",
                fix_suggestion="Choose a directory you have write access to, or fix its permissions, then retry.",
            ) from exc
        except OSError as exc:
            raise ProjectInitializationError(f"Failed to write '{output_path}': {exc}") from exc

        return MDProjectInitResult(directory=directory, template=template, workflow_yaml=output_path)
