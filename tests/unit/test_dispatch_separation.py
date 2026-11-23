"""
DD-143 layer-separation guard.

The claim this checkpoint makes is that execution information never
pollutes the scientific workflow and vice versa. That claim is worth
nothing as a docstring: it has to be mechanically checked, or it
erodes the first time someone adds a convenient key in the wrong file.

The lesson behind this file is DD-132's -- a message-based audit finds
duplicated TEXT, not duplicated SEMANTICS. So these tests read the
SOURCE and the actual key vocabularies rather than looking for
reassuring wording.
"""

from __future__ import annotations

import ast
from pathlib import Path

import pytest

import dock2md.dispatch as dispatch_package

DISPATCH_DIR = Path(dispatch_package.__file__).parent

#
# `staging.py` is the one declared seam: it inspects a resolved config
# object for portability. It does so STRUCTURALLY, via dataclass
# fields, and therefore imports nothing from the config modules -- so
# even the seam is on the allowed-imports side of this test.
#
FORBIDDEN_IMPORTS = {
    "workflow_config",
    "md_workflow_config",
    "run_engine",
    "md_run_orchestrator",
    "analysis_engine",
    "simulation_engine",
    "docking_runner",
}


def _dispatch_modules():
    return sorted(p for p in DISPATCH_DIR.glob("*.py"))


def _imported_names(path: Path) -> set[str]:
    tree = ast.parse(path.read_text(encoding="utf-8"))
    names: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module:
            names.add(node.module.split(".")[-1])
        elif isinstance(node, ast.Import):
            for alias in node.names:
                names.add(alias.name.split(".")[-1])
    return names


@pytest.mark.parametrize("module", _dispatch_modules(), ids=lambda p: p.name)
def test_no_dispatch_module_imports_the_scientific_layer(module):
    """
    Not "does not currently call" -- does not IMPORT. An import is the
    smallest unit of coupling that can grow, and forbidding it is the
    only version of this rule that a future contributor cannot
    accidentally violate.
    """
    leaked = _imported_names(module) & FORBIDDEN_IMPORTS
    assert not leaked, (
        f"{module.name} imports {sorted(leaked)} from the scientific layer. "
        "The dispatch layer decides WHERE a run happens; it must never "
        "learn WHAT the run computes."
    )


def test_the_two_key_vocabularies_do_not_overlap():
    """
    Nothing in the execution schema should be a word a chemist
    recognizes, and nothing in the workflow schema a word an
    administrator does. `meta` is the one shared name, and it is a
    house-wide versioning convention rather than a leak.
    """
    from dock2md.dispatch.profile import _TOP_LEVEL_KEYS as execution_keys
    from dock2md.workflow_config import _TOP_LEVEL_KEYS as workflow_keys

    overlap = (execution_keys & workflow_keys) - {"meta"}
    assert overlap == set(), (
        f"{sorted(overlap)} appears in both the workflow schema and the "
        "execution schema. A key that means something in both places is "
        "exactly how the separation erodes."
    )


def test_the_execution_schema_declares_no_scientific_concept():
    """
    A deliberately blunt check on the vocabulary itself. If one of
    these words ever needs to appear in an execution profile, the
    design has drifted and this test is the right place to have the
    argument.
    """
    from dock2md.dispatch.profile import _TOP_LEVEL_KEYS

    scientific = {
        "receptor", "ligands", "ligand_reference", "docking", "engine",
        "forcefield", "force_field", "temperature", "protocol", "solvation",
        "ranking", "interactions", "analysis", "score_gate", "property_filter",
        "admet_filter", "box", "replicas",
    }
    assert _TOP_LEVEL_KEYS & scientific == set()


def test_the_workflow_schema_declares_no_infrastructure_concept():
    """
    The mirror check, and the one that would catch the more likely
    drift: someone adding `host:` or `walltime:` to a workflow file
    because it was convenient at the time.
    """
    from dock2md.workflow_config import _TOP_LEVEL_KEYS

    infrastructure = {
        "backend", "scheduler", "connection", "host", "username",
        "remote_workdir", "transfer", "resources", "walltime", "partition",
        "cpus", "gpus", "monitor", "cleanup",
    }
    assert _TOP_LEVEL_KEYS & infrastructure == set()


def test_a_bare_run_does_not_import_an_ssh_transport():
    """
    Registry imports are lazy. A local run must not pay to import a
    transport it will never use.
    """
    import subprocess
    import sys

    code = (
        "import sys;"
        "from dock2md.dispatch.profile import ExecutionProfile;"
        "from dock2md.dispatch.registry import resolve_backend;"
        "resolve_backend(ExecutionProfile.default_local());"
        "print('ssh_backend' in ' '.join(sys.modules))"
    )
    completed = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "False", (
        "resolving the local backend imported the SSH transport. Built-in "
        "backends are loaded one at a time, on selection, so the default "
        "path's import graph stays exactly what it was."
    )
