"""
No workflow may run on a self-hosted runner.

The repository is public. For `pull_request` events GitHub runs the workflow
file from the pull request's own merge commit, so a fork can change any
`if:` guard, or add a new workflow, and make a self-hosted job run its code
on the maintainer's machine. The only reliable rule is that no workflow
names a self-hosted runner at all. This test fails if one does.
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

WORKFLOWS = sorted((Path(__file__).resolve().parents[2] / ".github" / "workflows").glob("*.y*ml"))


def _labels(runs_on) -> list[str]:
    if isinstance(runs_on, str):
        return [runs_on]
    if isinstance(runs_on, list):
        return [str(x) for x in runs_on]
    if isinstance(runs_on, dict):  # `runs-on: {group: ..., labels: [...]}`
        labels = runs_on.get("labels", [])
        return [str(x) for x in (labels if isinstance(labels, list) else [labels])] + [
            f"group:{runs_on['group']}"
        ] * ("group" in runs_on)
    return [str(runs_on)]


def test_there_are_workflows_to_check():
    assert WORKFLOWS, "no workflow files found; the path in this test is wrong"


@pytest.mark.parametrize("path", WORKFLOWS, ids=lambda p: p.name)
def test_no_job_uses_a_self_hosted_runner(path: Path):
    data = yaml.safe_load(path.read_text(encoding="utf-8"))
    for job_name, job in (data.get("jobs") or {}).items():
        labels = _labels(job.get("runs-on"))
        assert labels, f"{path.name}: job '{job_name}' has no runs-on"
        offending = [l for l in labels if "self-hosted" in l.lower() or l.startswith("group:")]
        assert not offending, (
            f"{path.name}: job '{job_name}' runs on {labels}. A public repository must not "
            "use a self-hosted runner (a fork pull request can reach it); use a GitHub-hosted label."
        )
