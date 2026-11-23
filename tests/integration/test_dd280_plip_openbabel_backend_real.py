"""
DD-280, through real PLIP: one `PLIPRunner.analyze()` on the committed
example complex records `plip_openbabel_backend` with the version the
loaded Open Babel library reports itself -- the value DD-221's probe logs
-- and it reaches the manifest's dependency_versions.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.dependency_tracking import get_used_dependencies, reset_dependency_tracking

_REPO_ROOT = Path(__file__).resolve().parent.parent.parent


def test_real_plip_analysis_records_its_openbabel_backend(tmp_path):
    mda = pytest.importorskip("MDAnalysis")
    pytest.importorskip("plip")
    # No direct `import openbabel` here: production loads PLIP's pybel first
    # and probes afterwards, and in an env whose Open Babel is a mixed
    # conda/PyPI install, importing the bindings first can abort the
    # process while pybel loads its plugins.
    from dock2md.plip_runner import (
        PLIPRunner,
        _plip_environment_once,
        reset_plip_environment_cache,
    )
    from dock2md.run_manifest import _detect_dependency_versions

    source = _REPO_ROOT / "examples" / "protein-ligand-basic" / "docked_complex.pdb"
    if not source.is_file():
        pytest.skip(f"fixture complex missing: {source}")
    universe = mda.Universe(str(source))
    universe.guess_TopologyAttrs(context="default", to_guess=["elements"])
    written = tmp_path / "complex.pdb"
    universe.atoms.write(str(written))

    reset_dependency_tracking()
    reset_plip_environment_cache()
    try:
        PLIPRunner(work_dir=tmp_path).analyze(written)
        event = get_used_dependencies()["plip_openbabel_backend"]
        probed = _plip_environment_once().openbabel_version  # DD-221's own probe
        assert probed is not None
        assert event.version == probed
        assert _detect_dependency_versions()["plip_openbabel_backend"] == event.version
    finally:
        reset_dependency_tracking()
