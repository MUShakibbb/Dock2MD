"""
test_admet_backend.py

Unit tests for admet_backend.py's optional-dependency handling and
batched-prediction plumbing (DD-056/DD-056A/DD-056B). The missing-
dependency path (`test_require_admet_ai_missing_raises_dependency_missing_error`)
is forced deterministically via `sys.modules` so it passes whether or
not `admet-ai` happens to be installed in the environment running this
suite. One additional test performs REAL inference and is skipped
automatically when the optional `admet-ai` extra is not installed
(`pytest.importorskip`) -- everything else mocks ONLY the model
invocation, never RDKit or the batching/alignment logic itself.
"""

from __future__ import annotations

import sys

import pytest

import dock2md.admet_backend as admet_backend
from dock2md.exceptions import ADMETPredictionError, DependencyMissingError

ASPIRIN_SMILES = "CC(=O)OC1=CC=CC=C1C(=O)O"


def test_admet_endpoint_columns_map_to_confirmed_column_names():
    """
    Locks in the exact admet-ai output columns for all 11 endpoints of
    the ADMET v1 set (DD-056A's original architecture-audit scope,
    completed in DD-056E), confirmed directly against the real
    `admet-ai==2.0.1` wheel's bundled `admet_ai/resources/data/admet.csv`
    reference table -- never guessed. A future rename upstream should
    break this test loudly, not silently mis-map probabilities.
    """
    assert admet_backend.ADMET_ENDPOINT_COLUMNS == {
        "bbb": "BBB_Martins",
        "hia": "HIA_Hou",
        "herg": "hERG",
        "pgp_inhibition": "Pgp_Broccatelli",
        "cyp1a2": "CYP1A2_Veith",
        "cyp2c19": "CYP2C19_Veith",
        "cyp2c9": "CYP2C9_Veith",
        "cyp2d6": "CYP2D6_Veith",
        "cyp3a4": "CYP3A4_Veith",
        "ames": "AMES",
        "dili": "DILI",
    }


def test_require_admet_ai_missing_raises_dependency_missing_error(monkeypatch):
    # Forces `from admet_ai import ADMETModel` to raise ImportError
    # regardless of whether admet-ai is actually installed here --
    # the standard sys.modules trick, deterministic either way.
    monkeypatch.setitem(sys.modules, "admet_ai", None)

    with pytest.raises(DependencyMissingError) as exc_info:
        admet_backend._require_admet_ai()

    message = str(exc_info.value)
    assert "ADMET prediction requires the optional dependency." in message
    assert admet_backend.ADMET_INSTALL_HINT in message


def test_require_admet_ai_missing_dependency_points_conda_users_at_a_standalone_install(monkeypatch):
    """
    DD-056F: a runtime error message is where a user copy-pastes a
    command without reading INSTALL.md, so the conda-path alternative is
    stated in the raised message itself. DD-279: its old reason (the
    plain command pulling PyPI Open Babel through plip) ended with
    DD-245, so the message must no longer claim that.
    """
    monkeypatch.setitem(sys.modules, "admet_ai", None)

    with pytest.raises(DependencyMissingError) as exc_info:
        admet_backend._require_admet_ai()

    message = str(exc_info.value)
    assert "conda-forge" in message
    assert "admet-ai>=2.0.1,<2.1" in message
    assert "docs/INSTALL.md" in message
    assert "openbabel" not in message


# F-9 / DD-258 / DD-279: chemprop 2.3 requires cuik_molmaker_pin, which
# pins rdkit==2026.03.6 exactly and replaces the environment files'
# conda rdkit. The cap must travel with every place that tells a user
# how to install admet-ai, or the "safe" command is not safe.
_CHEMPROP_CAP = "chemprop>=2.2.2,<2.3"


def test_admet_extra_caps_chemprop_below_2_3():
    import tomllib
    from pathlib import Path

    repo = Path(__file__).resolve().parents[2]
    extras = tomllib.loads((repo / "pyproject.toml").read_text(encoding="utf-8"))[
        "project"]["optional-dependencies"]
    assert _CHEMPROP_CAP in extras["admet"]


def test_conda_install_caveat_carries_the_chemprop_cap(monkeypatch):
    monkeypatch.setitem(sys.modules, "admet_ai", None)
    with pytest.raises(DependencyMissingError) as exc_info:
        admet_backend._require_admet_ai()
    assert f'"admet-ai>=2.0.1,<2.1" "{_CHEMPROP_CAP}"' in str(exc_info.value)


@pytest.mark.parametrize("doc", ["docs/INSTALL.md", "docs/USAGE.md"])
def test_documented_standalone_admet_command_carries_the_chemprop_cap(doc):
    from pathlib import Path

    text = (Path(__file__).resolve().parents[2] / doc).read_text(encoding="utf-8")
    for line in text.splitlines():
        if line.strip().startswith('pip install "admet-ai'):
            assert _CHEMPROP_CAP in line, f"{doc}: uncapped command {line.strip()!r}"


def test_ensure_admet_available_delegates_to_require_admet_ai(monkeypatch):
    monkeypatch.setitem(sys.modules, "admet_ai", None)
    with pytest.raises(DependencyMissingError):
        admet_backend.ensure_admet_available()


def test_predict_admet_batch_empty_list_never_imports_admet_ai(monkeypatch):
    def fail_if_called():
        raise AssertionError("_require_admet_ai must not be called for an empty batch")

    monkeypatch.setattr(admet_backend, "_require_admet_ai", fail_if_called)
    assert admet_backend.predict_admet_batch([]) == []


def test_predict_admet_batch_forwards_full_list_as_one_call(monkeypatch):
    """Proves ONE batched call, not one call per SMILES (DD-056A section 7)."""
    captured = {}

    class _FakeFrame:
        def __init__(self, records):
            self._records = records

        def __len__(self):
            return len(self._records)

        def reset_index(self, drop=False):
            return self

        def to_dict(self, orient):
            assert orient == "records"
            return self._records

    class _FakeModel:
        def predict(self, smiles):
            captured["smiles"] = list(smiles)
            captured["call_count"] = captured.get("call_count", 0) + 1
            return _FakeFrame([{"BBB_Martins": 0.9}, {"BBB_Martins": 0.1}])

    monkeypatch.setattr(admet_backend, "_get_model", lambda: _FakeModel())

    result = admet_backend.predict_admet_batch(["C1=CC=CC=C1", "C"])

    assert captured["call_count"] == 1
    assert captured["smiles"] == ["C1=CC=CC=C1", "C"]
    assert result == [{"BBB_Martins": 0.9}, {"BBB_Martins": 0.1}]


def test_predict_admet_batch_row_count_mismatch_raises_loudly(monkeypatch):
    """
    Never silently misaligns predictions to the wrong candidate by
    position -- a row-count mismatch (admet-ai internally dropping an
    unparseable SMILES) must fail loudly instead.
    """

    class _FakeFrame:
        def __len__(self):
            return 1  # caller sends 2 SMILES below

    class _FakeModel:
        def predict(self, smiles):
            return _FakeFrame()

    monkeypatch.setattr(admet_backend, "_get_model", lambda: _FakeModel())

    with pytest.raises(ADMETPredictionError, match="prediction row"):
        admet_backend.predict_admet_batch(["C", "CC"])


def test_get_model_caches_single_instance(monkeypatch):
    """Model-weight loading must happen at most once per process."""
    monkeypatch.setattr(admet_backend, "_MODEL", None)
    construction_count = {"n": 0}

    class _FakeModel:
        def __init__(self, **kwargs):
            construction_count["n"] += 1

    monkeypatch.setattr(admet_backend, "_require_admet_ai", lambda: _FakeModel)

    first = admet_backend._get_model()
    second = admet_backend._get_model()

    assert first is second
    assert construction_count["n"] == 1
    admet_backend._MODEL = None  # reset for other tests


def test_real_bbb_inference_smoke():
    """
    Real end-to-end inference against the actual installed admet-ai
    package -- skipped automatically when the optional extra is not
    installed. Proves the integration works, not just the mock
    contract above.
    """
    pytest.importorskip("admet_ai")
    admet_backend._MODEL = None  # ignore any cache left by mocked tests above

    results = admet_backend.predict_admet_batch([ASPIRIN_SMILES])

    assert len(results) == 1
    assert "BBB_Martins" in results[0]
    probability = results[0]["BBB_Martins"]
    assert 0.0 <= probability <= 1.0


def test_real_predict_output_contains_every_configured_column():
    """
    DD-056D audit: `admet.csv`'s `id` column (what ADMET_ENDPOINT_COLUMNS
    is built from) is metadata -- it is not automatically guaranteed to
    match the real, live `predict()` output's actual DataFrame column
    names (some packages drift between a task's registered name and its
    prediction-time column name). This permanently locks that they
    match, for every endpoint Dock2MD has ever configured, not just
    BBB -- skipped automatically when admet-ai is not installed, so it
    runs for real whenever the optional extra IS present (CI with the
    extra installed, or a developer's own machine) rather than only
    being checked once by hand during a research pass.
    """
    pytest.importorskip("admet_ai")
    admet_backend._MODEL = None

    results = admet_backend.predict_admet_batch([ASPIRIN_SMILES])

    assert len(results) == 1
    actual_columns = set(results[0].keys())
    missing = set(admet_backend.ADMET_ENDPOINT_COLUMNS.values()) - actual_columns
    assert not missing, f"admet-ai's real predict() output is missing configured column(s): {missing}"


# ==========================================================
# DD-258 (colab FINDINGS F-9): installed-but-broken admet-ai is not
# reported as "not installed".
# ==========================================================


def _fail_admet_ai_import(monkeypatch, exc):
    import builtins

    real_import = builtins.__import__

    def fake_import(name, *args, **kwargs):
        if name == "admet_ai":
            raise exc
        return real_import(name, *args, **kwargs)

    monkeypatch.delitem(sys.modules, "admet_ai", raising=False)
    monkeypatch.setattr(builtins, "__import__", fake_import)


def test_require_admet_ai_broken_shared_library_names_the_real_failure(monkeypatch):
    # The exact Colab failure: chemprop -> cuik_molmaker -> a PyPI-wheel
    # rdkit library a conda-forge rdkit does not provide. `exc.name` is
    # None for this OSError-flavoured ImportError.
    _fail_admet_ai_import(monkeypatch, ImportError(
        "libRDKitAbbreviations-9ed28c4f.so.1: cannot open shared object file"
    ))

    with pytest.raises(DependencyMissingError) as exc_info:
        admet_backend._require_admet_ai()

    message = str(exc_info.value)
    assert "installed but cannot be imported" in message
    assert "libRDKitAbbreviations-9ed28c4f.so.1" in message
    assert admet_backend.ADMET_CHEMPROP_PIN_HINT in message
    assert admet_backend.ADMET_INSTALL_HINT not in message
    assert "requires the optional dependency" not in message


def test_require_admet_ai_missing_transitive_module_names_it(monkeypatch):
    _fail_admet_ai_import(monkeypatch, ModuleNotFoundError(
        "No module named 'cuik_molmaker'", name="cuik_molmaker",
    ))

    with pytest.raises(DependencyMissingError) as exc_info:
        admet_backend._require_admet_ai()

    message = str(exc_info.value)
    assert "(cuik_molmaker)" in message
    assert "No module named 'cuik_molmaker'" in message
    assert admet_backend.ADMET_INSTALL_HINT not in message


def test_require_admet_ai_absent_module_keeps_install_hint(monkeypatch):
    _fail_admet_ai_import(monkeypatch, ModuleNotFoundError(
        "No module named 'admet_ai'", name="admet_ai",
    ))

    with pytest.raises(DependencyMissingError) as exc_info:
        admet_backend._require_admet_ai()

    message = str(exc_info.value)
    assert "requires the optional dependency" in message
    assert admet_backend.ADMET_INSTALL_HINT in message
