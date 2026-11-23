"""
admet_backend.py

Isolates Dock2MD's ONE optional, genuinely-not-always-installed heavy
dependency -- the third-party `admet-ai` package (DD-056A architecture
audit, DD-056B implementation) -- so every other module can import
`apply_admet_filter` (ligand_preparer.py) without ever importing
`torch`/`chemprop`/`admet_ai` themselves. `admet_ai` is deferred at
CALL time, not module-import time, matching `_require_rdkit`'s own
convention in ligand_preparer.py -- except unlike RDKit (a hard,
always-expected dependency), `admet_ai` is genuinely optional: its
absence is a normal, expected configuration state (`pip install
dock2md` alone never installs it), reported as a clear
`DependencyMissingError`, never a raw `ModuleNotFoundError` traceback.

Scope (DD-056B): only BBB (`ADMET_ENDPOINT_COLUMNS["bbb"]`) is wired
through the YAML/reporting layers today. ADMET-AI's own model already
predicts ~41 TDC endpoints in one forward pass (DD-056A section 7,
verified against `admet_ai/admet_model.py`'s actual source during
DD-056B) -- `predict_admet_batch` below deliberately returns every raw
column admet-ai produces, so a future checkpoint (HIA/P-gp/CYP/hERG/
Ames/DILI) only needs to extend `ADMET_ENDPOINT_COLUMNS` and the YAML
schema, never re-touch this module's inference call.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Optional

from .dependency_tracking import record_use
from .exceptions import ADMETPredictionError, DependencyMissingError

if TYPE_CHECKING:
    from admet_ai import ADMETModel

ADMET_INSTALL_HINT = 'pip install "dock2md[admet]"'
#
# DD-056F / DD-279: users on the verified conda-forge path
# (docs/INSTALL.md section E, `pip install -e . --no-deps`) are pointed
# at a standalone admet-ai install that never re-resolves Dock2MD's own
# dependencies. DD-056F's original reason -- the plain command pulling
# PyPI Open Babel through plip's metadata -- ended with DD-245 (no extra
# declares plip); a 2026-09-29 dry-run of `-e ".[admet]"` in a conda env
# installs admet_ai and chemprop 2.2.4 and no openbabel, plip or rdkit.
# The standalone command must carry DD-258's chemprop cap: without it pip
# resolves chemprop 2.3, which pins rdkit==2026.03.6 and replaces conda's
# rdkit. A runtime error message is where users copy-paste from, so the
# cap is stated here rather than only in INSTALL.md.
#
ADMET_CONDA_INSTALL_CAVEAT = (
    "If you installed Dock2MD via the conda-forge path (docs/INSTALL.md "
    "section E, `pip install -e . --no-deps`), you can instead add only "
    "admet-ai, without re-resolving Dock2MD's dependencies:\n\n"
    '  pip install "admet-ai>=2.0.1,<2.1" "chemprop>=2.2.2,<2.3"\n\n'
    "Keep the chemprop cap: chemprop 2.3 pins rdkit==2026.03.6 and "
    "would replace your conda rdkit with a PyPI wheel. See "
    "docs/INSTALL.md section F for the full explanation."
)

# DD-258: the fix for an admet-ai that is installed but fails to import
# inside chemprop 2.3 / cuik_molmaker (colab FINDINGS F-9).
ADMET_CHEMPROP_PIN_HINT = 'pip install "chemprop>=2.2.2,<2.3"'

#
# Internal Dock2MD endpoint key -> admet-ai's own raw output column
# name, confirmed directly against the real `admet-ai==2.0.1` wheel
# during DD-056B (its bundled `admet_ai/resources/data/admet.csv`
# reference table, `id` column) -- never guessed. `BBB_Martins` is
# admet-ai's TDC-sourced classification task name; its own reported
# benchmark for this task (same reference table) is AUROC 0.9004.
#
# ORIENTATION -- verified against admet-ai's own source, not assumed
# from the column name (`admet_ai/plot.py`'s `plot_radial_summary`,
# same 2.0.1 wheel): its "Blood-Brain Barrier Safe" radar-chart metric
# is computed as `max_percentile - BBB_Martins_percentile` -- an
# INVERSION, applied there for exactly the same reason and in exactly
# the same way as `hERG` and `ClinTox` (both confirmed-bad-when-high
# liabilities) are inverted for their own "...Safe"/"Non-Toxic" radar
# entries. This is only consistent if raw `BBB_Martins` itself means
# "higher = MORE blood-brain-barrier PERMEABLE" -- i.e. `probability_min`
# (reject a candidate whose predicted probability falls BELOW the
# threshold) is the scientifically correct default direction for this
# endpoint: it keeps compounds that DO cross the barrier, which is what
# a CNS-targeted screen wants. A future max-direction endpoint (e.g.
# hERG, confirmed by this same evidence to need the OPPOSITE direction
# -- high hERG probability is a liability, not a target) is exactly the
# case DD-056A/DD-056B flagged as needing `probability_max` support --
# implemented in DD-056C below (`hia`/`herg`), which generalized
# `apply_admet_filter` to accept `probability_min`/`probability_max`/both
# for every endpoint uniformly, `bbb` included.
#
# `hia` (HIA_Hou, "Human Intestinal Absorption") -- orientation verified
# during DD-056C's endpoint-semantics audit against TDC's own dataset
# description ("this ability of absorption ... is crucial for a drug to
# be delivered to the target") plus the universal literature convention
# for this exact named Hou et al. dataset (used identically, HIA+/HIA-,
# across essentially every ADMET tool that includes it) -- TDC's page
# prose does not spell out Y=1 as explicitly as it does for AMES/DILI/
# CYP3A4/Pgp below, so this is high-confidence-by-convention, not a
# page-quoted certainty like those four. "Higher = more absorbed" is the
# desirable direction -- `probability_min` (DD-056B/DD-056C precedent).
#
# `herg` (hERG, "hERG Blocking") -- orientation CONFIRMED, same evidence
# class as BBB above: `plot.py`'s `plot_radial_summary` computes its
# "hERG\nSafe" radar entry as `max_percentile - hERG_percentile`, the
# identical inversion pattern applied to `BBB_Martins`/`ClinTox` -- only
# consistent if raw `hERG` means "higher = MORE channel-blocking, a
# liability." `probability_max` (reject a candidate whose predicted
# probability rises ABOVE the threshold) is therefore the correct
# direction -- the first `probability_max` endpoint implemented,
# confirming DD-056B's own prediction of the opposite-direction case.
#
# DD-056D: the remaining pharmacokinetic/drug-drug-interaction
# endpoints -- P-gp inhibition and all five CYP450 isoforms. Column
# names confirmed the same way as every entry above: directly against
# `admet-ai==2.0.1`'s bundled `admet_ai/resources/data/admet.csv`
# reference table (never guessed), and cross-checked against the exact
# same names appearing in `admet_ai/resources/data/drugbank_approved.csv`
# -- ADMET-AI's own precomputed predictions for the DrugBank set,
# generated by its own predict() pipeline, giving independent
# confirmation beyond the metadata table alone that these are real
# predict()-time column names, not just registered task IDs.
#
# DD-056E: the final two endpoints of the ADMET v1 set -- Ames
# mutagenicity and drug-induced liver injury. Column names confirmed
# the same two-source way as DD-056D's entries: `admet.csv`'s `id`
# column ("AMES", "DILI") AND independently cross-checked against the
# same names appearing in `drugbank_approved.csv`.
#
# `ames` (AMES, "Mutagenicity") -- orientation CONFIRMED, explicitly
# stated on TDC's own dataset page (not inferred): "predict whether it
# is mutagenic (1) or not mutagenic (0)" -- Y=1 means the compound IS
# mutagenic. `probability_max`.
#
# `dili` (DILI, "Drug Induced Liver Injury") -- orientation CONFIRMED,
# explicitly stated on TDC's own dataset page: "predict whether it can
# cause liver injury (1) or not (0)" -- Y=1 means the compound CAUSES
# DILI. `probability_max`.
#
# Both directly page-confirmed, same evidence tier as `pgp_inhibition`/
# `cyp3a4` above -- no inference gap to carry forward, unlike
# `cyp1a2`/`cyp2c19`/`cyp2c9`/`cyp2d6`.
#
# `pgp_inhibition` (Pgp_Broccatelli, "P-glycoprotein Inhibition") --
# orientation CONFIRMED, explicitly stated on TDC's own dataset page
# (not inferred): "predict the activity of Pgp inhibition... inhibitors
# of Pgp can be used to overcome multidrug resistance" -- Y=1 means the
# compound INHIBITS P-gp, a liability (altered bioavailability/safety
# of co-administered drugs). `probability_max`.
#
# `cyp3a4` (CYP3A4_Veith, "CYP3A4 Inhibition") -- orientation CONFIRMED,
# explicitly stated on TDC's own dataset page: inhibiting this enzyme
# "would mean poor metabolism to this drug and other drugs" -- Y=1
# means the compound INHIBITS CYP3A4. `probability_max`.
#
# `cyp1a2`/`cyp2c19`/`cyp2c9`/`cyp2d6` (CYP*_Veith) -- orientation
# INFERRED, not independently TDC-page-confirmed per isoform: all five
# CYP_Veith tasks share the exact same source, assay methodology, and
# task construction (Veith et al.'s single unified PubChem qHTS
# screening campaign across all five isoforms at once) as `cyp3a4`
# above, whose direction IS explicitly confirmed -- standard practice
# in this field to treat the whole family as one convention. Flagged
# here, not silently assumed identical without saying so: verify
# independently before relying on this for a scientifically load-
# bearing decision. `probability_max` for all four, same as cyp3a4.
#
ADMET_ENDPOINT_COLUMNS: dict[str, str] = {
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

_MODEL: Optional["ADMETModel"] = None


def _require_admet_ai():
    """
    Deferred import of the optional `admet-ai` package. Raises a clear,
    actionable `DependencyMissingError` -- never a raw ImportError
    traceback -- naming the exact install command, matching every other
    optional-dependency failure's discipline in this codebase (e.g.
    flexible_docking's Meeko-missing error).
    """

    try:
        from admet_ai import ADMETModel
    except ImportError as exc:
        #
        # DD-258: only a missing `admet_ai` module means "not installed".
        # Any other ImportError comes from INSIDE an installed admet-ai --
        # e.g. chemprop 2.3's `cuik_molmaker` failing to load
        # `libRDKitAbbreviations-<hash>.so.1` against a conda-forge
        # rdkit -- and "pip install dock2md[admet]" would not fix it.
        #
        if isinstance(exc, ModuleNotFoundError) and exc.name == "admet_ai":
            raise DependencyMissingError(
                "ADMET prediction requires the optional dependency.",
                fix_suggestion=(
                    f"Install it using:\n\n  {ADMET_INSTALL_HINT}\n\n"
                    f"{ADMET_CONDA_INSTALL_CAVEAT}"
                ),
            ) from exc
        failing = exc.name or "a compiled extension"
        raise DependencyMissingError(
            "admet-ai is installed but cannot be imported: one of its own "
            f"imports failed ({failing}): {exc}",
            fix_suggestion=(
                "This is an environment conflict, not a missing package. "
                "chemprop 2.3 pulls in cuik_molmaker, which loads only "
                "with the PyPI rdkit wheel, not a conda-forge rdkit. "
                "Pin chemprop to the 2.2 series:\n\n"
                f"  {ADMET_CHEMPROP_PIN_HINT}\n\n"
                "See docs/DESIGN_DECISIONS.md DD-258."
            ),
        ) from exc
    return ADMETModel


def ensure_admet_available() -> None:
    """
    RunEngine's fail-fast entry point (DD-056B): called at the very top
    of `run()` whenever `admet_prediction.enabled: true`, regardless of
    which individual endpoint(s) underneath are turned on -- even
    `admet_prediction: {enabled: true, bbb: {enabled: false}}` must
    fail loudly here if `admet-ai` is not installed, never silently
    proceed as if ADMET were disabled. Deliberately does no model
    loading -- an import check only, so this is cheap enough to run
    before any candidate discovery.
    """

    _require_admet_ai()


def _get_model() -> "ADMETModel":
    """
    Lazily constructs and caches ONE `ADMETModel` instance for this
    process -- model-weight loading is real, non-trivial I/O that must
    never repeat per candidate or per batch. `include_physchem=False,
    drugbank_path=None` deliberately skip admet-ai's own physicochemical-
    descriptor computation and DrugBank-percentile ranking (both real,
    non-trivial extra compute per compound) -- Dock2MD needs only the
    raw per-task probabilities in `ADMET_ENDPOINT_COLUMNS`, confirmed by
    reading `admet_model.py`'s own `predict()`/`_add_drugbank_percentiles`
    source during DD-056B, not assumed from the README alone.
    """

    global _MODEL
    if _MODEL is None:
        ADMETModel = _require_admet_ai()
        _MODEL = ADMETModel(include_physchem=False, drugbank_path=None)
    return _MODEL


def predict_admet_batch(smiles_list: list[str]) -> list[dict[str, float]]:
    """
    ONE batched ADMET-AI inference call for the whole list -- never one
    call per compound (DD-056A section 7: admet-ai's own `predict()`
    builds a single PyTorch DataLoader over the full input list, real
    batched inference, confirmed against `admet_model.py`'s
    `_build_dataloader`/`_make_ensemble_predictions`). Returns one dict
    per INPUT POSITION, in the same order as `smiles_list` -- every raw
    admet-ai output column, not just `ADMET_ENDPOINT_COLUMNS`, so a
    future checkpoint can read additional columns from the exact same
    call without changing this function.

    Deliberately never indexes admet-ai's returned DataFrame by the
    SMILES string itself (its natural index): Dock2MD explicitly allows
    duplicate structures under different identifiers (DD-045) so two
    distinct candidates can share the exact same canonical SMILES --
    indexing by SMILES value would then return an ambiguous multi-row
    slice instead of one candidate's prediction. Position is the only
    safe key, exactly like `apply_property_filter`'s own original-index
    discipline.
    """

    if not smiles_list:
        return []

    model = _get_model()
    predictions = model.predict(smiles=list(smiles_list))
    record_use("admet-ai", detail=f"ADMET prediction ({len(smiles_list)} compounds)")

    if len(predictions) != len(smiles_list):
        #
        # admet-ai's own predict() silently drops any SMILES its
        # internal RDKit parse rejects (`_filter_valid_molecules`) --
        # every SMILES reaching this function already passed Dock2MD's
        # own `_cheap_canonical_smiles` RDKit parse, so this should
        # never trigger in practice. A loud, explicit failure here is
        # strictly preferable to silently misaligning predictions to
        # the wrong candidate by position -- never assumed safe.
        #
        raise ADMETPredictionError(
            f"admet-ai returned {len(predictions)} prediction row(s) for "
            f"{len(smiles_list)} input SMILES -- cannot safely align "
            "predictions back to their original compounds.",
        )

    predictions = predictions.reset_index(drop=True)
    return predictions.to_dict("records")
