"""
test_md_dd167_vocabulary.py

DD-167 introduced an `input:`/`force_field:` vocabulary built from real
`enabled: true/false` mode blocks, replacing a decision that was
previously scattered across `complex:`/`receptor:`/`ligand:`/
`system.mode`/`charmm_gui:` and a `force_field.family:` enum.

Two properties matter more than anything else here and are tested first:

1. **The old spelling keeps working, permanently** -- not for one
   deprecation window (docs/YAML_DESIGN_PRINCIPLES.md principle 5). The
   proof is not "it parses" but "it resolves to the same object".
2. **Mixing the two spellings is a hard error**, never a silent merge or
   a last-one-wins.

The merge of the old `CGenFF`/`CHARMM` families into one `charmm36:`
block is also pinned here: they were never two force fields
(`force_field_policy.py`'s two entries are field-for-field identical, and
on GROMACS the CHARMM-GUI route is normalized INTO the CGenFF route), so
the user picks `charmm36:` once and the provenance route follows from
which input mode is enabled.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

from dock2md.md_workflow_config import MDWorkflowConfigError, load_md_workflow_config


def _workspace(tmp_path: Path) -> Path:
    tmp_path.mkdir(parents=True, exist_ok=True)
    for name in ("complex.pdb", "receptor.pdb", "docked_complex.pdb",
                 "reference_ligand.sdf", "ligand.str", "ligand.mol2"):
        (tmp_path / name).write_text("placeholder\n")
    (tmp_path / "charmm36.ff").mkdir(exist_ok=True)
    return tmp_path


def _write(tmp_path: Path, text: str) -> Path:
    _workspace(tmp_path)
    path = tmp_path / "md.yaml"
    path.write_text(text)
    return path


OLD_COMPLEX = """\
complex: complex.pdb
ligand:
  identifier: LIG
  reference: reference_ligand.sdf
force_field:
  family: GAFF2
output:
  workspace: run_output
"""

NEW_COMPLEX = """\
input:
  complex:
    enabled: true
    file: complex.pdb
    identifier: LIG
    reference: reference_ligand.sdf
force_field:
  gaff2:
    enabled: true
output:
  workspace: run_output
"""


def _fields(cfg) -> dict:
    return {
        name: getattr(cfg, name)
        for name in dir(cfg)
        if not name.startswith("_") and not callable(getattr(cfg, name))
    }


# --------------------------------------------------------------------
# 1. Backward compatibility -- the property that must never regress
# --------------------------------------------------------------------

@pytest.mark.parametrize("old,new", [
    (OLD_COMPLEX, NEW_COMPLEX),
    (
        "receptor: receptor.pdb\nligand:\n  identifier: LIG\n"
        "  reference: reference_ligand.sdf\n  docked_complex: docked_complex.pdb\n"
        "force_field:\n  family: OpenFF\noutput:\n  workspace: run_output\n",
        "input:\n  receptor_and_pose:\n    enabled: true\n    receptor: receptor.pdb\n"
        "    pose: docked_complex.pdb\n    identifier: LIG\n    reference: reference_ligand.sdf\n"
        "force_field:\n  openff:\n    enabled: true\noutput:\n  workspace: run_output\n",
    ),
    (
        "system:\n  mode: apo\n  identifier: my_apo\nreceptor: receptor.pdb\n"
        "force_field:\n  family: GAFF2\noutput:\n  workspace: run_output\n",
        "input:\n  apo:\n    enabled: true\n    receptor: receptor.pdb\n    identifier: my_apo\n"
        "force_field:\n  gaff2:\n    enabled: true\noutput:\n  workspace: run_output\n",
    ),
    (
        "complex: complex.pdb\nligand:\n  identifier: LIG\n  reference: reference_ligand.sdf\n"
        "force_field:\n  family: CGenFF\n  str_path: ligand.str\n  mol2_path: ligand.mol2\n"
        "  resname: LIG\n  ff_dir: ./charmm36.ff\noutput:\n  workspace: run_output\n",
        "input:\n  complex_cgenff:\n    enabled: true\n    file: complex.pdb\n    identifier: LIG\n"
        "    reference: reference_ligand.sdf\n    str: ligand.str\n    mol2: ligand.mol2\n"
        "force_field:\n  charmm36:\n    enabled: true\n"
        "    ligand_name: LIG\n    ff_dir: ./charmm36.ff\noutput:\n  workspace: run_output\n",
    ),
    (
        "system:\n  mode: apo\n  identifier: my_apo\nreceptor: receptor.pdb\n"
        "force_field:\n  family: CGenFF\n  ff_dir: ./charmm36.ff\noutput:\n  workspace: run_output\n",
        "input:\n  apo:\n    file: receptor.pdb\n    identifier: my_apo\n"
        "force_field:\n  charmm36:\n    enabled: true\n    ff_dir: ./charmm36.ff\n"
        "output:\n  workspace: run_output\n",
    ),
])
def test_old_and_new_spellings_resolve_to_the_same_config(old, new, tmp_path):
    """
    The functional-equivalence proof principle 5 asks for, as a test
    rather than a comment: the same intended configuration written both
    ways must produce an identical resolved object, field for field.
    """

    old_cfg = load_md_workflow_config(_write(tmp_path / "old", old))
    new_cfg = load_md_workflow_config(_write(tmp_path / "new", new))

    old_fields, new_fields = _fields(old_cfg), _fields(new_cfg)
    assert set(old_fields) == set(new_fields)
    for name in old_fields:
        a, b = old_fields[name], new_fields[name]
        if isinstance(a, Path) and isinstance(b, Path):
            assert a.name == b.name, name       # differ only by tmp dir
        else:
            assert a == b, name


def test_a_pre_dd167_document_is_not_rewritten_at_all(tmp_path):
    """The normalization layer must be a true no-op for the old spelling."""

    cfg = load_md_workflow_config(_write(tmp_path, OLD_COMPLEX))
    assert cfg.mode == "complex"
    assert cfg.force_field_family == "GAFF2"
    assert cfg.identifier == "LIG"


# --------------------------------------------------------------------
# 2. Mixing the spellings is a hard error
# --------------------------------------------------------------------

def test_input_block_together_with_the_old_top_level_keys_is_refused(tmp_path):
    path = _write(tmp_path, NEW_COMPLEX + "complex: complex.pdb\n")
    with pytest.raises(MDWorkflowConfigError, match="define it in exactly one place"):
        load_md_workflow_config(path)


def test_force_field_family_together_with_a_mode_block_is_refused(tmp_path):
    path = _write(tmp_path, NEW_COMPLEX.replace(
        "force_field:\n  gaff2:\n    enabled: true\n",
        "force_field:\n  family: GAFF2\n  gaff2:\n    enabled: true\n",
    ))
    with pytest.raises(MDWorkflowConfigError, match="define it in exactly one place"):
        load_md_workflow_config(path)


# --------------------------------------------------------------------
# 3. Exactly-one-enabled, and `enabled` must be a real boolean
# --------------------------------------------------------------------

def test_no_input_mode_enabled_is_refused(tmp_path):
    path = _write(tmp_path, NEW_COMPLEX.replace("enabled: true\n    file", "enabled: false\n    file"))
    with pytest.raises(MDWorkflowConfigError, match="No 'input' mode is enabled"):
        load_md_workflow_config(path)


def test_two_input_modes_enabled_is_refused(tmp_path):
    path = _write(tmp_path, NEW_COMPLEX.replace(
        "force_field:",
        "  apo:\n    enabled: true\n    receptor: receptor.pdb\n    identifier: my_apo\nforce_field:",
    ))
    with pytest.raises(MDWorkflowConfigError, match="More than one 'input' mode is enabled"):
        load_md_workflow_config(path)


def test_no_force_field_enabled_is_refused(tmp_path):
    path = _write(tmp_path, NEW_COMPLEX.replace("gaff2:\n    enabled: true", "gaff2:\n    enabled: false"))
    with pytest.raises(MDWorkflowConfigError, match="No 'force_field' mode is enabled"):
        load_md_workflow_config(path)


def test_a_quoted_enabled_string_is_refused_rather_than_silently_truthy(tmp_path):
    """
    `enabled: "true"` is a string, and a truthiness check would silently
    accept it. The whole point of this vocabulary is that "is this mode
    on" is unambiguous, so it must be a real YAML boolean.
    """

    path = _write(tmp_path, NEW_COMPLEX.replace("enabled: true\n    file", 'enabled: "true"\n    file'))
    with pytest.raises(MDWorkflowConfigError, match="must be true or false"):
        load_md_workflow_config(path)


def test_a_missing_required_key_is_reported_under_its_new_name(tmp_path):
    """The error must name the key the user actually wrote, not its
    pre-DD-167 translation."""

    path = _write(tmp_path, NEW_COMPLEX.replace("    reference: reference_ligand.sdf\n", ""))
    with pytest.raises(MDWorkflowConfigError, match=r"'input\.complex\.reference' is required"):
        load_md_workflow_config(path)


def test_an_unknown_key_inside_a_mode_block_is_refused(tmp_path):
    path = _write(tmp_path, NEW_COMPLEX.replace("    file: complex.pdb\n", "    file: complex.pdb\n    typo: 1\n"))
    with pytest.raises(MDWorkflowConfigError, match="input.complex"):
        load_md_workflow_config(path)


# --------------------------------------------------------------------
# 4. The merge: one `charmm36:` block, two provenance routes
# --------------------------------------------------------------------

CHARMM36_FILE_ROUTE = (
    "input:\n  complex_cgenff:\n    enabled: true\n    file: complex.pdb\n"
    "    reference: reference_ligand.sdf\n    str: ligand.str\n    mol2: ligand.mol2\n"
    "force_field:\n  charmm36:\n    enabled: true\n"
    "    ligand_name: LIG\n    ff_dir: ./charmm36.ff\noutput:\n  workspace: run_output\n"
)


def test_charmm36_with_a_file_input_is_the_cgenff_route(tmp_path):
    cfg = load_md_workflow_config(_write(tmp_path, CHARMM36_FILE_ROUTE))
    assert cfg.force_field_family == "CGenFF"
    assert cfg.cgenff_resname == "LIG"
    assert cfg.cgenff_str_path.name == "ligand.str"
    assert cfg.cgenff_mol2_path.name == "ligand.mol2"


def test_the_old_resname_spelling_still_works_for_ligand_name(tmp_path):
    """`force_field.charmm36.resname` was renamed to `ligand_name`
    because `resname` already meant "which residue is the ligand" one
    block away. The old spelling keeps working, permanently."""

    old = CHARMM36_FILE_ROUTE.replace("ligand_name: LIG", "resname: LIG")
    assert load_md_workflow_config(_write(tmp_path, old)).cgenff_resname == "LIG"


def test_supplying_both_ligand_name_and_resname_is_refused(tmp_path):
    both = CHARMM36_FILE_ROUTE.replace(
        "    ligand_name: LIG\n", "    ligand_name: LIG\n    resname: LIG\n")
    with pytest.raises(MDWorkflowConfigError, match="define it in exactly one place"):
        load_md_workflow_config(_write(tmp_path, both))


def test_parameter_files_without_charmm36_enabled_are_refused(tmp_path):
    """`.str`/`.mol2` are CGenFF-only. Accepting them silently under
    GAFF2 would let a user believe they had configured something."""

    path = _write(tmp_path, (
        "input:\n  complex_cgenff:\n    enabled: true\n    file: complex.pdb\n"
        "    reference: reference_ligand.sdf\n    str: ligand.str\n    mol2: ligand.mol2\n"
        "force_field:\n  gaff2:\n    enabled: true\noutput:\n  workspace: run_output\n"
    ))
    with pytest.raises(MDWorkflowConfigError, match="only used with 'force_field.charmm36'"):
        load_md_workflow_config(path)


def test_charmm36_with_a_charmm_gui_input_must_not_repeat_the_parameter_files(tmp_path):
    """
    The job directory already supplies `.str`/`.mol2` and its own residue
    name, so restating them is a contradiction, not a harmless duplicate.
    """

    path = _write(tmp_path, (
        "input:\n  charmm_gui:\n    enabled: true\n    directory: ./job/\n    identifier: my_run\n"
        "force_field:\n  charmm36:\n    enabled: true\n    ff_dir: ./charmm36.ff\n"
        "    ligand_name: LIG\noutput:\n  workspace: run_output\n"
    ))
    with pytest.raises(MDWorkflowConfigError, match="already supplies"):
        load_md_workflow_config(path)


# --------------------------------------------------------------------
# 5. `identifier` is derived, not demanded
# --------------------------------------------------------------------

def test_apo_identifier_defaults_to_the_input_filename_stem(tmp_path):
    """
    A user who supplies `carbonic_anhydrase.pdb` should not have to
    retype that name. The identifier is a bookkeeping label -- it never
    builds a path, and the ledger it keys is workspace-scoped -- so
    deriving it cannot collide across runs that don't already share a
    workspace.
    """

    d = _workspace(tmp_path)
    (d / "carbonic_anhydrase.pdb").write_text("placeholder\n")
    path = d / "md.yaml"
    path.write_text(
        "input:\n  apo:\n    enabled: true\n    file: carbonic_anhydrase.pdb\n"
        "force_field:\n  gaff2:\n    enabled: true\noutput:\n  workspace: run_output\n"
    )
    cfg = load_md_workflow_config(path)
    assert cfg.mode == "apo"
    assert cfg.identifier == "carbonic_anhydrase"


def test_an_explicit_identifier_always_wins(tmp_path):
    d = _workspace(tmp_path)
    (d / "carbonic_anhydrase.pdb").write_text("placeholder\n")
    path = d / "md.yaml"
    path.write_text(
        "input:\n  apo:\n    enabled: true\n    file: carbonic_anhydrase.pdb\n"
        "    identifier: CAII_mutant\n"
        "force_field:\n  gaff2:\n    enabled: true\noutput:\n  workspace: run_output\n"
    )
    assert load_md_workflow_config(path).identifier == "CAII_mutant"


def test_ligand_modes_default_the_identifier_to_lig(tmp_path):
    cfg = load_md_workflow_config(_write(tmp_path, (
        "input:\n  complex:\n    enabled: true\n    file: complex.pdb\n"
        "    reference: reference_ligand.sdf\n"
        "force_field:\n  gaff2:\n    enabled: true\noutput:\n  workspace: run_output\n"
    )))
    assert cfg.identifier == "LIG"


# --------------------------------------------------------------------
# 6. DD-168 -- the CGenFF modes need no reference .sdf
# --------------------------------------------------------------------

def test_cgenff_modes_still_require_an_independent_reference_sdf(tmp_path):
    """
    DD-168 briefly made `reference` optional for CGenFF, treating the
    `.mol2` as the authoritative chemistry template. **Withdrawn.** The
    two files can legitimately disagree: for donepezil (CID 3152) this
    project holds both, and the CGenFF `.mol2` carries the piperidine
    nitrogen protonated (`N.4` in the file itself) while the SDF does not
    -- a +1 formal-charge difference for the same compound.

    Nothing validated the `.mol2` against the complex being simulated, so
    a mismatch that still permitted a substructure match would have put
    the wrong net charge into parameterization silently. The independent
    reference is the safety anchor and stays required for every family.
    """

    with pytest.raises(MDWorkflowConfigError, match=r"'input\.complex_cgenff\.reference' is required"):
        load_md_workflow_config(_write(
            tmp_path,
            CHARMM36_FILE_ROUTE.replace("    reference: reference_ligand.sdf\n", ""),
        ))


def test_a_cgenff_mode_with_its_reference_still_loads(tmp_path):
    """The counterpart: supplying all four files works as before."""

    cfg = load_md_workflow_config(_write(tmp_path, CHARMM36_FILE_ROUTE))
    assert cfg.reference_ligand_path.name == "reference_ligand.sdf"
    assert cfg.cgenff_mol2_path.name == "ligand.mol2"
    assert cfg.force_field_family == "CGenFF"


def test_a_non_cgenff_family_still_requires_the_reference(tmp_path):
    """Every family requires it -- the CGenFF exemption was withdrawn."""

    path = _write(tmp_path, (
        "input:\n  complex:\n    enabled: true\n    file: complex.pdb\n"
        "force_field:\n  gaff2:\n    enabled: true\noutput:\n  workspace: run_output\n"
    ))
    with pytest.raises(MDWorkflowConfigError, match=r"'input\.complex\.reference' is required"):
        load_md_workflow_config(path)


def test_charmm36_with_a_non_cgenff_input_mode_is_refused(tmp_path):
    """`input.complex` carries no .str/.mol2, so it cannot feed charmm36.
    The error should name the mode that can."""

    path = _write(tmp_path, (
        "input:\n  complex:\n    enabled: true\n    file: complex.pdb\n"
        "    reference: reference_ligand.sdf\n"
        "force_field:\n  charmm36:\n    enabled: true\n    ff_dir: ./charmm36.ff\n"
        "output:\n  workspace: run_output\n"
    ))
    with pytest.raises(MDWorkflowConfigError, match="complex_cgenff"):
        load_md_workflow_config(path)


# --------------------------------------------------------------------
# 7. A sole input mode needs no `enabled:` -- it is not a choice
# --------------------------------------------------------------------

SOLE_APO = (
    "input:\n  apo:\n    file: receptor.pdb\n"
    "force_field:\n  gaff2:\n    enabled: true\noutput:\n  workspace: run_output\n"
)


def test_a_sole_input_mode_is_enabled_by_presence(tmp_path):
    """
    `md_apo.yaml` offers exactly one input mode, so `enabled:` there
    would be a fake switch (YAML_DESIGN_PRINCIPLES principle 2) --
    there is nothing to choose between. Presence enables it.
    """

    cfg = load_md_workflow_config(_write(tmp_path, SOLE_APO))
    assert cfg.mode == "apo"
    assert cfg.identifier == "receptor"


def test_a_sole_input_mode_turned_off_explicitly_is_still_refused(tmp_path):
    """Presence-enables must not mean `enabled: false` is ignored -- an
    explicit off on the only mode says so out loud rather than silently
    resolving to nothing."""

    path = _write(tmp_path, SOLE_APO.replace(
        "  apo:\n    file", "  apo:\n    enabled: false\n    file"))
    with pytest.raises(MDWorkflowConfigError, match="No 'input' mode is enabled"):
        load_md_workflow_config(path)


def test_a_multi_mode_block_still_requires_an_explicit_choice(tmp_path):
    """
    The presence rule applies ONLY to a one-mode block. With two modes
    present, omitting `enabled:` from both must refuse rather than
    silently pick one.
    """

    path = _write(tmp_path, (
        "input:\n  complex:\n    file: complex.pdb\n    reference: reference_ligand.sdf\n"
        "  apo:\n    file: receptor.pdb\n"
        "force_field:\n  gaff2:\n    enabled: true\noutput:\n  workspace: run_output\n"
    ))
    with pytest.raises(MDWorkflowConfigError, match="No 'input' mode is enabled"):
        load_md_workflow_config(path)


def test_ff_dir_rejects_a_wildcard_and_accepts_a_real_relative_name(tmp_path):
    """
    An earlier template shipped `ff_dir: /path/to/charmm36-*.ff`, which
    cannot work: paths are neither globbed nor tilde/env-expanded, and
    must exist at load time. Pin both halves so the template's example
    stays a working one.
    """

    d = _workspace(tmp_path)
    (d / "charmm36-feb2026_cgenff-5.0.ff").mkdir()
    body = (
        "input:\n  complex_cgenff:\n    enabled: true\n    file: complex.pdb\n"
        "    reference: reference_ligand.sdf\n    str: ligand.str\n    mol2: ligand.mol2\n"
        "force_field:\n  charmm36:\n    enabled: true\n    ligand_name: LIG\n"
        "    ff_dir: {ff}\noutput:\n  workspace: run_output\n"
    )

    path = d / "md.yaml"
    path.write_text(body.format(ff="charmm36-feb2026_cgenff-5.0.ff"))
    assert load_md_workflow_config(path).cgenff_ff_dir.name == "charmm36-feb2026_cgenff-5.0.ff"

    for unusable in ("charmm36-*.ff", "~/charmm36-feb2026_cgenff-5.0.ff"):
        path.write_text(body.format(ff=unusable))
        with pytest.raises(MDWorkflowConfigError, match="does not point to a real file"):
            load_md_workflow_config(path)


# --------------------------------------------------------------------
# 8. `null` means "not configured", and must equal omitting the key
# --------------------------------------------------------------------

_NULLABLE = ("resname", "identifier")


@pytest.mark.parametrize("key", _NULLABLE)
def test_an_explicit_null_equals_omitting_the_key(key, tmp_path):
    """
    The templates ship several optional keys as a visible `key: null`
    rather than hiding them behind `#`, so a reader can see the whole
    configuration surface by scanning. That is only legitimate while
    `null` resolves EXACTLY as omission does -- otherwise the templates
    would be quietly changing the shipped defaults.
    """

    base = (
        "input:\n  complex:\n    enabled: true\n    file: complex.pdb\n"
        "    reference: reference_ligand.sdf\n{extra}"
        "force_field:\n  gaff2:\n    enabled: true\noutput:\n  workspace: run_output\n"
    )

    omitted = load_md_workflow_config(_write(tmp_path / "omitted", base.format(extra="")))
    explicit = load_md_workflow_config(
        _write(tmp_path / "explicit", base.format(extra=f"    {key}: null\n"))
    )

    assert omitted.identifier == explicit.identifier
    assert omitted.ligand_resname_override == explicit.ligand_resname_override


@pytest.mark.parametrize("snippet,key", [
    ("  seed: null\n", "protocol.seed"),
    ("  advanced:\n    tau_t_ps: null\n", "protocol.advanced.tau_t_ps"),
])
def test_protocol_keys_that_must_stay_commented_reject_null(snippet, key, tmp_path):
    """
    The counter-case, pinned so nobody 'improves' the templates by
    promoting these too: `protocol` keys are typed, and a null is
    refused rather than treated as absent. They must keep shipping as
    commented examples.
    """

    path = _write(tmp_path, (
        "input:\n  complex:\n    enabled: true\n    file: complex.pdb\n"
        "    reference: reference_ligand.sdf\n"
        "force_field:\n  gaff2:\n    enabled: true\n"
        "output:\n  workspace: run_output\n"
        f"protocol:\n  temperature_k: 300.0\n{snippet}"
    ))
    with pytest.raises(MDWorkflowConfigError):
        load_md_workflow_config(path)


# --------------------------------------------------------------------
# DD-250 (F-18) -- charmm36 in apo mode selects the receptor force field
# --------------------------------------------------------------------

APO_CHARMM36 = (
    "input:\n  apo:\n    file: receptor.pdb\n"
    "force_field:\n  charmm36:\n    enabled: true\n    ff_dir: ./charmm36.ff\n"
    "output:\n  workspace: run_output\n"
)


def test_apo_with_charmm36_is_the_receptor_only_cgenff_route(tmp_path):
    cfg = load_md_workflow_config(_write(tmp_path, APO_CHARMM36))
    assert cfg.mode == "apo"
    assert cfg.force_field_family == "CGenFF"
    assert cfg.cgenff_ff_dir.name == "charmm36.ff"
    assert cfg.cgenff_str_path is None


@pytest.mark.parametrize("key,value", [
    ("ligand_name", "LIG"), ("resname", "LIG"),
    ("cgenff_charmm2gmx_script", "/opt/cgenff_charmm2gmx.py"), ("err_path", "ligand.str"),
])
def test_apo_with_charmm36_refuses_ligand_parameterization_keys(key, value, tmp_path):
    path = _write(tmp_path, APO_CHARMM36.replace(
        "    ff_dir: ./charmm36.ff\n", f"    ff_dir: ./charmm36.ff\n    {key}: {value}\n"))
    with pytest.raises(MDWorkflowConfigError, match="an apo run has none") as excinfo:
        load_md_workflow_config(path)
    assert "apo_cgenff" not in str(excinfo.value)


def test_apo_with_charmm36_accepts_ligand_keys_left_null(tmp_path):
    """`null` equals omission (DD-167 section 8), so a template-style block loads."""

    path = _write(tmp_path, APO_CHARMM36.replace(
        "    ff_dir: ./charmm36.ff\n",
        "    ff_dir: ./charmm36.ff\n    cgenff_charmm2gmx_script: null\n    err_path: null\n"))
    assert load_md_workflow_config(path).force_field_family == "CGenFF"


def test_apo_with_charmm36_on_openmm_is_refused_in_both_spellings(tmp_path):
    """Would build an amber14 receptor recorded as CHARMM36/CGenFF."""

    new = _write(tmp_path, "engine: openmm\n" + APO_CHARMM36)
    with pytest.raises(MDWorkflowConfigError, match="GROMACS-only"):
        load_md_workflow_config(new)
    old = _write(tmp_path, (
        "engine: openmm\nsystem:\n  mode: apo\n  identifier: my_apo\nreceptor: receptor.pdb\n"
        "force_field:\n  family: CGenFF\n  ff_dir: ./charmm36.ff\noutput:\n  workspace: run_output\n"
    ))
    with pytest.raises(MDWorkflowConfigError, match="GROMACS-only"):
        load_md_workflow_config(old)


def test_charmm36_refusal_never_suggests_a_mode_that_does_not_exist(tmp_path):
    """The old f-string turned any mode name into '<mode>_cgenff'."""

    from dock2md.md_workflow_config import _INPUT_MODE_KEYS

    path = _write(tmp_path, (
        "input:\n  receptor_and_pose:\n    enabled: true\n    receptor: receptor.pdb\n"
        "    pose: docked_complex.pdb\n    reference: reference_ligand.sdf\n"
        "force_field:\n  charmm36:\n    enabled: true\n    ff_dir: ./charmm36.ff\n"
        "output:\n  workspace: run_output\n"
    ))
    with pytest.raises(MDWorkflowConfigError) as excinfo:
        load_md_workflow_config(path)
    suggested = re.search(r"Enable 'input\.(\w+)'", str(excinfo.value)).group(1)
    assert suggested == "receptor_and_pose_cgenff"
    assert suggested in _INPUT_MODE_KEYS


# --------------------------------------------------------------------
# DD-251 (F-24) -- the converter override reaches the resolver on every
# charmm36 route that runs it
# --------------------------------------------------------------------

def _charmm_gui_jobs(root: Path) -> None:
    job = root / "job"
    for rel in ("step1_pdbreader.pdb", "toppar/top_all36_cgenff.rtf", "toppar/par_all36_cgenff.prm"):
        (job / rel).parent.mkdir(parents=True, exist_ok=True)
        (job / rel).write_text("placeholder\n")
    for d in (job, root / "ligjob"):
        (d / "lig").mkdir(parents=True, exist_ok=True)
        (d / "lig" / "lig.rtf").write_text("RESI LIG 0.000\nEND\n")
        (d / "lig" / "lig.prm").write_text("BONDS\nEND\n")
        (d / "lig" / "LIG.sdf").write_text("placeholder\n")
        (d / "lig" / "LIG.mol2").write_text("placeholder\n")
    (root / "pose.pdb").write_text("placeholder\n")
    (root / "cgenff_charmm2gmx.py").write_text("# stand-in converter\n")


_CONVERTER_ROUTES = {
    "charmm_gui": "input:\n  charmm_gui:\n    enabled: true\n    directory: job\n",
    "charmm_gui_split": (
        "input:\n  charmm_gui_split:\n    enabled: true\n    receptor_directory: job\n"
        "    ligand_directory: ligjob\n    pose: pose.pdb\n"
    ),
    "complex_cgenff": (
        "input:\n  complex_cgenff:\n    enabled: true\n    file: complex.pdb\n"
        "    reference: reference_ligand.sdf\n    str: ligand.str\n    mol2: ligand.mol2\n"
    ),
    "receptor_and_pose_cgenff": (
        "input:\n  receptor_and_pose_cgenff:\n    enabled: true\n    receptor: receptor.pdb\n"
        "    pose: docked_complex.pdb\n    reference: reference_ligand.sdf\n"
        "    str: ligand.str\n    mol2: ligand.mol2\n"
    ),
}


def _converter_config(tmp_path: Path, route: str, *, engine: str = "gromacs", extra: str = "") -> Path:
    _workspace(tmp_path)
    _charmm_gui_jobs(tmp_path)
    ligand_name = "" if route.startswith("charmm_gui") else "    ligand_name: LIG\n"
    path = tmp_path / "md.yaml"
    path.write_text(
        f"engine: {engine}\n" + _CONVERTER_ROUTES[route]
        + "force_field:\n  charmm36:\n    enabled: true\n"
        + ("    ff_dir: ./charmm36.ff\n" if engine == "gromacs" else "")
        + ligand_name
        + f"    cgenff_charmm2gmx_script: {tmp_path / 'cgenff_charmm2gmx.py'}\n"
        + extra
        + "output:\n  workspace: run_output\n"
    )
    return path


@pytest.mark.parametrize("route", sorted(_CONVERTER_ROUTES))
def test_converter_override_reaches_the_resolver_on_every_gromacs_route(route, tmp_path):
    """
    F-24: on the CHARMM-GUI routes the key was dropped silently, so
    md prepare/run fell back to PATH and failed. Follow it the whole way:
    config -> normalize_charmm_gui_for_gromacs -> _build_backend -> resolver.
    """

    from dock2md.cgenff_backend import CGenFFBackend
    from dock2md.md_run_orchestrator import _build_backend, normalize_charmm_gui_for_gromacs

    converter = tmp_path / "cgenff_charmm2gmx.py"
    cfg = load_md_workflow_config(_converter_config(tmp_path, route))
    assert cfg.cgenff_charmm2gmx_script == str(converter)

    backend = _build_backend(normalize_charmm_gui_for_gromacs(cfg))
    assert isinstance(backend, CGenFFBackend)
    assert backend._cgenff_charmm2gmx_script_override == str(converter)
    assert CGenFFBackend._resolve_cgenff_charmm2gmx_script(
        backend._cgenff_charmm2gmx_script_override) == str(converter)


@pytest.mark.parametrize("route", ["charmm_gui", "charmm_gui_split"])
def test_converter_override_on_openmm_charmm_gui_is_refused(route, tmp_path):
    with pytest.raises(MDWorkflowConfigError, match="only used on engine: gromacs"):
        load_md_workflow_config(_converter_config(tmp_path, route, engine="openmm"))


@pytest.mark.parametrize("route", ["charmm_gui", "charmm_gui_split"])
def test_err_path_on_a_charmm_gui_route_is_refused(route, tmp_path):
    path = _converter_config(tmp_path, route, extra="    err_path: ligand.str\n")
    with pytest.raises(MDWorkflowConfigError, match="err_path"):
        load_md_workflow_config(path)


@pytest.mark.parametrize("route", ["charmm_gui", "charmm_gui_split"])
def test_null_converter_and_err_path_on_a_charmm_gui_route_still_load(route, tmp_path):
    """md_charmm.yaml ships both keys as a visible null; that must equal omission."""

    path = _converter_config(tmp_path, route, extra="    err_path: null\n")
    path.write_text(path.read_text().replace(
        f"cgenff_charmm2gmx_script: {tmp_path / 'cgenff_charmm2gmx.py'}",
        "cgenff_charmm2gmx_script: null",
    ))
    cfg = load_md_workflow_config(path)
    assert cfg.force_field_family == "CHARMM"
    assert cfg.cgenff_charmm2gmx_script is None


# --------------------------------------------------------------------
# DD-251 (N3) -- md_charmm.yaml's `ligand_name` must not block its own
# charmm_gui options once it is set to null
# --------------------------------------------------------------------

@pytest.mark.parametrize("route", ["charmm_gui", "charmm_gui_split"])
def test_null_ligand_name_on_a_charmm_gui_route_loads(route, tmp_path):
    path = _converter_config(tmp_path, route, extra="    ligand_name: null\n")
    assert load_md_workflow_config(path).force_field_family == "CHARMM"


@pytest.mark.parametrize("route", ["charmm_gui", "charmm_gui_split"])
def test_live_ligand_name_on_a_charmm_gui_route_says_how_to_fix_it(route, tmp_path):
    path = _converter_config(tmp_path, route, extra="    ligand_name: LIG\n")
    with pytest.raises(MDWorkflowConfigError, match="set them to null") as excinfo:
        load_md_workflow_config(path)
    assert "ligand_resname" in str(excinfo.value)


# --------------------------------------------------------------------
# DD-300 (campaign F-1) -- md_charmm.yaml ships `ff_dir`; a visible null
# must equal omission on engine: openmm, where ff_dir is not used at all
# --------------------------------------------------------------------

def _openmm_charmm_gui_config(tmp_path: Path, route: str, *, ff_dir_line: str) -> Path:
    path = _converter_config(tmp_path, route, engine="openmm")
    text = path.read_text().replace(
        f"    cgenff_charmm2gmx_script: {tmp_path / 'cgenff_charmm2gmx.py'}\n", "",
    )
    path.write_text(text.replace("    enabled: true\noutput:", f"    enabled: true\n{ff_dir_line}output:"))
    return path


@pytest.mark.parametrize("route", ["charmm_gui", "charmm_gui_split"])
def test_null_ff_dir_on_an_openmm_charmm_gui_route_loads_like_omission(route, tmp_path):
    """Fails on main: 'Unknown key(s) [ff_dir] ... one of: [family]' although the value is null."""

    omitted = load_md_workflow_config(_openmm_charmm_gui_config(tmp_path, route, ff_dir_line=""))
    nulled = load_md_workflow_config(_openmm_charmm_gui_config(tmp_path, route, ff_dir_line="    ff_dir: null\n"))
    assert nulled.engine == omitted.engine == "openmm"
    assert nulled.force_field_family == omitted.force_field_family == "CHARMM"
    assert nulled.cgenff_ff_dir is None and omitted.cgenff_ff_dir is None


@pytest.mark.parametrize("route", ["charmm_gui", "charmm_gui_split"])
def test_null_ff_dir_on_a_gromacs_charmm_gui_route_still_requires_it(route, tmp_path):
    """GROMACS has no bundled CHARMM36: a null must give the same 'ff_dir is required' as omission."""

    path = _converter_config(tmp_path, route, engine="gromacs")
    assert "    ff_dir: ./charmm36.ff\n" in path.read_text()  # the helper's own line, replaced, not duplicated
    path.write_text(path.read_text().replace("    ff_dir: ./charmm36.ff\n", "    ff_dir: null\n"))
    with pytest.raises(MDWorkflowConfigError, match="force_field.ff_dir"):
        load_md_workflow_config(path)


# --------------------------------------------------------------------
# DD-309 (campaign F-1, message half) -- an unknown-key error names the
# keys of the layout the user is WRITING, not of the one the loader
# translated it into
# --------------------------------------------------------------------

_APO_GAFF2_NEW = (
    "input:\n  apo:\n    file: receptor.pdb\n"
    "force_field:\n  gaff2:\n    enabled: true\n{extra}"
    "output:\n  workspace: run_output\n"
)
_APO_GAFF2_OLD = (
    "system:\n  mode: apo\n  identifier: my_apo\nreceptor: receptor.pdb\n"
    "force_field:\n  family: GAFF2\n{extra}"
    "output:\n  workspace: run_output\n"
)


def _refusal(path: Path) -> str:
    with pytest.raises(MDWorkflowConfigError, match="Unknown key") as excinfo:
        load_md_workflow_config(path)
    return str(excinfo.value)


@pytest.mark.parametrize("route", ["charmm_gui", "charmm_gui_split"])
def test_unknown_key_on_openmm_charmm36_names_the_new_layout_keys(route, tmp_path):
    """Fails on main: "... in 'force_field' section. Expected one of: ['family']"."""

    path = _converter_config(tmp_path, route, engine="openmm")
    path.write_text(path.read_text().replace(
        f"    cgenff_charmm2gmx_script: {tmp_path / 'cgenff_charmm2gmx.py'}\n",
        "    ff_dir: ./charmm36.ff\n"))
    message = _refusal(path)
    assert "'force_field.charmm36'" in message
    assert "'enabled'" in message
    assert "family" not in message  # a key the user is not writing and cannot use here
    assert "ff_dir" in message  # the offender is still named


def test_unknown_key_in_new_layout_apo_gaff2_names_the_new_layout_keys(tmp_path):
    message = _refusal(_write(tmp_path, _APO_GAFF2_NEW.format(extra="    acpype_bin: /opt/acpype\n")))
    assert "'force_field.gaff2'" in message
    assert "'enabled'" in message
    assert "family" not in message


def test_unknown_key_in_the_legacy_layout_still_names_family(tmp_path):
    """The legacy spelling's own message is correct and must not change."""

    message = _refusal(_write(tmp_path, _APO_GAFF2_OLD.format(extra="  acpype_bin: /opt/acpype\n")))
    assert "'force_field' section" in message
    assert "['family']" in message


# DD-314 -- a visible `null` on a ligand-parameterization key equals
# omission in apo mode too (DD-167 section 8); a real value is still refused
# --------------------------------------------------------------------

_APO_BLOCK = "input:\n  apo:\n    file: receptor.pdb\nforce_field:\n  {block}:\n    enabled: true\n{extra}output:\n  workspace: run_output\n"


@pytest.mark.parametrize("block,key", [("gaff2", "acpype_bin"), ("openff", "offxml")])
def test_a_null_ligand_key_in_apo_loads_like_omission(block, key, tmp_path):
    """Fails on main: "Unknown key(s) ['acpype_bin'] in 'force_field' section", though the value is null."""

    omitted = load_md_workflow_config(_write(tmp_path / "omitted", _APO_BLOCK.format(block=block, extra="")))
    nulled = load_md_workflow_config(
        _write(tmp_path / "nulled", _APO_BLOCK.format(block=block, extra=f"    {key}: null\n")))
    assert nulled.mode == omitted.mode == "apo"
    assert nulled.force_field_family == omitted.force_field_family
    assert nulled.acpype_bin is None and nulled.openff_offxml is None


@pytest.mark.parametrize("block,key,value", [("gaff2", "acpype_bin", "/opt/acpype"), ("openff", "offxml", "openff-2.1.0.offxml")])
def test_a_real_ligand_key_in_apo_is_still_refused(block, key, value, tmp_path):
    """There is no ligand to parameterize, so a value (not a null) must keep failing."""

    path = _write(tmp_path, _APO_BLOCK.format(block=block, extra=f"    {key}: {value}\n"))
    with pytest.raises(MDWorkflowConfigError, match="Unknown key"):
        load_md_workflow_config(path)


@pytest.mark.parametrize("block,key,value", [("gaff2", "acpype_bin", "/opt/acpype"), ("openff", "offxml", "openff-2.1.0.offxml")])
def test_a_ligand_key_value_still_reaches_the_config_in_complex_mode(block, key, value, tmp_path):
    base = (
        "input:\n  complex:\n    enabled: true\n    file: complex.pdb\n"
        "    reference: reference_ligand.sdf\nforce_field:\n  {block}:\n    enabled: true\n    {key}: {value}\n"
        "output:\n  workspace: run_output\n"
    )
    config = load_md_workflow_config(_write(tmp_path, base.format(block=block, key=key, value=value)))
    assert (config.acpype_bin if key == "acpype_bin" else config.openff_offxml) == value
