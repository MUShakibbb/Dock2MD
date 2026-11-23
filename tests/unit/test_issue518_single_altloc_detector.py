"""#518: a receptor whose altLoc residues each carry ONE code (what
`validate-docking --complex` extracts) must be seen by the DD-121 auto-default,
because Meeko refuses any altLoc letter. Receptors that already have
multi-code residues must behave exactly as before."""

from dock2md.docking_runner import _choose_default_altloc, _detect_altloc_conformers


def _atom(serial, name, altloc, resname, resnum, chain="A"):
    return (
        f"ATOM  {serial:5d} {name:<4s}{altloc}{resname:>3s} {chain}{resnum:4d}    "
        f"{1.0 * serial:8.3f}{0.0:8.3f}{0.0:8.3f}  0.50  0.00           C\n"
    )


def _write(tmp_path, lines):
    path = tmp_path / "r.pdb"
    path.write_text("".join(lines))
    return path


def test_single_code_residues_are_reported_when_nothing_has_two_codes(tmp_path):
    path = _write(tmp_path, [
        _atom(1, "CA", "A", "THR", 21), _atom(2, "CB", "A", "THR", 21),
        _atom(3, "CA", " ", "GLY", 22),
        _atom(4, "CA", "A", "SER", 30),
    ])
    # The default call is unchanged (DD-244's Validation G harness relies on it).
    assert _detect_altloc_conformers(path) == ([], set())
    labels, codes = _detect_altloc_conformers(path, include_single=True)
    assert labels == ["A:THR21", "A:SER30"]
    assert codes == {"A"}
    code, residues, _ = _choose_default_altloc(path, None)
    assert code == "A" and residues == labels


def test_single_code_other_than_A_becomes_the_default(tmp_path):
    path = _write(tmp_path, [_atom(1, "CA", "B", "THR", 21)])
    code, residues, codes = _choose_default_altloc(path, None)
    assert code == "B" and residues == ["A:THR21"] and codes == {"B"}


def test_multi_code_receptor_is_unchanged(tmp_path):
    path = _write(tmp_path, [
        _atom(1, "CA", "A", "THR", 21), _atom(2, "CA", "B", "THR", 21),
        _atom(3, "CA", "C", "SER", 30),  # single code next to a multi-code residue
    ])
    labels, codes = _detect_altloc_conformers(path)
    assert labels == ["A:THR21"]
    assert codes == {"A", "B"}


def test_receptor_without_altlocs_reports_nothing(tmp_path):
    path = _write(tmp_path, [_atom(1, "CA", " ", "THR", 21)])
    assert _detect_altloc_conformers(path) == ([], set())
    assert _choose_default_altloc(path, None)[0] is None


def test_explicit_default_is_kept(tmp_path):
    path = _write(tmp_path, [_atom(1, "CA", "A", "THR", 21)])
    assert _choose_default_altloc(path, "B")[0] == "B"
