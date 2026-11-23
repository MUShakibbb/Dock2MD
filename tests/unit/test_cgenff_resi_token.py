"""
test_cgenff_resi_token.py

Pure-Python coverage for `cgenff_backend._find_resi_token` -- the
single-RESI gate every CGenFF stream passes through before its token
becomes converter argv and the output-filename prefix (DN-005). Before
DN-005 this function had zero direct test coverage: `re.search` accepted
a multi-RESI `.str` on its first match alone, silently using the first
molecule's token while the error message claimed the backend "supports
exactly one molecule per .str".

No real CGenFF `.str`/`.mol2` files or real `cgenff_charmm2gmx.py`
execution needed -- the real, live subprocess pathway is covered by
`tests/integration/test_cgenff_backend.py` against the untracked local
fixtures (both of which carry exactly one RESI record, so they exercise
only the single-RESI branch pinned here).
"""

from __future__ import annotations

import pytest

from dock2md.cgenff_backend import _find_resi_token, build_paramchem_stream
from dock2md.exceptions import ParameterizationError


def _single_resi_str(token: str = "JZ4") -> str:
    """Minimal real-shaped single-molecule stream: one RESI line."""
    return (
        "* test stream\n"
        "\n"
        f"RESI {token}          0.000\n"
        f"ATOM 1  CA  {token}   ... \n"
        "\n"
        "read param card flex append\n"
        "\n"
        "BONDS\n"
        "\n"
        "END\n"
    )


def _two_resi_str(first: str = "MOL1", second: str = "MOL2") -> str:
    """Two concatenated single-molecule streams -- the DN-005 input."""
    return _single_resi_str(first) + "\n" + _single_resi_str(second)


class TestFindResiTokenSingleMolecule:
    """The real, common case: one RESI record, one token returned."""

    def test_single_resi_returns_the_token_verbatim(self):
        assert _find_resi_token(_single_resi_str("JZ4")) == "JZ4"

    def test_single_resi_keeps_colon_suffixed_tokens_intact(self):
        # ParamChem names ligands by source (e.g. 'pubchem:'); the token
        # is passed through verbatim, never sanitized.
        assert _find_resi_token(_single_resi_str("pubchem:")) == "pubchem:"

    def test_resi_line_deeper_in_the_file_is_found(self):
        # re.MULTILINE anchors at every line start, not just the first.
        text = "* comments first\n\n" + _single_resi_str("LIG")
        assert _find_resi_token(text) == "LIG"


class TestFindResiTokenRefusals:
    """DN-005: silent-first-match became a loud, structured refusal."""

    def test_two_resi_records_are_refused_not_silently_first_matched(self):
        with pytest.raises(ParameterizationError) as exc_info:
            _find_resi_token(_two_resi_str("MOL1", "MOL2"))

        # The message must name BOTH tokens so the user can see what the
        # file actually holds, not just that it is ambiguous.
        message = str(exc_info.value)
        assert "MOL1" in message
        assert "MOL2" in message

    def test_two_resi_refusal_is_structured_expected_found(self):
        with pytest.raises(ParameterizationError) as exc_info:
            _find_resi_token(_two_resi_str("MOL1", "MOL2"))

        assert exc_info.value.expected == "exactly one 'RESI <token>' record"
        assert exc_info.value.found == "2 records: MOL1, MOL2"

    def test_three_resi_records_are_refused_with_all_tokens_named(self):
        with pytest.raises(ParameterizationError) as exc_info:
            _find_resi_token(
                _two_resi_str("AAA", "BBB")
                + "\n"
                + _single_resi_str("CCC")
            )

        message = str(exc_info.value)
        for token in ("AAA", "BBB", "CCC"):
            assert token in message
        assert exc_info.value.found == "3 records: AAA, BBB, CCC"

    def test_missing_resi_still_raises_the_original_error(self):
        # The pre-DN-005 missing-RESI refusal is unchanged, not widened
        # or narrowed by the multi-RESI branch.
        with pytest.raises(
            ParameterizationError,
            match="Could not find a 'RESI <token>' line",
        ):
            _find_resi_token("* no resi here\n\nEND\n")


class TestBuildParamchemStreamGate:
    """The CHARMM-GUI bridge fails fast on a multi-RESI .rtf input too."""

    def test_build_paramchem_stream_refuses_multi_resi_rtf(self, tmp_path):
        rtf = tmp_path / "ligand.rtf"
        prm = tmp_path / "ligand.prm"
        rtf.write_text(_two_resi_str("LIG1", "LIG2"))
        prm.write_text("read param card flex append\n\nBONDS\n\nEND\n")

        with pytest.raises(ParameterizationError, match="more than one molecule"):
            build_paramchem_stream(rtf, prm)

    def test_build_paramchem_stream_accepts_single_resi_rtf(self, tmp_path):
        rtf = tmp_path / "ligand.rtf"
        prm = tmp_path / "ligand.prm"
        rtf.write_text(_single_resi_str("JZ4"))
        prm.write_text("BONDS\n\nEND\n")

        stream = build_paramchem_stream(rtf, prm)
        assert "RESI JZ4" in stream
        assert "read param card flex append" in stream
