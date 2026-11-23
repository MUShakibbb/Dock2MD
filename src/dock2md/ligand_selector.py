"""
The one grammar of a qualified ligand selector (DD-295).

`CHAIN:RESNAME:RESNUM` (e.g. `A:SB2:800`) or the chainless
`RESNAME:RESNUM` (e.g. `SB2:800`) names one residue; a token with no colon
at all (`SB2`) is a bare residue name and never reaches this module.

DD-109 gave users one qualified-selector syntax, and two parsers had grown
to read it (`receptor_ligand_extraction` for `docking.box.autobox_receptor_
ligand`, `ligand_chemistry_restoration` for `ligand.resname`). They did not
agree -- the second silently accepted `A:1:x:y` as `A:1` -- and neither was
called when a configuration was read, so `validate-config` certified a
selector that was guaranteed to fail at run time. This module is stdlib-only
on purpose: both of those modules and the YAML loader can import it without
dragging `docking_runner` into a leaf, which is why the second parser was
never simply imported from the first.

It raises `LigandSelectorSyntaxError`, a plain `ValueError`; each caller
re-raises it as the error class its own layer uses.
"""

from __future__ import annotations

from typing import Optional

_EXPECTED = "'CHAIN:RESNAME:RESNUM' (e.g. 'A:E20:604') or 'RESNAME:RESNUM' (e.g. 'E20:604')"


class LigandSelectorSyntaxError(ValueError):
    """The token is not a well-formed qualified ligand selector."""


def parse_qualified_ligand_selector(token: str) -> tuple[Optional[str], str, int]:
    """
    Parse a token that contains a colon into `(chain, resname, resnum)`;
    `chain` is `None` for the chainless form.
    """

    text = token.strip()
    parts = text.split(":")
    if len(parts) == 3:
        chain: Optional[str] = parts[0].strip() or None
        resname, resnum_text = parts[1].strip(), parts[2].strip()
    elif len(parts) == 2:
        chain = None
        resname, resnum_text = parts[0].strip(), parts[1].strip()
    else:
        raise LigandSelectorSyntaxError(
            f"'{token}' is malformed -- expected {_EXPECTED}; got {len(parts)} "
            "colon-separated parts."
        )
    if not resname:
        raise LigandSelectorSyntaxError(f"'{token}': residue name cannot be empty.")
    try:
        resnum = int(resnum_text)
    except ValueError:
        hint = ""
        if len(parts) == 2 and len(resname) == 1:
            # `A:SB2` is read as RESNAME 'A', RESNUM 'SB2'. A one-letter
            # first part is almost always a chain the user forgot to
            # complete -- say so, since the bare "not an integer" message
            # points at the wrong half of the token.
            hint = (
                f" '{resname}:{resnum_text}' was read as RESNAME:RESNUM; if '{resname}' is "
                f"a chain, write all three parts, e.g. '{resname}:{resnum_text}:<residue number>'."
            )
        raise LigandSelectorSyntaxError(
            f"'{token}': residue number '{resnum_text}' is not an integer. Expected {_EXPECTED}.{hint}"
        ) from None
    return chain, resname, resnum
