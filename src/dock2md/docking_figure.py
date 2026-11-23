"""
docking_figure.py

PNG rendering for `validate-docking` (DD-097/DD-118): the crystal
("REF") ligand overlaid on a docked pose, inside the receptor's
binding-pocket context -- the QC figure a manual PyMOL or Discovery
Studio session would otherwise be needed to build by hand from
`complex_all_poses.pdb`.

DD-118: figure generation is BEST-EFFORT and on by default -- `--no-
figure` opts out entirely, but there is no way to make a missing PyMOL
a hard error. If PyMOL isn't installed, `is_pymol_available()` reports
that (a plain bool, never raises) and the caller skips rendering with
an informational log line, never a crash -- a rendered figure is a
convenience output, not something that should block the scientific
result (the RMSD numbers/reports) a user actually needs. Every other
`validate-docking` output (`docking_results.sdf`,
`complex_all_poses.pdb`, the RMSD reports) has never depended on PyMOL
either way.

Backed by PyMOL (the `pymol-open-source` PyPI wheel, `pip install
"dock2md[figure]"`), via the `pymol2` instance-based API rather than
the classic `pymol.finish_launching()` global-singleton entry point --
the instance API can be constructed and torn down per call without
touching global interpreter state, which matters here since this
function may run inside a process that renders more than once (e.g.
the top-scored AND best-RMSD figures in the same run) or alongside
other PyMOL-using code.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import tempfile
from dataclasses import replace
from pathlib import Path

from .models import Ligand, Protein
from .writer import PDBWriter, resolve_ligand_chain_id

# DD-118: publication-grade raster output -- 3000x2250 px at 300 dpi is
# a real 10x7.5 inch figure at 300 dpi (the resolution most journals'
# author guidelines require for combined color+line figures), not just
# a screen-preview size.
_FIGURE_WIDTH_PX = 3000
_FIGURE_HEIGHT_PX = 2250
_FIGURE_DPI = 300


def is_pymol_available() -> bool:
    """
    Non-raising check -- DD-118's best-effort figure generation uses
    this to decide whether to attempt rendering at all, logging an
    informational skip rather than failing the run when it's `False`.
    """

    try:
        import pymol2  # noqa: F401
    except ImportError:
        return False
    return True


def render_pose_overlay_figure(
    protein: Protein,
    native_ligand: Ligand,
    top_pose_ligand: Ligand,
    top_pose_number: int,
    path: Path,
) -> Path:
    """
    Render `path` (a PNG): receptor pocket residues as thin lines, the
    crystal ligand as yellow sticks, the docked pose (`top_pose_number`
    identifies which one, for the residue name/label only -- despite
    the parameter name this is used for both the top-scored AND the
    best-RMSD figure) as cyan sticks, superimposed. Caller must check
    `is_pymol_available()` first -- this raises `ImportError` (NOT
    caught here) if PyMOL genuinely isn't importable, since DD-118's
    best-effort/no-crash contract is enforced by the CALLER choosing
    not to call this at all, not by this function silently no-op-ing.
    """

    import pymol2

    reference_chain_id = resolve_ligand_chain_id(protein.chain_ids)
    pose_chain_id = resolve_ligand_chain_id((*protein.chain_ids, reference_chain_id))
    pose_residue_name = f"P{top_pose_number:02d}"

    writer = PDBWriter()
    writer.add_original_protein(protein)

    ref_atoms = [
        replace(atom, residue_name="REF", residue_index=1)
        for atom in native_ligand.atoms
    ]
    writer.add_ligand(replace(native_ligand, atoms=ref_atoms), chain_id=reference_chain_id)

    pose_atoms = [
        replace(atom, residue_name=pose_residue_name, residue_index=2)
        for atom in top_pose_ligand.atoms
    ]
    writer.add_ligand(replace(top_pose_ligand, atoms=pose_atoms), chain_id=pose_chain_id)

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(prefix="dock2md_figure_") as tmp:
        complex_path = Path(tmp) / "reference_vs_top_pose.pdb"
        writer.write(complex_path, overwrite=True)

        session = pymol2.PyMOL()
        session.start()
        try:
            cmd = session.cmd
            cmd.load(str(complex_path), "complex")
            cmd.bg_color("white")
            cmd.hide("everything")

            cmd.select("receptor", "complex and polymer")
            cmd.select("crystal_lig", f"complex and chain {reference_chain_id} and resn REF")
            cmd.select("pose_lig", f"complex and chain {pose_chain_id} and resn {pose_residue_name}")

            cmd.dss("receptor")
            cmd.show("cartoon", "receptor")
            cmd.set("cartoon_transparency", 0.5)
            cmd.color("gray70", "receptor")

            cmd.select("pocket", "byres (receptor within 4.5 of (crystal_lig or pose_lig))")
            cmd.show("lines", "pocket")
            cmd.color("gray40", "pocket and elem C")

            #
            # By-element coloring on non-carbon atoms only (what
            # `util.cnc` does globally) -- done manually rather than via
            # `cmd.util.cnc`, since that helper defaults to the global
            # `pymol.cmd` singleton and raises "Missing PyMOL instance"
            # against a `pymol2.PyMOL()` instance's own `cmd`.
            #
            cmd.show("sticks", "crystal_lig")
            cmd.color("yellow", "crystal_lig and elem C")
            cmd.show("sticks", "pose_lig")
            cmd.color("cyan", "pose_lig and elem C")
            ligands_sel = "crystal_lig or pose_lig"
            cmd.color("red", f"({ligands_sel}) and elem O")
            cmd.color("blue", f"({ligands_sel}) and elem N")
            cmd.color("orange", f"({ligands_sel}) and elem S")
            cmd.color("tv_orange", f"({ligands_sel}) and elem P")
            cmd.color("white", f"({ligands_sel}) and elem H")

            cmd.orient("crystal_lig or pose_lig")
            cmd.zoom("crystal_lig or pose_lig", buffer=8)

            cmd.set("ray_opaque_background", 1)
            #
            # DD-118 follow-up: real user report -- a large receptor at
            # the default `cartoon_transparency=0.5` (needed so the
            # ligand stays visible even where a helix/strand passes in
            # front of it, confirmed by directly comparing against an
            # opaque cartoon, which visibly occludes ligand atoms in a
            # tightly-packed pocket) took ~2 minutes PER FIGURE to ray-
            # trace with no progress output at all -- looked identical
            # to a hang. Measured directly, not guessed: `antialias=1`
            # (down from 2) cuts ray-trace time roughly 3x with no
            # visible quality loss at this resolution (side-by-side
            # comparison), and `ray_shadows=0` cuts it further (~30%)
            # -- cast shadows add nothing scientifically informative to
            # a binding-pocket figure. Transparency and resolution
            # themselves are UNCHANGED -- those are real, deliberate
            # quality choices (DD-118), not the actual bottleneck.
            #
            cmd.set("antialias", 1)
            cmd.set("ray_shadows", 0)
            cmd.png(
                str(path), width=_FIGURE_WIDTH_PX, height=_FIGURE_HEIGHT_PX,
                dpi=_FIGURE_DPI, ray=1,
            )
        finally:
            session.stop()

    return path
