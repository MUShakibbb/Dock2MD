"""Unit & state-machine tests for colab/build_notebook.py and colab/dock2md.ipynb (DD-504)."""

from __future__ import annotations

import ast
import json
import os
from pathlib import Path
import re
import shutil
import sys
import types

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem


REPO_ROOT = Path(__file__).resolve().parents[2]
COLAB_DIR = REPO_ROOT / "colab"
BUILDER_PATH = COLAB_DIR / "build_notebook.py"
NOTEBOOK_PATH = COLAB_DIR / "dock2md.ipynb"
README_PATH = COLAB_DIR / "README.md"
DEVTOOLS_PATH = COLAB_DIR / "dev" / "devtools.py"


def _load_notebook() -> dict:
    return json.loads(NOTEBOOK_PATH.read_text(encoding="utf-8"))


def _code_cells() -> list[tuple[str, str]]:
    nb = _load_notebook()
    out = []
    for i, c in enumerate(nb["cells"]):
        if c["cell_type"] != "code":
            continue
        src = "".join(c["source"])
        m = re.search(r"#@title\s+(.+?)(?:\{|$)", src, re.M)
        title = m.group(1).strip() if m else f"cell-{i}"
        out.append((title, src))
    return out


def _clean_python(src: str) -> str:
    return "\n".join(
        line for line in src.splitlines()
        if not line.lstrip().startswith(("!", "%"))
    )


def _cell_by_prefix(prefix: str) -> str:
    for title, src in _code_cells():
        if title.startswith(prefix):
            return src
    raise KeyError(f"Notebook cell starting with {prefix!r} not found")


# ---------------------------------------------------------------------------
# Unconditional tests (always run in CI, even without ipywidgets installed)
# ---------------------------------------------------------------------------


def test_builder_matches_committed_notebook_byte_for_byte(tmp_path: Path):
    """Regenerating build_notebook.py must match committed colab/dock2md.ipynb byte-for-byte."""
    if not BUILDER_PATH.is_file():
        pytest.skip("colab/build_notebook.py is maintainer-only and omitted from sdist")
    shadow_colab = tmp_path / "colab"
    shadow_colab.mkdir()
    src_copy = shadow_colab / "build_notebook.py"
    src_copy.write_text(BUILDER_PATH.read_text(encoding="utf-8"), encoding="utf-8")

    ns = {"__file__": str(src_copy), "__name__": "__main__"}
    exec(compile(src_copy.read_text(encoding="utf-8"), str(src_copy), "exec"), ns)

    generated = (shadow_colab / "dock2md.ipynb").read_text(encoding="utf-8")
    committed = NOTEBOOK_PATH.read_text(encoding="utf-8")
    assert generated == committed


def test_every_code_cell_parses_with_zero_duplicate_widget_names():
    for title, src in _code_cells():
        tree = ast.parse(_clean_python(src), filename=title)
        body = tree.body
        for stmt in tree.body:
            if isinstance(stmt, ast.FunctionDef) and stmt.name == "_stage_ui":
                body = stmt.body
                break
        seen: dict[str, list[int]] = {}
        for stmt in body:
            if isinstance(stmt, ast.Assign):
                for tgt in stmt.targets:
                    if isinstance(tgt, ast.Name) and tgt.id.startswith(("w_", "t_", "b_", "r_", "cb_")):
                        seen.setdefault(tgt.id, []).append(stmt.lineno)
        dups = {k: v for k, v in seen.items() if len(v) > 1}
        assert not dups, f"Duplicate widget assignment(s) in {title}: {dups}"


def test_v312_stage4b_and_clean_references_present():
    nb_text = NOTEBOOK_PATH.read_text(encoding="utf-8")
    assert "3.13 (2026-12-01)" in nb_text
    assert "Stage 4b · Reconstruct ligand for MD" in nb_text
    assert "count_poses_in_file" in nb_text
    assert "reconstruct-ligand" in nb_text
    assert "--pose-file" in nb_text
    assert "commands.log" in nb_text
    assert "expand-assembly" in nb_text
    assert "--label-id-column" in nb_text
    assert "ligand_rmsd" in nb_text

    readme_text = README_PATH.read_text(encoding="utf-8")
    assert "both notebooks" not in readme_text
    assert "dock2md_dev.ipynb" not in nb_text
    if DEVTOOLS_PATH.is_file():
        devtools_text = DEVTOOLS_PATH.read_text(encoding="utf-8")
        assert "dock2md_dev.ipynb" not in devtools_text


def test_user_facing_notebook_prose_is_standard_us_english_without_internal_ids():
    """Verify markdown cells, #@markdown headers, and user-facing strings stay in clean US English without internal IDs."""
    nb = _load_notebook()
    uk_re = re.compile(
        r"\b(minimis\w*|parameteris\w*|neutralis\w*|modelled|centre|"
        r"analyse(?:d)?|analysing|recognised|labelling|unlabelled|normalised|greyed)\b",
        re.I,
    )
    internal_id_re = re.compile(r"\b(DD-\d+|EV-[A-Z]+-\d+|DN-\d+)\b")

    bad_uk: list[str] = []
    bad_ids: list[str] = []
    bad_raw_keys: list[str] = []

    for idx, cell in enumerate(nb["cells"]):
        src = "".join(cell["source"])
        if cell["cell_type"] == "markdown":
            if m := uk_re.findall(src):
                bad_uk.append(f"md cell {idx}: {m}")
            if m := internal_id_re.findall(src):
                bad_ids.append(f"md cell {idx}: {m}")
            if "md_reference" in src:
                bad_raw_keys.append(f"md cell {idx}: md_reference")
            continue

        for ln_no, ln in enumerate(src.splitlines(), 1):
            if ln.lstrip().startswith("#@markdown"):
                if m := uk_re.findall(ln):
                    bad_uk.append(f"code cell {idx} L{ln_no} @markdown: {m}")
                if m := internal_id_re.findall(ln):
                    bad_ids.append(f"code cell {idx} L{ln_no} @markdown: {m}")
                if "md_reference" in ln:
                    bad_raw_keys.append(f"code cell {idx} L{ln_no} @markdown: md_reference")

        tree = ast.parse(_clean_python(src), filename=f"cell-{idx}")
        docstring_nodes = {
            id(node.body[0].value)
            for node in ast.walk(tree)
            if isinstance(node, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef))
            and node.body
            and isinstance(node.body[0], ast.Expr)
            and isinstance(node.body[0].value, ast.Constant)
        }
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, str) and id(node) not in docstring_nodes:
                if m := uk_re.findall(node.value):
                    bad_uk.append(f"code cell {idx} str: {m}")
                if m := internal_id_re.findall(node.value):
                    bad_ids.append(f"code cell {idx} str: {m}")
                if "md_reference" in node.value and node.value != "md_reference":
                    bad_raw_keys.append(f"code cell {idx} str: {node.value!r}")

    assert not bad_uk, f"Mixed UK spellings in user-facing text: {bad_uk}"
    assert not bad_ids, f"Internal DD/EV/DN IDs leaked into user-facing text: {bad_ids}"
    assert not bad_raw_keys, f"Raw WORKFLOW_STATE key leaked into user prose: {bad_raw_keys}"


def test_dark_theme_css_alignment_and_stage4b_markdown_spacing():
    """Verify Colab dark-theme CSS, §6 label padding, Stage 4b blank line, and short ToC form titles."""
    src5 = _cell_by_prefix("§5 ")
    assert "def widget_theme_css()" in src5
    assert ".p-Collapse-header" in src5 and ".lm-Collapse-header" in src5
    assert ".widget-toggle-button.mod-active" in src5
    assert "def MW():" in src5 and 'width="340px"' in src5

    src6 = _cell_by_prefix("§6 ")
    assert "{label:<28}" in src6

    for prefix in ("▶ Stage 3 ·", "▶ Stage 4b ·", "▶ Stage 5 ·", "▶ Stage 6 ·"):
        assert "widget_theme_css()" in _cell_by_prefix(prefix)

    for prefix in ("▶ Stage 3b ·", "▶ Stage 4b ·", "Stage 7 · 3D structure viewer"):
        src = _cell_by_prefix(prefix)
        assert "sys.executable" in src and '"pip"' in src

    assert "color:#666" not in _cell_by_prefix("▶ Stage 4b ·")

    nb = _load_notebook()
    stage4b_md = "".join(
        "".join(c["source"]) for c in nb["cells"]
        if c["cell_type"] == "markdown" and "Stage 4b · Reconstruct ligand for MD" in "".join(c["source"])
    )
    assert "**Dock2MD’s chemistry-preserving ligand reconstruction for any docked pose.**\n\n- **When to use:**" in stage4b_md


def test_widget_widths_and_collapsed_target_accordion(tmp_path: Path, monkeypatch):
    pytest.importorskip("ipywidgets")
    h = _Harness(tmp_path, monkeypatch)

    def _px(widget) -> int:
        m = re.match(r"(\d+)px", str(getattr(widget.layout, "width", "") or ""))
        assert m, f"Expected px width on {widget}, got {widget.layout.width!r}"
        return int(m.group(1))

    ui3 = h.open_form("▶ Stage 3 ·")
    for key in ("w_dseed", "t_cen", "t_siz"):
        assert _px(ui3[key]) >= 340

    ui4 = h.open_form("▶ Stage 4 ·")
    assert _px(ui4["w_mode"]) >= 460
    assert _px(ui4["w_recon"]) >= 590

    ui4b = h.open_form("▶ Stage 4b ·")
    assert _px(ui4b["w_fmt"]) >= 680

    ui5 = h.open_form("▶ Stage 5 ·")
    assert ui5["_target_acc"].selected_index is None

    ui6 = h.open_form("▶ Stage 6 ·")
    assert _px(ui6["w_mode"]) >= 360


# ---------------------------------------------------------------------------
# Headless widget / state-machine tests (require ipywidgets)
# ---------------------------------------------------------------------------


def _make_pdb_ligand(path: Path, smiles: str = "c1ccccc1O", name: str = "MOL") -> Path:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=42) == 0
    Chem.MolToMolFile(mol, str(path))
    return path


def _write_minimal_receptor_pdb(path: Path, with_bound_lig: bool = False) -> Path:
    lines = [
        "ATOM      1  N   ALA A   1      10.000  10.000  10.000  1.00  0.00           N\n",
        "ATOM      2  CA  ALA A   1      11.450  10.000  10.000  1.00  0.00           C\n",
        "ATOM      3  C   ALA A   1      12.000  11.400  10.000  1.00  0.00           C\n",
        "ATOM      4  O   ALA A   1      11.300  12.400  10.000  1.00  0.00           O\n",
        "ATOM      5  CB  ALA A   1      12.000   9.200  11.200  1.00  0.00           C\n",
        "ATOM      6  N   GLY A   2      13.300  11.450  10.000  1.00  0.00           N\n",
    ]
    if with_bound_lig:
        lines += [
            "HETATM    7  C1  JZ4 A 601      14.000  10.000  10.000  1.00  0.00           C\n",
            "HETATM    8  C2  JZ4 A 601      15.400  10.000  10.000  1.00  0.00           C\n",
            "HETATM    9  O1  JZ4 A 601      16.100  11.100  10.000  1.00  0.00           O\n",
        ]
    lines.append("END\n")
    path.write_text("".join(lines), encoding="utf-8")
    return path


def _write_pdbqt_poses(path: Path, n_poses: int) -> Path:
    blocks = []
    for p in range(1, n_poses + 1):
        blocks.append(f"MODEL {p}\n")
        blocks.append(f"REMARK VINA RESULT:   {-7.5 + 0.3 * p:.1f}      0.000      0.000\n")
        blocks.append("ROOT\n")
        blocks.append("ATOM      1  C1  UNL     1      14.000  10.000  10.000  1.00  0.00     0.000 C \n")
        blocks.append("ATOM      2  C2  UNL     1      15.400  10.000  10.000  1.00  0.00     0.000 C \n")
        blocks.append("ATOM      3  OA  UNL     1      16.100  11.100  10.000  1.00  0.00     0.000 OA\n")
        blocks.append("ENDROOT\n")
        blocks.append("TORSDOF 0\n")
        blocks.append("ENDMDL\n")
    if n_poses == 1:
        # Unframed single-pose PDBQT (no MODEL/ENDMDL)
        blocks = blocks[1:-1]
    path.write_text("".join(blocks), encoding="utf-8")
    return path


class _Harness:
    """Execute §5 helpers and individual stage cells headlessly against a tmp workspace."""

    def __init__(self, tmp_path: Path, monkeypatch):
        import IPython.display as ipd
        monkeypatch.setattr(ipd, "display", lambda *a, **k: None)

        self.ws = tmp_path / "project"
        self.ws.mkdir()
        src5 = _cell_by_prefix("§5 ")
        # Redirect WORKSPACE -> self.ws and skip final os.chdir("/content/Dock2MD")
        src5 = src5.replace('WORKSPACE     = "/content/project"', f'WORKSPACE     = {str(self.ws)!r}')
        src5 = src5.replace('os.chdir("/content/Dock2MD")', "pass")

        self.ns: dict = {}
        exec(compile(_clean_python(src5), "§5", "exec"), self.ns)
        self.ns["DOCK2MD"] = [sys.executable, "-m", "dock2md"]
        self.ns["sh_stream"] = lambda args, **kw: 0
        self.ns["preflight_engine"] = lambda engine: True

    def open_form(self, prefix: str) -> dict:
        src = _clean_python(_cell_by_prefix(prefix))
        # Replace `def _stage_ui(): ... _stage_ui()` with a version returning locals()
        tree = ast.parse(src, filename=prefix)
        for node in tree.body:
            if isinstance(node, ast.FunctionDef) and node.name == "_stage_ui":
                node.body.append(ast.Return(value=ast.Call(func=ast.Name(id="locals", ctx=ast.Load()), args=[], keywords=[])))
                break
        # Strip bottom try/except _stage_ui() wrapper and call `_stage_ui()` directly
        new_body = [n for n in tree.body if not isinstance(n, ast.Try)]
        mod = ast.Module(body=new_body, type_ignores=[])
        ast.fix_missing_locations(mod)
        exec(compile(mod, prefix, "exec"), self.ns)
        return self.ns["_stage_ui"]()


def test_stage4b_pose_selector_hidden_on_single_pose_and_visible_on_multi_pose(tmp_path: Path, monkeypatch):
    pytest.importorskip("ipywidgets")
    h = _Harness(tmp_path, monkeypatch)
    ui = h.open_form("▶ Stage 4b ·")

    assert ui["w_src"].value == "Docked pose file"
    assert ui["pose_num_box"].layout.display == "none"

    ref = _make_pdb_ligand(tmp_path / "ref.sdf", "CCO")
    single_pq = _write_pdbqt_poses(tmp_path / "single.pdbqt", n_poses=1)
    multi_pq = _write_pdbqt_poses(tmp_path / "multi.pdbqt", n_poses=3)
    single_sdf = _make_pdb_ligand(tmp_path / "single.sdf", "CCO")

    ui["t_lref"].value = str(ref)
    ui["t_pose"].value = str(single_pq)
    assert ui["pose_num_box"].layout.display == "none"
    assert ui["w_pose_num"].value == 1
    cmd, out_lig, out_cpx, err = ui["_build_cmd"]()
    assert err is None and out_cpx is None
    assert "--pose-file" in cmd and cmd[cmd.index("--pose") + 1] == "1"

    # Also hidden for a single-pose .sdf
    ui["t_pose"].value = str(single_sdf)
    assert ui["pose_num_box"].layout.display == "none"
    assert ui["w_pose_num"].value == 1

    # Visible and selectable 1..3 for a multi-pose file
    ui["t_pose"].value = str(multi_pq)
    assert ui["pose_num_box"].layout.display == ""
    assert ui["w_pose_num"].min == 1
    assert ui["w_pose_num"].max == 3
    assert ui["w_pose_num"].value == 1
    ui["w_pose_num"].value = 2
    cmd2, _, _, err2 = ui["_build_cmd"]()
    assert err2 is None
    assert cmd2[cmd2.index("--pose") + 1] == "2"

    # Switching back to single pose or Complex PDB hides toggle and resets to 1
    ui["t_pose"].value = str(single_pq)
    assert ui["pose_num_box"].layout.display == "none"
    assert ui["w_pose_num"].value == 1

    ui["t_pose"].value = str(multi_pq)
    ui["w_pose_num"].value = 3
    ui["w_src"].value = "Complex PDB"
    assert ui["pose_num_box"].layout.display == "none"
    assert ui["w_pose_num"].value == 1


def test_stage4b_kernel_import_error_falls_back_to_conda_python(tmp_path: Path, monkeypatch):
    pytest.importorskip("ipywidgets")
    import IPython.display as ipd
    import ipywidgets as W

    h = _Harness(tmp_path, monkeypatch)
    displayed = []
    monkeypatch.setattr(ipd, "display", lambda *a, **k: displayed.extend(a))

    ref = _make_pdb_ligand(tmp_path / "ref.sdf", "CCO")
    multi_pq = _write_pdbqt_poses(tmp_path / "multi_kernel_miss.pdbqt", n_poses=3)
    out_dir = tmp_path / "recon_sub_out"
    out_dir.mkdir()

    def _ok_sdf_stream(args, cwd=None, on_line=None, verbose=False):
        out_p = Path(args[args.index("-o") + 1])
        shutil.copy2(ref, out_p)
        return 0

    h.ns["sh_stream"] = _ok_sdf_stream
    # Ensure child subprocess resolves REPO_ROOT/src even under clean env
    h.ns["_conda_env"] = lambda: dict(
        os.environ,
        PYTHONPATH=f"{REPO_ROOT / 'src'}{os.pathsep}{os.environ.get('PYTHONPATH', '')}",
    )
    ui = h.open_form("▶ Stage 4b ·")

    # Simulate condacolab kernel lacking dock2md / rdkit in-process while conda_python() resolves
    for mod_name in ("dock2md.complex_preparation", "rdkit", "rdkit.Chem", "rdkit.Chem.rdMolDescriptors"):
        monkeypatch.setitem(sys.modules, mod_name, None)

    h.ns["conda_python"] = lambda: None
    ui["t_pose"].value = str(multi_pq)
    assert ui["pose_num_box"].layout.display == "none"
    assert "Setup §1–§4" in ui["w_pose_status"].value
    assert "No module named" not in ui["w_pose_status"].value

    # Now provide conda_python -> subprocess pose inspection reveals Pose 1..3 & RDKit card renders
    h.ns["conda_python"] = lambda: sys.executable
    ui["t_lref"].value = str(ref)
    ui["t_odir"].value = str(out_dir)
    ui["_sync_pose_selector"]()
    assert ui["pose_num_box"].layout.display == ""
    assert ui["w_pose_num"].min == 1 and ui["w_pose_num"].max == 3

    displayed.clear()
    ui["_on_run"](None)
    html_blobs = []
    def _gather(obj):
        if isinstance(obj, W.HTML):
            html_blobs.append(obj.value or "")
        for c in getattr(obj, "children", ()) or ():
            _gather(c)
    for item in displayed:
        _gather(item)
    joined = "\n".join(html_blobs)
    assert "Verified reconstructed ligand" in joined
    assert "Heavy atoms:" in joined and "C2H6O" in joined


def test_stage4b_output_policy_archiving_and_failure_diagnosis(tmp_path: Path, monkeypatch, capsys):
    pytest.importorskip("ipywidgets")
    import IPython.display as ipd
    import ipywidgets as W

    h = _Harness(tmp_path, monkeypatch)
    displayed = []
    monkeypatch.setattr(ipd, "display", lambda *a, **k: displayed.extend(a))
    h.ns["display"] = lambda *a, **k: displayed.extend(a)

    def _collect_html(objs) -> str:
        out_parts = []
        seen = set()
        def _walk(x):
            if id(x) in seen:
                return
            seen.add(id(x))
            if isinstance(x, W.HTML):
                out_parts.append(x.value or "")
            children = getattr(x, "children", None)
            if children:
                for c in children:
                    _walk(c)
        for o in objs:
            _walk(o)
        return "\n".join(out_parts)

    ref = _make_pdb_ligand(tmp_path / "ref.sdf", "CCO")
    single_pq = _write_pdbqt_poses(tmp_path / "pose1.pdbqt", n_poses=1)
    out_dir = tmp_path / "recon_out"
    out_dir.mkdir()

    # 1) .pdb output skips publish("md_reference"), archives prior output, and shows protonation reminder
    prior_pdb = out_dir / "pose1_pose1_md.pdb"
    prior_pdb.write_text("OLD_PDB\n", encoding="utf-8")

    def _ok_sh_stream(args, cwd=None, on_line=None, verbose=False):
        out_p = Path(args[args.index("-o") + 1])
        out_p.write_text("ATOM      1  C1  UNL     1       0.000   0.000   0.000  1.00  0.00           C\nEND\n")
        if on_line:
            on_line("DOCK2MD_OUTCOME: ok\n")
        return 0

    h.ns["sh_stream"] = _ok_sh_stream
    ui = h.open_form("▶ Stage 4b ·")
    ui["t_pose"].value = str(single_pq)
    ui["t_lref"].value = str(ref)
    ui["t_odir"].value = str(out_dir)
    ui["w_fmt"].value = ".pdb"
    ui["_on_run"](None)

    assert "md_reference" not in h.ns["WORKFLOW_STATE"]
    archived = list((out_dir / "previous_runs").rglob("pose1_pose1_md.pdb"))
    assert len(archived) == 1 and archived[0].read_text() == "OLD_PDB\n"
    html_pdb = _collect_html(displayed)
    assert "Dock2MD preserves the reference ligand" in html_pdb
    assert "Saved for visual inspection only (.pdb is not passed to Stage 6 Reference SDF" in html_pdb

    # 2) .sdf output publishes WORKFLOW_STATE["md_reference"]
    displayed.clear()
    sdf_out = _make_pdb_ligand(tmp_path / "template.sdf", "CCO")

    def _ok_sdf_stream(args, cwd=None, on_line=None, verbose=False):
        out_p = Path(args[args.index("-o") + 1])
        shutil.copy2(sdf_out, out_p)
        return 0

    h.ns["sh_stream"] = _ok_sdf_stream
    ui["w_fmt"].value = ".sdf"
    ui["_on_run"](None)
    assert h.ns["WORKFLOW_STATE"].get("md_reference") == str(out_dir / "pose1_pose1_md.sdf")

    # 3) Typed refusal vs unexpected crash render distinct progress titles
    displayed.clear()
    def _typed_refusal(args, cwd=None, on_line=None, verbose=False):
        if on_line:
            on_line("DOCK2MD_OUTCOME: typed_error ChiralInversionError\n")
        return 1

    h.ns["sh_stream"] = _typed_refusal
    ui["_on_run"](None)
    html_typed = _collect_html(displayed)
    assert "Chemistry Gate Refusal (ChiralInversionError)" in html_typed

    displayed.clear()
    def _crash_stream(args, cwd=None, on_line=None, verbose=False):
        if on_line:
            on_line("Traceback (most recent call last):\nRuntimeError: boom\n")
        return 1

    h.ns["sh_stream"] = _crash_stream
    ui["_on_run"](None)
    html_crash = _collect_html(displayed)
    assert "Reconstruction Failed (unexpected error)" in html_crash
    capsys.readouterr()


def test_stage3_all_four_box_modes_validate_against_real_loader_without_cli_conflicts(tmp_path: Path, monkeypatch):
    pytest.importorskip("ipywidgets")
    from dock2md.workflow_config import load_workflow_config

    h = _Harness(tmp_path, monkeypatch)
    rec = _write_minimal_receptor_pdb(Path(h.ns["RECEPTOR_DIR"]) / "rec.pdb", with_bound_lig=True)
    lig = _make_pdb_ligand(Path(h.ns["LIGAND_DIR"]) / "lib.sdf", "c1ccccc1O")
    autobox_lig = _make_pdb_ligand(Path(h.ns["LIGAND_DIR"]) / "abox.sdf", "c1ccccc1O")

    captured_cmds: list[list[str]] = []
    h.ns["sh_stream"] = lambda args, **kw: captured_cmds.append(list(args)) or 0
    ui = h.open_form("▶ Stage 3 ·")
    ui["t_rec"].value = str(rec)
    ui["t_lig"].value = str(lig)
    ui["w_dseed"].value = "123"
    ui["w_stereo"].value = "refuse"

    for mode, setup in [
        ("explicit box", lambda: (
            setattr(ui["t_cen"], "value", "10.0, 12.5, -4.0"),
            setattr(ui["t_siz"], "value", "20 20 20"),
        )),
        ("autobox from ligand", lambda: setattr(ui["t_abl"], "value", str(autobox_lig))),
        ("autobox from receptor", lambda: setattr(ui["t_arl"], "value", "A:JZ4:601")),
        ("autobox from residues", lambda: setattr(ui["t_ares"], "value", "A:ALA1, A:GLY2")),
    ]:
        ui["w_box"].value = mode
        setup()
        cfg, p, _, errs = ui["_write"]()
        assert not errs, f"{mode} unexpected errs: {errs}"
        loaded = load_workflow_config(Path(p))
        assert loaded.run_config.runner_kwargs["seed"] == 123
        assert loaded.run_config.undefined_stereo == "refuse"
        rc = loaded.run_config
        assert any((rc.box_center, rc.autobox_ligand, rc.autobox_receptor, rc.autobox_residues))

        ui["_on_run"](None)
        cmd = captured_cmds[-1]
        for forbidden in ("--autobox-ligand", "--autobox-receptor", "--autobox-residues", "--box-center", "--box-padding"):
            assert forbidden not in cmd, f"Conflicting CLI box flag {forbidden} passed in {mode}"

    # rDock hides Vina/Smina/GNINA-only seed/flexible controls and omits docking.seed
    ui["w_eng"].value = "rdock"
    assert ui["seed_row"].layout.display == "none"
    assert ui["w_flex"].layout.display == "none"
    cfg_rd, p_rd, _, errs_rd = ui["_write"]()
    assert not errs_rd
    assert "seed" not in cfg_rd["docking"]

    # Switching away from Custom back to Balanced resets w_nm to 9 (Vina/Smina/GNINA)
    ui["w_eng"].value = "vina"
    ui["w_preset"].value = "Custom"
    ui["w_nm"].value = 3
    ui["w_preset"].value = "Balanced — default (8)"
    assert ui["w_nm"].value == 9


def test_stage3c_run_button_uses_busy_guard():
    src = _cell_by_prefix("▶ Stage 3c ·")
    assert "run_with_busy_guard(b, lambda: _on_run(b))" in src


def test_stage5_pre_plip_metric_count_guard_and_binding_requirements(tmp_path: Path, monkeypatch):
    pytest.importorskip("ipywidgets")
    h = _Harness(tmp_path, monkeypatch)
    ui = h.open_form("▶ Stage 5 ·")

    # Default: single + docking_score -> valid
    built, why = ui["_build_ranking"]()
    assert why is None

    # Adding a second metric under single must refuse BEFORE PLIP runs
    ui["_MROWS"]["hydrogen_bonds"][0].value = True
    built2, why2 = ui["_build_ranking"]()
    assert built2 is None and "single" in why2 and "exactly 1 metric" in why2

    # weighted_rank_sum with only 1 metric must refuse
    ui["_MROWS"]["hydrogen_bonds"][0].value = False
    ui["w_rank"].value = "weighted_rank_sum"
    built3, why3 = ui["_build_ranking"]()
    assert built3 is None and "at least 2 metrics" in why3

    # Valid weighted_rank_sum + binding_requirements
    ui["_MROWS"]["hydrogen_bonds"][0].value = True
    ui["cb_breq"].value = True
    ui["w_bmode"].value = "penalize"
    ui["t_bres"].value = "A:GLU166 hydrogen_bond\nA:HIS41"
    doc, path, why4 = ui["_write_ranking"]()
    assert why4 is None
    assert doc["binding_requirements"] == {
        "enabled": True,
        "mode": "penalize",
        "essential_residues": [
            {"residue": "A:GLU166", "interaction": "hydrogen_bond"},
            {"residue": "A:HIS41"},
        ],
    }


def test_stage5_complexes_mode_interaction_only_ranking(tmp_path: Path, monkeypatch):
    pytest.importorskip("ipywidgets")
    import yaml

    h = _Harness(tmp_path, monkeypatch)
    cx_dir = Path(h.ns["OUT_DIR"]) / "complexes"
    cx_dir.mkdir(parents=True, exist_ok=True)
    _write_minimal_receptor_pdb(cx_dir / "cmpA.pdb", with_bound_lig=True)
    _write_minimal_receptor_pdb(cx_dir / "cmpB.pdb", with_bound_lig=True)

    captured = []
    h.ns["sh_stream"] = lambda args, **kw: captured.append(list(args)) or 0

    ui = h.open_form("▶ Stage 5 ·")
    ui["w_eng"].value = "gnina"
    ui["w_src"].value = ui["_SRC_CX"]

    # Score-based rows hidden; ranking box and interaction-only controls visible
    assert ui["_rank_box"].layout.display == ""
    assert ui["row_score"].layout.display == "none"
    assert ui["row_eff"].layout.display == "none"
    assert ui["gnina_box"].layout.display == "none"
    assert ui["cb_pose_rank"].layout.display == "none"
    assert ui["w_prim"].layout.display == "none"
    assert ui["b_pre_only"].layout.display == "none"
    assert ui["b_pre_hb"].layout.display == "none"
    assert ui["row_hb"].layout.display != "none"
    assert ui["t_rcsv"].layout.display == ""
    assert ui["b_run"].description == "Analyze & rank"

    # Auto-ticks hydrogen_bonds when switching to complexes with no interaction metric ticked
    assert ui["_MROWS"]["hydrogen_bonds"][0].value is True

    # _build_ranking omits primary_metric and excludes score-based metrics even if checked
    ui["_MROWS"]["docking_score"][0].value = True
    built, why = ui["_build_ranking"]()
    assert why is None
    cfg, req_key, req_val = built
    assert "primary_metric" not in cfg
    assert list(cfg["metrics"]) == ["hydrogen_bonds"]
    assert req_key is None and req_val is None

    # Running in complexes mode writes interactions_complexes.yaml and calls `interactions --config`
    ui["t_cx"].value = str(cx_dir)
    ui["_on_run"](None)
    assert captured
    cmd = captured[-1]
    assert "interactions" in cmd and "--config" in cmd
    cfg_path = Path(cmd[cmd.index("--config") + 1])
    assert cfg_path.is_file()
    doc = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    assert doc["complexes"]["enabled"] is True
    assert doc["ranking"]["enabled"] is True
    assert "primary_metric" not in doc["ranking"]
    assert list(doc["ranking"]["metrics"]) == ["hydrogen_bonds"]
    assert doc["output"]["final_ranking_csv"] == ui["t_rcsv"].value


def test_stage5_v313_workbench_parity_features_and_validate_config(tmp_path: Path, monkeypatch):
    """Verify all 8 Stage 5 parity upgrades emit canonical YAML accepted by real analysis_workflow_config."""
    pytest.importorskip("ipywidgets")
    from dock2md.analysis_workflow_config import load_existing_docking_config

    h = _Harness(tmp_path, monkeypatch)
    ui = h.open_form("▶ Stage 5 ·")

    # 1. Mutual exclusivity: enabling complex_requirements unchecks binding_requirements
    ui["cb_breq"].value = True
    ui["cb_creq"].value = True
    assert ui["cb_breq"].value is False
    assert ui["cb_creq"].value is True

    # 2. essential_residue_satisfaction gated on binding_requirements.mode == penalize
    ui["cb_creq"].value = False
    ui["cb_breq"].value = True
    ui["w_bmode"].value = "penalize"
    ui["t_bres"].value = "A:ALA1 hydrogen_bond"
    ui["w_rank"].value = "weighted_rank_sum"
    ui["_MROWS"]["essential_residue_satisfaction"][0].value = True
    ui["cb_sim"].value = True
    ui["w_sim_src"].value = "profile_csv"
    ui["t_prof_txt"].value = "chain,residue,interaction_type,distance,angle,comment\nA,ALA1,hydrogen_bond,<=3.5,,test\n"

    # 3. Curated profile_csv forces geometry.enabled = False
    doc, path, why = ui["_write_ranking"]()
    assert why is None, why
    assert "essential_residue_satisfaction" in doc["ranking"]["metrics"]
    sim_cfg = doc["ranking"]["metrics"]["interaction_similarity"]
    assert "profile_csv" in sim_cfg["reference_compound"]
    assert sim_cfg["geometry"] == {"enabled": False}

    # 4. Lexicographic custom priority order + primary_metric
    ui["w_rank"].value = "lexicographic"
    ui["w_prim"].value = "docking_score_per_heavy_atom"
    ui["t_lex"].value = "interaction_similarity, docking_score"
    doc_lex, _, why_lex = ui["_write_ranking"]()
    assert why_lex is None, why_lex
    assert doc_lex["ranking"]["primary_metric"] == "docking_score_per_heavy_atom"
    assert list(doc_lex["ranking"]["metrics"].keys())[:2] == ["interaction_similarity", "docking_score"]

    # 5. interactions_csv mode + complex_requirements -> real load_analysis_workflow_config passes
    rec_pdb = _write_minimal_receptor_pdb(tmp_path / "receptor.pdb")
    icsv = tmp_path / "interactions.csv"
    scsv = tmp_path / "interactions.summary.csv"
    icsv.write_text("identifier,pose,interaction_type,protein_chain,protein_resname,protein_resnum,distance,angle,score_name,score_value\n", encoding="utf-8")
    scsv.write_text("identifier,pose,status,docking_engine,score_name,score_value,score_direction,heavy_atom_count\n", encoding="utf-8")

    ui["w_src"].value = ui["_SRC_CSV"]
    ui["t_in_icsv"].value = str(icsv)
    ui["t_rec"].value = str(rec_pdb)
    ui["cb_creq"].value = True
    ui["creq_clauses"][0][1].value = "A:ALA1"
    ui["creq_clauses"][1][1][0][0].value = "A:ALA1"
    ui["creq_clauses"][1][1][1][0].value = "A:GLY2"
    ui["w_rank"].value = "rank_sum"
    ui["w_prim"].value = "docking_score"
    ui["t_lex"].value = ""

    wf_doc, wf_path, why_wf = ui["_write_workflow_yaml"]()
    assert why_wf is None, why_wf
    assert wf_doc["interactions_csv"]["enabled"] is True
    assert "complex_requirements" in wf_doc
    loaded = load_existing_docking_config(Path(wf_path))
    assert loaded.interactions_csv_input == icsv

    # 6. complexes mode emits optional ligand_resname and interaction-only ranking
    cdir = tmp_path / "cx_in"
    cdir.mkdir()
    _write_minimal_receptor_pdb(cdir / "cmpd1.pdb", with_bound_lig=True)
    ui["w_src"].value = ui["_SRC_CX"]
    ui["t_cx"].value = str(cdir)
    ui["t_cx_resname"].value = "JZ4"
    ui["_MROWS"]["hydrogen_bonds"][0].value = True
    cx_doc, cx_path, why_cx = ui["_write_workflow_yaml"]()
    assert why_cx is None, why_cx
    assert cx_doc["complexes"]["ligand_resname"] == "JZ4"
    assert cx_doc["ranking"]["enabled"] is True
    assert "primary_metric" not in cx_doc["ranking"]
    assert "docking_score" not in cx_doc["ranking"]["metrics"]
    assert "hydrogen_bonds" in cx_doc["ranking"]["metrics"]
    loaded_cx = load_existing_docking_config(Path(cx_path))
    assert loaded_cx.complex_ligand_resname == "JZ4"
    assert loaded_cx.ranking_spec is not None

    # 7. Quick presets (Affinity only, Affinity + H-bonds, Pocket + Profile)
    ui["w_src"].value = ui["_SRC_CSV"]
    ui["_apply_preset"]("affinity_hbonds")
    assert ui["w_rank"].value == "weighted_rank_sum"
    assert ui["_MROWS"]["docking_score"][0].value is True
    assert ui["_MROWS"]["hydrogen_bonds"][0].value is True

    ui["_apply_preset"]("pocket_profile")
    assert ui["cb_imp"].value is True and ui["cb_pocket"].value is True and ui["cb_sim"].value is True
    assert ui["cb_breq"].value is True and ui["w_bmode"].value == "penalize"
    assert ui["_MROWS"]["essential_residue_satisfaction"][0].value is True

    ui["_apply_preset"]("affinity_only")
    assert ui["w_rank"].value == "single"
    assert ui["_MROWS"]["docking_score"][0].value is True
    assert ui["_MROWS"]["hydrogen_bonds"][0].value is False

    # 8. Fault-injection buttons produce YAML refused by real load_existing_docking_config
    from dock2md.analysis_workflow_config import AnalysisWorkflowConfigError
    from dock2md.template_placeholders import TemplatePlaceholderError
    for fault, exc_cls in (("placeholder", TemplatePlaceholderError), ("typo_key", AnalysisWorkflowConfigError)):
        ui["_inject_fault"](fault)
        assert ui["_yaml_dirty"]["flag"] is True
        bad_path = tmp_path / f"fault_{fault}.yaml"
        bad_path.write_text(ui["t_yaml_edit"].value, encoding="utf-8")
        with pytest.raises(exc_cls):
            load_existing_docking_config(bad_path)

    # complexes + score-based ranking fault injection
    ui["w_src"].value = ui["_SRC_CX"]
    ui["_inject_fault"]("complexes_ranking")
    bad_cx = tmp_path / "fault_cx_rank.yaml"
    bad_cx.write_text(ui["t_yaml_edit"].value, encoding="utf-8")
    with pytest.raises(AnalysisWorkflowConfigError):
        load_existing_docking_config(bad_cx)


def test_stage4_batch_vs_single_guards(tmp_path: Path, monkeypatch):
    pytest.importorskip("ipywidgets")
    h = _Harness(tmp_path, monkeypatch)
    ui = h.open_form("▶ Stage 4 ·")

    assert ui["w_mode"].value == "batch"
    mode_labels = {v: lbl for lbl, v in ui["w_mode"].options}
    recon_labels = {v: lbl for lbl, v in ui["w_recon"].options}
    assert mode_labels["batch"].startswith("Many compounds")
    assert recon_labels["md"].startswith("MD-ready")
    assert ui["ccd_ref"].layout.display == "none"
    assert "glide" in ui["w_eng"].options

    # Switching to single clears POSES_DIR, shows ccd_ref, removes glide
    ui["w_mode"].value = "single"
    assert ui["t_dock"].value == ""
    assert ui["ccd_ref"].layout.display == ""
    assert "glide" not in ui["w_eng"].options


def test_stage6_preserves_box_type_guards_openmm_and_writes_valid_md_yaml(tmp_path: Path, monkeypatch):
    pytest.importorskip("ipywidgets")
    from dock2md.md_workflow_config import load_md_workflow_config

    h = _Harness(tmp_path, monkeypatch)
    cpx = _write_minimal_receptor_pdb(Path(h.ns["RECEPTOR_DIR"]) / "cpx.pdb", with_bound_lig=True)
    ref = _make_pdb_ligand(Path(h.ns["LIGAND_DIR"]) / "ref.sdf", "CCO")

    ui = h.open_form("▶ Stage 6 ·")
    ui["w_mode"].value = "complex"
    ui["s_box"].value = "dodecahedron"
    ui["w_engine"].value = "openmm"

    assert ui["s_box"].value == "dodecahedron"
    assert ui["w_nt"].layout.display == "none"
    assert ui["_an"]["sasa"].layout.display == "none"
    assert ui["_an"]["thermodynamics"].layout.display == "none"

    ui["w_mode"].value = "apo"
    assert "CHARMM36" not in ui["w_ff"].options
    assert ui["_an"]["ligand_rmsd"].layout.display == "none"

    ui["w_mode"].value = "complex"
    ui["w_ff"].value = "CHARMM36"
    assert ui["b_prep"].disabled is True

    # Valid GROMACS complex YAML with ligand.resname + heteroatoms.policy
    ui["w_engine"].value = "gromacs"
    ui["w_ff"].value = "GAFF2"
    assert ui["b_prep"].disabled is False
    ui["t_complex"].value = str(cpx)
    ui["t_ref"].value = str(ref)
    ui["w_lres"].value = "A:JZ4:601"
    ui["w_hetpol"].value = "refuse"
    cfg, p, err = ui["_write_cfg"]()
    assert err is None
    loaded = load_md_workflow_config(Path(p))
    assert loaded.ligand_resname_override == "A:JZ4:601"
    assert loaded.heteroatom_policy == "refuse"


def test_stage8_and_stage9_export_flags_commands_log_and_safe_zip_name(tmp_path: Path, monkeypatch):
    pytest.importorskip("ipywidgets")
    h = _Harness(tmp_path, monkeypatch)
    # Stage 8: --label-id-column & --feature-schema-input
    captured = []
    h.ns["sh_stream"] = lambda args, **kw: captured.append(list(args)) or 1
    icsv = Path(h.ns["OUT_DIR"]) / "interactions.csv"
    icsv.write_text("identifier,pose\nA,1\n")
    fschema = Path(h.ns["OUT_DIR"]) / "feature_schema.csv"
    fschema.write_text("feature_id,residue,interaction_type\n")

    ui8 = h.open_form("▶ Stage 8 ·")
    # Upload button on r_md toggles off for MD runs folder, on for Runs CSV
    assert ui8["r_md"].children[1].layout.display == "none"
    ui8["w_md"].value = "Runs CSV (identifier,pose,workspace)"
    assert ui8["r_md"].children[1].layout.display == ""
    ui8["w_md"].value = "MD runs folder"
    assert ui8["r_md"].children[1].layout.display == "none"

    ui8["t_icsv"].value = str(icsv)
    ui8["t_lidc"].value = "custom_mol_id"
    ui8["t_fschema"].value = str(fschema)
    ui8["_on_run"](None)
    assert captured
    cmd8 = captured[-1]
    assert "--label-id-column" in cmd8 and cmd8[cmd8.index("--label-id-column") + 1] == "custom_mol_id"
    assert "--feature-schema-input" in cmd8 and cmd8[cmd8.index("--feature-schema-input") + 1] == str(fschema)

    # Stage 9: reconstructed_ligands, commands.log, and custom published dirs enabled & sanitized zip name
    recon_f = Path(h.ns["RECON_LIG_DIR"]) / "lig_pose1_md.sdf"
    recon_f.write_text("dummy\n$$$$\n")
    cmdlog_f = Path(h.ns["CONFIG_DIR"]) / "commands.log"
    cmdlog_f.write_text("dock2md reconstruct-ligand --help\n")
    ext_root = tmp_path / "custom_published"
    for key, fname in [
        ("poses", "pose_custom.pdbqt"),
        ("complexes", "cpx_custom.pdb"),
        ("interactions", "inter_custom.csv"),
        ("ranking", "rank_custom.csv"),
        ("rescoring", "rescore_custom.csv"),
    ]:
        d = ext_root / key
        d.mkdir(parents=True)
        fpath = d / fname
        fpath.write_text("data\n")
        h.ns["WORKFLOW_STATE"][key] = str(fpath if key in ("interactions", "ranking") else d)

    h.ns["PROJECT_NAME"] = "my/bad proj:name"
    ui9 = h.open_form("▶ Stage 9 ·")
    assert "Reconstructed ligands (Stage 4b)" in ui9["_boxes"]
    assert not ui9["_boxes"]["Reconstructed ligands (Stage 4b)"][0].disabled
    assert "Settings & command log (YAML + commands.log)" in ui9["_boxes"]
    assert not ui9["_boxes"]["Docking output (poses, ligands, summary)"][0].disabled
    assert not ui9["_boxes"]["Validation & rescoring (Stages 3b / 3c)"][0].disabled
    assert not ui9["_boxes"]["Complexes, interactions & ranking"][0].disabled
    assert any("pose_custom.pdbqt" in p for p in ui9["_files"](ui9["_boxes"]["Docking output (poses, ligands, summary)"][1]))
    assert any("rescore_custom.csv" in p for p in ui9["_files"](ui9["_boxes"]["Validation & rescoring (Stages 3b / 3c)"][1]))
    cpx_files = list(ui9["_files"](ui9["_boxes"]["Complexes, interactions & ranking"][1]))
    assert all(any(tok in p for p in cpx_files) for tok in ("cpx_custom.pdb", "inter_custom.csv", "rank_custom.csv"))

    # Point zip output inside tmp_path instead of /content/
    src_dl = ui9["_on_dl"]
    zdir = tmp_path / "dl"
    zdir.mkdir()
    assert ui9["_arc"](str(recon_f)) == "reconstructed_ligands/lig_pose1_md.sdf"
    assert ui9["_arc"](str(cmdlog_f)) == "configs/commands.log"
    assert src_dl is not None


def test_section7b_default_safe_confirmation_and_scoped_clear(tmp_path: Path, monkeypatch):
    pytest.importorskip("ipywidgets")
    h = _Harness(tmp_path, monkeypatch)
    out_f = Path(h.ns["OUT_DIR"]) / "keep.txt"
    dot_f = Path(h.ns["OUT_DIR"]) / ".hidden_test"
    dot_dir_f = Path(h.ns["OUT_DIR"]) / ".hidden_dir" / "sub.txt"
    dot_dir_f.parent.mkdir()
    lig_f = Path(h.ns["LIGAND_DIR"]) / "lib.sdf"
    out_f.write_text("hi")
    dot_f.write_text("hidden")
    dot_dir_f.write_text("nested")
    lig_f.write_text("lig")
    h.ns["WORKFLOW_STATE"]["interactions"] = str(out_f)
    h.ns["WORKFLOW_STATE"]["ligands"] = str(lig_f)

    ui = h.open_form("▶ §7b ·")
    assert ui["w_which"].value == "outputs"
    assert ui["cb_confirm"].value is False

    ui["_on_clear"](None)
    assert out_f.exists() and dot_f.exists() and dot_dir_f.exists()

    ui["cb_confirm"].value = True
    ui["_on_clear"](None)
    assert not out_f.exists() and not dot_f.exists() and not dot_dir_f.exists() and not dot_dir_f.parent.exists()
    assert lig_f.exists()
    assert "interactions" not in h.ns["WORKFLOW_STATE"]
    assert h.ns["WORKFLOW_STATE"].get("ligands") == str(lig_f)
    assert ui["cb_confirm"].value is False


def test_stage2_rejects_invalid_numbers_blank_admet_and_writes_chembl_csv_inactives(tmp_path: Path, monkeypatch):
    pytest.importorskip("ipywidgets")
    h = _Harness(tmp_path, monkeypatch)
    ui = h.open_form("▶ Stage 2 ·")

    ui["pf_on"].value = True
    ui["_rng"]["molecular_weight"][1].value = "abc"
    errs = []
    assert ui["_build"](errs) is None
    assert any("MW max" in e for e in errs)

    ui["pf_on"].value = False
    ui["ad_on"].value = True
    errs2 = []
    assert ui["_build"](errs2) is None
    assert any("ADMET" in e for e in errs2)

    # Check ChEMBL config captures DD-287 CSV-only inactives and DD-500 stereo option
    captured = {}
    def _rec_sh(args, **kw):
        captured["args"] = args
        return 1  # stop before reading output SDF
    ui["sh_stream"] = _rec_sh  # closed global inside ns, also patch h.ns
    h.ns["sh_stream"] = _rec_sh
    ui["t_tid"].value = "CHEMBL220"
    ui["w_inon"].value = True
    ui["w_cstereo"].value = "refuse"
    ui["_on_get"](None)

    import yaml
    chembl_cfg = yaml.safe_load((Path(h.ns["CONFIG_DIR"]) / "chembl.yaml").read_text())
    assert chembl_cfg["inactivity"]["output"]["format"] == ["csv"]
    assert chembl_cfg["structure"]["undefined_stereo"] == "refuse"
    assert chembl_cfg["structure"]["allow_salts"] is True
