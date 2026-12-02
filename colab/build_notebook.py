#!/usr/bin/env python3
"""Generator for colab/dock2md.ipynb — the Dock2MD "Colab Project" wizard.

Why a generator (not hand-edited .ipynb JSON): the notebook keeps pace with an
evolving package as new engines, analyses, and options are added. An upgrade is a
small reviewable diff here, then a regenerate — never a hand-edit of notebook JSON.

    python colab/build_notebook.py     # rewrites colab/dock2md.ipynb

UPGRADE-PROOFING — where new capabilities land:
  * The in-cell YAML editors embed the package's OWN templates, read live from
    src/dock2md/templates/ at generation time. New config keys appear the moment
    the templates gain them — just regenerate.
  * The generic command cell (STEP 3) runs ANY current/future subcommand.
  * The friendly quick-form dropdowns are the only place naming today's options;
    that lives in the ENUM lists just below — the single maintenance point.

Setup cells (§1–§7) are plain Python + #@param. Every stage form is an ipywidgets
panel emitted by codeui(), whose body runs inside a function so the widgets of
each stage stay local.
"""
import json, pathlib, re

REPO = pathlib.Path(__file__).resolve().parent.parent
NOTEBOOK_VERSION = "3.13 (2026-12-01)"
# The Dock2MD ref the notebook installs (§3 clones it). `main` while developing; in a tagged release
# commit, set this to that tag (e.g. `v0.5.1`), so the notebook installs what it was tested with.
# Do not leave a name here on `main` before that tag exists: a ref that does not exist makes every §3 run fail.
RELEASE_REF = "main"
REF_NOTE = ("the Dock2MD version to install: `main` (the development version, the default until a release is tagged), "
            "a release tag, or any branch name" if RELEASE_REF == "main" else
            f"the Dock2MD version to install: the release tag `{RELEASE_REF}` (the default: the version this notebook "
            "was tested with), or any branch name")

# --- single maintenance point for the quick-form dropdowns --------------------
# READ = engines whose docking OUTPUT Dock2MD can parse (has a parser); RUN =
# engines Dock2MD can EXECUTE (has a runner). GOLD/Glide are read-only (no
# runner — commercial/no-conda); GNINA both runs and reads.
ENGINES_READ = ["vina", "rdock", "smina", "gnina", "glide", "gold", "autodock4"]
ENGINES_RUN  = ["vina", "smina", "gnina", "autodock4", "rdock"]
# MD force fields are ENGINE-dependent: GROMACS supports GAFF2, OpenFF, or CHARMM36
# (from CGenFF .str/.mol2 or a CHARMM-GUI job); OpenMM supports GAFF2, OpenFF, or
# CHARMM36 (from a CHARMM-GUI job only; OpenMM does not accept CGenFF or apo+CHARMM36).
# The MD form switches available force fields dynamically by engine and input mode.
FF_GROMACS   = ["GAFF2", "OpenFF", "CHARMM36"]
FF_OPENMM    = ["GAFF2", "OpenFF", "CHARMM36"]
RECON_MODES  = ["auto", "md", "visualization"]
POSE_ENGINES_RECON = ["auto", "vina", "smina", "gnina", "autodock4", "rdock", "gold", "generic"]
# -----------------------------------------------------------------------------

cells = []
def md(t):   cells.append({"cell_type": "markdown", "metadata": {}, "source": t.strip("\n").splitlines(keepends=True)})
# --- the notebook's look, in one place ("Academic serif", chosen 2026-10-01) -------------
# Headings use a serif (Times New Roman, falling back to Times / Liberation Serif / any serif
# on Linux and Android); body text stays in Colab's own sans so our widgets sit with its
# controls. Colab draws each output in its own iframe, so a shared stylesheet would not
# reach every cell: colours are instead applied to the inline styles below at build time.
# Change a colour or the heading font HERE; nothing else in this file hard-codes them.
HEAD_FONT = "Times New Roman,Times,Liberation Serif,serif"   # unquoted: sits inside style='...'
PAL = {                       # legacy inline colour -> role colour (mid-tones read on light AND dark)
    "#888": "#7d8591", "#555": "#7d8591", "#999": "#7d8591", "#bbb": "#a3a9b3",   # muted text
    "#0a7": "#1a9e55",                                                           # ok
    "#c33": "#e5534b", "#c00": "#e5534b",                                        # error
    "#06c": "#4493f8",                                                           # info / running
}
RULE = "rgba(125,133,145,.5)"  # hairline under a section heading
def _style(t):
    t = re.sub(r"#(?:888|555|999|bbb|0a7|c33|c00|06c)\b", lambda m: PAL[m.group(0)], t)
    return t.replace("__HEAD_FONT__", HEAD_FONT).replace("__RULE__", RULE)
def code(t): cells.append({"cell_type": "code", "metadata": {}, "execution_count": None, "outputs": [], "source": _style(t).strip("\n").splitlines(keepends=True)})
def codet(t, subs):
    for k, v in subs.items(): t = t.replace(k, v)
    code(t)
def codeui(t, subs=None):
    """Emit a reactive (ipywidgets) form cell whose body runs inside a function, so its
    widget variables are LOCAL — not module globals shared (and clobbered) across stages.
    Button handlers close over those locals, so an earlier stage's buttons keep working
    after a later stage runs. The leading #@title / #@markdown directives stay at module
    level (Colab needs them there); everything else is indented into the function."""
    if subs:
        for k, v in subs.items(): t = t.replace(k, v)
    lines = t.strip("\n").split("\n")
    i = 0
    while i < len(lines) and (lines[i].lstrip().startswith("#@") or lines[i].strip() == ""):
        i += 1
    head, body = lines[:i], lines[i:]
    call = ["try:", "    _stage_ui()", "except NameError as _e:",
            "    print(\"✗ Run the '\\u00a75 \\u00b7 Set up the workspace & load helpers' \"",
            "          \"cell once first, then re-run this cell.\")",
            "    raise"]
    wrapped = (
        head
        + [
            "def _stage_ui():",
            '    if "widget_theme_css" in globals():',
            "        from IPython.display import display as _d2m_theme_disp",
            "        _d2m_theme_disp(widget_theme_css())",
        ]
        + ["    " + l if l.strip() else "" for l in body]
        + call
    )
    code("\n".join(wrapped))
def pylist(xs): return "[" + ", ".join(f'"{x}"' for x in xs) + "]"

# =============================================================================
md(r"""
# 🧬 Dock2MD on Colab

**Chemistry-accurate docking, ligand reconstruction, interaction profiling, and MD — in one browser notebook.**

Docked poses from PDBQT or external docking suites routinely lose bond orders, formal charges, tautomer states, and explicit hydrogens. Carrying those errors forward corrupts interaction analysis and simulation topologies alike. Dock2MD restores each docked ligand against its authoritative chemistry reference, verifies geometry and stereochemistry gates before parameterization, and carries your hits into GROMACS or OpenMM molecular dynamics.

This notebook lets you run the full pipeline **or** jump straight to **Stage 4b** to reconstruct a docked pose file from any external docking program into an MD-ready `.sdf`/`.mol` ligand:

- **Validates docking first** by redocking a crystal ligand against its known pose (`PASS` or `FAIL`);
- **Refuses loudly on stereochemical or valence mismatches** instead of silently mutating your ligand;
- **Records every command, setting, and tool version** (`configs/commands.log` + Reproducibility Card).

Each stage is an interactive form whose outputs pre-fill downstream stages automatically. Start from a receptor + library, a docked pose file + reference ligand, a complex PDB, or a ChEMBL target.

**Quick start**
1. Run **Setup §1–§7** (`§1` installs conda and restarts the kernel once; `§4b` adds docking engines when needed; `§7` uploads files or connects Google Drive).
   In `§4`, choose `docking-analysis` (CPU, ~3–5 min), `md-gromacs`, or `md-openmm` (GPU runtime recommended for MD).
2. Work through only the stages you need. For MD, select *Runtime → Change runtime type → T4 GPU*.

**Stages** · 🧪 2 Filter · 🎯 3 Dock · 📏 3b Validate · 🧠 3c GNINA rescoring · 🧩 4 Complexes ·
🧬 4b Reconstruct ligand · 🏆 5 Interactions & ranking · 🎞️ 6 MD · 📊 7 MD results · 🧮 8 Dataset · 📦 9 Download
""")

# --- SETUP -------------------------------------------------------------------
md(r"""## ⚙️ Setup (run once per session)""")

code(r'''
#@title §1 · Install conda (restarts the kernel once) { display-mode: "form" }
#@markdown When it finishes, Colab shows a red **"Your session crashed"** banner: that is the
#@markdown planned restart, and nothing is wrong.
#@markdown Close the banner and go on to §2. Don't run this cell again.
# Stay on 0.1.x: 0.2 switches to a new (Pixi-based) install method. Each 0.1.x release
# targets one Colab Python version (0.1.13 = Python 3.13), so allow later 0.1.x
# releases rather than pinning one that breaks when Colab upgrades Python.
!pip install -q "condacolab>=0.1.13,<0.2"
import contextlib, io
with contextlib.redirect_stdout(io.StringIO()):   # hide condacolab's import-time 0.2 announcement
    import condacolab
condacolab.install()
''')

code(r'''
#@title §2 · Confirm conda is ready (after the restart) { display-mode: "form" }
import contextlib, io, warnings
with contextlib.redirect_stdout(io.StringIO()):   # hide condacolab's import-time 0.2 announcement
    import condacolab
condacolab.check()
# Colab's own jupyter_client calls datetime.utcnow(), which Python 3.13 flags on every
# cell; it is not Dock2MD's and says nothing about your run, so keep it out of the output.
warnings.filterwarnings("ignore", message=r".*datetime\.utcnow\(\) is deprecated.*", category=DeprecationWarning)
# Libraries imported later can insert their own DeprecationWarning filter ahead of this
# one, so also drop the message at display time (only this message; others still show).
if not getattr(warnings.showwarning, "_d2m_quiet", False):
    _show = warnings.showwarning
    def _quiet_showwarning(message, category, filename, lineno, file=None, line=None):
        if "utcnow() is deprecated" in str(message): return
        _show(message, category, filename, lineno, file, line)
    _quiet_showwarning._d2m_quiet = True
    warnings.showwarning = _quiet_showwarning
''')

codet(r'''
#@title §3 · Get Dock2MD { display-mode: "form" }
#@markdown Downloads Dock2MD into `/content/Dock2MD`. BRANCH is __REF_NOTE__. Running it again
#@markdown switches an existing copy to BRANCH.
REPO_URL = "github.com/MUShakibbb/Dock2MD.git"  #@param {type:"string"}
BRANCH   = "__REPO_REF__"                       #@param {type:"string"}
GITHUB_TOKEN = ""   # optional; a Colab Secret named GITHUB_TOKEN is read first (private mirrors only)
import os, subprocess, getpass, base64
DEST = "/content/Dock2MD"

def _secret_token():
    # Colab Secrets first. Any failure (not on Colab, secret missing, notebook
    # access not granted) just means "no secret" -- never a crash.
    try:
        from google.colab import userdata
        return (userdata.get("GITHUB_TOKEN") or "").strip()
    except Exception:
        return ""

def _git(args, token=""):
    # The token travels as an HTTP auth header, never in the URL: it is not
    # written to .git/config and cannot appear in an error message.
    # GIT_TERMINAL_PROMPT=0 makes a refused clone fail instead of hanging.
    auth = []
    if token:
        b64 = base64.b64encode(f"x-access-token:{token}".encode()).decode()
        auth = ["-c", f"http.extraHeader=Authorization: Basic {b64}"]
    r = subprocess.run(["git", *auth, *args], capture_output=True, text=True,
                       env={**os.environ, "GIT_TERMINAL_PROMPT": "0"})
    msg = (r.stderr or r.stdout).strip()
    if token:
        msg = msg.replace(token, "***").replace(b64, "***")
    return r.returncode, msg

token = _secret_token() or GITHUB_TOKEN.strip()
if token: print("  using a GitHub token")
if os.path.isdir(os.path.join(DEST, ".git")):
    # Existing clone: switch it to BRANCH rather than reusing a stale checkout. Without
    # this, a fix pushed to GitHub never reaches a runtime that already cloned once -- the
    # notebook silently runs old code (e.g. an old env file). A tag gives a detached HEAD,
    # which has nothing to pull; a branch is brought up to date. Reset the remote to the
    # token-free URL first: older versions of this cell stored the token inside it.
    print(f"ℹ {DEST} already exists: switching it to {BRANCH} ...")
    _git(["-C", DEST, "remote", "set-url", "origin", f"https://{REPO_URL}"])
    rc, msg = _git(["-C", DEST, "fetch", "--quiet", "--tags", "--force", "origin"], token)
    if rc == 0: rc, msg = _git(["-C", DEST, "checkout", "--quiet", BRANCH], token)
    if rc == 0 and _git(["-C", DEST, "symbolic-ref", "-q", "HEAD"])[0] == 0:       # on a branch
        rc, msg = _git(["-C", DEST, "pull", "--ff-only", "--quiet"], token)
    if rc != 0:
        print("  ⚠ Could not update; carrying on with the copy already here:")
        print("   ", msg[:300])
        print("    For a fresh copy,")
        print("    delete /content/Dock2MD in the Files pane and run this cell again.")
else:
    clone = ["clone", "-q", "--branch", BRANCH, f"https://{REPO_URL}", DEST]
    rc, msg = _git(clone, token)
    _auth_words = ("authentication", "could not read username", "repository not found", "403", "401", "404",
                   "terminal prompts disabled", "invalid username or password")
    if rc != 0 and not token and any(w in msg.lower() for w in _auth_words):
        # Anonymous clone rejected in the way GitHub rejects a private repository. Prompt for a
        # token interactively (kept out of the notebook, unlike the form field). Any other failure
        # (a ref that does not exist, no network) is reported below with the tool's own message.
        print("ℹ GitHub refused the download without a token, so this looks like a private repository.")
        print("  (it said: " + msg[:200].replace("\n", " ") + ")")
        token = getpass.getpass("GitHub token (read access to the repo): ").strip()
        if token:
            rc, msg = _git(clone, token)
    if rc != 0:
        raise RuntimeError(f"Could not download Dock2MD (git clone failed): {msg[:500]}. "
                           f"Check that BRANCH ('{BRANCH}') exists and that this runtime has network access.")
os.chdir(DEST)
_head = subprocess.run(["git", "-C", DEST, "log", "-1", "--pretty=%h %s"],
                       capture_output=True, text=True).stdout.strip()
_tag = subprocess.run(["git", "-C", DEST, "describe", "--tags", "--always"],
                      capture_output=True, text=True).stdout.strip()
print(f"✓ Dock2MD ready in {DEST}\n  version: {_tag}  (git commit {_head})")
''', {"__REPO_REF__": RELEASE_REF, "__REF_NOTE__": REF_NOTE})

code(r'''
#@title §4 · Install the scientific environment { display-mode: "form" }
#@markdown Pick **one** environment for the work you plan:
#@markdown - **`docking-analysis`**: docking, interactions (PLIP) and ranking. No GPU, ~3–5 min.
#@markdown - **`md-gromacs`**: all of that **plus** MD with **GROMACS** (GAFF2, OpenFF, or
#@markdown   CHARMM36 from CGenFF files or a CHARMM-GUI job). Installs GROMACS, CUDA and AmberTools (~10–15 min).
#@markdown - **`md-openmm`**: all of that **plus** MD with **OpenMM** (GAFF2, OpenFF, or
#@markdown   CHARMM36 from a CHARMM-GUI job only). Installs much faster than `md-gromacs`.
#@markdown
#@markdown Need both MD engines? Install one, finish your work, then run this cell again with the other.
ENVIRONMENT = "docking-analysis"  #@param ["docking-analysis", "md-gromacs", "md-openmm"]
import importlib.util, shutil
import subprocess, os, time
class SetupError(Exception):
    # IPython shows only this line instead of a Python traceback.
    def _render_traceback_(self): return [f"✗ {self}"]
def run_logged(label, cmd, log_name):
    """Run one install step with its output in /content/install_logs; print one
    line on success, and the relevant log lines + the log path on failure."""
    os.makedirs("/content/install_logs", exist_ok=True)
    log = f"/content/install_logs/{log_name}"
    print(f"• {label} ...", end=" ", flush=True); t0 = time.time()
    with open(log, "w") as fh:
        rc = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, shell=isinstance(cmd, str)).returncode
    if rc == 0:
        print(f"done ({time.time() - t0:.0f} s)"); return
    lines = open(log, errors="replace").read().splitlines()
    key = [l for l in lines if any(k in l.lower() for k in ("error", "failed", "conflict", "cannot", "not found"))]
    print(f"✗ failed (exit code {rc})")
    print("  " + "\n  ".join((key or lines)[-12:]))
    raise SetupError(f"{label} failed. Read the full log at {log}, then run this cell again.")
def fix_gnina_libs(binary="/usr/local/bin/gnina"):
    """Make the CUDA 12 libraries a GNINA GPU build uses findable. A Colab runtime that ships CUDA 13
    has no libcudart.so.12 on the library path, although the cu12 copies sit in pip's `nvidia`
    packages (or can be installed from them). Some are linked at start (ldd lists them), others are
    loaded only while the network runs (libnvrtc, libcusolver, libcusparse: GNINA aborts mid-run
    without them), so every cu12 `nvidia/*/lib` directory is registered with ldconfig. That also
    serves every other program that runs GNINA, Dock2MD itself included."""
    import glob
    def _missing():
        r = subprocess.run(["ldd", binary], capture_output=True, text=True)
        return [l.split()[0] for l in r.stdout.splitlines() if "not found" in l]
    def _nvidia_dirs():
        pats = ["/usr/local/lib/python3*/dist-packages/nvidia/*/lib", "/usr/local/lib/python3*/site-packages/nvidia/*/lib"]
        return sorted(d for pat in pats for d in glob.glob(pat) if os.path.basename(os.path.dirname(d)) != "cu13")
    def _have(names):
        return [n for n in names if not any(os.path.exists(os.path.join(d, n)) for d in _nvidia_dirs() + ["/usr/lib/x86_64-linux-gnu"])]
    need = _missing() + ["libnvrtc.so.12", "libcusolver.so.11", "libcusparse.so.12"]
    if _have(need):
        run_logged("CUDA 12 libraries for GNINA (pip)", ["pip", "install", "-q", "nvidia-cuda-runtime-cu12", "nvidia-cublas-cu12",
                   "nvidia-cufft-cu12", "nvidia-cuda-nvrtc-cu12", "nvidia-cusolver-cu12", "nvidia-cusparse-cu12"], "engines_gnina_cuda.log")
    with open("/etc/ld.so.conf.d/gnina-cuda.conf", "w") as fh: fh.write("\n".join(_nvidia_dirs()) + "\n")
    subprocess.run(["ldconfig"], capture_output=True)
    still = _missing() + _have(need)
    if still:
        raise SetupError("GNINA cannot find these libraries: " + ", ".join(still) + ". Switch to a GPU runtime with CUDA 12, or run GNINA on a CPU runtime (which installs the v1.1 CPU binary).")
def install_gnina():
    """Install the pinned GNINA release binary (§4b ticks it; Stage 3c installs it on first use).
    GNINA has no conda package. Pinned release binaries, the two Dock2MD has run:
    v1.3.3 CUDA 12.8 build on a GPU runtime (~2 GB; DD-195), v1.1 on CPU (EV-RUN-009;
    v1.3.3 needs cuDNN and fails without a GPU). Release asset names differ per version,
    so `latest/download/gnina` is not a stable URL."""
    _gpu = subprocess.run("nvidia-smi -L", shell=True, capture_output=True).returncode == 0
    _url = ("https://github.com/gnina/gnina/releases/download/v1.3.3/gnina.cuda12.8.static" if _gpu
            else "https://github.com/gnina/gnina/releases/download/v1.1/gnina")
    run_logged(f"GNINA {'1.3.3 (GPU build)' if _gpu else '1.1 (CPU build)'} (release binary)",
               f"wget -q {_url} -O /usr/local/bin/gnina && chmod +x /usr/local/bin/gnina", "engines_gnina.log")
    if _gpu: fix_gnina_libs()
    run_logged("GNINA check", "gnina --version", "engines_gnina_check.log")
env_file = {"docking-analysis":"colab/environment-colab-docking-only.yml",
            "md-gromacs":"colab/environment-colab-full.yml",
            "md-openmm":"colab/environment-colab-md-openmm.yml"}[ENVIRONMENT]
env_path = f"/content/Dock2MD/{env_file}"
# The pinned GROMACS is the CUDA build, which conda can only install when a GPU driver
# is present (it needs the __cuda virtual package). On a CPU runtime use the CPU build
# of the same version -- enough for `md prepare` and small test runs.
if ENVIRONMENT == "md-gromacs" and shutil.which("nvidia-smi") is None:
    _txt = open(env_path).read()
    assert "=nompi_cuda*" in _txt, "environment file changed: update the CPU-runtime GROMACS swap"
    env_path = "/content/install_logs/environment-md-gromacs-cpu.yml"
    os.makedirs("/content/install_logs", exist_ok=True)
    open(env_path, "w").write(_txt.replace("=nompi_cuda*", "=nompi_h*"))
    print("ℹ No GPU on this runtime, so this installs the CPU build of GROMACS. MD will be slow; for real runs, switch to a GPU runtime.")
# Switching tier (e.g. docking-analysis -> md-gromacs): the first tier's pip step left
# pip-owned torch, scipy, torchmetrics, ... that the new tier's conda packages replace.
# libmamba cannot overwrite pip-owned files and aborts halfway ("cannot remove ...
# torch/include"), leaving a mixed environment. Remove pip's packages first; the pip
# step below reinstalls whatever conda does not provide.
import importlib.metadata as _md
_tier_file = "/content/install_logs/.tier"
_prev = open(_tier_file).read().strip() if os.path.exists(_tier_file) else None
_pip_owned = sorted({d.metadata["Name"] for d in _md.distributions()
                     if (d.read_text("INSTALLER") or "").strip() == "pip"} - {"dock2md", "condacolab"})
# On a runtime whose driver reports CUDA 13 the Colab setup leaves "cuda-version 13.*" in conda-meta/pinned
# (seen on a fresh T4 runtime on 2026-10-02, before any package was installed). GROMACS' CUDA build needs
# cuda-version <13 (it is a CUDA 12.9 build, which a CUDA 13 driver runs), so the md-gromacs solve fails with
# "pin on cuda-version =13 is not installable", on a first install and after switching from another tier alike.
# Drop that one pin for md-gromacs. md-openmm needs the same (F-34): its environment file asks for
# cuda-version <13 too, and `dock2md doctor` prints `conda install cuda-version=12.9` as its hint.
if ENVIRONMENT in ("md-gromacs", "md-openmm"):
    _pin = os.path.join(os.environ.get("CONDA_PREFIX", "/usr/local"), "conda-meta", "pinned")
    if os.path.exists(_pin):
        _kept = [l for l in open(_pin).read().splitlines() if not l.startswith("cuda-version")]
        open(_pin, "w").write("".join(l + "\n" for l in _kept))
if _prev != ENVIRONMENT and "admet_ai" in {n.lower().replace("-", "_") for n in _pip_owned}:
    run_logged(f"Removing pip packages left by the previous environment ({len(_pip_owned)})",
               ["pip", "uninstall", "-y", *_pip_owned], "pip_uninstall.log")
run_logged(f"Installing conda packages for '{ENVIRONMENT}'",
           ["mamba","env","update","-n","base","-f",env_path], "conda_env.log")
# Only [admet] (ADMET-AI) comes from pip here; the other extras' deps (meeko,
# spyrmsd, MDAnalysis 2.10.0, ...) are in the env files above. plip and Open Babel
# are conda-only (DD-245 / FINDINGS.md F-4): pip must never install either, or it
# pulls PyPI's openbabel over conda's and breaks its Python bindings.
# chemprop<2.3: chemprop 2.3 adds cuik_molmaker, a compiled extension that only loads
# against PyPI's rdkit wheel, so under conda's rdkit ADMET-AI fails to import (F-9).
run_logged("Installing the Dock2MD package", ["pip","install","-e","/content/Dock2MD[admet]","chemprop>=2.2.2,<2.3"],
           "pip_dock2md.log")
# Verify the CONDA env actually populated. Check CONDA-ONLY signals: obabel always;
# gmx+acpype for md-gromacs; the `openmm` import for md-openmm. rdkit/plip/meeko are
# pip deps of dock2md, so they import even if the conda env failed -- a false pass;
# the tier-specific conda tools are the real signal.
importlib.invalidate_caches()
missing = []
if shutil.which("obabel") is None: missing.append("openbabel (obabel)")
if ENVIRONMENT == "md-gromacs":
    if shutil.which("gmx")    is None: missing.append("gromacs (gmx)")
    if shutil.which("acpype") is None: missing.append("acpype")
if ENVIRONMENT == "md-openmm":
    if importlib.util.find_spec("openmm") is None: missing.append("openmm")
if missing:
    raise SetupError(f"The environment is incomplete; missing: {', '.join(missing)}. "
                     "Check /content/install_logs/conda_env.log, then run this cell again.")
else:
    tag = {"docking-analysis":"obabel", "md-gromacs":"gmx + acpype + obabel",
           "md-openmm":"openmm + obabel"}[ENVIRONMENT]
    open(_tier_file, "w").write(ENVIRONMENT)
    _have = [b for b in ("vina", "smina", "gnina", "rbdock", "autodock4") if shutil.which(b)]
    if _have:
        _next = f"A docking engine is already installed ({', '.join(_have)}). Next: §4b only to add another, otherwise §5."
    else:
        _next = "Next: §4b to install a docking engine, then §5."
    print(f"✓ Environment ready ({tag} found). {_next}")
''')

code(r'''
#@title §4b · Install docking engines (optional) { display-mode: "form" }
#@markdown Needed only when Dock2MD executes docking or rescoring (**Stages 3, 3b, 3c**); external pose files in **Stage 4 / 4b** need no docking binary.
#@markdown - **Vina:** official `v1.2.5` static binary · **Smina / rDock:** conda (`bioconda`) · **AutoDock4:** `apt` (`autodock4` + `autogrid4`)
#@markdown - **GNINA:** pinned release (`v1.3.3` CUDA 12.8 build, ~2 GB, on GPU; `v1.1` on CPU)
#@markdown - **PyMOL:** optional `conda-forge` install (~1 min) for Stage 3b overlay images; add extra conda packages in `EXTRA_PACKAGES`.
INSTALL_VINA      = True   #@param {type:"boolean"}
INSTALL_SMINA     = False  #@param {type:"boolean"}
INSTALL_RDOCK     = False  #@param {type:"boolean"}
INSTALL_AUTODOCK4 = False  #@param {type:"boolean"}
INSTALL_GNINA     = False  #@param {type:"boolean"}
INSTALL_PYMOL     = True   #@param {type:"boolean"}
EXTRA_PACKAGES    = ""     #@param {type:"string"}
import shutil, subprocess
if "run_logged" not in globals():
    raise NameError("Run §4 first, then this cell.")
if INSTALL_VINA:
    # Static release binary, not conda: conda-forge's newest vina pins an older Boost,
    # which makes the solver downgrade rdkit underneath the ADMET models (FINDINGS F-9).
    run_logged("Vina 1.2.5 (release binary)",
               "wget -q https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v1.2.5/"
               "vina_1.2.5_linux_x86_64 -O /usr/local/bin/vina && chmod +x /usr/local/bin/vina "
               "&& vina --version", "engines_vina.log")
pkgs = ((["smina"] if INSTALL_SMINA else []) + (["rdock"] if INSTALL_RDOCK else []) +
        (["pymol-open-source"] if INSTALL_PYMOL else []) + EXTRA_PACKAGES.split())
def _rdkit_version():
    return subprocess.run(["python", "-c", "import rdkit; print(rdkit.__version__)"],
                          capture_output=True, text=True).stdout.strip()
if pkgs:
    _rd0 = _rdkit_version()
    run_logged("Conda: " + " ".join(pkgs),
               ["mamba","install","-n","base","-y","-c","conda-forge","-c","bioconda",*pkgs], "engines_conda.log")
    _rd1 = _rdkit_version()
    if _rd1 != _rd0:
        print(f"⚠ Installing {' '.join(pkgs)} changed rdkit {_rd0} → {_rd1}. "
              "ADMET prediction (Stage 2) may stop working; re-run §4 to restore it.")
if INSTALL_AUTODOCK4:
    # AutoDock4 (autodock4/autogrid4) — from Ubuntu's own packages on the Colab VM.
    run_logged("AutoDock4 (apt)", "apt-get install -y -q autodock autogrid", "engines_apt.log")
    if not (shutil.which("autodock4") and shutil.which("autogrid4")):
        raise SetupError("AutoDock4 was installed, but autodock4/autogrid4 cannot be found. "
                         "Check /content/install_logs/engines_apt.log, then run this cell again.")
if INSTALL_GNINA:
    install_gnina()
if not (INSTALL_VINA or pkgs or INSTALL_AUTODOCK4 or INSTALL_GNINA):
    print("ℹ Nothing ticked, so nothing was installed.")
else:
    found = [b for b in ("vina", "smina", "rbdock", "autodock4", "gnina") if shutil.which(b)]
    print("✓ Docking engines found:", ", ".join(found) or "none")
    if INSTALL_PYMOL:
        print("✓ PyMOL (Stage 3b overlay picture):",
              "ready" if subprocess.run(["python", "-c", "import pymol2"], capture_output=True).returncode == 0
              else "not working; check /content/install_logs/engines_conda.log")
''')

# --- STEP 1 · PREPARE ---------------------------------------------------------
md(r"""
---
# 🗂️ Setup (§5–§7b) · Environment & workspace
Your project lives in `/content/project`, organized by file role (`receptor`, `ligands`, `docking`,
`reconstructed_ligands`, `outputs`, `configs`, `run`). Colab clears `/content` when the runtime resets:
see *Keeping results across sessions* at the end. Run **§5** and **§6** once; **§7** and **§7b** are optional.""")

code(r'''
#@title §5 · Set up the workspace & load helpers (run once, after §1–§4b) { display-mode: "form" }
#@markdown Creates your project folder and loads what every stage form needs.
#@markdown PROJECT_NAME only names your results zip and Reproducibility Card.
PROJECT_NAME = "my_project"  #@param {type:"string"}

import os, sys, math, shlex, shutil, subprocess, glob, re, datetime, urllib.request, urllib.error
WORKSPACE     = "/content/project"
RECEPTOR_DIR  = f"{WORKSPACE}/receptor";  LIGAND_DIR    = f"{WORKSPACE}/ligands"
DOCKING_DIR   = f"{WORKSPACE}/docking";   RECON_LIG_DIR = f"{WORKSPACE}/reconstructed_ligands"
OUT_DIR       = f"{WORKSPACE}/outputs";   CONFIG_DIR    = f"{WORKSPACE}/configs"
RUN_DIR       = f"{WORKSPACE}/run"
POSES_DIR     = f"{DOCKING_DIR}/poses"   # Stage 3 (dock -o DOCKING_DIR) writes raw poses here, their 3D structures to docking/ligands
for d in (RECEPTOR_DIR, LIGAND_DIR, DOCKING_DIR, RECON_LIG_DIR, OUT_DIR, CONFIG_DIR, RUN_DIR, POSES_DIR):
    os.makedirs(d, exist_ok=True)
os.chdir("/content/Dock2MD")
if os.path.isdir("/content/Dock2MD/src") and "/content/Dock2MD/src" not in sys.path:
    sys.path.insert(0, "/content/Dock2MD/src")

# How to invoke dock2md. IMPORTANT (condacolab): the Jupyter kernel's
# sys.executable is /usr/bin/python3.real, but `pip install -e .` (run with the
# conda `pip`) installs dock2md into the CONDA base env under /usr/local -- a
# fresh `python3.real -m dock2md` subprocess can't see it ("No module named
# dock2md"). The `dock2md` console script (pyproject [project.scripts]) lands on
# PATH with the conda-python shebang, so it always works; prefer it, then fall
# back to any python that can actually import the package.
def _resolve_dock2md():
    def _works(cmd):
        try: return subprocess.run(cmd + ["--help"], capture_output=True, timeout=120,
                                   env=dict(os.environ, MPLBACKEND="Agg")).returncode == 0
        except Exception: return False
    cands = []
    exe = shutil.which("dock2md")
    if exe: cands.append([exe])                                    # console script (preferred)
    for py in ("/usr/local/bin/python", shutil.which("python"), shutil.which("python3"), sys.executable):
        if py and os.path.exists(py): cands.append([py, "-m", "dock2md"])
    for c in cands:                                                # use the first that actually runs
        if _works(c): return c
    return cands[0] if cands else [sys.executable, "-m", "dock2md"]  # last resort (errors loudly)
DOCK2MD    = _resolve_dock2md()
_CONDA_PY_CACHE = None
def _conda_env():
    _env = dict(os.environ, MPLBACKEND="Agg")
    if os.path.isdir("/content/Dock2MD/src"):
        _pp = _env.get("PYTHONPATH", "")
        if "/content/Dock2MD/src" not in _pp.split(os.pathsep):
            _env["PYTHONPATH"] = f"/content/Dock2MD/src{os.pathsep + _pp if _pp else ''}"
    return _env

def conda_python():
    """Return a Python executable able to import dock2md and rdkit, or None if not installed yet."""
    global _CONDA_PY_CACHE
    if _CONDA_PY_CACHE and os.path.exists(_CONDA_PY_CACHE):
        return _CONDA_PY_CACHE
    cands = []
    if len(DOCK2MD) >= 2 and DOCK2MD[1] == "-m":
        cands.append(DOCK2MD[0])
    elif DOCK2MD and os.path.isfile(DOCK2MD[0]):
        try:
            with open(DOCK2MD[0], "r", encoding="utf-8", errors="ignore") as _fh:
                _first = _fh.readline().strip()
            if _first.startswith("#!"):
                _parts = shlex.split(_first[2:].strip())
                if _parts:
                    _py = shutil.which(_parts[1]) if (os.path.basename(_parts[0]) == "env" and len(_parts) > 1) else _parts[0]
                    if _py: cands.append(_py)
        except Exception:
            pass
    cands += ["/usr/local/bin/python", shutil.which("python"), shutil.which("python3"), sys.executable]
    seen = set()
    _env = _conda_env()
    for _py in cands:
        if not _py or not os.path.exists(_py) or _py in seen:
            continue
        seen.add(_py)
        try:
            _r = subprocess.run([_py, "-c", "import dock2md, rdkit"], capture_output=True, text=True, timeout=20, env=_env)
            if _r.returncode == 0:
                _CONDA_PY_CACHE = _py
                return _py
        except Exception:
            pass
    return None
ENGINE_BIN  = {"vina":"vina","smina":"smina","gnina":"gnina","rdock":"rbdock","autodock4":"autodock4"}
_ENGINE_AUX = {"rdock": ("rbcavity",), "autodock4": ("autogrid4",)}

# Workflow-state manager: each stage publishes its outputs here, and downstream
# stages auto-use them as input defaults (with a "use another file" override).
# Empty until a stage populates it, so a section you skip just falls back to
# manual upload / its default path — exactly the branching a partial run needs.
WORKFLOW_STATE = {}
def publish(key, path):
    """Record a stage output so later stages can pre-fill their inputs from it."""
    if path and os.path.exists(path): WORKFLOW_STATE[key] = path; print(f"  ↪ passed on to later stages: {key} = {path}")

def complex_for(cid, cdir):
    """The md complex '<id>_poseN_complex.pdb' for compound `cid` in `cdir` -- an exact,
    case-insensitive id match (complex names are lower-cased), never a substring:
    'benzene' must not pick 'ethylbenzene_pose1_complex.pdb'."""
    if not cdir or not os.path.isdir(cdir): return None
    pre = str(cid).lower() + "_pose"
    hits = sorted(p for p in glob.glob(os.path.join(cdir, "**", "*_complex.pdb"), recursive=True)
                  if os.path.basename(p).lower().startswith(pre))
    return hits[0] if hits else None

def ranked_ids():
    """Compound ids in Stage 5's final ranking order, or [] if there is no ranking yet."""
    p = WORKFLOW_STATE.get("ranking")
    if not p or not os.path.isfile(p): return []
    import csv
    with open(p, newline="") as fh:
        return [r["compound_id"] for r in csv.DictReader(fh) if r.get("compound_id")]

def ligands_beside(poses_dir):
    """Where `batch -d <poses>` and `interactions -d <poses>` will find the ligands' 3D structures with no -l:
    the ligands/ folder next to poses/ (what `dock -o` writes, DD-297), or SDF files inside the poses folder
    itself (older `dock` output, or poses you brought with their structures). None when there are none."""
    if not poses_dir or not os.path.isdir(poses_dir): return None
    d = os.path.join(os.path.dirname(poses_dir.rstrip("/")), "ligands")
    if os.path.isdir(d) and glob.glob(os.path.join(d, "**", "*.sdf"), recursive=True): return d
    if glob.glob(os.path.join(poses_dir, "**", "*.sdf"), recursive=True): return poses_dir
    return None

def have(binary): return shutil.which(binary) is not None
def append_command_log(args, rc=None, cwd="/content/Dock2MD"):
    """Record every invoked command under configs/commands.log for Stage 9 export."""
    try:
        os.makedirs(CONFIG_DIR, exist_ok=True)
        ts = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        status = f"exit={rc}" if rc is not None else "started"
        line = f"[{ts}] ({status}) (cwd={cwd}) $ " + " ".join(shlex.quote(str(a)) for a in args) + "\n"
        with open(os.path.join(CONFIG_DIR, "commands.log"), "a", encoding="utf-8") as fh:
            fh.write(line)
    except Exception:
        pass
def sh(args, cwd="/content/Dock2MD"):
    print("$", " ".join(shlex.quote(str(a)) for a in args), "\n", flush=True)
    rc = subprocess.run([str(a) for a in args], cwd=cwd, env=dict(os.environ, MPLBACKEND="Agg")).returncode
    append_command_log(args, rc, cwd=cwd)
    print("\n✓ done" if rc == 0 else f"\n✗ failed (exit code {rc}); the output above says why")
    return rc
def flag(args, name, value, *, is_bool=False):
    if is_bool:
        if value: args.append(name)
    elif value not in (None, "", []): args += [name, str(value)]
    return args
def preflight_engine(engine):
    bins = [ENGINE_BIN.get(engine, engine), *_ENGINE_AUX.get(engine, ())]
    missing = [b for b in bins if not have(b)]
    if not missing: return True
    print(f"✗ The {engine} engine needs {', '.join(repr(b) for b in missing)}, which is not installed.")
    print("  → Install it in §4b (or add it to EXTRA_PACKAGES there), then try again.")
    return False

def _classify(path):
    ext = os.path.splitext(path)[1].lower()
    if ext == ".pdb":   return RECEPTOR_DIR, "receptor / complex PDB"
    if ext in (".pdbqt", ".dlg"): return DOCKING_DIR, "docking output / prepared PDBQT"
    if ext in (".sdf", ".sd", ".mol", ".mol2"): return LIGAND_DIR, "ligand / reference chemistry"
    if ext in (".smi", ".smiles", ".csv", ".tsv", ".xlsx"): return LIGAND_DIR, "ligand library"
    if ext in (".yaml", ".yml"): return CONFIG_DIR, "workflow config"
    return WORKSPACE, "other"

def upload_here():
    """Open Colab's file picker right in this cell and auto-file each choice into the
    workspace (same classification as §7). Lets you upload from inside any section."""
    import zipfile
    from google.colab import files
    os.chdir(WORKSPACE); picked = list(files.upload()); os.chdir("/content/Dock2MD")
    staged = []
    for name in picked:
        src = os.path.join(WORKSPACE, name)
        if name.lower().endswith(".zip"):
            with zipfile.ZipFile(src) as z: z.extractall(WORKSPACE)
            os.remove(src)
            staged += [p for p in glob.glob(f"{WORKSPACE}/**/*", recursive=True) if os.path.isfile(p)]
        else:
            staged.append(src)
    filed = []
    for src in dict.fromkeys(staged):
        if not os.path.isfile(src): continue
        d, kind = _classify(src); dest = os.path.join(d, os.path.basename(src))
        if os.path.abspath(src) != os.path.abspath(dest):
            os.makedirs(d, exist_ok=True); shutil.move(src, dest)
        filed.append(dest)
        print(f"  • filed {os.path.basename(dest)} → {d.replace(WORKSPACE + '/', '')}  ({kind})")
    return filed   # dest paths, so a reactive upload button can grab what was just filed

# --- Shared reactive UI helpers (loaded here so this one cell sets up everything the
#     workflow stages need: workspace, dock2md resolver, AND the form/progress helpers) -
import time, threading
import ipywidgets as W
from IPython.display import display

STY = {"description_width": "170px"}
# Factories, not shared Layout objects: a Layout is a widget model, so one instance shared by
# many fields makes wshow() on ONE field hide every field that uses it (all stages).
def TW(): return W.Layout(width="470px", max_width="100%")   # path / text fields
def MW(): return W.Layout(width="340px", max_width="100%")   # medium coord / seed / optional fields
def NW(): return W.Layout(width="250px", max_width="100%")   # compact number fields

def widget_theme_css():
    """Per-iframe CSS ensuring Accordion headers & ToggleButtons remain high-contrast in Colab light & dark themes."""
    from IPython.display import HTML as _D2M_HTML
    return _D2M_HTML(
        "<style>"
        ".widget-accordion .p-Collapse-header,"
        ".widget-accordion .lm-Collapse-header,"
        ".p-AccordionPanel-title,"
        ".lm-AccordionPanel-title{"
        "color:var(--colab-primary-text-color,inherit)!important;"
        "background-color:var(--colab-secondary-surface-color,rgba(125,133,145,.16))!important;"
        "border-color:var(--colab-border-color,rgba(125,133,145,.45))!important;}"
        ".widget-accordion .p-Collapse-header *,"
        ".widget-accordion .lm-Collapse-header *,"
        ".p-AccordionPanel-title *,"
        ".lm-AccordionPanel-title *{color:inherit!important;}"
        ".widget-accordion .p-Collapse-header:hover,"
        ".widget-accordion .lm-Collapse-header:hover{background-color:rgba(68,147,248,.22)!important;}"
        ".widget-toggle-buttons .widget-toggle-button.mod-active,"
        ".jupyter-button.mod-active{"
        "background-color:#1f6feb!important;color:#ffffff!important;"
        "border-color:#4493f8!important;font-weight:600!important;}"
        "</style>"
    )

def wshow(widget, on): widget.layout.display = "" if on else "none"

def _parse_num(s, label="value", *, kind=float, lo=None, hi=None):
    """Parse an optional numeric text box cleanly; returns (value_or_None, error_str_or_None)."""
    raw = str(s).strip()
    if not raw: return None, None
    try:
        if kind is int:
            if not re.fullmatch(r"[+-]?\d+", raw):
                return None, f"{label}: expected a whole integer, got '{raw}'."
            val = int(raw)
        else:
            val = float(raw)
            if not math.isfinite(val):
                return None, f"{label}: must be a finite number, got '{raw}'."
    except ValueError:
        return None, f"{label}: expected a number, got '{raw}'."
    if lo is not None and val < lo:
        return None, f"{label}: must be >= {lo} (got {val})."
    if hi is not None and val > hi:
        return None, f"{label}: must be <= {hi} (got {val})."
    return val, None

def _num(s):
    return _parse_num(s)[0]

def run_with_busy_guard(btn, fn):
    """Prevent duplicate clicks while a long command runs; always restores button state."""
    if getattr(btn, "_d2m_busy", False): return
    btn._d2m_busy = True
    orig_desc = getattr(btn, "description", "Run")
    btn.disabled = True
    btn.description = "Running..."
    try:
        return fn()
    finally:
        btn.disabled = False
        btn.description = orig_desc
        btn._d2m_busy = False

def upload_to(dest_dir):
    """Open Colab's picker and move the chosen file(s) into dest_dir *by role* --
    e.g. a .pdbqt dropped on the Receptor row is filed as a receptor, not auto-
    classified as docking output. Returns the final paths. Repeatable (each call
    reopens the picker)."""
    from google.colab import files
    os.makedirs(dest_dir, exist_ok=True)
    os.chdir(WORKSPACE); picked = list(files.upload()); os.chdir("/content/Dock2MD")
    out = []
    for name in picked:
        src = os.path.join(WORKSPACE, name); dst = os.path.join(dest_dir, name)
        if os.path.abspath(src) != os.path.abspath(dst):
            shutil.move(src, dst)
        out.append(dst); print("  • filed", name, "->", dest_dir.replace(WORKSPACE + "/", ""))
    return out

def file_row(desc, fallback="", state_key=None, dest_dir=None):
    """A [ path text | Upload | source badge ] row. Auto-fills from
    WORKFLOW_STATE[state_key] when an upstream stage published it (green badge), and
    the Upload button files into dest_dir by role. Upload is repeatable."""
    val, from_prev = fallback, False
    if state_key and WORKFLOW_STATE.get(state_key):
        val, from_prev = WORKFLOW_STATE[state_key], True
    txt = W.Text(value=val, description=desc, style=STY, layout=TW())
    up  = W.Button(description=("Upload another" if from_prev else "Upload"),
                   icon="upload", tooltip="Upload a file from your computer to use here instead",
                   layout=W.Layout(width="150px"))
    bad = W.HTML(value=("<span style='color:#0a7'>&#10003; From the previous stage</span>"
                        if from_prev else ""))
    def _pick(_):
        filed = (upload_to(dest_dir) if dest_dir else (upload_here() or []))
        if filed:
            txt.value = filed[-1]
            bad.value = "<span style='color:#06c'>&#8593; Your upload (replaces the earlier file)</span>"
            up.description = "Upload another"
    up.on_click(_pick)
    return W.HBox([txt, up, bad]), txt

def ccd_row(target, desc="Or RCSB ligand code"):
    """[ RCSB ligand code | Get from RCSB ] under a reference-ligand row. Downloads the Chemical Component
    Dictionary 'ideal' SDF for a ligand's code (e.g. STI for imatinib) into the ligands folder and puts its
    path in `target`. That file is the authority for bond orders, charges and hydrogens; the coordinates
    always come from the pose, so its own (ideal, off-pocket) coordinates are never used as a pose."""
    code = W.Text(value="", description=desc, placeholder="e.g. STI", style=STY, layout=NW())
    btn  = W.Button(description="Get from RCSB", icon="download", layout=W.Layout(width="150px"),
                    tooltip="Download the RCSB Chemical Component Dictionary ideal SDF for this ligand code")
    msg  = W.HTML()
    def _get(_):
        c = code.value.strip().upper()
        if not re.fullmatch(r"[A-Z0-9]{1,5}", c):
            msg.value = "<span style='color:#c00'>&#10007; Give the ligand's code, 1 to 5 letters or digits (e.g. STI).</span>"; return
        url = "https://files.rcsb.org/ligands/download/%s_ideal.sdf" % c
        try:
            with urllib.request.urlopen(url, timeout=30) as r: data = r.read().decode("utf-8", "replace")
        except urllib.error.HTTPError as e:
            msg.value = ("<span style='color:#c00'>&#10007; RCSB has no ideal SDF for %s.</span>" % c if e.code == 404 else
                         "<span style='color:#c00'>&#10007; RCSB answered %s.</span>" % e.code); return
        except Exception as e:
            msg.value = "<span style='color:#c00'>&#10007; Could not reach RCSB: %s</span>" % str(e)[:120]; return
        if "$$$$" not in data or "M  END" not in data:
            msg.value = "<span style='color:#c00'>&#10007; RCSB did not return an SDF for %s.</span>" % c; return
        os.makedirs(LIGAND_DIR, exist_ok=True)
        dest = "%s/%s_ideal.sdf" % (LIGAND_DIR, c)
        open(dest, "w").write(data)
        target.value = dest
        msg.value = "<span style='color:#06c'>&#8593; RCSB ideal SDF for %s saved and used (chemistry only)</span>" % c
    btn.on_click(_get)
    return W.VBox([W.HBox([code, btn]), msg])

def pdb_row(target, desc="Or RCSB PDB entry", *, allow_expand_assembly=True):
    """[ RCSB PDB entry | Get from RCSB ] (+ optional biological-assembly expander)
    under a receptor or complex PDB row. Downloads the deposited PDB entry into
    receptor/ and puts its path in `target` without modifying coordinates. When the
    biological unit is a multimeric assembly (REMARK 350 BIOMT), ticking 'Expand
    biological assembly' reveals `dock2md expand-assembly` controls on demand."""
    code = W.Text(value="", description=desc, placeholder="e.g. 1IEP", style=STY, layout=NW())
    btn  = W.Button(description="Get from RCSB", icon="download", layout=W.Layout(width="150px"),
                    tooltip="Download this entry's PDB file from RCSB into the receptor folder")
    msg  = W.HTML()
    def _get(_):
        c = code.value.strip().upper()
        if not re.fullmatch(r"[0-9][A-Z0-9]{3}", c):
            msg.value = "<span style='color:#c00'>&#10007; Give the entry's 4-character PDB ID (e.g. 1IEP).</span>"; return
        url = "https://files.rcsb.org/download/%s.pdb" % c
        try:
            with urllib.request.urlopen(url, timeout=60) as r: data = r.read().decode("utf-8", "replace")
        except urllib.error.HTTPError as e:
            msg.value = ("<span style='color:#c00'>&#10007; RCSB has no PDB-format file for %s: check the ID (a very large "
                         "entry is only served as mmCIF; for that, download and upload a PDB file instead).</span>" % c if e.code == 404 else
                         "<span style='color:#c00'>&#10007; RCSB answered %s.</span>" % e.code); return
        except Exception as e:
            msg.value = "<span style='color:#c00'>&#10007; Could not reach RCSB: %s</span>" % str(e)[:120]; return
        if "ATOM  " not in data and "HETATM" not in data:
            msg.value = "<span style='color:#c00'>&#10007; RCSB did not return coordinates for %s.</span>" % c; return
        os.makedirs(RECEPTOR_DIR, exist_ok=True)
        dest = "%s/%s.pdb" % (RECEPTOR_DIR, c)
        open(dest, "w").write(data)
        target.value = dest
        msg.value = "<span style='color:#06c'>&#8593; RCSB entry %s saved and used</span>" % c
    btn.on_click(_get)
    rows = [W.HBox([code, btn])]
    if allow_expand_assembly:
        cb_asm = W.Checkbox(value=False, indent=False, layout=W.Layout(width="420px"),
                            description="Expand biological assembly (REMARK 350 BIOMT)")
        w_aid = W.Text(value="", description="Assembly ID", placeholder="blank unless multiple",
                       style=STY, layout=NW())
        w_kch = W.Text(value="", description="Keep chains", placeholder="e.g. A,B (blank = all)",
                       style=STY, layout=NW())
        b_asm = W.Button(description="Expand assembly", icon="cubes", layout=W.Layout(width="160px"),
                         tooltip="Run dock2md expand-assembly on the current PDB file")
        asm_panel = W.VBox([W.HBox([w_aid, w_kch, b_asm]),
                            W.HTML("<span style='color:#888'>Applies REMARK 350 BIOMT symmetry operators (plain deposited PDB only). Run once without 'Keep chains' to inspect chain IDs if needed.</span>")])
        def _sync_asm(*_):
            wshow(asm_panel, cb_asm.value)
        cb_asm.observe(_sync_asm, "value"); _sync_asm()
        def _run_asm(_):
            import html as _html
            rec = target.value.strip()
            if not rec or not os.path.isfile(rec):
                msg.value = "<span style='color:#c00'>&#10007; Select or download a deposited PDB file above before expanding an assembly.</span>"; return
            os.makedirs(RECEPTOR_DIR, exist_ok=True)
            base = os.path.splitext(os.path.basename(rec))[0]
            out_rec = os.path.join(RECEPTOR_DIR, f"{base}_assembly.pdb")
            cmd = DOCK2MD + ["expand-assembly", "-r", rec, "-o", out_rec]
            if w_aid.value.strip(): cmd += ["--assembly-id", w_aid.value.strip()]
            if w_kch.value.strip(): cmd += ["--keep-chains", w_kch.value.strip()]
            r = subprocess.run([str(a) for a in cmd], cwd="/content/Dock2MD", capture_output=True, text=True,
                               env=dict(os.environ, MPLBACKEND="Agg"))
            append_command_log(cmd, r.returncode)
            txt = ((r.stdout or "") + "\n" + (r.stderr or "")).strip()
            if r.returncode == 0 and os.path.isfile(out_rec):
                target.value = out_rec
                short = _html.escape("\n".join(txt.splitlines()[-6:])) if txt else "written"
                msg.value = f"<span style='color:#0a7'>&#10003; Expanded assembly saved &rarr; <code>{_html.escape(out_rec)}</code></span><pre style='margin:4px 0;font-size:11px'>{short}</pre>"
            else:
                msg.value = "<span style='color:#c00'>&#10007; expand-assembly refused or failed:</span><pre style='margin:4px 0;font-size:11px'>" + _html.escape(txt[-800:]) + "</pre>"
        b_asm.on_click(lambda b: run_with_busy_guard(b, lambda: _run_asm(b)))
        rows += [cb_asm, asm_panel]
    rows.append(msg)
    return W.VBox(rows)

def published_badge(path, note="Later stages pre-fill this automatically (re-run the next stage's cell if its form is already open, or use Upload there to pick another file)."):
    """Green 'output published' banner a stage shows after a successful run."""
    import html as _html
    note_html = f"<br><span style='font-weight:400;color:#888'>{_html.escape(note)}</span>" if note else ""
    return W.HTML("<div style='color:#0a7;font-weight:600'>&#10003; Saved &rarr; <code>%s</code>%s</div>" % (_html.escape(str(path)), note_html))

# --- shared form styling (keeps every stage's form visually consistent & clean) ---
def section_header(text):
    """A tidy, accented section label used inside the reactive forms -- replaces plain
    bold text so grouped fields read as clear, consistent sections."""
    return W.HTML("<div style='margin:16px 0 6px;padding:0 0 3px;border-bottom:1px solid __RULE__;"
                  "font-family:__HEAD_FONT__;font-weight:600;font-size:1.2em;letter-spacing:.01em'>%s</div>" % text)

def form_ready(msg="Form ready."):
    """A confirmation banner shown at the TOP of a form once its cell has run, so it's
    obvious the ipywidgets form loaded (the one-time cost of a reactive, engine-aware form)."""
    return W.HTML("<div style='margin:2px 0 8px;padding:8px 12px;border-radius:8px;"
                  "background:rgba(68,147,248,.12);border:1px solid rgba(68,147,248,.45)'>"
                  "&#10003; <b>%s</b></div>" % msg)

# --- shared pose selector (maps friendly choices to the CLI's --pose expression) ---
# Every returned docking pose is ranked 1..N by the engine's own score. Stages that
# reconstruct/analyse poses default to the single best (pose 1); this control lets a
# user widen that to a range or every pose. "All poses" is capped at the Num modes that Stage 3
# used (WORKFLOW_STATE["num_modes"], 9 if poses came from elsewhere): `interactions` drops
# out-of-range pose numbers silently, but `build`/`batch` report each missing pose as a skip, so an
# open-ended range such as 1-999 made about 990 skip lines per compound.
_POSE_PRESETS = {
    "Best pose only (1)": "1",
    "Top 3 poses (1-3)": "1-3",
    "All poses (up to Num modes)": "ALL",
    "Custom…": None,
}
def pose_selector(default="Best pose only (1)"):
    """Return (widgets_to_display, get_value) for a reactive pose picker. `get_value()`
    yields a --pose expression like '1', '1-3', '1-9', or a custom '1,2,4'."""
    sel = W.Dropdown(options=list(_POSE_PRESETS), value=default,
                     description="Pose(s)", style=STY, layout=W.Layout(width="360px"))
    txt = W.Text(value="1", placeholder="e.g. 1  |  1-3  |  1,2,4  |  1-3,7",
                 description="Custom poses", style=STY, layout=TW())
    note = W.HTML("<span style='color:#888'>Poses are numbered best first by docking score. "
                  "More poses mean more complexes and interaction rows; Stage 5’s ranking keeps one row per compound.</span>")
    def _sync(*_):
        txt.layout.display = "" if sel.value == "Custom…" else "none"
    sel.observe(_sync, "value"); _sync()
    def get_value():
        preset = _POSE_PRESETS[sel.value]
        if preset == "ALL":
            return "1-%d" % max(1, int(WORKFLOW_STATE.get("num_modes", 9)))
        return preset if preset is not None else (txt.value.strip() or "1")
    return [sel, txt, note], get_value

def gnina_score_selector(engine_dd):
    """Return (widget, get_value) for GNINA's score term (--gnina-score / docking.gnina_score),
    shown only while engine_dd is 'gnina'. get_value() -> the term, or None for any other
    engine (the package default, cnnscore, then applies)."""
    dd = W.Dropdown(options=["cnnscore", "cnnaffinity", "minimizedaffinity"], value="cnnscore",
                    description="GNINA score", style=STY)
    note = W.HTML("<span style='color:#888'>Which GNINA value counts as the docking score: CNN pose score "
                  "(0–1, higher is better; the default, as GNINA orders its own poses by it), CNN affinity (higher is better), or the minimized "
                  "Vina-style affinity (kcal/mol, lower is better). Set the score threshold on the same scale.</span>")
    box = W.VBox([dd, note])
    engine_dd.observe(lambda *_: wshow(box, engine_dd.value == "gnina"), names="value")
    wshow(box, engine_dd.value == "gnina")
    return box, (lambda: dd.value if engine_dd.value == "gnina" else None)

def keep_toggle(label, default_dir):
    """Return (widgets, get_dir) for an opt-in retention control: a checkbox that,
    when ticked, reveals a target-folder field. get_dir() -> path or None (transient)."""
    cb  = W.Checkbox(value=False, indent=False, layout=W.Layout(width="520px"), description=label)
    txt = W.Text(value=default_dir, description="→ folder", style=STY, layout=TW())
    def _sync(*_):
        txt.layout.display = "" if cb.value else "none"
    cb.observe(_sync, "value"); _sync()
    def get_dir():
        return txt.value.strip() if cb.value and txt.value.strip() else None
    return [cb, txt], get_dir

class Progress:
    """Reusable live execution UI (AlphaFold-style): a title, a bar, the current task,
    an elapsed timer, and an optional checklist of phases. Usage:
        p = Progress("Stage 3 - Docking", steps=[...]); box = p.widget()
        with out: display(box)
        p.start("Validating inputs"); p.step("Docking"); ...; p.finish(ok=True)
    A background thread updates the elapsed clock live while a command runs; when phase
    percentages aren't known, the bar shimmers (indeterminate) instead of standing still."""
    def __init__(self, title, steps=None):
        self.title = title; self.steps = list(steps or []); self.cur = -1
        self._t0 = None; self._run = False; self._shim = 0; self._det = None
        self.w_title  = W.HTML()
        self.bar      = W.FloatProgress(min=0, max=100, value=0, layout=W.Layout(width="70%"))
        self.w_task   = W.HTML()
        self.w_elapsed= W.HTML()
        self.w_check  = W.HTML()
        self.box = W.VBox([self.w_title, self.bar, self.w_task, self.w_elapsed, self.w_check])
    def widget(self): return self.box
    def _render_check(self, failed=False):
        rows = []
        for i, s in enumerate(self.steps):
            if   i <  self.cur:            mark, col = "&#10003;", "#0a7"   # done
            elif i == self.cur and failed: mark, col = "&#10007;", "#c00"   # failed here
            elif i == self.cur:            mark, col = "&#9654;",  "#06c"   # running
            else:                          mark, col = "&#9675;",  "#999"   # pending
            rows.append("<div style='color:%s'>%s&nbsp; %s</div>" % (col, mark, s))
        self.w_check.value = "".join(rows)
    def start(self, task=""):
        self._t0 = time.time(); self._run = True
        self.w_title.value = "<b style='font-family:__HEAD_FONT__;font-size:1.15em'>%s</b>" % self.title
        self.cur = 0 if self.steps else -1
        self.update(task); self._render_check()
        threading.Thread(target=self._tick, daemon=True).start()
    def _tick(self):
        while self._run:
            el = int(time.time() - self._t0)
            self.w_elapsed.value = "<span style='color:#888'>Elapsed: %02d:%02d</span>" % (el // 60, el % 60)
            if self._det is not None:
                done, total = self._det                          # real N/total -- exact, no shimmer
                self.bar.value = min(100.0, 100.0 * done / max(total, 1))
            elif self.steps:
                base = 100.0 * self.cur / max(len(self.steps), 1)
                self._shim = (self._shim + 4) % 12
                self.bar.value = min(99.0, base + self._shim)   # gentle shimmer within the step
            else:
                self.bar.value = (self.bar.value + 4) % 100      # indeterminate
            time.sleep(1)
    def step(self, name=None):
        if name and name in self.steps: self.cur = self.steps.index(name)
        else: self.cur = min(self.cur + 1, len(self.steps) - 1)
        self._render_check()
    def update(self, task):
        self.w_task.value = ("<b>Now:</b> %s" % task) if task else ""
    def count(self, done, total, task=None):
        """Switch the bar to a REAL determinate fraction (done/total) -- e.g. ligands
        completed out of the discovered library size -- instead of the per-phase shimmer."""
        self._det = (done, total)
        if task: self.update(task)
    def finish(self, ok=True, task=None):
        self._run = False
        if ok and self.steps: self.cur = len(self.steps)   # all-done only on success;
        # on failure leave self.cur at the phase actually reached (shown as a red X)
        self.bar.value = 100; self.bar.bar_style = "success" if ok else "danger"
        self._render_check(failed=not ok)
        el = int(time.time() - (self._t0 or time.time()))
        self.w_elapsed.value = "<span style='color:%s'>%s in %02d:%02d</span>" % (
            ("#0a7" if ok else "#c00"), ("Done" if ok else "Failed"), el // 60, el % 60)
        self.update(task or ("Complete" if ok else "Failed: the messages below say why"))

# Library notices that say nothing about the result (MDAnalysis reading a plain PDB,
# no netCDF writer; RDKit re-tagging a 2D-labelled mol2). Kept in the full log, not
# shown or counted, so the first warnings on screen are the ones worth reading.
_BENIGN_NOTICES = ("netcdf4 is not available", "found no information for attr",
                   "molecule is tagged as 2d",
                   "found missing chainids",   # MDAnalysis writing a PDB whose waters/ions carry no chain
                   "redefining '[electric_potential]'",           # pint unit registry (via OpenFF)
                   "pdb file is missing resid information",       # MDAnalysis reading a ligand-only PDB
                   "dcdreader currently makes independent timesteps")   # MDAnalysis 3.0 deprecation notice

def sh_stream(args, cwd="/content/Dock2MD", on_line=None, verbose=False):
    """Run a dock2md command and keep its output readable. Live: the command, then
    only WARNING/ERROR lines (the first few; the rest are counted). On failure: the
    last lines of the log. Always: the full log in a collapsed section.
    verbose=True streams every line (the Advanced cell uses it). on_line still sees
    every line, so Progress callbacks work unchanged."""
    print("$", " ".join(shlex.quote(str(a)) for a in args), flush=True)
    # Unbuffered child output (live lines), and a plain matplotlib backend: Colab sets
    # MPLBACKEND to its inline backend, which the conda Python cannot load, so any
    # child that imports matplotlib (e.g. ADMET-AI) would crash.
    _env = dict(os.environ, PYTHONUNBUFFERED="1", MPLBACKEND="Agg")
    p = subprocess.Popen([str(a) for a in args], cwd=cwd, text=True, bufsize=1, env=_env,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    full, shown, n_warn, manifest_refused, _in_refusal = [], set(), 0, False, False
    import re as _re
    try:
        for line in p.stdout:
            full.append(line.rstrip("\n"))
            low = line.lstrip().lower()
            _head = low.startswith(("error", "expected:", "found:", "suggestion:", "suggested fix:", "traceback", "dock2md_outcome:")) or " failed:" in low
            if low.startswith(("expected:", "found:", "suggestion:", "suggested fix:")):
                _in_refusal = True
            elif _in_refusal and (line.startswith((" ", "\t")) or not line.strip()):
                pass
            else:
                _in_refusal = False
            is_err = _head or _in_refusal
            # A Python warning is two lines: "path:N: SomeWarning: message", then the source
            # line ("  warnings.warn("). Show the first, never the second.
            _pyw = _re.search(r"\b[A-Za-z]*Warning: (.*)", line)
            if verbose:
                print(line, end="")
            elif any(n in low for n in _BENIGN_NOTICES):
                shown.add(len(full) - 1)
            elif is_err:
                if not low.startswith("dock2md_outcome:") and not (_in_refusal and not line.strip()):
                    print(line, end="")
                shown.add(len(full) - 1)
            elif low.startswith("warnings.warn("):
                shown.add(len(full) - 1)
            elif _pyw and not low.startswith("warning"):
                n_warn += 1
                if n_warn <= 5: print("WARNING:", _pyw.group(1).strip()); shown.add(len(full) - 1)
            elif low.startswith("warning"):
                n_warn += 1
                if n_warn <= 5: print(line, end=""); shown.add(len(full) - 1)
            # Package refusal (#179): the output folder already holds ANOTHER run's
            # run_manifest.json. The forms can't pass --overwrite-manifest, so say
            # what to change here rather than only echoing the CLI's own advice.
            if "Run manifest" in line and "belongs to" in line: manifest_refused = True
            if on_line:
                try: on_line(line)
                except Exception: pass
    except KeyboardInterrupt:
        # Interrupting the cell must also stop the command, or it keeps running unseen.
        p.terminate()
        try: p.wait(timeout=15)
        except subprocess.TimeoutExpired: p.kill()
        append_command_log(args, 130, cwd=cwd)
        print("✗ Interrupted: the running command was stopped.")
        return 130
    p.wait()
    append_command_log(args, p.returncode, cwd=cwd)
    if n_warn > 5 and not verbose:
        print(f"… {n_warn - 5} more warning(s) in the full log below.")
    if p.returncode == 0:
        print("✓ done")
    else:
        if not verbose:
            # Only what the live output hasn't shown yet (e.g. a traceback body);
            # routine INFO lines stay in the full log below.
            tail = [l for i, l in enumerate(full[-15:], len(full) - len(full[-15:]))
                    if i not in shown and not l.lstrip().startswith("INFO")]
            print(f"✗ Failed (exit code {p.returncode})" + (". Last lines of the log:" if tail else ""))
            if tail: print("\n".join("   " + l for l in tail))
        if manifest_refused:
            print("→ That output folder already holds another run (its run_manifest.json). Give this\n"
                  "   form its own output folder. To replace that record on purpose, run the same command\n"
                  "   with --overwrite-manifest in the 'Advanced · run any Dock2MD command' cell.")
    if full and not verbose:
        import html as _html
        acc = W.Accordion(children=[W.HTML("<pre style='max-height:420px;overflow:auto;font-size:11px'>"
                                           + _html.escape("\n".join(full)) + "</pre>")])
        acc.set_title(0, f"Full log ({len(full)} lines)"); acc.selected_index = None
        if "widget_theme_css" in globals(): display(widget_theme_css())
        display(acc)
    return p.returncode

print(f"✓ Workspace ready for project '{PROJECT_NAME}':")
subprocess.run(["find", WORKSPACE, "-maxdepth", "1", "-type", "d"])
print("✓ Stage forms ready. Next: §6 checks what this runtime can run.")
''')

code(r'''
#@title §6 · Check what this runtime can run { display-mode: "form" }
#@markdown Key: ✓ ready · ✗ missing and needed ·
#@markdown `·` not part of the environment you picked (e.g. MD tools under `docking-analysis`).
#@markdown The full `dock2md doctor` report is in the collapsed section at the bottom.
import importlib, os, shutil, subprocess, sys
import ipywidgets as W
from IPython.display import display
importlib.invalidate_caches()   # so freshly §4-installed packages are seen, not cached-missing

def _ver(mod):
    try:
        m = importlib.import_module(mod); return getattr(m, "__version__", "installed")
    except Exception: return None

def _row(label, present, detail, tier):
    if present:         mark, note = "✓", str(detail)
    elif tier == "core":  mark, note = "✗", "missing and needed: re-run §4"
    elif tier == "admet": mark, note = "·", "optional (installed by §4 for Stage 2 ADMET filtering)"
    elif tier == "md":    mark, note = "·", "MD only (md-gromacs / md-openmm)"
    else:                 mark, note = "·", "optional (install in §4b)"
    print(f"  {mark} {label:<28} {note}")

try:
    import importlib.metadata as _md; _d2m = _md.version("dock2md")
except Exception: _d2m = "not installed — run §4"
_gpu = subprocess.run("nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>/dev/null",
                      shell=True, capture_output=True, text=True).stdout.strip()
print(f"Python {'.'.join(map(str, sys.version_info[:3]))} · Dock2MD {_d2m} · GPU: {_gpu or 'none (fine for docking; MD needs one)'}")

core_missing = []
print("\nPython packages   (core = every environment · md = MD environments only)")
for label, mod, tier in [("rdkit","rdkit","core"),("plip","plip","core"),("openbabel","openbabel","core"),
                         ("meeko","meeko","core"),("gemmi","gemmi","core"),("scipy","scipy","core"),
                         ("pyyaml","yaml","core"),("spyrmsd","spyrmsd","core"),
                         ("admet_ai","admet_ai","admet"),
                         ("openff.toolkit","openff.toolkit","md"),
                         ("openff.interchange","openff.interchange","md"),("openmmforcefields","openmmforcefields","md"),
                         ("MDAnalysis","MDAnalysis","md"),("openmm","openmm","md")]:
    v = _ver(mod)
    if not v and tier == "core": core_missing.append(label)
    _row(label, bool(v), v, tier)
_ob = _ver("openbabel")
if _ob and not str(_ob).startswith(("3.1.1", "3.1.0")):   # the declared 3.1.1 self-reports 3.1.0
    print(f"  ℹ Open Babel {_ob}: Dock2MD's documented environment uses 3.1.1, which conda-forge does not\n"
          f"    build for Python {sys.version_info[0]}.{sys.version_info[1]}. Protonation, and so some PLIP interactions, can differ\n"
          "    between the two versions — keep this in mind when comparing with results from a local install.")
_rd = _ver("rdkit")
if _rd:
    print(f"  ℹ RDKit {_rd}: the §4 tiers can resolve different RDKit patch releases (seen on 2026-11-10: 2026.03.6 in\n"
          "    docking-analysis, 2026.03.1 in md-gromacs). The version in use is recorded in the Reproducibility Card.")

print("\nExternal tools")
for label, binname, tier in [("GROMACS (gmx)","gmx","md"),("ACPYPE","acpype","md"),("antechamber","antechamber","md"),
                             ("Vina","vina","engine"),("Smina","smina","engine"),("GNINA","gnina","engine"),
                             ("rDock (rbdock)","rbdock","engine"),("rDock cavity (rbcavity)","rbcavity","engine"),
                             ("AutoDock4","autodock4","engine"),("AutoDock4 grid (autogrid4)","autogrid4","engine")]:
    p = shutil.which(binname); _row(label, bool(p), p, tier)
if shutil.which("gmx"):
    _gs = subprocess.run("gmx --version 2>/dev/null | grep -i 'GPU support'", shell=True,
                         capture_output=True, text=True).stdout.strip()
    if _gs: print("  ", _gs)

# One-line verdict: what can this runtime run right now?
_engines = [b for b in ("vina", "smina", "gnina", "rbdock", "autodock4") if shutil.which(b)]
_md = [n for n, ok in (("GROMACS", shutil.which("gmx")), ("OpenMM", _ver("openmm"))) if ok]
if core_missing:
    print(f"\n✗ Not ready: core packages missing ({', '.join(core_missing)}). Re-run §4.")
else:
    print("\n✓ Ready — docking: " + (", ".join(_engines) or "no engine yet (install one in §4b)")
          + " · MD: " + (", ".join(_md) + ("" if _gpu else " (no GPU attached)") if _md else "not installed"))

# The package's own check (runs in the same Python the stages use, via §5's resolver).
# It lists every optional tool for every tier, so it is collapsed; exit code 1 just
# means something optional is absent.
try:
    _doc = subprocess.run(DOCK2MD + ["doctor"], capture_output=True, text=True, timeout=300,
                          env=dict(os.environ, MPLBACKEND="Agg"))
    _txt = (_doc.stdout + _doc.stderr).strip()
    _ok, _miss = _txt.count("[OK"), _txt.count("[MISSING]")
    # BROKEN = installed but unusable (e.g. a PyPI Open Babel shadowing conda's);
    # never expected, so it is shown, not collapsed.
    _broken = [l for l in _txt.splitlines() if l.startswith("[BROKEN")]
    for _l in _broken: print("✗", _l)
    _box = W.Output()
    with _box: print(_txt)
    _acc = W.Accordion(children=[_box])
    _acc.set_title(0, f"dock2md doctor — {_ok} OK · {_miss} not installed (normal for other environments)"
                      + (f" · {len(_broken)} BROKEN" if _broken else ""))
    _acc.selected_index = 0 if _broken else None
    if "widget_theme_css" in globals(): display(widget_theme_css())
    display(_acc)
except NameError:
    print("ℹ The dock2md doctor report needs §5: run §5, then this cell again.")
except Exception as e:
    print(f"⚠ dock2md doctor could not run: {e}")
''')

code(r'''
#@title §7 · Upload files or connect Google Drive (optional) { display-mode: "form" }
#@markdown **Upload** sorts your files by type into receptor, ligands, docking output or config
#@markdown (a `.zip` is unpacked). **Mount Google Drive** keeps results between sessions.
#@markdown A `.pdbqt` uploaded here counts as docking output; for a `.pdbqt` receptor, use the **Upload** button in the stage.
UPLOAD_FROM_COMPUTER = True   #@param {type:"boolean"}
MOUNT_GOOGLE_DRIVE   = False  #@param {type:"boolean"}

import os, glob
if UPLOAD_FROM_COMPUTER:
    print("Choose file(s) to upload:")
    upload_here()                       # shared helper from §5 — picks + classifies
if MOUNT_GOOGLE_DRIVE:
    from google.colab import drive
    drive.mount("/content/drive")
    print("✓ Google Drive connected at /content/drive. Use paths under /content/drive/MyDrive/… in the stages, "
          f"or copy files into {WORKSPACE}.")

def _count(path):
    ext = os.path.splitext(path)[1].lower()
    try:
        if ext == ".sdf": return open(path, errors="ignore").read().count("$$$$")
        if ext in (".smi",".smiles"): return sum(1 for l in open(path, errors="ignore") if l.strip())
    except Exception: pass
    return 0
n_ligands = sum(_count(p) for p in glob.glob(f"{LIGAND_DIR}/*") if os.path.isfile(p))
print("\nIn your project now:")
print("  receptor present     :", "✓" if glob.glob(f"{RECEPTOR_DIR}/*") else "✗")
print("  ligand(s) present    :", "✓" if glob.glob(f"{LIGAND_DIR}/*") else "✗",
      (f"— batch ({n_ligands} molecules)" if n_ligands > 1 else ""))
print("  docking output present:", "✓" if glob.glob(f"{DOCKING_DIR}/*") else "✗")
_rec = sorted(glob.glob(f"{RECEPTOR_DIR}/*.pdb") + glob.glob(f"{RECEPTOR_DIR}/*.pdbqt"))
_lig = sorted(p for p in glob.glob(f"{LIGAND_DIR}/*") if os.path.isfile(p))
if _rec or _lig:
    print("\n➡ Files found (the stage forms look for receptor/receptor.pdb and ligands/library.sdf; "
          "if yours are named differently, type the path or use Upload in the stage):")
    if _rec: print(f"     receptor = {_rec[0]}")
    if _lig: print(f"     ligands  = {_lig[0]}")
print("\nTip: every stage form also has Upload buttons on its input rows.")
''')

# --- Workspace tools: browse / clear -----------------------------------------
codeui(r'''
#@title ▶ §7b · Workspace tools (show / clear) { display-mode: "form" }
#@markdown **Show files** lists everything in your project. **Delete files…** empties one folder (or all
#@markdown of them) and clears downstream state for that folder after you tick confirmation.
import os, glob
import ipywidgets as W
from IPython.display import display

_dirs = {
    "outputs": OUT_DIR,
    "receptor": RECEPTOR_DIR,
    "ligands": LIGAND_DIR,
    "docking": DOCKING_DIR,
    "reconstructed_ligands": RECON_LIG_DIR,
    "configs": CONFIG_DIR,
    "run": RUN_DIR,
    "chembl": os.path.join(WORKSPACE, "chembl"),
    "charmm_gui": os.path.join(WORKSPACE, "charmm_gui"),
    "rescoring": os.path.join(WORKSPACE, "rescoring"),
    "validation": os.path.join(OUT_DIR, "validation"),
    "ALL of project": WORKSPACE,
}
w_which = W.Dropdown(options=list(_dirs), value="outputs",
                     description="Folder", style={"description_width": "90px"})
cb_confirm = W.Checkbox(value=False, indent=False, layout=W.Layout(width="430px"),
                        description="I understand this permanently deletes the selected folder(s)")
b_show  = W.Button(description="Show files", icon="folder-open", button_style="info", layout=W.Layout(width="160px"))
b_clear = W.Button(description="Delete files…", icon="trash", button_style="warning", layout=W.Layout(width="180px"))
out = W.Output()
def _on_show(_):
    out.clear_output()
    with out:
        entries = sorted(os.path.join(r, fn) for r, ds, fs in os.walk(WORKSPACE) for fn in [*ds, *fs])
        print("%s  (%d entries)" % (WORKSPACE, len(entries)))
        if not entries: print("  (empty)")
        for p in entries:
            rel = p.replace(WORKSPACE + "/", "")
            print("  %s/" % rel if os.path.isdir(p) else "  %-55s %6.0f KB" % (rel, os.path.getsize(p) / 1024))
def _on_clear(_):
    out.clear_output()
    with out:
        if not cb_confirm.value:
            print("✗ Tick 'I understand this permanently deletes the selected folder(s)' first.")
            return
        which = w_which.value
        target = _dirs[which]; n = 0
        if os.path.exists(target):
            for root, dirs, files in os.walk(target, topdown=False):
                for fn in files:
                    os.remove(os.path.join(root, fn)); n += 1
                for dn in dirs:
                    dp = os.path.join(root, dn)
                    if not os.listdir(dp): os.rmdir(dp)
        for d in (RECEPTOR_DIR, LIGAND_DIR, DOCKING_DIR, RECON_LIG_DIR, OUT_DIR, CONFIG_DIR, RUN_DIR, POSES_DIR):
            os.makedirs(d, exist_ok=True)
        if which == "ALL of project":
            WORKFLOW_STATE.clear()
        else:
            abs_t = os.path.abspath(target)
            for k, v in list(WORKFLOW_STATE.items()):
                if isinstance(v, str):
                    abs_v = os.path.abspath(v)
                    if abs_v == abs_t or abs_v.startswith(abs_t + os.sep):
                        WORKFLOW_STATE.pop(k, None)
            if which == "configs":
                WORKFLOW_STATE.pop("filter_cfg", None)
            if which == "docking":
                WORKFLOW_STATE.pop("num_modes", None)
        cb_confirm.value = False
        print("✓ Cleared '%s': %d file(s) deleted. Downstream state updated cleanly." % (which, n))
b_show.on_click(_on_show); b_clear.on_click(_on_clear)
display(W.VBox([b_show, W.HBox([w_which, b_clear]), cb_confirm, out]))
''')

# =============================================================================
md(r"""
---
# 🧪 Stage 2 · Library filtering *(optional)*
**Build a ChEMBL active/inactive library or filter your own compounds before 3D preparation and docking.**

- **Criteria:** molecular properties (MW, logP, HBD/HBA, TPSA, rotatable bonds), drug-likeness (QED, 0–1, higher is more drug-like), structural alerts, and predicted ADMET.
- **Efficiency & provenance:** filtering runs before 3D embedding, and every excluded compound is recorded with its exclusion reason. Saved filters apply automatically in **Stage 3**.
- **Caveat:** pre-filled limits are general rules of thumb, not target-specific thresholds — check the **Preview filters** count before saving so overly strict cutoffs do not discard active compounds prematurely.""")

codeui(r'''
#@title ▶ Stage 2 · Open form { display-mode: "form" }
import ipywidgets as W
from IPython.display import display

pf_on = W.Checkbox(value=False, description="Filter by molecular properties",
                   indent=False, layout=W.Layout(width="380px"))
# One [min | max] pair per descriptor (property_filter.descriptors.<name>: {min, max}).
_DESC = [("molecular_weight", "MW", "500"), ("logp", "logP", "5"), ("hbd", "H-bond donors", "5"),
         ("hba", "H-bond acceptors", "10"), ("tpsa", "TPSA", "140"), ("rotatable_bonds", "Rotatable bonds", "10")]
_rng = {k: (W.Text(value="", description=f"{lbl} min", style=STY, layout=NW()),
            W.Text(value=mx, description=f"{lbl} max", style=STY, layout=NW())) for k, lbl, mx in _DESC}
pf_box = W.VBox([W.HBox(list(_rng[k])) for k, _, _ in _DESC] +
                [W.HTML("<span style='color:#888'>A compound must meet every limit you set; leave a field blank to skip it.</span>")])

# QED (druglikeness_filter, Bickerton 2012) and structural alerts (structural_alert_filter,
# RDKit FilterCatalog; a compound matching ANY ticked catalog is removed).
dl_on = W.Checkbox(value=False, description="Filter by drug-likeness (QED, 0–1)",
                   indent=False, layout=W.Layout(width="380px"))
qed_min = W.Text(value="0.5", description="QED min (0-1)", style=STY, layout=NW())
sa_on = W.Checkbox(value=False, description="Remove compounds with structural alerts",
                   indent=False, layout=W.Layout(width="380px"))
_cat = {c: W.Checkbox(value=(c == "pains"), description=lbl, indent=False, layout=W.Layout(width="200px"))
        for c, lbl in [("pains", "PAINS"), ("brenk", "Brenk"), ("nih", "NIH"), ("zinc", "ZINC")]}
sa_box = W.VBox([W.HBox(list(_cat.values())),
                 W.HTML("<span style='color:#888'>Removes any compound that matches a ticked list. PAINS: groups that fool many assays · Brenk: reactive or toxic groups.</span>")])

ad_on = W.Checkbox(value=False, description="Filter by predicted ADMET (ADMET-AI model)",
                   indent=False, layout=W.Layout(width="380px"))
bbb  = W.Text(value="", description="BBB prob. min",  style=STY, layout=NW())
herg = W.Text(value="", description="hERG prob. max", style=STY, layout=NW())
ames = W.Text(value="", description="Ames prob. max", style=STY, layout=NW())
dili = W.Text(value="", description="DILI prob. max", style=STY, layout=NW())
ad_box = W.VBox([W.HBox([bbb, herg]), W.HBox([ames, dili]),
                 W.HTML("<span style='color:#888'>Predicted probabilities, 0–1; leave blank to skip one. Dock2MD suggests no universal cutoffs: set them for your project. BBB: crosses the blood–brain barrier · hERG: heart-channel block · Ames: mutagenic · DILI: liver injury.</span>")])

def _sync(*_):
    wshow(pf_box, pf_on.value); wshow(ad_box, ad_on.value)
    wshow(qed_min, dl_on.value); wshow(sa_box, sa_on.value)
for _w in (pf_on, ad_on, dl_on, sa_on): _w.observe(_sync, names="value")

def _build(errs=None):
    if errs is None: errs = []
    cfg = {}
    if pf_on.value:
        desc = {}
        for k, lbl, _ in _DESC:
            is_int = k in ("hbd", "hba", "rotatable_bonds")
            lo_min = None if k == "logp" else 0
            lo, e1 = _parse_num(_rng[k][0].value, f"{lbl} min", kind=(int if is_int else float), lo=lo_min)
            hi, e2 = _parse_num(_rng[k][1].value, f"{lbl} max", kind=(int if is_int else float), lo=lo_min)
            if e1: errs.append(e1)
            if e2: errs.append(e2)
            if lo is not None and hi is not None and lo > hi:
                errs.append(f"{lbl}: min ({lo}) cannot exceed max ({hi}).")
            b = {kk: v for kk, v in (("min", lo), ("max", hi)) if v is not None}
            if b: desc[k] = b
        if desc: cfg["property_filter"] = {"enabled": True, "descriptors": desc}
    if dl_on.value:
        qv, qe = _parse_num(qed_min.value, "QED min", kind=float, lo=0.0, hi=1.0)
        if qe: errs.append(qe)
        elif qv is None: errs.append("QED min: enter a cutoff between 0 and 1 (or untick drug-likeness filtering).")
        else: cfg["druglikeness_filter"] = {"enabled": True, "qed": {"min": qv}}
    if sa_on.value and any(cb.value for cb in _cat.values()):
        cfg["structural_alert_filter"] = {"enabled": True,
                                          **{c: {"enabled": cb.value} for c, cb in _cat.items()}}
    elif sa_on.value:
        errs.append("Structural alerts enabled, but no catalog is ticked.")
    if ad_on.value:
        ad = {"enabled": True}
        for name, widget, bound_key in (("BBB", bbb, "probability_min"),
                                        ("hERG", herg, "probability_max"),
                                        ("Ames", ames, "probability_max"),
                                        ("DILI", dili, "probability_max")):
            v, err = _parse_num(widget.value, f"ADMET {name}", kind=float, lo=0.0, hi=1.0)
            if err: errs.append(err)
            elif v is not None: ad[name.lower()] = {"enabled": True, bound_key: v}
        if len(ad) > 1:
            cfg["admet_filter"] = ad   # current name ('admet_prediction' is deprecated)
        elif not errs:
            errs.append("Predicted ADMET filter is enabled, but all four cutoffs are blank — enter at least one cutoff (0–1) or untick ADMET filtering.")
    return None if errs else cfg

out = W.Output()
b_save = W.Button(description="Save filters", icon="save", button_style="success", layout=W.Layout(width="180px"))
b_yaml = W.Button(description="Show filter settings (YAML)", icon="eye", layout=W.Layout(width="250px"))
def _on_save(_):
    out.clear_output()
    with out:
        import yaml
        errs = []; cfg = _build(errs)
        if errs:
            for e in errs: print("✗", e)
            return
        WORKFLOW_STATE["filter_cfg"] = cfg
        if cfg: print("✓ Saved. Stage 3 applies these filters when it docks:\n"); print(yaml.safe_dump(cfg, sort_keys=False))
        else: WORKFLOW_STATE.pop("filter_cfg", None); print("ℹ No filters set, so Stage 3 docks every ligand.")
def _on_yaml(_):
    out.clear_output()
    with out:
        import yaml
        errs = []; cfg = _build(errs)
        if errs:
            for e in errs: print("✗", e)
            return
        print(yaml.safe_dump(cfg, sort_keys=False) if cfg else "(no filters set)")
b_save.on_click(_on_save); b_yaml.on_click(_on_yaml)

# Preview: run the same filters on a library now (`dock2md filter`) -- nothing is docked.
# The standalone filter file names its sections differently (filter_config_merge.py).
_TO_FILTER_FILE = {"property_filter": "physicochemical", "druglikeness_filter": "druglikeness",
                   "structural_alert_filter": "structural_alerts", "admet_filter": "admet"}
r_plib, t_plib = file_row("Library to preview", LIGAND_DIR + "/library.sdf", "ligands", dest_dir=LIGAND_DIR)
t_psmc = W.Text(value="", description="SMILES column", placeholder="auto", style=STY, layout=NW())
t_pidc = W.Text(value="", description="ID column", placeholder="auto", style=STY, layout=NW())
t_psht = W.Text(value="", description="XLSX sheet", placeholder="only if >1 sheet", style=STY, layout=NW())
ptbl_box = W.VBox([W.HBox([t_psmc, t_pidc, t_psht]), W.HTML(
    "<span style='color:#888'>Optional column names for CSV/TSV/XLSX preview tables (blank = auto-detect).</span>")])
def _plib_sync(*_):
    wshow(ptbl_box, t_plib.value.lower().endswith((".csv", ".tsv", ".xlsx")))
t_plib.observe(_plib_sync, names="value"); _plib_sync()
b_prev = W.Button(description="Preview filters", icon="filter", layout=W.Layout(width="180px"))
def _on_prev(_):
    out.clear_output()
    with out:
        import yaml, csv
        from collections import Counter
        errs = []; cfg = _build(errs)
        if errs:
            for e in errs: print("✗", e)
            return
        if not cfg: print("✗ Turn on at least one filter first."); return
        if not os.path.exists(t_plib.value): print("✗ Ligand library not found (upload it on the row above):", t_plib.value); return
        fdoc = {_TO_FILTER_FILE[k]: v for k, v in cfg.items() if k in _TO_FILTER_FILE}
        fpath = CONFIG_DIR + "/filtering_preview.yaml"; os.makedirs(CONFIG_DIR, exist_ok=True)
        with open(fpath, "w") as f: yaml.safe_dump(fdoc, f, sort_keys=False)
        pdir = OUT_DIR + "/filter_preview"; os.makedirs(pdir, exist_ok=True)
        cmd = DOCK2MD + ["filter", "--ligands", t_plib.value, "--filter-config", fpath,
                         "-o", pdir + "/passed.csv", "--summary", pdir + "/summary.csv", "--overwrite"]
        if t_plib.value.lower().endswith((".csv", ".tsv", ".xlsx")):
            flag(cmd, "--smiles-column", t_psmc.value.strip())
            flag(cmd, "--id-column", t_pidc.value.strip())
            flag(cmd, "--sheet", t_psht.value.strip())
        rc = sh_stream(cmd)
        if rc != 0 or not os.path.exists(pdir + "/summary.csv"): return
        rows = list(csv.DictReader(open(pdir + "/summary.csv")))
        print(f"\n{len(rows)} compounds: " + ", ".join(f"{n} {k}" for k, n in Counter(r.get('status') for r in rows).items()))
        for r in [r for r in rows if r.get("failure_stage")][:15]:
            print(f"  ✗ {r.get('identifier')}: {r.get('message')}")
b_prev.on_click(lambda b: run_with_busy_guard(b, lambda: _on_prev(b)))

# ---- Library from ChEMBL (dock2md chembl retrieve): known actives for a target --------
t_tid  = W.Text(value="", placeholder="e.g. CHEMBL220", description="ChEMBL target", style=STY, layout=NW())
t_uni  = W.Text(value="", placeholder="e.g. P22303", description="…or UniProt", style=STY, layout=NW())
b_find = W.Button(description="Find targets", icon="search", layout=W.Layout(width="140px"))
t_org  = W.Text(value="Homo sapiens", description="Organism", style=STY, layout=NW())
w_ttyp = W.Dropdown(options=["SINGLE PROTEIN", "PROTEIN COMPLEX", "PROTEIN FAMILY"], value="SINGLE PROTEIN",
                    description="Target type", style=STY)
_act = {t: W.Checkbox(value=t in ("IC50", "Ki"), description=t, indent=False, layout=W.Layout(width="90px"))
        for t in ("IC50", "Ki", "Kd", "EC50")}
w_cut  = W.FloatText(value=100.0, description="Potency ≤ (nM)", style=STY, layout=NW())
w_cap  = W.IntText(value=50, description="Keep most potent", style=STY, layout=NW())
w_csalt = W.Checkbox(value=True, indent=False, layout=W.Layout(width="420px"),
                     description="Allow salts (keep largest fragment instead of refusing salt forms)")
w_cstereo = W.Dropdown(options=[("Warn and embed (default)", "warn"), ("Refuse unspecified stereo", "refuse")],
                       value="warn", description="Undefined stereo", style=STY)
# Opt-in measured inactives (DD-288): a separate CSV label table (DD-287), never merged into docking library.
w_inon = W.Checkbox(value=False, description="Also get inactives (separate CSV labels)", indent=False,
                    layout=W.Layout(width="300px"))
w_inact = W.FloatText(value=10000.0, description="Inactive ≥ (nM)", style=STY, layout=NW())
w_disc = W.Dropdown(options=[("Keep as actives, drop from inactives", "exclude_from_inactives"),
                             ("Drop from both sets", "exclude_from_both")],
                    value="exclude_from_inactives", description="If listed as both", style=STY)
inact_note = W.HTML("<span style='color:#888'>Exports measured inactives as <code>CSV</code> labels (skips slow 3D embedding) for Stage 8 dataset labeling. Values between the two cutoffs count as neither active nor inactive.</span>")
inact_box = W.VBox([W.HBox([w_inact, w_disc]), inact_note], layout=W.Layout(display="none"))
w_inon.observe(lambda c: setattr(inact_box.layout, "display", "" if c["new"] else "none"), names="value")
b_get  = W.Button(description="Get compounds", icon="cloud-download", button_style="success", layout=W.Layout(width="180px"))
chembl_note = W.HTML("<span style='color:#888'>Uses exact measured values only (no \"&lt;\" values). Needs internet. "
                     "Every active found is prepared in 3D (2–10 s per molecule on a free Colab CPU; CHEMBL220 at "
                     "≤ 1 nM = 194 actives, ~30 min), so a tighter <b>Potency</b> cutoff is the way to go faster. "
                     "<b>Allow salts</b> keeps only the largest fragment when ticked, or refuses salt forms when unticked. "
                     "<b>Keep most potent</b> trims your docked library by pChEMBL (0 = keep all).</span>")
def _on_find(_):
    out.clear_output()
    with out:
        if not t_uni.value.strip(): print("✗ Type a UniProt accession (e.g. P22303) first."); return
        sh_stream(DOCK2MD + ["chembl", "resolve-target", "--uniprot", t_uni.value.strip()], verbose=True)
        print("\n→ Copy the target_chembl_id you want into the 'ChEMBL target' field.")
def _on_get(_):
    out.clear_output()
    with out:
        import yaml, csv, math, json
        tid = t_tid.value.strip().upper()
        types = [t for t, cb in _act.items() if cb.value]
        if not tid.startswith("CHEMBL"): print("✗ Enter a ChEMBL target ID (e.g. CHEMBL220), or look one up from a UniProt accession with Find targets."); return
        if not types or w_cut.value <= 0: print("✗ Tick at least one activity type and set a Potency cutoff above 0."); return
        if w_inon.value and w_inact.value < w_cut.value:
            print(f"✗ 'Inactive ≥' ({w_inact.value:g} nM) must be at or above 'Potency ≤' ({w_cut.value:g} nM)."); return
        odir = f"{WORKSPACE}/chembl/{tid}"
        cfg = {"meta": {"version": 1},
               "target": {"chembl_id": tid, "organism": t_org.value.strip(), "target_type": w_ttyp.value},
               # Only exact ("=") measurements: the pChEMBL pre-filter below keeps nothing else, so
               # allowing "<"/"<=" would record a rule the result does not follow.
               "activity": {"enabled": True, "types": types, "relation": {"allowed": ["="]},
                            "threshold": {"value": float(w_cut.value), "unit": "nM"},
                            # the same cutoff as pChEMBL, applied on ChEMBL's side (much less to download)
                            "pchembl": {"minimum": round(9 - math.log10(w_cut.value), 2)}},
               "structure": {"require_structure": True, "allow_salts": bool(w_csalt.value), "undefined_stereo": w_cstereo.value},
               "output": {"directory": odir, "format": ["sdf", "csv"]}}
        if w_inon.value:
            cfg["inactivity"] = {"enabled": True, "relation": {"allowed": [">", ">=", "="]},
                                 "threshold": {"value": float(w_inact.value), "unit": "nM"},
                                 "discordant": w_disc.value,
                                 "output": {"format": ["csv"]}}
        cpath = f"{CONFIG_DIR}/chembl.yaml"; os.makedirs(CONFIG_DIR, exist_ok=True)
        with open(cpath, "w") as f: yaml.safe_dump(cfg, f, sort_keys=False)
        # The package logs download pages, then nothing while it 3D-prepares each molecule
        # (the slow step): keep one live status line so a long pull never looks stalled.
        st = W.HTML("<span style='color:#888'>Contacting ChEMBL …</span>"); display(st)
        _q = ["actives", "inactives"] if w_inon.value else ["actives"]
        def _chembl_line(line):
            m = _re.search(r"page (\d+) fetched, (\d+) record", line)
            if m: st.value = (f"<span style='color:#888'>Downloading {_q[0]}: page {m.group(1)}, "
                              f"{m.group(2)} records …</span>")
            elif "Retrieved" in line and "activity record" in line:
                if len(_q) > 1: _q.pop(0)
                else: st.value = ("<span style='color:#888'>Download done. Cleaning the records and preparing 3D "
                                  "structures for docking. This is the slow step (a few s per molecule on "
                                  "Colab) …</span>")
        import re as _re
        rc = sh_stream(DOCK2MD + ["chembl", "retrieve", cpath], on_line=_chembl_line)
        st.value = "" if rc == 0 else "<span style='color:#c00'>✗ Could not get compounds from ChEMBL. The messages above say why.</span>"
        if rc != 0: return
        sdf = f"{odir}/{tid}_chembl.sdf"; meta = f"{odir}/{tid}_chembl_metadata.csv"
        if not os.path.exists(sdf): print("✗ No structure file (SDF) was written. The log above says why."); return
        recs = [r.lstrip("\n") for r in _re.split(r"\$\$\$\$\r?\n?", open(sdf).read()) if r.strip()]
        best = {}
        for row in csv.DictReader(open(meta)):
            v = _num(row.get("pchembl_value") or "")
            if v is not None: best[row["molecule_chembl_id"]] = max(v, best.get(row["molecule_chembl_id"], v))
        try:
            prov = json.load(open(f"{odir}/{tid}_chembl_provenance.json"))
            lost = sum((prov.get("molecules_missing_sdf_by_reason") or {}).values())
            print(f"\n✓ {prov.get('molecules_retained')} actives found; {prov.get('molecules_with_sdf')} prepared for docking"
                  + (f" ({lost} could not be prepared)" if lost else "") + ".")
            salts = prov.get("molecules_salt_rejected") or 0
            if salts and not w_csalt.value:
                print(f"  {salts} compound(s) were refused as salt forms (Allow salts is off).")
            ina = prov.get("inactivity")
            if ina:
                if ina.get("sdf_path"):
                    print(f"{ina.get('molecules_retained')} measured inactives; {ina.get('molecules_with_sdf')} with 3D "
                          f"structures in {ina.get('sdf_path')} (separate from the docking library).")
                else:
                    print(f"{ina.get('molecules_retained')} measured inactives written to CSV labels in "
                          f"{odir}/{tid}_chembl_inactives_metadata.csv (CSV labels only; no 3D SDF generated).")
                d = ina.get("discordant_molecules") or 0
                if d: print(f"  {d} compound{'s have' if d > 1 else ' has'} both a potent and an inactive record; " +
                            (f"kept as active{'s' if d > 1 else ''}, left out of the inactives."
                             if ina.get("discordant") == "exclude_from_inactives" else "left out of both sets.")
                            + f" List: {ina.get('discordant_csv_path')}")
        except Exception as e:
            print(f"⚠ Could not summarize ChEMBL provenance JSON: {e}")
        publish("chembl_actives", meta)   # Stage 8 labels the dataset with these
        # Only when inactives were asked for this time: an older retrieve of the same target leaves its
        # inactives file on disk, and publish() never clears a key set by an earlier target.
        if w_inon.value: publish("chembl_inactives", f"{odir}/{tid}_chembl_inactives_metadata.csv")
        else: WORKFLOW_STATE.pop("chembl_inactives", None)
        lib = sdf
        if w_cap.value > 0 and len(recs) > w_cap.value:
            keep = sorted(recs, key=lambda r: -best.get(r.split("\n", 1)[0].strip(), 0))[:int(w_cap.value)]
            lib = f"{LIGAND_DIR}/{tid}_top{int(w_cap.value)}.sdf"; os.makedirs(LIGAND_DIR, exist_ok=True)
            open(lib, "w").write("".join(r.rstrip("\n") + "\n$$$$\n" for r in keep))
            print(f"Kept the {len(keep)} most potent (highest pChEMBL) of {len(recs)}; the full set stays in {sdf}.")
        publish("ligands", lib); display(published_badge(lib))
b_find.on_click(lambda b: run_with_busy_guard(b, lambda: _on_find(b)))
b_get.on_click(lambda b: run_with_busy_guard(b, lambda: _on_get(b)))
chembl_box = W.VBox([W.HBox([t_tid, t_uni, b_find]), W.HBox([t_org, w_ttyp]),
                     W.HBox([W.HTML("Activity types&nbsp;"), *_act.values()]), W.HBox([w_cut, w_cap]),
                     W.HBox([w_csalt, w_cstereo]), chembl_note,
                     w_inon, inact_box, b_get])
chembl_acc = W.Accordion(children=[chembl_box]); chembl_acc.set_title(0, "Get known actives from ChEMBL (optional)")
chembl_acc.selected_index = None

_sync()
display(W.VBox([chembl_acc,
                section_header("Filters <span style='font-family:inherit;font-weight:400;font-size:.75em;color:#888'>(optional; applied in Stage 3)</span>"),
                pf_on, pf_box, dl_on, qed_min, sa_on, sa_box, ad_on, ad_box, W.HBox([b_save, b_yaml]),
                section_header("Preview filters on a library"),
                r_plib, ptbl_box, b_prev, out]))
''')

# =============================================================================
md(r"""
---
# 🎯 Stage 3 · Docking
**Prepare each ligand in 3D, dock it into your receptor, and pass surviving poses to Stages 4 and 5.**

- **Receptor requirement:** Dock2MD docks into your receptor exactly as uploaded (no hydrogens added, no missing atoms rebuilt, no minimization). Prepare the protein beforehand (e.g., PDBFixer or ChimeraX Dock Prep; verify that catalytic metal ions were not stripped).
- **Score threshold:** applied to each ligand’s best pose in the engine’s native units — `kcal/mol` for Vina, Smina, and AutoDock4 (more negative is stronger; e.g., `−7.0` keeps `≤ −7.0`), CNN score/affinity or minimized affinity for GNINA, and dimensionless scores for rDock (lower is more favorable).""")

codeui(r'''
#@title ▶ Stage 3 · Open form { display-mode: "form" }
import os, glob, re, subprocess, yaml
import ipywidgets as W
from IPython.display import display

r_rec, t_rec = file_row("Receptor (.pdb/.pdbqt)", RECEPTOR_DIR + "/receptor.pdb", "receptor", dest_dir=RECEPTOR_DIR)
pdb_rec = pdb_row(t_rec, allow_expand_assembly=True)
r_lig, t_lig = file_row("Ligand library",   LIGAND_DIR + "/library.sdf",    "ligands", dest_dir=LIGAND_DIR)
lig_note = W.HTML("<span style='color:#888'>Accepts <code>.smi</code>, <code>.sdf</code>, <code>.mol2</code>, <code>.mol</code>, <code>.pdb</code>, <code>.csv</code>/<code>.tsv</code>/<code>.xlsx</code> tables, Meeko-annotated <b>.pdbqt</b> (with <code>REMARK SMILES</code>), or a <b>folder</b> of molecules. Input protonation states are used verbatim. Existing 3D coordinates are preserved.</span>")
t_smc = W.Text(value="", description="SMILES column", placeholder="auto", style=STY, layout=NW())
t_idc = W.Text(value="", description="ID column", placeholder="auto", style=STY, layout=NW())
t_sht = W.Text(value="", description="XLSX sheet", placeholder="only if >1 sheet", style=STY, layout=NW())
table_box = W.VBox([W.HBox([t_smc, t_idc, t_sht]), W.HTML(
    "<span style='color:#888'>Table columns: leave blank for auto-detected names (<code>smiles</code>, <code>id</code>, <code>cid</code>); otherwise specify headers.</span>")])
w_salt = W.Checkbox(value=False, indent=False, layout=W.Layout(width="560px", max_width="100%"),
                    description="Allow salts: keep only the largest fragment (drops counter-ions such as Cl⁻)")
w_stereo = W.Dropdown(options=[("Warn and embed (default)", "warn"), ("Refuse unspecified stereo", "refuse")],
                      value="warn", description="Undefined stereo", style=STY)
def _lib_sync(*_):
    wshow(table_box, t_lig.value.lower().endswith((".csv", ".tsv", ".xlsx")))
t_lig.observe(_lib_sync, names="value"); _lib_sync()
w_eng = W.Dropdown(options=__ENGINES_RUN__, value="vina", description="Engine", style=STY)
gsc_w, gsc_val = gnina_score_selector(w_eng)
w_thr = W.FloatText(value=-7.0, description="Score threshold", style=STY, layout=NW())
thr_note = W.HTML("")
def _thr_default(*_):
    """GNINA CNN scores are higher-is-better; Vina/Smina/AutoDock4/minimizedaffinity/rDock are lower-is-better."""
    cnn = w_eng.value == "gnina" and gsc_val() in ("cnnscore", "cnnaffinity")
    w_thr.value = 0.0 if cnn else -7.0
    thr_note.value = ("<span style='color:#888'>Threshold: " + (
        "<b>0 keeps all poses</b> (GNINA CNN scores are higher-is-better; raise cutoff to filter weak poses)."
        if cnn else
        "&minus;7.0 keeps poses scoring at or below this value (kcal/mol for Vina/Smina/AutoDock4/minimized affinity; rDock uses its own dimensionless score).") +
        " Changing engine or score resets this field.</span>")
w_eng.observe(_thr_default, names="value")
gsc_w.children[0].observe(_thr_default, names="value")
_thr_default()
_PRESET_EXH = {"Quick preview (exhaustiveness 4)": 4, "Balanced — default (8)": 8, "Thorough (16)": 16}
w_preset = W.Dropdown(options=list(_PRESET_EXH) + ["Custom"], value="Balanced — default (8)",
                      description="Docking mode", style=STY, layout=W.Layout(width="370px", max_width="100%"))
runtime_note = W.HTML(
    "<span style='color:#888'><b>Colab timing</b> (2 vCPUs, exhaustiveness 8): seconds for fragments, "
    "~1–3 min per drug-sized ligand. Try <b>Quick preview</b> on a few compounds first.</span>")
w_exh   = W.IntText(value=8, description="Exhaustiveness", style=STY, layout=NW())
w_nm    = W.IntText(value=9, description="Num modes",      style=STY, layout=NW())
w_dseed = W.Text(value="", description="Docking seed", placeholder="random (optional int)", style=STY, layout=MW())
w_wrk   = W.IntText(value=1, description="Parallel ligands", style=STY, layout=NW())
exh_box = W.VBox([W.HBox([w_exh, w_nm]),
                  W.HTML("<span style='color:#888'>Vina/Smina/GNINA: <b>Num modes</b> = max poses kept; <b>Exhaustiveness</b> trades speed for conformational search depth.</span>")])
seed_row = W.VBox([w_dseed, W.HTML("<span style='color:#888'>Vina/Smina/GNINA random seed (integer; leave blank for engine-chosen seed).</span>")])
wrk_note = W.HTML("<span style='color:#888'><b>Parallel ligands</b> helps only above 2 vCPUs; numerical results are identical.</span>")

w_box = W.Dropdown(options=["explicit box", "autobox from ligand", "autobox from receptor",
                            "autobox from residues"],
                   value="explicit box", description="Binding site", style=STY)
r_abl, t_abl = file_row("Box around this ligand", "", None, dest_dir=LIGAND_DIR)
t_cen = W.Text(value="0 0 0",    description="Box center  x y z", style=STY, layout=MW())
t_siz = W.Text(value="22 22 22", description="Box size  x y z",   style=STY, layout=MW())
box_expl_note = W.HTML("<span style='color:#888'>Replace <code>0 0 0</code> with your pocket center in receptor coordinates (spaces or commas OK). Dock2MD stops if the box holds fewer than 5 receptor heavy atoms. Tip: if the receptor contains a co-crystallized ligand, choose <b>autobox from receptor</b> instead.</span>")
box_expl = W.VBox([t_cen, t_siz, box_expl_note])
box_recep_note = W.HTML("<span style='color:#888'>Uses the receptor's own bound ligand (ignoring waters, ions, crystallographic additives, and covalent attachments).</span>")
t_arl = W.Text(value="", description="Bound ligand (optional)", placeholder="e.g. E20  or  A:E20:604",
               style=STY, layout=MW())
b_pbox = W.Button(description="Preview autobox", icon="crosshairs", layout=W.Layout(width="175px"),
                  tooltip="Inspect bound ligand candidates and computed autobox center/size from the receptor PDB")
box_prev_msg = W.HTML()
box_recep = W.VBox([box_recep_note, W.HBox([t_arl, b_pbox]), W.HTML(
    "<span style='color:#888'>Give a residue name (<code>E20</code>) or <code>CHAIN:RESNAME:RESNUM</code> only when multiple ligands are present.</span>"),
    box_prev_msg])
t_ares = W.Text(value="", description="Binding-site residues", placeholder="A:HIS41 A:CYS145",
                style=STY, layout=TW())
box_res = W.VBox([t_ares, W.HTML(
    "<span style='color:#888'>Separate with spaces or commas: <code>A:41</code>, <code>A:HIS41</code>, or <code>HIS41</code> (unique chain only).</span>")])
t_pad = W.FloatText(value=4.0, description="Autobox padding (Å)", style=STY, layout=NW())
pad_note = W.HTML("<span style='color:#888'>Margin added on each side (default 4.0 Å). For <b>autobox from ligand</b>, use a pocket-aligned ligand (not an off-site RCSB ideal SDF).</span>")
pad_box = W.VBox([t_pad, pad_note])

def _on_preview_box(_):
    import html as _html
    rec = t_rec.value.strip()
    if not rec or not os.path.isfile(rec):
        box_prev_msg.value = "<span style='color:#c00'>&#10007; Select or download a receptor PDB above first.</span>"; return
    pad_v, pad_e = _parse_num(t_pad.value, "Autobox padding", kind=float, lo=0.0)
    if pad_e or pad_v is None:
        box_prev_msg.value = f"<span style='color:#c00'>&#10007; {pad_e or 'Invalid padding'}</span>"; return
    cmd = DOCK2MD + ["box", "--complex", rec, "--padding", str(pad_v), "--format", "plain"]
    if t_arl.value.strip(): cmd += ["--ligand-resname", t_arl.value.strip()]
    r = subprocess.run([str(a) for a in cmd], cwd="/content/Dock2MD", capture_output=True, text=True,
                       env=dict(os.environ, MPLBACKEND="Agg"))
    append_command_log(cmd, r.returncode)
    txt = ((r.stdout or "") + "\n" + (r.stderr or "")).strip()
    if r.returncode == 0:
        box_prev_msg.value = "<span style='color:#0a7'>&#10003; Autobox preview:</span><pre style='margin:4px 0;font-size:11px'>" + _html.escape(txt) + "</pre>"
    else:
        cmd_det = DOCK2MD + ["detect-ligand", rec]
        if t_arl.value.strip(): cmd_det += ["--ligand-resname", t_arl.value.strip()]
        rd = subprocess.run([str(a) for a in cmd_det], cwd="/content/Dock2MD", capture_output=True, text=True,
                            env=dict(os.environ, MPLBACKEND="Agg"))
        append_command_log(cmd_det, rd.returncode)
        dtxt = ((rd.stdout or "") + "\n" + (rd.stderr or "")).strip()
        box_prev_msg.value = ("<span style='color:#c00'>&#10007; Could not auto-detect single bound ligand:</span>"
                              "<pre style='margin:4px 0;font-size:11px'>" + _html.escape((dtxt or txt)[-900:]) + "</pre>")
b_pbox.on_click(lambda b: run_with_busy_guard(b, lambda: _on_preview_box(b)))

w_flex = W.Checkbox(value=False, indent=False, layout=W.Layout(width="560px", max_width="100%"),
                    description="Let chosen side chains move (flexible docking; Vina/Smina/GNINA, .pdb receptor)")
t_flex = W.Text(value="", placeholder="e.g. A:TYR100, B:ARG200", description="Flexible residues", style=STY, layout=TW())
flex_note = W.HTML("<span style='color:#888'>Separate with commas, e.g. <code>A:TYR100</code> or <code>TYR100</code>.</span>")
flex_box = W.VBox([t_flex, flex_note])

t_out   = W.Text(value=DOCKING_DIR, description="Docking folder", style=STY, layout=TW())
keep_note = W.HTML("<span style='color:#888'>Writes <code>poses/</code>, <code>ligands/</code> (3D chemistry for Stages 4/4b/5), and <code>docking_summary.csv</code>.</span>")

w_dhet = W.Checkbox(value=False, indent=False, layout=W.Layout(width="560px", max_width="100%"),
                    description="Keep receptor waters / metal ions / cofactors (HETATM) during docking")
w_nconf = W.IntText(value=0, description="Conformers (SMILES)", style=STY, layout=NW())
w_eseed = W.Text(value="", description="Embedding seed", placeholder="42 (package default)", style=STY, layout=MW())
w_strict = W.Checkbox(value=False, indent=False, layout=W.Layout(width="460px", max_width="100%"),
                      description="Strict mode (--strict: exit non-zero if any compound fails)")
conf_note = W.HTML("<span style='color:#888'>SMILES/2D only: conformer count (0 = default 15) and integer random seed (blank = 42).</span>")

def _sync(*_):
    wshow(r_abl, w_box.value == "autobox from ligand")
    wshow(box_expl, w_box.value == "explicit box")
    wshow(box_recep, w_box.value == "autobox from receptor")
    wshow(box_res, w_box.value == "autobox from residues")
    wshow(pad_box, w_box.value != "explicit box")
    _exh_engine = w_eng.value in ("vina", "smina", "gnina")
    _custom = w_preset.value == "Custom"
    wshow(w_preset, _exh_engine)
    wshow(runtime_note, _exh_engine)
    wshow(exh_box, _exh_engine and _custom)
    wshow(seed_row, _exh_engine)
    wshow(w_flex, _exh_engine)
    wshow(flex_box, _exh_engine and w_flex.value)
    if _exh_engine and not _custom:
        w_exh.value = _PRESET_EXH[w_preset.value]
        w_nm.value = 9
w_box.observe(_sync, names="value"); w_flex.observe(_sync, names="value")
w_eng.observe(_sync, names="value"); w_preset.observe(_sync, names="value")

_PLACEHOLDER = ("A:XXX", "B:YYY")
def _parse_vec3(raw, label, *, positive=False):
    toks = [t for t in re.split(r"[\s,]+", str(raw).strip()) if t]
    if len(toks) != 3:
        return None, f"{label}: enter 3 numbers separated by spaces or commas (got {len(toks)} token(s))."
    vals = []
    for i, t in enumerate(toks):
        v, e = _parse_num(t, f"{label}[{i}]", kind=float)
        if e: return None, e
        if positive and v <= 0:
            return None, f"{label}: all box dimensions must be > 0 (got {v})."
        vals.append(v)
    return vals, None

def _build():
    errs = []
    run = t_out.value.strip().rstrip("/") or DOCKING_DIR
    output = {"interactions_csv": run + "/docking_summary.csv"}
    cfg = {"meta": {"schema_version": 2}, "receptor": t_rec.value.strip(), "ligands": t_lig.value.strip(),
           "output": output,
           "docking": {"engine": w_eng.value, **({"gnina_score": gsc_val()} if gsc_val() else {})},
           "score_gate": {"enabled": True, "threshold": float(w_thr.value)}}
    if w_eng.value in ("vina", "smina", "gnina"):
        exh = _PRESET_EXH.get(w_preset.value) or int(w_exh.value)
        if exh < 1: errs.append("Exhaustiveness must be >= 1.")
        else: cfg["docking"]["exhaustiveness"] = exh
        nm = int(w_nm.value)
        if nm < 1: errs.append("Num modes must be >= 1.")
        else: cfg["docking"]["num_modes"] = nm
        ds, dse = _parse_num(w_dseed.value, "Docking seed", kind=int)
        if dse: errs.append(dse)
        elif ds is not None: cfg["docking"]["seed"] = ds
    wrk, wrke = _parse_num(w_wrk.value, "Parallel ligands", kind=int, lo=1)
    if wrke: errs.append(wrke)
    elif wrk and wrk > 1: cfg["execution"] = {"workers": wrk}

    lp = {"allow_salts": bool(w_salt.value), "undefined_stereo": w_stereo.value}
    if t_lig.value.lower().endswith((".csv", ".tsv", ".xlsx")):
        if t_smc.value.strip(): lp["smiles_column"] = t_smc.value.strip()
        if t_idc.value.strip(): lp["id_column"] = t_idc.value.strip()
        if t_sht.value.strip(): lp["sheet"] = t_sht.value.strip()
    nc, nce = _parse_num(w_nconf.value, "Conformers", kind=int, lo=0)
    if nce: errs.append(nce)
    elif nc and nc > 0: lp["n_conformers"] = nc
    es, ese = _parse_num(w_eseed.value, "Embedding seed", kind=int)
    if ese: errs.append(ese)
    elif es is not None: lp["embedding_seed"] = es
    cfg["ligand_preparation"] = lp
    if w_dhet.value:
        cfg["complex_reconstruction"] = {"include_hetatm": True}

    fc = WORKFLOW_STATE.get("filter_cfg") or {}
    for _sec in ("property_filter", "druglikeness_filter", "structural_alert_filter", "admet_filter"):
        if fc.get(_sec): cfg[_sec] = fc[_sec]

    pad_v, pad_e = _parse_num(t_pad.value, "Autobox padding", kind=float, lo=0.0)
    if pad_e: errs.append(pad_e)
    if w_box.value == "explicit box":
        cen, ce = _parse_vec3(t_cen.value, "Box center")
        siz, se = _parse_vec3(t_siz.value, "Box size", positive=True)
        if ce: errs.append(ce)
        if se: errs.append(se)
        if cen and siz: cfg["docking"]["box"] = {"center": cen, "size": siz}
    elif w_box.value == "autobox from ligand":
        abl = t_abl.value.strip()
        if not abl: errs.append("Box around this ligand: provide a ligand file path.")
        elif pad_v is not None: cfg["docking"]["box"] = {"autobox_ligand": abl, "padding": pad_v}
    elif w_box.value == "autobox from receptor":
        bdoc = {"autobox_receptor": True}
        if t_arl.value.strip(): bdoc["autobox_receptor_ligand"] = t_arl.value.strip()
        if pad_v is not None: bdoc["padding"] = pad_v
        cfg["docking"]["box"] = bdoc
    elif w_box.value == "autobox from residues":
        toks = [t for t in re.split(r"[\s,]+", t_ares.value.strip()) if t]
        if not toks: errs.append("Binding-site residues: enter at least one residue (e.g. A:HIS41 A:CYS145).")
        elif pad_v is not None: cfg["docking"]["box"] = {"autobox_residues": toks, "padding": pad_v}

    res = [r.strip() for r in t_flex.value.split(",")
           if r.strip() and not r.strip().upper().startswith(_PLACEHOLDER)]
    if w_eng.value in ("vina", "smina", "gnina") and w_flex.value and res:
        cfg["flexible_docking"] = {"enabled": True, "residues": res}
    return cfg, run, errs

def _write():
    cfg, run, errs = _build()
    if errs:
        return None, None, run, errs
    os.makedirs(CONFIG_DIR, exist_ok=True)
    p = CONFIG_DIR + "/docking.yaml"
    with open(p, "w") as f: yaml.safe_dump(cfg, f, sort_keys=False)
    return cfg, p, run, []

out = W.Output()
b_yaml = W.Button(description="Show docking settings (YAML)", icon="eye", layout=W.Layout(width="250px"))
b_run  = W.Button(description="Run docking", icon="play", button_style="success", layout=W.Layout(width="200px"))
def _on_yaml(_):
    out.clear_output()
    with out:
        cfg, p, _, errs = _write()
        if errs:
            for e in errs: print("✗", e)
            return
        print("Config -> " + p + "\n"); print(yaml.safe_dump(cfg, sort_keys=False))
_PHASES = ["Preparing ligand library", "Running %s docking"]
_MARKERS = [("discovered", 0), ("prepared", 0), ("docked", 1), ("docking", 1)]
def _on_run(_):
    out.clear_output()
    with out:
        cfg, p, run, errs = _write()
        if errs:
            for e in errs: print("✗", e)
            return
        poses = run + "/poses"
        if not os.path.isfile(t_rec.value.strip()):
            print("✗ Receptor not found:", t_rec.value,
                  "\n  → Upload or download it on the 'Receptor' row above (.pdb or .pdbqt)."); return
        if not os.path.exists(t_lig.value.strip()):
            print("✗ Ligand library not found:", t_lig.value,
                  "\n  → Upload one on the 'Ligand library' row above",
                  "(SDF / SMILES .smi / MOL2 / MOL / CSV / XLSX)."); return
        if w_box.value == "autobox from ligand" and not os.path.isfile(t_abl.value.strip()):
            print("✗ Autobox ligand file not found:", t_abl.value); return
        res = [r for r in t_flex.value.split(",") if r.strip() and not r.strip().upper().startswith(_PLACEHOLDER)]
        if w_eng.value in ("vina", "smina", "gnina") and w_flex.value and res and not t_rec.value.strip().lower().endswith(".pdb"):
            print("✗ Flexible docking needs a .pdb receptor, not .pdbqt. Upload the .pdb, or untick flexible side chains."); return
        if not preflight_engine(w_eng.value): return
    _rec_abs = os.path.abspath(t_rec.value.strip())
    _own = ["poses", "ligands", "docking_inputs", "complexes", "docking_summary.csv",
            "docking_summary.summary.csv", "docking_summary.run_provenance.json",
            "run_manifest.json", "PROVENANCE.md", "CITATION.txt"]
    _old = [n for n in _own if os.path.exists(os.path.join(run, n))
            and os.path.abspath(os.path.join(run, n)) != _rec_abs
            and (not os.path.isdir(os.path.join(run, n)) or os.listdir(os.path.join(run, n)))]
    if _old:
        _prev = os.path.join(run, "previous_runs", time.strftime("%Y%m%d-%H%M%S"))
        os.makedirs(_prev, exist_ok=True)
        for n in _old: os.rename(os.path.join(run, n), os.path.join(_prev, n))
        with out: print(f"ℹ Previous run outputs moved to {_prev}.")
    steps = [s % w_eng.value if "%s" in s else s for s in _PHASES]
    prog = Progress("Stage 3 · Docking", steps=steps)
    with out: display(prog.widget())
    prog.start(steps[0])
    _seen = set(); _tally = {"total": None, "done": 0}
    _re_total = re.compile(r"(?:discovered|loaded)\s+(\d+)\s+ligand", re.I)
    _re_done  = re.compile(r"'[^']+':\s+docked", re.I)
    def _advance(line):
        low = line.lower()
        m = _re_total.search(line)
        if m and _tally["total"] is None:
            _tally["total"] = int(m.group(1))
        if _re_done.search(line):
            if prog.cur < 1 and len(steps) > 1:
                prog.step(steps[1])
            _tally["done"] += 1
            if _tally["total"]:
                _t = _tally.setdefault("t0", prog._t0 or time.time())
                _left = (time.time() - _t) / _tally["done"] * (_tally["total"] - _tally["done"])
                _eta = ("" if _tally["done"] == _tally["total"] else
                        " — about %.1f h left" % (_left / 3600) if _left >= 5400 else
                        " — about %d min left" % max(1, round(_left / 60)) if _left >= 60 else
                        " — under a minute left")
                prog.count(_tally["done"], _tally["total"],
                           "Docked %d / %d ligands%s" % (_tally["done"], _tally["total"], _eta))
            return
        for kw, idx in _MARKERS:
            if kw in low and idx not in _seen and idx >= prog.cur:
                _seen.add(idx); prog.step(steps[idx]); prog.update(steps[idx] + " ..."); break
    cmd = DOCK2MD + ["dock", "--config", p, "-o", run, "--overwrite"]
    if w_strict.value: cmd.append("--strict")
    with out:
        rc = sh_stream(cmd, on_line=_advance)
    prog.finish(ok=(rc == 0))
    import csv
    _sum = os.path.join(run, "docking_summary.summary.csv")
    if os.path.exists(_sum):
        _rows = list(csv.DictReader(open(_sum)))
        _gated = [r for r in _rows if r.get("status") == "gated"]
        _scores = [float(m.group(1)) for r in _gated
                   for m in [re.search(r"score=(-?[\d.]+)", r.get("message", ""))] if m]
        if _gated:
            with out:
                _higher = (w_eng.value == "gnina" and gsc_val() in ("cnnscore", "cnnaffinity"))
                _best = f" (best score among them {(max(_scores) if _higher else min(_scores)):.2f})" if _scores else ""
                print(f"ℹ {len(_gated)} of {len(_rows)} ligand(s) did not pass the score threshold "
                      f"{w_thr.value}{_best}. To keep weaker binders, loosen the threshold and re-run.")
        _flagged = [r.get("identifier", "?") for r in _rows if (r.get("docking_reliability_flags") or "").strip()]
        if _flagged:
            with out:
                print(f"ℹ {len(_flagged)} ligand(s) are outside the range where {w_eng.value} is reliable "
                      f"({', '.join(sorted(set(_flagged))[:5])}{', …' if len(set(_flagged)) > 5 else ''}). "
                      "They are docked and kept, so treat their poses with caution; the reason is in the "
                      "docking_reliability_flags column of docking_summary.summary.csv.")
    if rc == 0:
        publish("poses", poses)
        WORKFLOW_STATE["num_modes"] = int(w_nm.value) if w_eng.value in ("vina", "smina", "gnina") and int(w_nm.value) > 0 else 9
        publish("receptor", t_rec.value.strip())
        with out: display(published_badge(poses))
b_yaml.on_click(_on_yaml); b_run.on_click(lambda b: run_with_busy_guard(b, lambda: _on_run(b)))

_adv_acc = W.Accordion(children=[W.VBox([w_dhet, w_stereo, W.HBox([w_nconf, w_eseed], layout=W.Layout(flex_flow="row wrap")), conf_note,
                                         w_flex, flex_box, w_wrk, wrk_note, w_strict])])
_adv_acc.set_title(0, "Advanced (optional): HETATM · stereo & conformers · flexible residues · parallel ligands · strict")
_adv_acc.selected_index = None
_sync()
display(W.VBox([
    form_ready("Docking form ready."),
    section_header("Inputs"), r_rec, pdb_rec, r_lig, lig_note, table_box, w_salt,
    section_header("Engine &amp; score threshold"), W.HBox([w_eng, w_thr], layout=W.Layout(flex_flow="row wrap")), gsc_w, thr_note,
    section_header("Speed / thoroughness"), w_preset, runtime_note, exh_box, seed_row,
    section_header("Binding site (search box)"), w_box, r_abl, box_expl, box_recep, box_res, pad_box,
    section_header("Output"), t_out, keep_note,
    _adv_acc,
    W.HBox([b_yaml, b_run]), out,
]))
''', {"__ENGINES_RUN__": pylist(ENGINES_RUN)})

# =============================================================================
md(r"""
---
# 📏 Stage 3b · Docking validation *(optional check)*
**Verify whether your docking engine and box settings reproduce a known crystal pose before screening new ligands.**

- **Verdict rule:** Dock2MD redocks the co-crystallized ligand and measures heavy-atom RMSD on the **top-scored** pose — **`< 2.0 Å` = PASS** (`< 1.0 Å` excellent).
- **Interpretation:** the closest pose among all modes is also reported, but never decides the verdict (a prospective screen cannot pick it). If the top-scored pose fails while a lower-ranked pose is `< 2.0 Å`, the search found the binding mode but the scoring function ranked another pose higher.""")

codeui(r'''
#@title ▶ Stage 3b · Open form { display-mode: "form" }
#@markdown Needs a docking engine (§4b) and either the receptor plus the crystal ligand, or one complex PDB holding both (a reference ligand is optional).
import os, json, glob, subprocess
import ipywidgets as W
from IPython.display import display

w_src = W.ToggleButtons(options=["receptor + crystal ligand", "one complex PDB"],
                        value="receptor + crystal ligand", description="Input", style={"description_width": "170px", "button_width": "210px"})
r_rec, t_rec = file_row("Receptor (.pdb/.pdbqt)", RECEPTOR_DIR + "/receptor.pdb", "receptor", dest_dir=RECEPTOR_DIR)
r_cry, t_cry = file_row("Crystal ligand", "", "reference_ligand", dest_dir=LIGAND_DIR)
cry_note = W.HTML("<span style='color:#888'>Its coordinates are taken as the true binding pose, so take it from the experimental structure "
                  "(the crystal or complex file). A file with the right chemistry but other coordinates is not refused: it docks the wrong region and fails. Leave 'Dock ligand' blank to redock the crystal ligand itself.</span>")
# DD-106/DD-113: validate-docking --complex derives the crystal ligand (and, unless a
# receptor is given, a protein-only receptor) from the complex's own coordinates.
r_cpx, t_cpx = file_row("Complex PDB", "", None, dest_dir=RECEPTOR_DIR)
pdb_cpx = pdb_row(t_cpx)
r_rl,  t_rl  = file_row("Reference ligand (optional)", "", "reference_ligand", dest_dir=LIGAND_DIR)
ccd_rl = ccd_row(t_rl, "Or RCSB code (optional)")
t_lrn = W.Text(value="", description="Ligand resname", placeholder="optional: JZ4, or A:STI:201", style=STY, layout=MW())
cpx_note = W.HTML("<span style='color:#888'><b>The reference ligand is optional.</b> Dock2MD splits the complex into the crystal ligand and a receptor (ligand and waters removed, supported metal ions kept). "
                  "It supplies bond orders; blank = perceived from the crystal geometry, reliable for a well-resolved pose, but give one when protonation, stereochemistry or tautomer matter. Give the residue name only if the complex has several ligands; if the same ligand appears in several chains (1IEP has two imatinib copies), give <code>CHAIN:RESNAME:RESNUM</code>, e.g. <code>A:STI:201</code>.</span>")
r_dl,  t_dl  = file_row("Dock ligand (optional)", "", None, dest_dir=LIGAND_DIR)
t_alt = W.Text(value="", description="Altloc (optional)", placeholder="e.g. A", style=STY, layout=NW())
alt_note = W.HTML("<span style='color:#888'>Altloc (alternate location): some crystal structures model a residue in two or more positions (A, B, …). Pick which to keep for "
                  "residues that have them (blank = A; every affected residue is named in a warning). Vina, Smina and GNINA only.</span>")
box_sep = W.VBox([r_rec, r_cry, cry_note]); box_cpx = W.VBox([r_cpx, pdb_cpx, r_rl, ccd_rl, t_lrn, cpx_note])
def _src_sync(*_):
    cpx = w_src.value == "one complex PDB"
    wshow(box_sep, not cpx); wshow(box_cpx, cpx)
w_src.observe(_src_sync, names="value"); _src_sync()
w_eng = W.Dropdown(options=__ENGINES_RUN__, value="vina", description="Engine", style=STY)
w_exh = W.IntText(value=8, description="Exhaustiveness", style=STY, layout=NW())
w_nm  = W.IntText(value=9, description="Num modes",      style=STY, layout=NW())
w_seed= W.Text(value="",   description="Seed (optional)", placeholder="random (int)", style=STY, layout=MW())
w_keepc = W.Checkbox(value=True, description="Also save a protein–ligand PDB for each pose", indent=False, layout=W.Layout(width="380px"))
w_fig = W.Checkbox(value=True, indent=False, layout=W.Layout(width="560px", max_width="100%"),
                   description="Draw the overlay figure (crystal ligand vs. top-scored pose, PyMOL)")
srch_note = W.HTML("<span style='color:#888'>Exhaustiveness / Num modes / Seed / Altloc apply to vina / smina / gnina only. A blank seed lets the engine pick one at random; set an integer seed to make the check repeatable.</span>")
alt_box = W.VBox([t_alt, alt_note])
exh_seed_row = W.HBox([w_exh, w_nm, w_seed], layout=W.Layout(flex_flow="row wrap"))
def _eng_sync(*_):
    vsg = w_eng.value in ("vina", "smina", "gnina")
    wshow(alt_box, vsg)
    wshow(exh_seed_row, vsg)
    srch_note.value = ("<span style='color:#888'>Exhaustiveness / Num modes / Seed / Altloc apply to vina / smina / gnina. Leave Seed blank for a random run, or set an integer seed to repeat it.</span>"
                       if vsg else
                       "<span style='color:#888'>Uses engine defaults for " + w_eng.value + " (Exhaustiveness, Num modes, Seed, and Altloc apply only to Vina/Smina/GNINA).</span>")
w_eng.observe(_eng_sync, names="value"); _eng_sync()
t_out = W.Text(value=OUT_DIR + "/validation", description="Output", style=STY, layout=TW())

out = W.Output()
b_run = W.Button(description="Validate (redock)", icon="play", button_style="success", layout=W.Layout(width="210px"))

def _show_results(report_dir):
    jpath = os.path.join(report_dir, "validation_report.json")
    if not os.path.exists(jpath):
        print("✗ No validation report was written. The log above says why."); return
    rep = json.load(open(jpath))
    status = rep.get("status", "?"); col = "#0a7" if status.startswith("PASS") else "#c00"
    display(W.HTML("<div style='font-family:__HEAD_FONT__;font-size:1.3em;font-weight:700;color:%s'>%s</div>"
                   "<div>Top-scored pose #%s · score %.2f · <b>RMSD %.2f &Aring;</b>"
                   " &nbsp;<span style='color:#888'>(closest pose: RMSD %.2f &Aring; at pose #%s; for information, not the verdict)</span></div>" % (
                   col, status, rep.get("top_scored_pose"), rep.get("top_scored_score", float("nan")),
                   rep.get("top_scored_rmsd", float("nan")), rep.get("best_rmsd", float("nan")), rep.get("best_rmsd_pose"))))
    poses = rep.get("poses", [])
    # --- the package's PyMOL overlay figure(s): top-scored pose, plus best-RMSD when it differs
    if w_fig.value:
        from IPython.display import Image
        figs = sorted(glob.glob(os.path.join(report_dir, "docking_validation_overlay*.png")))
        for f in figs:
            print(os.path.basename(f)); display(Image(filename=f, width=760))   # full file stays on disk
        if figs: print("Crystal ligand (yellow) vs. the docked pose (cyan), with the pocket around them.")
        else: print("ℹ No overlay picture was drawn. Is PyMOL installed (§4b)?")
    # --- RMSD table -----------------------------------------------------------
    try:
        import pandas as pd
        df = pd.DataFrame(poses).rename(columns={"rmsd": "rmsd_A"})
        if not df.empty: print("\n" + df.to_string(index=False))
    except Exception:
        for p in poses: print("  pose %s  score %.2f  rmsd %.2f A" % (p["pose"], p["score"], p["rmsd"]))
    # --- RMSD-per-pose bar chart (thresholds at 1.0 / 2.0 A) ------------------
    try: import matplotlib.pyplot as plt
    except ImportError:
        subprocess.run(["pip", "install", "-q", "matplotlib"]); import matplotlib.pyplot as plt
    try:
        if poses:
            top = rep.get("top_scored_pose")
            xs = [str(p["pose"]) for p in poses]; ys = [p["rmsd"] for p in poses]
            cols = ["#c0392b" if p["pose"] == top else "#3b7dd8" for p in poses]
            fig, ax = plt.subplots(figsize=(7, 3.2))
            ax.bar(xs, ys, color=cols)
            ax.axhline(2.0, color="#e67e22", ls="--", lw=1, label="2.0 A (pass)")
            ax.axhline(1.0, color="#27ae60", ls="--", lw=1, label="1.0 A (excellent)")
            ax.set_xlabel("pose"); ax.set_ylabel("heavy-atom RMSD (A)")
            ax.set_title("Redocking RMSD per pose  (red = top-scored, the verdict pose)")
            ax.legend(fontsize=8); plt.tight_layout(); plt.show()
    except Exception as e:
        print("(RMSD plot skipped:", e, ")")
    # --- 3D overlay: crystal pose + all docked poses in the receptor frame ----
    allp = os.path.join(report_dir, "complex_all_poses.pdb")
    if os.path.exists(allp):
        try: import py3Dmol
        except ImportError:
            subprocess.run([sys.executable, "-m", "pip", "install", "-q", "py3Dmol"]); import py3Dmol
        v = py3Dmol.view(width=820, height=520)
        v.addModel(open(allp).read(), "pdb")
        v.setStyle({"cartoon": {"color": "spectrum"}})
        v.addStyle({"hetflag": True}, {"stick": {"radius": 0.18}})
        v.zoomTo({"hetflag": True}); v.show()
        print("3D view: the protein as a cartoon; the crystal ligand and every docked pose as sticks. "
              "Poses lying on top of the crystal ligand mean docking reproduced it well. In complex_all_poses.pdb the crystal ligand is residue REF and the poses are P01, P02, …")

def _on_run(_):
    out.clear_output()
    cpx = w_src.value == "one complex PDB"
    with out:
        if cpx:
            if not os.path.isfile(t_cpx.value.strip()):
                print("✗ Complex PDB not found:", t_cpx.value,
                      "\n  → Upload it on the 'Complex PDB' row above."); return
            if t_rl.value.strip() and not os.path.isfile(t_rl.value.strip()):
                print("✗ Reference ligand not found:", t_rl.value); return
        else:
            if not os.path.isfile(t_rec.value.strip()):
                print("✗ Receptor not found:", t_rec.value,
                      "\n  → Upload it on the 'Receptor' row above."); return
            if not os.path.isfile(t_cry.value.strip()):
                print("✗ Crystal ligand not found:", t_cry.value,
                      "\n  → Upload the crystal pose on the 'Crystal ligand' row above."); return
        if t_dl.value.strip() and not os.path.isfile(t_dl.value.strip()):
            print("✗ Dock ligand not found:", t_dl.value); return
        seed_val, seed_err = _parse_num(w_seed.value, "Seed", kind=int)
        if w_eng.value in ("vina", "smina", "gnina") and seed_err:
            print("✗", seed_err); return
        if not preflight_engine(w_eng.value): return
    if cpx:
        args = DOCK2MD + ["validate-docking", "--complex", t_cpx.value.strip()]
        flag(args, "--reference-ligand", t_rl.value.strip())
        flag(args, "--ligand-resname", t_lrn.value.strip())
        flag(args, "--dock-ligand", t_dl.value.strip())      # blank = redock the complex's own ligand
    else:
        args = DOCK2MD + ["validate-docking", "--receptor", t_rec.value.strip(),
                          "--crystal-ligand", t_cry.value.strip(),
                          "--dock-ligand", t_dl.value.strip() or t_cry.value.strip()]
    args += ["--engine", w_eng.value, "-o", t_out.value, "--overwrite"]
    if w_eng.value in ("vina", "smina", "gnina"):      # the package refuses all of these for other engines
        flag(args, "--default-altloc", t_alt.value.strip())
        flag(args, "--exhaustiveness", w_exh.value)
        flag(args, "--num-modes", w_nm.value)
        if seed_val is not None: flag(args, "--seed", seed_val)
    if w_keepc.value: args.append("--keep-pose-complexes")
    if not w_fig.value: args.append("--no-figure")
    elif subprocess.run(["python", "-c", "import pymol2"], capture_output=True).returncode != 0:
        # The package skips the figure silently when PyMOL is missing; say so here.
        with out: print("ℹ PyMOL is not installed, so the overlay figure will be skipped. Tick INSTALL_PYMOL "
                        "in §4b and run it (about a minute), or untick the figure box to hide this note.")
    prog = Progress("Stage 3b · Docking validation (redocking)")   # indeterminate -- one engine run
    with out: display(prog.widget())
    prog.start("Redocking the crystal ligand and scoring pose RMSD ...")
    with out: rc = sh_stream(args)
    prog.finish(ok=(rc == 0))
    if rc == 0:
        publish("validation", t_out.value)
        ref_out = t_rl.value.strip() if cpx else t_cry.value.strip()
        if ref_out and os.path.isfile(ref_out):
            publish("reference_ligand", ref_out)
        with out: _show_results(t_out.value)
b_run.on_click(lambda b: run_with_busy_guard(b, lambda: _on_run(b)))

display(W.VBox([
    section_header("Inputs"), w_src, box_sep, box_cpx, r_dl, alt_box,
    section_header("Engine &amp; search"), w_eng, exh_seed_row, srch_note,
    section_header("Output"), t_out, w_keepc, w_fig,
    b_run, out,
]))
''', {"__ENGINES_RUN__": pylist(ENGINES_RUN)})

# =============================================================================
md(r"""
---
# 🧠 Stage 3c · GNINA rescoring *(optional)*
Score poses from **any docking program** with GNINA's neural network (CNN), without docking again.
**Needs:** a receptor and pose files in any format Open Babel reads · a **GPU runtime** (CPU works, much slower) ·
GNINA installs itself on first run. **Details:** [colab/README.md, section “Stage 3c · GNINA rescoring”](https://github.com/MUShakibbb/Dock2MD/blob/main/colab/README.md#stage-3c--gnina-rescoring)""")

codeui(r'''
#@title ▶ Stage 3c · Open form { display-mode: "form" }
#@markdown Needs a receptor and docked poses. GNINA is installed on first run.
import os, re, gzip, glob, csv, shutil, tarfile, textwrap, zipfile, subprocess, time
import ipywidgets as W
from IPython.display import display

RS_IN = WORKSPACE + "/rescoring/poses_in"
RS_REC = WORKSPACE + "/rescoring/receptors_in"
_rec_prev = bool(WORKFLOW_STATE.get("receptor"))
t_rec = W.Text(value=WORKFLOW_STATE.get("receptor") or RECEPTOR_DIR + "/receptor.pdb", description="Receptor(s)", style=STY, layout=TW(),
               placeholder="a file, a folder, a pattern or a .zip")
b_urec = W.Button(description="Upload receptor(s)", icon="upload", layout=W.Layout(width="170px"),
                  tooltip="Upload one or more receptor files (.zip and .tar.gz are opened)")
rec_msg = W.HTML("<span style='color:#0a7'>&#10003; From Stage 3</span>" if _rec_prev else "")
_from_prev = bool(WORKFLOW_STATE.get("poses"))
t_pos = W.Text(value=WORKFLOW_STATE.get("poses") or RS_IN, description="Poses", style=STY, layout=TW(),
               placeholder="a file, a folder or a pattern such as /content/poses/*.pdbqt")
b_up = W.Button(description="Upload poses", icon="upload", layout=W.Layout(width="150px"),
                tooltip="Upload pose files (any number, any format; .zip and .tar.gz are opened)")
up_msg = W.HTML("<span style='color:#0a7'>&#10003; From Stage 3</span>" if _from_prev else "")
pos_note = W.HTML("<span style='color:#888'>Any format Open Babel can read (SDF, MOL2, PDBQT, PDB, XYZ, ... also .gz, .zip, .tar.gz). "
                  "A file may hold one pose or many. Files that hold no molecule are listed and skipped. "
                  "<b>Several receptors:</b> each pose file is scored against the receptor whose file name its own name starts with "
                  "(<code>3W2S_EGFR.pdb</code> for <code>3W2S_EGFR__run1.sdf</code>); a pose file that matches none is listed and not scored. "
                  "After an upload the folders it created are listed: paste the right one into each field.</span>")

w_mode = W.Dropdown(options=[("Score only: keep every pose as it is", "score"),
                             ("Minimize, then score: relax each pose in the pocket first", "minimize"),
                             ("Minimize with the CNN, then score (slowest)", "refinement")],
                    value="score", description="Mode", style=STY, layout=W.Layout(width="520px", max_width="100%"))
w_rank = W.Dropdown(options=[("CNN score (pose quality 0-1, higher is better)", "CNNscore"),
                             ("CNN affinity (predicted pKd, higher is better)", "CNNaffinity"),
                             ("Minimized affinity (kcal/mol, lower is better)", "minimizedAffinity")],
                    value="CNNscore", description="Rank poses by", style=STY, layout=W.Layout(width="520px", max_width="100%"))
t_cnn = W.Text(value="", description="CNN model", placeholder="blank = GNINA's default ensemble", style=STY, layout=TW())
t_extra = W.Text(value="", description="Extra GNINA flags", placeholder="optional, e.g. --cnn_rotation 4", style=STY, layout=TW())
t_out = W.Text(value=OUT_DIR + "/gnina_rescoring", description="Output", style=STY, layout=TW())
b_run = W.Button(description="Rescore with GNINA", button_style="success", icon="play", layout=W.Layout(width="220px"))
out = W.Output()

# ---- reading poses: formats come from Open Babel's own list, never from a fixed set here ----------
def _ob_readable():
    r = subprocess.run(["obabel", "-L", "formats", "read"], capture_output=True, text=True)
    return {l.split()[0].lower() for l in r.stdout.splitlines() if " -- " in l}

def _is_gz(path):
    with open(path, "rb") as fh: return fh.read(2) == b"\x1f\x8b"

def _text_of(path):
    op = gzip.open if _is_gz(path) else open
    with op(path, "rt", errors="replace") as fh: return fh.read().replace("\r\n", "\n")

def _head(path, n=8192):
    op = gzip.open if _is_gz(path) else open
    with op(path, "rb") as fh: return fh.read(n).decode("utf-8", "replace")

# Maestro files (Glide pose-viewer .maegz, .mae) are read with RDKit in the conda Python, the way the Dock2MD
# package reads them: the receptor entry Glide flags (b_glide_receptor) is dropped and every numeric entry property
# (r_i_docking_score, r_i_glide_gscore, ...) is kept as an SD field.
MAE_PY = r"""
import gzip, io, sys
from rdkit import Chem
raw = open(sys.argv[1], "rb").read()
if raw[:2] == b"\x1f\x8b": raw = gzip.decompress(raw)
sup = Chem.MaeMolSupplier(io.BytesIO(raw), sanitize=False, removeHs=False)
n = 0
with open(sys.argv[2], "w") as out:
    for m in sup:
        if m is None or m.GetNumConformers() == 0: continue
        pr = m.GetPropsAsDict(includePrivate=False, includeComputed=False)
        if pr.get("b_glide_receptor"): continue
        m.SetProp("_Name", str(pr.get("s_m_title") or (m.GetProp("_Name") if m.HasProp("_Name") else "")))
        out.write(Chem.MolToMolBlock(m, kekulize=False))
        for k, v in pr.items():
            if isinstance(v, (int, float)) and not isinstance(v, bool): out.write("> <%s>\n%s\n\n" % (k, v))
        out.write("$$$$\n"); n += 1
print(n)
"""

def _ext_of(path):
    n = path.lower()
    if n.endswith(".gz"): n = n[:-3]
    return os.path.splitext(n)[1].lstrip(".")

def _is_mae(path):
    return _ext_of(path) in ("mae", "maegz") or "f_m_ct" in _head(path, 4096)

def _sniff(text):
    """The format of a file whose extension Open Babel does not know, from its content."""
    lines = text.split("\n")
    if "$$$$" in text or any(l.startswith("M  END") for l in lines): return "sdf"
    if "@<TRIPOS>MOLECULE" in text: return "mol2"
    if any(l.startswith(("ATOM", "HETATM")) for l in lines):
        return "pdbqt" if any(l.startswith(("ROOT", "TORSDOF", "BRANCH")) for l in lines) else "pdb"
    if lines and lines[0].strip().isdigit() and len(lines) > 2 and len(lines[2].split()) >= 4: return "xyz"
    return None

def _split_sdf(text):
    recs, cur = [], []
    for ln in text.split("\n"):
        if ln.strip() == "$$$$": recs.append(cur); cur = []
        else: cur.append(ln)
    if any(l.strip() for l in cur): recs.append(cur)
    return [r for r in recs if any(l.startswith("M  END") for l in r)]

def _sd_numbers(rec):
    """The numeric data fields an SDF record already carries (a docking program's own score, say)."""
    props, name = {}, None
    for i, ln in enumerate(rec):
        m = re.match(r"> +<([^>]+)>", ln)
        if m: name = m.group(1)
        elif name and ln.strip():
            try: props[name] = float(ln.split()[0])
            except ValueError: pass
            name = None
    return props

def _coords(rec):
    xyz = []
    if len(rec) > 3 and "V3000" in rec[3]:
        for ln in rec:
            p = ln.split()
            if len(p) >= 7 and p[0] == "M" and p[1] == "V30" and p[2].isdigit():
                try: xyz.append((float(p[4]), float(p[5]), float(p[6])))
                except ValueError: pass
        return xyz
    try: n = int(rec[3][:3])
    except (ValueError, IndexError): return xyz
    for ln in rec[4:4 + n]:
        try: xyz.append((float(ln[0:10]), float(ln[10:20]), float(ln[20:30])))
        except ValueError: pass
    return xyz

def _remark_scores(text):
    """Per-pose scores a PDBQT file carries in its REMARK lines (Vina, Smina), in file order."""
    out = []
    for blk in re.split(r"^ENDMDL\s*$", text, flags=re.M):
        if not re.search(r"^(ATOM|HETATM)", blk, flags=re.M): continue
        d = {}
        m = re.search(r"^REMARK\s+VINA RESULT:\s+(-?\d+\.\d+)", blk, flags=re.M)
        if m: d["in_vina_result"] = float(m.group(1))
        m = re.search(r"^REMARK\s+minimizedAffinity\s+(-?\d+\.\d+)", blk, flags=re.M)
        if m: d["in_minimizedAffinity"] = float(m.group(1))
        out.append(d)
    return out

BIG_ATOMS = 1000          # a docked ligand has far fewer atoms than this; a receptor has thousands

def _residues(text):
    """How many distinct residues the first model of a PDB/PDBQT text holds (a ligand has one or a few)."""
    seen = set()
    for ln in text.split("\n"):
        if ln.startswith(("ENDMDL", "END")) and seen: break
        if ln.startswith(("ATOM", "HETATM")): seen.add(ln[17:27])
    return len(seen)

def _gather(spec, work):
    """Every file behind `spec` (a file, a folder or a glob pattern); archives are opened into `work`."""
    spec = spec.strip()
    if os.path.isdir(spec):
        found = [p for p in glob.glob(spec.rstrip("/") + "/**/*", recursive=True) if os.path.isfile(p)]
    elif os.path.isfile(spec): found = [spec]
    else: found = [p for p in glob.glob(spec, recursive=True) if os.path.isfile(p)]
    files, n_arch = [], 0
    for p in sorted(found):
        low = p.lower()
        label = os.path.relpath(p, spec) if os.path.isdir(spec) else os.path.basename(p)
        dest = os.path.join(work, "archive_%d" % n_arch)
        try:
            if low.endswith(".zip"):
                with zipfile.ZipFile(p) as z: z.extractall(dest)
            elif low.endswith((".tar", ".tar.gz", ".tgz", ".tar.bz2", ".tar.xz")):
                with tarfile.open(p) as t: t.extractall(dest)
            else:
                files.append((p, label)); continue
        except Exception as e:
            print("  ! could not open archive %s: %s" % (os.path.basename(p), str(e)[:100])); continue
        n_arch += 1
        files += [(q, os.path.basename(p) + "/" + os.path.relpath(q, dest)) for q in
                  sorted(glob.glob(dest + "/**/*", recursive=True)) if os.path.isfile(q) and "__MACOSX" not in q]
    return [f for f in files if not os.path.basename(f[0]).startswith(".")]

def _read_poses(path, readable):
    """(poses, why_not): each pose is {'rec': SDF record lines, 'name': title, 'extra': {numbers}}."""
    try:
        if _is_mae(path):
            tmp = path + ".rs_mae.sdf"
            r = subprocess.run(["python", "-c", textwrap.dedent(MAE_PY), path, tmp], capture_output=True, text=True)   # the form body is indented, and so is this string
            if r.returncode != 0 or not os.path.exists(tmp):
                return [], "Maestro file not readable: " + (r.stderr.strip().splitlines() or ["no output"])[-1][:100]
            recs = _split_sdf(open(tmp, errors="replace").read()); os.remove(tmp)
            recs = [rc for rc in recs if _coords(rc)]
            if not recs: return [], "no ligand pose in this Maestro file"
            return [{"rec": rc, "name": (rc[0].strip() if rc and rc[0].strip() else ""),
                     "extra": {"in_" + k: v for k, v in _sd_numbers(rc).items()}} for rc in recs], None
        text = _text_of(path)
    except Exception as e: return [], "unreadable: %s" % str(e)[:80]
    fmt = _ext_of(path)
    rem = []
    if fmt == "dlg" or "DOCKED: MODEL" in text:
        # AutoDock4 docking log: the poses are the "DOCKED:" lines (PDBQT with the prefix), one MODEL per run
        text = "\n".join(l[8:] for l in text.split("\n") if l.startswith("DOCKED: "))
        rem = [{"in_dlg_free_energy": float(m.group(1))} if m else {} for m in
               (re.search(r"Estimated Free Energy of Binding\s*=\s*(-?\d+\.\d+)", b) for b in text.split("ENDMDL")[:-1])]
        fmt = "pdbqt"
    elif fmt not in readable: fmt = _sniff(text)
    if not fmt: return [], "format not recognized"
    if fmt == "sdf": recs = _split_sdf(text)
    else:
        tmp = path + ".rs_in." + fmt
        with open(tmp, "w") as fh: fh.write(text)       # plain copy of the (possibly gzipped) input
        r = subprocess.run(["obabel", "-i" + fmt, tmp, "-osdf"], capture_output=True, text=True)
        os.remove(tmp)
        recs = _split_sdf(r.stdout.replace("\r\n", "\n"))
    recs = [r for r in recs if _coords(r)]                # a "molecule" without atoms (a text file, say) is not a pose
    if not recs: return [], "no molecule found (read as %s)" % fmt
    if max(len(_coords(r)) for r in recs) > BIG_ATOMS or (fmt in ("pdb", "pdbqt") and _residues(text) > 40):
        return [], "looks like a protein or other macromolecule, not a pose: give it in the Receptor(s) field"
    if fmt == "pdbqt" and not rem: rem = _remark_scores(text)
    if fmt == "mol2":                                   # scores a program left in the file after each molecule (GOLD, DOCK)
        blocks = text.split("@<TRIPOS>MOLECULE")[1:]
        tags = [{"in_" + m.group(1): float(m.group(2)) for m in re.finditer(r"^> <([^>]+)>\s*\n\s*(-?\d+\.?\d*(?:[eE][-+]?\d+)?)\s*$", b, flags=re.M)} for b in blocks]
        if len(tags) == len(recs): rem = tags
    poses = []
    for i, rec in enumerate(recs):
        extra = {"in_" + k: v for k, v in _sd_numbers(rec).items() if k not in ("MODEL", "MASTER")}
        if len(rem) == len(recs): extra.update(rem[i])
        nm = rec[0].strip() if rec and rec[0].strip() else ""
        if "/" in nm or nm.endswith(".rs_in." + fmt): nm = os.path.basename(nm).replace(".rs_in." + fmt, "")   # Open Babel titles a molecule by its file
        poses.append({"rec": rec, "name": nm, "extra": extra})
    return poses, None

# ---- running GNINA ---------------------------------------------------------------------------------
def _run_gnina(rec_path, pool, cmd_extra, outdir, log_name):
    scored = os.path.join(outdir, log_name + ".sdf"); log = os.path.join(outdir, log_name + ".log")
    cmd = ["gnina", "-r", rec_path, "-l", pool, "-o", scored] + cmd_extra
    with open(log, "w") as fh:
        fh.write("$ " + " ".join(cmd) + "\n"); fh.flush()
        rc = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT).returncode
    return rc, scored, log

def _write_pool(poses, path):
    with open(path, "w") as fh:
        for p in poses: fh.write("\n".join(p["rec"]) + "\n$$$$\n")

def _parse_scored(path, expect):
    """{tag: {score fields}} from GNINA's output SDF; matched by the tag in the title, else by order."""
    if not os.path.exists(path): return {}
    recs = _split_sdf(open(path, errors="replace").read().replace("\r\n", "\n"))
    res = {}
    tags = [t for t, _ in expect]
    for i, rec in enumerate(recs):
        t = rec[0].strip()
        if t not in tags:
            if len(recs) == len(tags): t = tags[i]
            else: continue
        d = _sd_numbers(rec); d["_rec"] = rec
        res[t] = d
    return res

def _ensure_gnina():
    gpu = subprocess.run("nvidia-smi -L", shell=True, capture_output=True).returncode == 0
    if shutil.which("gnina"):
        if gpu:
            try: fix_gnina_libs(shutil.which("gnina"))
            except Exception as e: print("✗", e); return False
        return True
    print("ℹ GNINA is not installed on this runtime, so it is being installed now (once per session): " +
          ("the GPU build, about 2 GB, 1 to 3 minutes." if gpu else "the CPU build, about 1 minute."))
    try: install_gnina()
    except Exception as e:
        print("✗ GNINA could not be installed:", e); return False
    return shutil.which("gnina") is not None

def _upload_into(dest, msg):
    os.makedirs(dest, exist_ok=True)
    with out:
        got = upload_to(dest)
        for p in got:
            if p.lower().endswith((".zip", ".tar", ".tar.gz", ".tgz")):
                try:
                    if p.lower().endswith(".zip"):
                        with zipfile.ZipFile(p) as z: z.extractall(dest)
                    else:
                        with tarfile.open(p) as t: t.extractall(dest)
                    os.remove(p)
                except Exception as e: print("  ! could not open", os.path.basename(p), ":", str(e)[:100])
        folders = {}
        for q in glob.glob(dest + "/**/*", recursive=True):
            if os.path.isfile(q): folders[os.path.dirname(q)] = folders.get(os.path.dirname(q), 0) + 1
        print("In %s:" % dest)
        for d, n in sorted(folders.items()): print("  %s  (%d file%s)" % (d, n, "" if n == 1 else "s"))
    msg.value = "<span style='color:#06c'>&#8593; uploaded; check the folder list below</span>"
    return folders
def _on_upload(_):
    f = _upload_into(RS_IN, up_msg)
    if len(f) == 1: t_pos.value = list(f)[0]
    else: t_pos.value = RS_IN
def _on_upload_rec(_):
    f = _upload_into(RS_REC, rec_msg)
    t_rec.value = list(f)[0] if len(f) == 1 else RS_REC
b_up.on_click(_on_upload); b_urec.on_click(_on_upload_rec)

def _on_run(_):
    out.clear_output()
    with out:
        if not (os.path.exists(t_rec.value) or glob.glob(t_rec.value)):
            print("✗ Receptor not found:", t_rec.value, "\n  → Upload it with the 'Upload receptor(s)' button above."); return
        if not t_pos.value.strip():
            print("✗ No poses given. Upload them with the button, or type a folder or file path."); return
        if not (have("obabel")):
            print("✗ Open Babel is not installed. Run §4 (the environment) first."); return
        odir = t_out.value.strip(); os.makedirs(odir, exist_ok=True)
        work = os.path.join(odir, "_work"); shutil.rmtree(work, ignore_errors=True); os.makedirs(work)
        if not _ensure_gnina(): return
        if subprocess.run("nvidia-smi -L", shell=True, capture_output=True).returncode != 0:
            print("ℹ No GPU on this runtime: GNINA will use the CPU, and its CNN is slow there (about a second or more per pose). "
                  "For a library, switch to a GPU runtime (Runtime > Change runtime type).")
        prog = Progress("Stage 3c · GNINA rescoring")
        display(prog.widget()); prog.start("Reading pose files ...")
        readable = _ob_readable()
        files = _gather(t_pos.value, work)
        if not files:
            prog.finish(ok=False); print("✗ No files found at", t_pos.value); return
        # receptors: any number; each is used as is when Open Babel knows its extension, else converted to PDB
        recs = {}
        for rf, _lab in _gather(t_rec.value, work):
            fmt = _ext_of(rf) if _ext_of(rf) in readable else _sniff(_text_of(rf))
            if not fmt: continue
            if _ext_of(rf) in readable: recs[rf] = rf
            else:
                cv = os.path.join(work, "rec_%d.pdb" % len(recs))
                subprocess.run(["obabel", "-i" + fmt, rf, "-opdb", "-O", cv], capture_output=True); recs[rf] = cv
        if not recs:
            prog.finish(ok=False); print("✗ No receptor found at", t_rec.value); return
        def _stem(p):
            n = os.path.basename(p)
            if n.lower().endswith(".gz"): n = n[:-3]
            return os.path.splitext(n)[0].lower()
        def _pair(pose_file):
            if len(recs) == 1: return list(recs)[0]
            nm = os.path.basename(pose_file).lower()
            hit = [r for r in recs if nm.startswith(_stem(r))]
            hit = hit or [r for r in recs if _stem(r) in nm]
            return max(hit, key=lambda r: len(_stem(r))) if hit else None
        poses, skipped, tagged, unpaired = [], [], [], []
        for fi, (f, label) in enumerate(files):
            ps, why = _read_poses(f, readable)
            if why: skipped.append((label, why)); continue
            rk = _pair(f)
            if rk is None: unpaired.append(label); continue
            for pi, p in enumerate(ps, 1):
                p["file"] = label
                p["pose"] = pi; p["tag"] = "RS%d_%d" % (fi, pi); p["receptor"] = rk
                p["rec"] = [p["tag"]] + p["rec"][1:]
                poses.append(p); tagged.append((p["tag"], p))
        print("Read %d pose(s) from %d of %d file(s); %d receptor(s)." % (len(poses), len(files) - len(skipped) - len(unpaired), len(files), len(recs)))
        for f, why in skipped[:15]: print("  skipped %s: %s" % (f, why))
        if len(skipped) > 15: print("  ... and %d more skipped" % (len(skipped) - 15))
        for f in unpaired[:15]: print("  not scored %s: its name starts with none of the receptor names (%s)" % (f, ", ".join(_stem(r) for r in recs)))
        if not poses:
            prog.finish(ok=False); print("✗ Nothing to score."); return
        got, failed, logs = {}, [], []
        for rk in sorted({p["receptor"] for p in poses}):
            grp = [p for p in poses if p["receptor"] == rk]
            rec_path = recs[rk]
            extra = ["--cnn_scoring", "rescore" if w_mode.value != "refinement" else "refinement"]
            if w_mode.value == "score": extra.append("--score_only")
            else:
                xyz = [c for p in grp for c in _coords(p["rec"])]
                if not xyz:
                    prog.finish(ok=False); print("✗ Could not read pose coordinates to build the search box."); return
                lo = [min(c[k] for c in xyz) - 4 for k in range(3)]; hi = [max(c[k] for c in xyz) + 4 for k in range(3)]
                extra += ["--minimize"]
                for k, ax in enumerate("xyz"):
                    extra += ["--center_" + ax, "%.3f" % ((lo[k] + hi[k]) / 2), "--size_" + ax, "%.3f" % (hi[k] - lo[k])]
            if t_cnn.value.strip(): extra += ["--cnn", t_cnn.value.strip()]
            if t_extra.value.strip(): extra += t_extra.value.split()
            pool = os.path.join(work, "pool.sdf"); _write_pool(grp, pool)
            prog.update("Scoring %d pose(s) against %s with GNINA ..." % (len(grp), _stem(rk)))
            rc, scored, log = _run_gnina(rec_path, pool, extra, work, "gnina_" + _stem(rk)); logs.append(log)
            r_all = _parse_scored(scored, [(p["tag"], p) for p in grp]) if rc == 0 else {}
            got.update(r_all)
            if len(r_all) < len(grp):
                # one bad pose can stop a whole run: score file by file to find which ones GNINA refuses
                print("ℹ GNINA did not score every pose against %s in one run; retrying file by file." % _stem(rk))
                for f in sorted({p["file"] for p in grp}):
                    sub = [p for p in grp if p["file"] == f]
                    sp = os.path.join(work, "one.sdf"); _write_pool(sub, sp)
                    rc1, sc1, lg1 = _run_gnina(rec_path, sp, extra, work, "gnina_one")
                    r1 = _parse_scored(sc1, [(p["tag"], p) for p in sub]) if rc1 == 0 else {}
                    got.update(r1)
                    if len(r1) < len(sub):
                        last = [l for l in open(lg1, errors="replace").read().splitlines() if l.strip()][-1:]
                        failed.append((f, last[0][:120] if last else "no output"))
        if not got:
            prog.finish(ok=False)
            print("✗ GNINA scored nothing. Last lines of", logs[-1]); print("\n".join(open(logs[-1], errors="replace").read().splitlines()[-12:])); return
        # ---- results ----
        rows = []
        for tag, p in tagged:
            g = got.get(tag)
            if not g: continue
            row = {"file": p["file"], "receptor": _stem(p["receptor"]), "pose": p["pose"], "ligand": p["name"],
                   "CNNscore": g.get("CNNscore"), "CNNaffinity": g.get("CNNaffinity"),
                   "CNNaffinity_variance": g.get("CNNaffinity_variance", g.get("CNNvariance")),
                   "CNN_VS": g.get("CNN_VS"), "minimizedAffinity": g.get("minimizedAffinity")}
            row.update(p["extra"]); row["_rec"] = g["_rec"]; rows.append(row)
        key = w_rank.value; rev = key != "minimizedAffinity"
        have_key = [r for r in rows if r.get(key) is not None]
        have_key.sort(key=lambda r: r[key], reverse=rev)
        rows = have_key + [r for r in rows if r.get(key) is None]
        seen = {}
        for r in rows:
            seen[r["file"]] = seen.get(r["file"], 0) + 1; r["rank_in_file"] = seen[r["file"]]
        cols = ["file", "receptor", "pose", "ligand", "rank_in_file", "CNNscore", "CNNaffinity", "CNNaffinity_variance", "CNN_VS", "minimizedAffinity"]
        extras = sorted({k for r in rows for k in r if k.startswith("in_")})
        def _write_csv(path, rs):
            with open(path, "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=cols + extras, extrasaction="ignore"); w.writeheader(); w.writerows(rs)
        allcsv = os.path.join(odir, "gnina_rescored_poses.csv"); bestcsv = os.path.join(odir, "gnina_best_per_file.csv")
        _write_csv(allcsv, rows); _write_csv(bestcsv, [r for r in rows if r["rank_in_file"] == 1])
        with open(os.path.join(odir, "gnina_rescored_poses.sdf"), "w") as fh:
            for r in rows:
                rec = list(r["_rec"]); rec[0] = r["ligand"] or "%s_pose%d" % (r["file"], r["pose"])
                while rec and not rec[-1].strip(): rec.pop()
                fh.write("\n".join(rec) + "\n\n> <source_file>\n%s\n\n> <source_pose>\n%d\n\n$$$$\n" % (r["file"], r["pose"]))
        with open(os.path.join(odir, "gnina_run.log"), "w") as fh:
            for lg in logs: fh.write(open(lg, errors="replace").read() + "\n")
        shutil.rmtree(work, ignore_errors=True)
        prog.finish(ok=True)
        print("✓ Scored %d of %d pose(s) from %d file(s)." % (len(rows), len(poses), len({r['file'] for r in rows})))
        for f, why in failed[:10]: print("  ✗ GNINA did not score some poses of %s: %s" % (f, why))
        try:
            import pandas as pd
            df = pd.read_csv(bestcsv)
            print("Best pose of each file, ranked by %s (top %d):" % (key, min(15, len(df))))
            display(df.head(15))
        except Exception as e: print("(table not shown:", e, ")")
        print("Saved:", allcsv, "\n       ", bestcsv, "\n       ", os.path.join(odir, "gnina_rescored_poses.sdf"))
        publish("rescoring", odir)
b_run.on_click(lambda b: run_with_busy_guard(b, lambda: _on_run(b)))

display(W.VBox([
    form_ready(), section_header("Inputs"), W.HBox([t_rec, b_urec, rec_msg]), W.HBox([t_pos, b_up, up_msg]), pos_note,
    section_header("Scoring"), w_mode, w_rank, t_cnn, t_extra,
    section_header("Output"), t_out, b_run, out,
]))
''')

# =============================================================================
md(r"""
---
# 🧩 Stage 4 · Complex generation
**Reconstruct chemistry-accurate protein–ligand complexes from docked poses for interaction analysis and MD.**

- **Why it is needed:** Vina, Smina, GNINA, and AutoDock4 poses store 3D coordinates without bond orders, aromaticity, formal charges, or stereochemistry. Dock2MD transfers those coordinates onto the reference ligand, relaxes explicit hydrogens with heavy atoms fixed, and stops with an error if any bond or stereocenter disagrees. (rDock and Glide poses retain their own chemistry.)
- **Inputs:** Stage 3 poses and prepared reference ligands fill in automatically; for external docking output, upload your poses and reference chemistry.
- **Ligand only?** To reconstruct a docked ligand alone for external MD (CGenFF, CHARMM-GUI, ACPYPE) without building a complex, use **Stage 4b** below.""")

codeui(r'''
#@title ▶ Stage 4 · Open form { display-mode: "form" }
import os, glob, shutil, time as _time
import ipywidgets as W
from IPython.display import display

r_rec,  t_rec  = file_row("Receptor (.pdb/.pdbqt)", RECEPTOR_DIR + "/receptor.pdb", "receptor", dest_dir=RECEPTOR_DIR)
r_dock, t_dock = file_row("Docking poses", POSES_DIR, "poses", dest_dir=DOCKING_DIR)
w_mode = W.Dropdown(options=[("Many compounds (a folder of poses)", "batch"), ("One compound (one pose file)", "single")],
                    value="batch", description="Mode", style=STY, layout=W.Layout(width="460px", max_width="100%"))
w_eng  = W.Dropdown(options=__ENGINES_READ__, value="vina", description="Docked with", style=STY)
gsc_w, gsc_val = gnina_score_selector(w_eng)
_RECON_LABELS = {
    "auto": "Automatic (MD-ready if reference given, else viewing only)",
    "md": "MD-ready (full chemistry + explicit H)",
    "visualization": "Viewing only (heavy atoms only)",
}
w_recon = W.Dropdown(options=[(_RECON_LABELS.get(m, m), m) for m in __RECON_MODES__],
                     value="auto", description="Complex mode", style=STY, layout=W.Layout(width="590px", max_width="100%"))
pose_w, pose_val = pose_selector()
r_ref, t_ref = file_row("Reference ligand", "", "reference_ligand", dest_dir=LIGAND_DIR)
ccd_ref = ccd_row(t_ref)
t_out  = W.Text(value=OUT_DIR + "/complexes", description="Output folder", style=STY, layout=TW())
recon_note = W.HTML()
_SINGLE_ENGINES = [e for e in __ENGINES_READ__ if e != "glide"]
def _sync(_=None):
    batch = w_mode.value == "batch"
    allowed = list(__ENGINES_READ__) if batch else _SINGLE_ENGINES
    if list(w_eng.options) != allowed:
        cur = w_eng.value if w_eng.value in allowed else "vina"
        w_eng.options = allowed
        w_eng.value = cur
    if not batch and t_dock.value.strip() and os.path.isdir(t_dock.value.strip()):
        t_dock.value = ""
    wshow(ccd_ref, not batch)
    t_ref.description = "Reference folder (optional)" if batch else "Reference ligand (optional)"
    t_ref.placeholder = ("folder with one <ID>.sdf per docked compound" if batch
                         else "the docked compound as .sdf / .mol2")
    recon_note.value = (
        "<span style='color:#888'>"
        "<b>MD-ready:</b> full chemistry + explicit H (required by Stage 5 PLIP and Stage 6 MD).<br>"
        "<b>Viewing only:</b> heavy atoms only (visual inspection).<br>"
        "<b>Automatic:</b> builds <b>MD-ready</b> when reference chemistry is provided. "
        + ("In many-compounds mode, leave Reference folder blank to reuse Stage 3's saved <code>ligands/</code> folder."
           if batch else "Fetch an RCSB ideal SDF above or upload a <code>.sdf</code>/<code>.mol2</code> reference.")
        + "</span>")
w_mode.observe(_sync, names="value"); _sync()

def _reference_for(complex_name, ref):
    """The reference SDF for '<id>_poseN_complex.pdb' (ids are lower-cased in complex names)."""
    if ref and os.path.isfile(ref): return ref
    if ref and os.path.isdir(ref):
        cid = complex_name.split("_pose")[0].lower()
        hits = [p for p in glob.glob(os.path.join(ref, "*")) if os.path.splitext(os.path.basename(p))[0].lower() == cid]
        return hits[0] if hits else None
    return None

out = W.Output()
b_run = W.Button(description="Generate complexes", icon="play", button_style="success", layout=W.Layout(width="220px"))
def _on_run(_):
    out.clear_output()
    with out:
        dock_in = t_dock.value.strip()
        _batch = w_mode.value == "batch"
        if not os.path.exists(t_rec.value.strip()):
            print("✗ Receptor not found:", t_rec.value); return
        if not os.path.exists(dock_in):
            print("✗ Docking poses not found:", dock_in,
                  "\n  Run Stage 3 first, or upload docking output on the row above."); return
        if _batch and not os.path.isdir(dock_in):
            print("✗ Many-compounds mode needs a FOLDER of poses, not a single file. Switch Mode to 'One compound (one pose file)' or choose poses/."); return
        if not _batch and not os.path.isfile(dock_in):
            print("✗ One-compound mode needs a SINGLE pose file, not a folder:", dock_in); return
        if not _batch and w_eng.value == "glide":
            print("✗ Glide containers hold multiple compounds and are not supported in one-compound mode. Switch Mode to 'Many compounds (a folder of poses)'."); return
        if _batch and t_ref.value.strip() and not os.path.isdir(t_ref.value.strip()):
            print("✗ Many-compounds mode needs a FOLDER of reference ligands (one <ID>.sdf per docked compound),",
                  "\n  not a single file. Switch Mode to 'One compound (one pose file)' or point to a folder."); return
        if not _batch and t_ref.value.strip() and not os.path.isfile(t_ref.value.strip()):
            print("✗ Single mode needs a reference ligand FILE (.sdf/.mol2), not a folder:", t_ref.value); return
        if w_recon.value == "md" and not t_ref.value.strip() and not (_batch and ligands_beside(dock_in)):
            print("✗ 'md' complexes need reference chemistry: fill in the reference row,",
                  "or choose 'auto' for visualization complexes."); return
    prog = Progress("Stage 4 · Complex generation")
    with out: display(prog.widget())
    prog.start("Building complexes from " + os.path.basename(dock_in.rstrip("/")) + " ...")
    sub = "batch" if _batch else "build"
    args = DOCK2MD + [sub, "-r", t_rec.value.strip(), "-d", dock_in, "--engine", w_eng.value,
                      "--mode", w_recon.value, "--pose", pose_val(), "-o", t_out.value.strip(), "--overwrite"]
    _ref = t_ref.value.strip()
    _auto_ref = None
    if sub == "batch" and not _ref and w_recon.value != "visualization":
        _auto_ref = ligands_beside(dock_in)
        if _auto_ref:
            if w_recon.value == "auto":
                args[args.index("--mode") + 1] = "md"
            with out: print(f"ℹ Using the ligand structures found with the poses ({_auto_ref}) as the md reference.")
    flag(args, "-l", _ref)
    flag(args, "--gnina-score", gsc_val())
    _t0 = _time.time() - 1
    odir = t_out.value.strip()
    os.makedirs(odir, exist_ok=True)
    _existing_pdbs = sorted(f for f in os.listdir(odir) if f.endswith(".pdb"))
    if _existing_pdbs:
        _prev = os.path.join(os.path.dirname(odir.rstrip("/")), "previous_runs",
                             os.path.basename(odir.rstrip("/")) + "_" + _time.strftime("%Y%m%d-%H%M%S"))
        os.makedirs(_prev, exist_ok=True)
        for _fn in _existing_pdbs:
            shutil.move(os.path.join(odir, _fn), os.path.join(_prev, _fn))
        with out: print(f"ℹ Moved {len(_existing_pdbs)} existing PDB complex(es) to {_prev}.")
    with out: rc = sh_stream(args)
    built = sorted(f for f in (os.listdir(odir) if os.path.isdir(odir) else [])
                   if f.endswith(".pdb") and os.path.getmtime(os.path.join(odir, f)) >= _t0)
    if rc == 0 and not built:
        rc = 1
        with out: print("✗ No complexes were built: every compound was skipped (the warnings above say why).",
                        "\n  → Usual cause: no reference ligand file matches the compound ID (name each one <ID>.sdf).")
    prog.finish(ok=(rc == 0))
    if rc == 0:
        with out:
            print(f"✓ {len(built)} complex(es) built in {odir}")
            if all(f.endswith("_visual.pdb") for f in built):
                print("ℹ These are visualization complexes (heavy atoms only): fine for viewing, "
                      "not for MD. Add reference chemistry for md complexes.")
        publish("complexes", odir)
        _refdir = _ref or _auto_ref
        if _refdir and os.path.isdir(_refdir): WORKFLOW_STATE["reference_dir"] = _refdir
        _md = [f for f in built if f.endswith("_complex.pdb")]
        if _md:
            _pick, _why = None, "the first complex. Rank the library in Stage 5 to use the top hit instead"
            for _cid in ranked_ids():
                _pick = complex_for(_cid, odir)
                if _pick: _why = "the top-ranked compound from Stage 5"; break
            _pick = _pick or os.path.join(odir, sorted(_md)[0])
            with out:
                publish("top_complex", _pick)
                _r = _reference_for(os.path.basename(_pick), _refdir)
                if _r: publish("md_reference", _r)
                if len(_md) > 1: print(f"ℹ Stage 6 (MD) will start from {os.path.basename(_pick)}: {_why}.")
        with out: display(published_badge(odir))
b_run.on_click(lambda b: run_with_busy_guard(b, lambda: _on_run(b)))
display(W.VBox([
    form_ready(), section_header("Inputs"), r_rec, r_dock, W.HBox([w_mode, w_eng]), gsc_w, w_recon,
    section_header("Pose selection"), *pose_w,
    r_ref, ccd_ref, recon_note, section_header("Output"), t_out, b_run, out,
]))
''', {"__ENGINES_READ__": pylist(ENGINES_READ), "__RECON_MODES__": pylist(RECON_MODES)})

# =============================================================================
md(r"""
---
# 🧬 Stage 4b · Reconstruct ligand for MD *(standalone)*
**Dock2MD’s chemistry-preserving ligand reconstruction for any docked pose.**

- **When to use:** if you **docked outside Dock2MD** or plan to **run MD outside Dock2MD** (CGenFF, CHARMM-GUI Ligand Reader, ACPYPE, or standalone AMBER/GROMACS setups) — Dock2MD transfers docked 3D coordinates onto your authoritative reference chemistry (exact bond orders, formal charges, stereochemistry, tautomer/protonation state) and relaxes explicit hydrogens with heavy atoms fixed.
- **Default input:** any single- or multi-pose docked ligand file (`.pdbqt`, `.sdf`, `.sd`, `.mol`, `.mol2`, `.pdb`, `.dlg`). Defaults to **pose 1**; when a multi-pose file is provided, a **Pose number** selector appears automatically (staying hidden for single-pose files).
- **Or Complex PDB:** extract and repair the bound ligand from an existing protein–ligand complex PDB (with an option to also write an MD-ready complex PDB).""")

codet_args = {"__POSE_ENGINES__": pylist(POSE_ENGINES_RECON)}
codeui(r'''
#@title ▶ Stage 4b · Open form { display-mode: "form" }
import html as _html, os, pathlib, re, shutil, time as _time
import ipywidgets as W
from IPython.display import display

w_src = W.ToggleButtons(
    options=["Docked pose file", "Complex PDB"],
    value="Docked pose file",
    description="Input source",
    style={"description_width": "130px", "button_width": "190px"},
)
r_pose, t_pose = file_row("Docked pose file", "", None, dest_dir=DOCKING_DIR)
pose_hint = W.HTML("<span style='color:#888'>Single- or multi-pose file from any docking program (<code>.pdbqt</code>, <code>.sdf</code>, <code>.sd</code>, <code>.mol</code>, <code>.mol2</code>, <code>.pdb</code>, <code>.dlg</code>). Pose 1 is taken by default.</span>")
w_peng = W.Dropdown(options=__POSE_ENGINES__, value="auto", description="Docking engine", style=STY)
w_pose_num = W.BoundedIntText(value=1, min=1, max=1, description="Pose number", style=STY, layout=NW())
w_pose_info = W.HTML("")
pose_num_box = W.VBox([w_pose_num, w_pose_info])
w_pose_status = W.HTML("")
wshow(pose_num_box, False)

r_cpx, t_cpx = file_row("Complex PDB", "", "top_complex", dest_dir=RECEPTOR_DIR)
pdb_cpx = pdb_row(t_cpx, allow_expand_assembly=True)
t_res = W.Text(value="", description="Ligand resname", placeholder="auto-detect (or JZ4, A:E20:604)", style=STY, layout=TW())
cb_cpx = W.Checkbox(value=False, indent=False, layout=W.Layout(width="520px", max_width="100%"),
                    description="Also write an MD-ready complex PDB (replaces ligand in complex)")
pose_box = W.VBox([r_pose, pose_hint, w_peng, w_pose_status, pose_num_box])
cpx_box  = W.VBox([r_cpx, pdb_cpx, t_res, cb_cpx])

r_lref, t_lref = file_row("Reference chemistry", "", "reference_ligand", dest_dir=LIGAND_DIR)
ccd_lref = ccd_row(t_lref)
lref_note = W.HTML("<span style='color:#888'>Authoritative chemistry source (<code>.sdf</code>, <code>.mol</code>, <code>.mol2</code>) carrying exact bond orders, formal charges, tautomer/protonation state, and stereochemistry (or fetch an RCSB CCD ideal SDF above).</span>")
w_fmt = W.Dropdown(
    options=[
        ("SDF — recommended for MD (preserves bond orders & formal charges)", ".sdf"),
        ("MOL — V2000/V3000 with bond orders & formal charges", ".mol"),
        ("PDB — inspection only (drops bond orders & formal charges)", ".pdb"),
    ],
    value=".sdf", description="Output format", style=STY, layout=W.Layout(width="680px", max_width="100%"),
)
pdb_warn = W.HTML("<div style='margin:4px 0;padding:6px 10px;border-radius:6px;background:rgba(210,153,34,.14);border:1px solid rgba(210,153,34,.5)'>"
                  "⚠ <b>Warning:</b> <code>.pdb</code> drops bond orders and formal charges — choose <code>.sdf</code> or <code>.mol</code> when handing the ligand to ACPYPE, CGenFF, CHARMM-GUI, or OpenMM.</div>")
t_stem = W.Text(value="", description="Output filename stem", placeholder="auto (e.g. ligand_pose1_md)", style=STY, layout=TW())
t_odir = W.Text(value=RECON_LIG_DIR, description="Output folder", style=STY, layout=TW())

def _count_poses_via_runtime(pose_path, engine):
    try:
        from dock2md.complex_preparation import count_poses_in_file
        return count_poses_in_file(pathlib.Path(pose_path), engine=engine), None
    except ImportError:
        py = conda_python() if "conda_python" in globals() else None
        if not py:
            return None, "no_runtime"
        _code = (
            "import sys; from pathlib import Path; "
            "from dock2md.complex_preparation import count_poses_in_file; "
            "print(count_poses_in_file(Path(sys.argv[1]), engine=sys.argv[2]))"
        )
        _env = _conda_env() if "_conda_env" in globals() else dict(os.environ, MPLBACKEND="Agg")
        _r = subprocess.run([py, "-c", _code, pose_path, engine], capture_output=True, text=True, timeout=30, env=_env)
        if _r.returncode != 0:
            _err = (_r.stderr or _r.stdout or "pose inspection failed").strip().splitlines()
            return None, (_err[-1][:180] if _err else "pose inspection failed")
        return int(_r.stdout.strip().splitlines()[-1]), None

def _sync_pose_selector(*_):
    if w_src.value != "Docked pose file":
        w_pose_num.min = 1; w_pose_num.max = 1; w_pose_num.value = 1
        wshow(pose_num_box, False); w_pose_status.value = ""; return
    p = t_pose.value.strip()
    if not p or not os.path.isfile(p):
        w_pose_num.min = 1; w_pose_num.max = 1; w_pose_num.value = 1
        wshow(pose_num_box, False); w_pose_status.value = ""; return
    try:
        n, _err = _count_poses_via_runtime(p, w_peng.value)
    except Exception as exc:
        n, _err = None, str(exc)[:180]
    if _err == "no_runtime":
        w_pose_num.min = 1; w_pose_num.max = 1; w_pose_num.value = 1
        wshow(pose_num_box, False)
        w_pose_status.value = "<span style='color:#c60'>⚠ Dock2MD / RDKit is not installed in this runtime yet — run <b>Setup §1–§4</b> first so Stage 4b can inspect poses and reconstruct your ligand.</span>"
        return
    if _err is not None or n is None:
        w_pose_num.min = 1; w_pose_num.max = 1; w_pose_num.value = 1
        wshow(pose_num_box, False)
        w_pose_status.value = f"<span style='color:#c60'>⚠ Could not inspect pose count: {_html.escape(str(_err or 'unknown error')[:180])}</span>"
        return
    if n <= 1:
        w_pose_num.min = 1; w_pose_num.max = 1; w_pose_num.value = 1
        wshow(pose_num_box, False)
        w_pose_status.value = ("<span style='color:#0a7'>&#10003; Single pose detected — using pose 1.</span>"
                               if n == 1 else "<span style='color:#c00'>&#10007; No ligand poses detected in this file.</span>")
    else:
        cur = int(w_pose_num.value) if 1 <= int(w_pose_num.value) <= n else 1
        w_pose_num.min = 1; w_pose_num.max = n; w_pose_num.value = cur
        wshow(pose_num_box, True)
        w_pose_info.value = f"<span style='color:#888'>Multi-pose file: <b>{n} poses</b> detected (defaults to pose 1).</span>"
        w_pose_status.value = f"<span style='color:#06c'>ℹ {n} poses available in file — choose pose number below (default: 1).</span>"

def _sync_mode(*_):
    is_pose = w_src.value == "Docked pose file"
    wshow(pose_box, is_pose)
    wshow(cpx_box, not is_pose)
    _sync_pose_selector()

def _sync_fmt(*_):
    wshow(pdb_warn, w_fmt.value == ".pdb")

w_src.observe(_sync_mode, names="value")
t_pose.observe(_sync_pose_selector, names="value")
w_peng.observe(_sync_pose_selector, names="value")
w_fmt.observe(_sync_fmt, names="value")
_sync_mode(); _sync_fmt()

def _build_cmd():
    is_pose = w_src.value == "Docked pose file"
    ref = t_lref.value.strip()
    if not ref or not os.path.isfile(ref):
        return None, None, None, "Reference chemistry file not found: " + (ref or "(blank)")
    odir = t_odir.value.strip() or RECON_LIG_DIR
    ext = w_fmt.value
    user_stem = re.sub(r"[^A-Za-z0-9._-]+", "_", t_stem.value.strip()).strip("_")
    if is_pose:
        pose_p = t_pose.value.strip()
        if not pose_p or not os.path.isfile(pose_p):
            return None, None, None, "Docked pose file not found: " + (pose_p or "(blank)")
        pose_idx = int(w_pose_num.value) if pose_num_box.layout.display != "none" else 1
        base = user_stem or (os.path.splitext(os.path.basename(pose_p))[0] + f"_pose{pose_idx}_md")
        out_lig = os.path.join(odir, base + ext)
        cmd = DOCK2MD + ["reconstruct-ligand", "--pose-file", pose_p, "-l", ref, "-o", out_lig,
                         "--pose", str(pose_idx), "--engine", w_peng.value]
        return cmd, out_lig, None, None
    cpx_p = t_cpx.value.strip()
    if not cpx_p or not os.path.isfile(cpx_p):
        return None, None, None, "Complex PDB file not found: " + (cpx_p or "(blank)")
    base = user_stem or (os.path.splitext(os.path.basename(cpx_p))[0] + "_ligand_md")
    out_lig = os.path.join(odir, base + ext)
    if cb_cpx.value:
        out_cpx = os.path.join(odir, base + "_complex.pdb")
        cmd = DOCK2MD + ["prepare-complex", "-c", cpx_p, "-l", ref, "-o", out_cpx, "--write-ligand", out_lig]
        flag(cmd, "--ligand-resname", t_res.value.strip())
        return cmd, out_lig, out_cpx, None
    cmd = DOCK2MD + ["reconstruct-ligand", "-c", cpx_p, "-l", ref, "-o", out_lig]
    flag(cmd, "--ligand-resname", t_res.value.strip())
    return cmd, out_lig, None, None

out = W.Output()
b_run = W.Button(description="Reconstruct ligand", icon="wrench", button_style="success", layout=W.Layout(width="220px"))

def _on_run(_):
    out.clear_output()
    cmd, out_lig, out_cpx, err = _build_cmd()
    if err:
        with out: print("✗", err)
        return
    os.makedirs(os.path.dirname(out_lig), exist_ok=True)
    _existing = [fp for fp in (out_lig, out_cpx) if fp and os.path.isfile(fp)]
    if _existing:
        _prev = os.path.join(os.path.dirname(out_lig), "previous_runs", _time.strftime("%Y%m%d-%H%M%S"))
        os.makedirs(_prev, exist_ok=True)
        for _fp in _existing:
            shutil.move(_fp, os.path.join(_prev, os.path.basename(_fp)))
        with out: print(f"ℹ Archived {len(_existing)} existing output file(s) to {_prev}.")
    prog = Progress("Stage 4b · Ligand reconstruction")
    with out: display(prog.widget())
    prog.start("Mapping atoms, transferring pose coordinates, and optimizing hydrogens ...")
    _lines = []
    with out: rc = sh_stream(cmd, on_line=lambda l: _lines.append(l.rstrip("\n")))
    prog.finish(ok=(rc == 0))
    with out:
        if rc != 0:
            _msg, _in_sec, _outcome = [], False, ""
            for _ln in _lines:
                _lw = _ln.lstrip().lower()
                if _lw.startswith("dock2md_outcome:"):
                    _outcome = _ln.split(":", 1)[1].strip(); _in_sec = False
                elif _lw.startswith("error:"):
                    _msg.append(_ln.strip()); _in_sec = False
                elif _lw.startswith(("expected:", "found:", "suggestion:", "suggested fix:")):
                    _msg.append(_ln.strip()); _in_sec = True
                elif _in_sec and _ln.startswith((" ", "\t")) and _ln.strip():
                    _msg.append("  " + _ln.strip())
                elif _in_sec and _ln.strip():
                    _in_sec = False
            _parts = _outcome.split()
            if _parts and _parts[0] == "typed_error":
                _cls = f" ({_html.escape(_parts[1])})" if len(_parts) > 1 else ""
                _title = f"&#10007; Chemistry Gate Refusal{_cls}"
            else:
                _title = "&#10007; Reconstruction Failed (unexpected error)"
            _body = "<br>".join(_html.escape(m) for m in (_msg[-10:] if _msg else _lines[-8:]))
            display(W.HTML(
                "<div style='margin:6px 0;padding:10px 12px;border-radius:8px;background:rgba(229,83,75,.12);border:1px solid #e5534b'>"
                f"<b style='color:#c00'>{_title}</b><br>"
                + (_body or "Reconstruction failed — inspect the log above.") + "</div>"))
            return
        if not os.path.isfile(out_lig):
            print("✗ Expected reconstructed ligand was not written:", out_lig); return
        def _inspect_ligand_summary(_fpath):
            try:
                from rdkit import Chem
                from rdkit.Chem import rdMolDescriptors
                _ext = os.path.splitext(_fpath)[1].lower()
                _mol = (Chem.MolFromPDBFile(_fpath, removeHs=False, sanitize=True) if _ext == ".pdb"
                        else Chem.MolFromMolFile(_fpath, removeHs=False, sanitize=True))
                if _mol is None:
                    return None
                _nh = _mol.GetNumHeavyAtoms(); _nt = _mol.GetNumAtoms()
                return {
                    "n_heavy": _nh, "n_h": _nt - _nh, "n_tot": _nt,
                    "q": Chem.GetFormalCharge(_mol), "formula": rdMolDescriptors.CalcMolFormula(_mol),
                }
            except ImportError:
                _py = conda_python() if "conda_python" in globals() else None
                if not _py:
                    return None
                import json as _json
                _code = (
                    "import json, os, sys; from rdkit import Chem; from rdkit.Chem import rdMolDescriptors; "
                    "p = sys.argv[1]; "
                    "m = Chem.MolFromPDBFile(p, removeHs=False, sanitize=True) if os.path.splitext(p)[1].lower() == '.pdb' "
                    "else Chem.MolFromMolFile(p, removeHs=False, sanitize=True); "
                    "nh = m.GetNumHeavyAtoms() if m else None; nt = m.GetNumAtoms() if m else None; "
                    "print(json.dumps(None if m is None else {'n_heavy': nh, 'n_h': nt - nh, 'n_tot': nt, "
                    "'q': Chem.GetFormalCharge(m), 'formula': rdMolDescriptors.CalcMolFormula(m)}))"
                )
                _env = _conda_env() if "_conda_env" in globals() else dict(os.environ, MPLBACKEND="Agg")
                _r = subprocess.run([_py, "-c", _code, _fpath], capture_output=True, text=True, timeout=30, env=_env)
                if _r.returncode != 0:
                    return None
                return _json.loads(_r.stdout.strip().splitlines()[-1])

        try:
            _sum = _inspect_ligand_summary(out_lig)
            if _sum is not None:
                n_heavy = _sum["n_heavy"]
                n_h     = _sum["n_h"]
                n_tot   = _sum["n_tot"]
                q       = _sum["q"]
                formula = _sum["formula"]
                q_str   = f"{q:+d}" if q != 0 else "0"
                display(W.HTML(
                    "<div style='margin:6px 0;padding:8px 12px;border-radius:8px;background:rgba(26,158,85,.12);border:1px solid #1a9e55'>"
                    f"<b style='color:#0a7'>&#10003; Verified reconstructed ligand</b> &middot; <code>{_html.escape(formula)}</code><br>"
                    f"Heavy atoms: <b>{n_heavy}</b> &middot; Explicit H: <b>{n_h}</b> (Total: <b>{n_tot}</b>) &middot; "
                    f"Net formal charge: <b>{q_str}</b><br>"
                    "<span style='color:#888;font-size:.92em'>Check: is this the protonation state you want? Dock2MD preserves the reference ligand’s protonation state verbatim.</span></div>"))
        except Exception as exc:
            print(f"ℹ RDKit summary skipped: {exc}")
        try:
            try:
                import py3Dmol
            except ImportError:
                subprocess.run([sys.executable, "-m", "pip", "install", "-q", "py3Dmol"], capture_output=True)
                import py3Dmol
            _block = open(out_lig, encoding="utf-8", errors="replace").read()
            _pfmt  = "pdb" if out_lig.lower().endswith(".pdb") else "sdf"
            _v = py3Dmol.view(width=760, height=380)
            _v.addModel(_block, _pfmt)
            _v.setStyle({"stick": {"radius": 0.16}, "sphere": {"scale": 0.25}})
            _v.zoomTo(); _v.show()
        except Exception:
            pass
        b_dl = W.Button(description="Download reconstructed ligand", icon="download", button_style="info", layout=W.Layout(width="250px"))
        def _dl(_btn):
            try:
                from google.colab import files
                files.download(out_lig)
            except Exception as exc:
                print(f"File ready at {out_lig} (browser download unavailable here: {exc})")
        b_dl.on_click(_dl)
        display(b_dl)
        if not out_lig.lower().endswith(".pdb"):
            publish("md_reference", out_lig)
            _badge_note = "Ready to download for CGenFF / CHARMM-GUI / ACPYPE, and pre-filled into Stage 6 Reference SDF."
        else:
            _badge_note = "Saved for visual inspection only (.pdb is not passed to Stage 6 Reference SDF; choose .sdf/.mol for MD)."
        if out_cpx and os.path.isfile(out_cpx):
            publish("top_complex", out_cpx)
        display(published_badge(out_lig, note=_badge_note))

b_run.on_click(lambda b: run_with_busy_guard(b, lambda: _on_run(b)))
display(W.VBox([
    form_ready("Standalone ligand reconstruction ready (defaults to Pose 1 from docked pose files)."),
    section_header("Input"), w_src, pose_box, cpx_box,
    section_header("Reference chemistry &amp; output"), r_lref, ccd_lref, lref_note, w_fmt, pdb_warn, t_stem, t_odir,
    b_run, out,
]))
''', codet_args)

# =============================================================================
md(r"""
---
# 🏆 Stage 5 · Interactions & ranking
**Profile protein–ligand contacts with PLIP, inspect 3D interactions, and rank screened compounds across one or more criteria.**

- **Three starting points:**
  - **Docking poses from Stage 3:** rebuilds MD-ready complexes, runs PLIP, and ranks compounds.
  - **Complexes from Stage 4:** runs PLIP directly on pre-built complexes and supports **interaction-only ranking** (hydrogen bonds, important residue coverage, pocket coverage, contact similarity, and active-site requirements) without score-based metrics.
  - **Interactions CSV (re-rank):** skips reconstruction and PLIP to test ranking strategies, weights, curated profiles, and active-site rules directly on an existing `interactions.csv` + `interactions.summary.csv`.
- **Multi-criterion ranking & active-site rules:** supports `single`, `lexicographic` (with custom priority order), `rank_sum`, and `weighted_rank_sum`; `important_residue_coverage`, `binding_site_coverage`, `interaction_similarity` (known-binder pose or curated `profile_csv`), `essential_residue_satisfaction`, simple `binding_requirements` (`filter` / `penalize`), nested AND/OR `complex_requirements`, `validate-config` preflight, and an interactive 3D PLIP contact viewer.""")

codeui(r'''
#@title ▶ Stage 5 · Open form { display-mode: "form" }
import os, glob
import ipywidgets as W
from IPython.display import display

# Input source: Stage 4's complexes (PLIP + interaction-only ranking; no docking score),
# Stage 3's poses (rebuild + PLIP + ranking), or an existing interactions.csv (instant re-ranking).
_SRC_CX, _SRC_POSES, _SRC_CSV = "Complexes from Stage 4", "Docking poses from Stage 3", "Interactions CSV (re-rank)"
w_src  = W.ToggleButtons(options=[_SRC_CX, _SRC_POSES, _SRC_CSV],
                         value=_SRC_POSES if WORKFLOW_STATE.get("poses") or not WORKFLOW_STATE.get("complexes") else _SRC_CX,
                         style={"button_width": "205px"})
src_note = W.HTML()
r_cx,   t_cx   = file_row("Complexes folder", OUT_DIR + "/complexes", "complexes", dest_dir=OUT_DIR + "/complexes")
t_cx_resname   = W.Text(value="", description="Ligand resname", placeholder="Auto-detect (leave blank unless cofactors/ions are ambiguous)",
                        style=STY, layout=TW())
cx_box = W.VBox([r_cx, t_cx_resname])

r_in_icsv, t_in_icsv = file_row("Interactions CSV", OUT_DIR + "/interactions.csv", "interactions", dest_dir=OUT_DIR)
csv_rec_note = W.HTML("<span style='color:#888'>Needs companion <code>interactions.summary.csv</code> in the same folder. "
                      "Supply a receptor PDB below if you use residue rules/metrics or a known-binder reference pose.</span>")
csv_in_box = W.VBox([r_in_icsv, csv_rec_note])

r_rec,  t_rec  = file_row("Receptor (.pdb/.pdbqt)", RECEPTOR_DIR + "/receptor.pdb", "receptor", dest_dir=RECEPTOR_DIR)
r_dock, t_dock = file_row("Docking poses", POSES_DIR, "poses", dest_dir=DOCKING_DIR)
w_eng  = W.Dropdown(options=__ENGINES_READ__, value="vina", description="Docked with", style=STY)
gsc_w, gsc_val = gnina_score_selector(w_eng)
pose_w, pose_val = pose_selector()
# Score pre-selection BEFORE PLIP (--top-n / --top-percent / --score-cutoff are mutually
# exclusive): analyze only the best candidates of a large library.
_SEL = {"none — analyze everything": None, "top N": "--top-n",
        "top %": "--top-percent", "score cutoff": "--score-cutoff"}
w_sel  = W.Dropdown(options=list(_SEL), value="none — analyze everything", description="Pre-select", style=STY, layout=W.Layout(width="370px", max_width="100%"))
t_selv = W.FloatText(value=10, description="Value", style=STY, layout=NW())
w_unit = W.Dropdown(options=["compound", "pose"], value="compound", description="Select per", style=STY)
sel_note = W.HTML("<span style='color:#888'>Keeps only the best candidates by docking score before the "
                  "interaction analysis. Score cutoff is in the engine's own units and direction "
                  "(e.g. −7 kcal/mol for Vina). Per <b>compound</b> judges each compound by its best pose; per <b>pose</b> judges every pose on its own.</span>")
sel_box = W.VBox([W.HBox([t_selv, w_unit]), sel_note])
w_sel.observe(lambda *_: wshow(sel_box, _SEL[w_sel.value] is not None), names="value")
wshow(sel_box, False)
w_het = W.Checkbox(value=False, indent=False, layout=W.Layout(width="560px", max_width="100%"),
                   description="Keep waters / metal ions / cofactors (HETATM) in the receptor")
het_note = W.HTML("<span style='color:#888'>Needed for PLIP to report <b>water bridges</b> and <b>metal "
                  "complexes</b>: without it those atoms are discarded, so such contacts cannot appear.</span>")
w_val_cx = W.Checkbox(value=True, indent=False, layout=W.Layout(width="560px", max_width="100%"),
                      description="Validate reconstructed complex geometry (recommended)")
r_scores, t_scores = file_row("Score manifest CSV (optional)", "", None, dest_dir=DOCKING_DIR)
scores_note = W.HTML("<span style='color:#888'>Optional precomputed <code>scores_input</code> CSV "
                     "(<code>identifier,docking_file,pose,score_value</code>) to override on-disk score parsing.</span>")
_build_acc = W.Accordion(children=[W.VBox([w_val_cx, r_scores, scores_note])])
_build_acc.set_title(0, "Complex build & score manifest options (optional)")
_build_acc.selected_index = None

r_ref, t_ref = file_row("Reference ligand(s) (optional)", "", "reference_ligand", dest_dir=LIGAND_DIR)
ccd_ref = ccd_row(t_ref, "Or RCSB code (1 ligand)")
ref_note = W.HTML()
# Poses from these engines carry no bond orders, so Dock2MD needs each compound's 3D structure from somewhere.
_NEEDS_REF = ("vina", "smina", "gnina", "autodock4")
def _need_reference():
    """True when these poses need a reference and none is given or found beside them."""
    return (w_eng.value in _NEEDS_REF and not t_ref.value.strip() and not ligands_beside(t_dock.value))
def _ref_sync(*_):
    _g = "<span style='color:#888'>"
    if t_ref.value.strip():
        ref_note.value = _g + "Using your reference ligand(s): a file for one compound, or a folder with one <code>&lt;ID&gt;.sdf</code> per compound (named like the pose files).</span>"
    elif w_eng.value not in _NEEDS_REF:
        ref_note.value = _g + "<b>Not needed</b> for this engine: its poses carry their own chemistry.</span>"
    elif ligands_beside(t_dock.value):
        ref_note.value = _g + "<b>Optional, leave blank.</b> Using the ligand structures found with the poses (<code>%s</code>)." % ligands_beside(t_dock.value) + "</span>"
    else:
        ref_note.value = ("<span style='color:#c60'><b>Needed for these poses</b> (Vina, Smina, GNINA and AutoDock4 poses carry no bond orders, and no "
                          "<code>ligands/</code> folder was found next to them): upload a folder with one <code>&lt;ID&gt;.sdf</code> per compound, "
                          "named like the pose files (or one .sdf/.mol2 for a single compound), or fetch one compound's ideal SDF by its RCSB code.</span>")
for _w in (t_ref, t_dock, w_eng): _w.observe(_ref_sync, names="value")
_ref_sync()
# Retention: interaction analysis is TRANSIENT by default -- reconstructed complexes and
# raw PLIP output are made in scratch space and discarded once interactions.csv is written.
keepc_w, keepc_dir = keep_toggle("Keep reconstructed complexes (PDB)", OUT_DIR + "/complexes")
keepp_w, keepp_dir = keep_toggle("Keep raw PLIP output (per-pose reports)", OUT_DIR + "/plip_output")
retain_note = W.HTML("<span style='color:#888'>By default only "
                     "<code>interactions.csv</code> is kept. Tick <b>Keep reconstructed complexes</b> to enable the interactive 3D PLIP viewer and carry hits into Stage 6 MD.</span>")

# Ranking criteria & strategies (builds canonical `ranking:` + optional requirements YAML)
_STRATS = ["single", "lexicographic", "rank_sum", "weighted_rank_sum"]
_ITYPES = ["hydrogen_bond", "hydrophobic", "salt_bridge", "pi_stacking", "pi_cation", "halogen_bond", "water_bridge", "metal_complex"]
_GREY = "<span style='color:#888'>%s</span>"
w_rank = W.Dropdown(options=_STRATS, value="single", description="Ranking", style=STY, layout=MW())
w_prim = W.Dropdown(options=["docking_score", "docking_score_per_heavy_atom"], value="docking_score",
                    description="Primary metric", style=STY, layout=MW())
b_pre_only = W.Button(description="Affinity only", layout=W.Layout(width="130px"), tooltip="Single-metric docking score")
b_pre_hb   = W.Button(description="Affinity + H-bonds", layout=W.Layout(width="160px"), tooltip="Weighted 60/40 docking score + H-bonds")
b_pre_full = W.Button(description="Pocket + Profile", layout=W.Layout(width="150px"), tooltip="Multi-metric pocket coverage + curated profile + penalize")
presets_row = W.HBox([W.HTML("<span style='color:#888;margin-right:6px;line-height:28px'>Quick presets:</span>"),
                      b_pre_only, b_pre_hb, b_pre_full])
t_lex  = W.Text(value="", description="Priority order", placeholder="Optional: comma-separated metric names (blank = form order)",
                style=STY, layout=TW())
lex_note = W.HTML(_GREY % "For <code>lexicographic</code>, list ticked metric names in priority order (e.g. <code>important_residue_coverage, docking_score</code>), or leave blank to use the order shown below.")
lex_box = W.VBox([t_lex, lex_note])
rank_note = W.HTML()
_WTS = []            # every weight box: shown only for weighted_rank_sum
def _weight(v=1.0, desc="weight", width="150px"):
    w = W.FloatText(value=v, description=desc, style={"description_width": "50px"}, layout=W.Layout(width=width)); _WTS.append(w); return w
_MROWS = {}          # metric -> (checkbox, weight)
def _mrow(key, label, on=False):
    cb = W.Checkbox(value=on, description=label, indent=False, layout=W.Layout(width="430px"))
    _MROWS[key] = (cb, _weight()); return W.HBox([cb, _MROWS[key][1]])
row_score = _mrow("docking_score", "by docking score", True)
row_eff   = _mrow("docking_score_per_heavy_atom", "by size-normalized score (score per heavy atom)")
row_hb    = _mrow("hydrogen_bonds", "by hydrogen-bond count (from PLIP)")
# GNINA-only metrics (the package refuses them for any other engine) -- shown for gnina.
gnina_box = W.VBox([_mrow("cnn_score", "by CNN score"), _mrow("cnn_affinity", "by CNN affinity"), _mrow("minimized_affinity", "by minimized affinity")])
def _eng_rank_sync(*_):
    is_g = w_eng.value == "gnina"
    wshow(gnina_box, is_g and w_src.value != _SRC_CX)
    opts = ["docking_score", "docking_score_per_heavy_atom"] + (["cnn_score", "cnn_affinity", "minimized_affinity"] if is_g else [])
    cur = w_prim.value if w_prim.value in opts else "docking_score"
    w_prim.options = opts
    w_prim.value = cur
w_eng.observe(_eng_rank_sync, names="value")
_eng_rank_sync()

# --- what you know about the target: residues, pocket, known binder / curated profile ---
cb_imp = W.Checkbox(value=False, indent=False, layout=W.Layout(width="430px"), description="by important residues I expect contacts with")
wt_imp = _weight()
imp_rows = []        # (residue text, interaction, weight, row)
imp_box = W.VBox([])
def _imp_refresh(): imp_box.children = [e[3] for e in imp_rows]
def _imp_add(*_):
    t = W.Text(placeholder="A:GLU166", description="Residue", style={"description_width": "60px"}, layout=W.Layout(width="230px"))
    d = W.Dropdown(options=["any contact"] + _ITYPES, value="any contact", layout=W.Layout(width="170px"))
    w = W.FloatText(value=1.0, description="weight", style={"description_width": "50px"}, layout=W.Layout(width="140px"))
    rm = W.Button(icon="trash", tooltip="Remove this residue", layout=W.Layout(width="40px"))
    entry = (t, d, w, W.HBox([t, d, w, rm]))
    def _rm(_): imp_rows.remove(entry); _imp_refresh()
    rm.on_click(_rm); imp_rows.append(entry); _imp_refresh()
b_imp_add = W.Button(description="Add residue", icon="plus", layout=W.Layout(width="150px"))
b_imp_add.on_click(_imp_add); _imp_add(); _imp_add()
cb_geo_imp = W.Checkbox(value=False, indent=False, layout=W.Layout(width="560px", max_width="100%"),
                        description="Also grade each contact by its distance (a good geometry scores higher)")
imp_note = W.HTML(_GREY % "Residue as <code>A:GLU166</code> (chain:name+number) or <code>A:166</code>. The interaction narrows a residue to one kind of contact. "
                  "The per-residue weight is its importance inside this criterion (2 counts a residue double). The score is the weighted fraction of your residues that the pose contacts.")
imp_body = W.VBox([imp_box, b_imp_add, cb_geo_imp, imp_note])

cb_pocket = W.Checkbox(value=False, indent=False, layout=W.Layout(width="430px"), description="by pocket coverage (residues lining the pocket)")
wt_pocket = _weight()
t_pocket = W.Text(value="", description="Pocket residues", placeholder="A:HIS41 A:CYS145 A:GLU166", style=STY, layout=TW())
pocket_body = W.VBox([t_pocket, W.HTML(_GREY % "Space or comma separated. The score is the fraction of these residues the pose engages; every residue counts the same.")])

cb_sim = W.Checkbox(value=False, indent=False, layout=W.Layout(width="430px"), description="by interaction similarity (known binder or curated profile)")
wt_sim = _weight()
w_sim_src = W.ToggleButtons(options=[("Known binder pose", "pose"), ("Curated profile CSV", "profile_csv")],
                            value="pose", style={"button_width": "190px"})
r_bind, t_bind = file_row("Known binder pose", "", None, dest_dir=LIGAND_DIR)
r_bchem, t_bchem = file_row("Binder chemistry (optional)", "", None, dest_dir=LIGAND_DIR)
cb_geo_sim = W.Checkbox(value=False, indent=False, layout=W.Layout(width="560px", max_width="100%"),
                        description="Also grade shared contacts by how close their distances are to the binder's")
sim_pose_box = W.VBox([r_bind, r_bchem, cb_geo_sim, W.HTML(_GREY % "The binder's pose (a co-crystal complex PDB is fine) is analyzed against the receptor like every candidate and used as supplied: "
                      "align it to your receptor first. Binder chemistry is only needed when the pose is .pdb/.pdbqt and its bond orders matter.")])
r_prof, t_prof = file_row("Profile CSV file (optional)", "", None, dest_dir=CONFIG_DIR)
t_prof_txt = W.Textarea(
    value="chain,residue,interaction_type,distance,angle,comment\nA,PHE295,hydrogen_bond,<=3.8,,Backbone NH anchor\nA,TRP86,pi_stacking,<=5.5,,Aromatic stacking\n",
    description="Inline CSV", style=STY, layout=W.Layout(width="540px", max_width="100%", height="95px"))
sim_prof_box = W.VBox([r_prof, t_prof_txt, W.HTML(_GREY % "Curated <code>profile_csv</code> declares required contacts and optional distance/angle acceptance bands. "
                      "Geometry grading stays off (refused for curated profiles). Leave file path blank to use the inline CSV above.")])
def _sim_src_sync(*_):
    is_pose = w_sim_src.value == "pose"
    wshow(sim_pose_box, is_pose); wshow(sim_prof_box, not is_pose)
    if not is_pose: cb_geo_sim.value = False
w_sim_src.observe(_sim_src_sync, names="value"); _sim_src_sync()
sim_body = W.VBox([w_sim_src, sim_pose_box, sim_prof_box])

for _cb, _body in ((cb_imp, imp_body), (cb_pocket, pocket_body), (cb_sim, sim_body)):
    _cb.observe(lambda *_, _c=_cb, _b=_body: wshow(_b, _c.value), names="value"); wshow(_body, False)

# --- Active-site requirements (mutually exclusive: binding_requirements vs complex_requirements) ---
cb_breq = W.Checkbox(value=False, indent=False, layout=W.Layout(width="460px"),
                     description="Require essential contacts (binding_requirements)")
w_bmode = W.Dropdown(options=[("filter — exclude poses missing required contacts", "filter"),
                              ("penalize — keep all compounds and unlock essential_residue_satisfaction", "penalize")],
                     value="filter", description="Requirement mode", style=STY, layout=TW())
t_bres  = W.Textarea(value="", placeholder="One per line, e.g.:\nA:GLU166 hydrogen_bond\nA:HIS41",
                     description="Essential contacts", style=STY, layout=W.Layout(width="470px", height="72px"))
row_ess = _mrow("essential_residue_satisfaction", "rank by essential_residue_satisfaction (penalize mode)")
breq_body = W.VBox([w_bmode, t_bres, row_ess,
                    W.HTML(_GREY % "One residue per line: <code>CHAIN:RES [interaction_type]</code> (omit interaction type to allow any PLIP contact). Requires a receptor PDB.")])
def _bmode_sync(*_):
    wshow(row_ess, cb_breq.value and w_bmode.value == "penalize")
    if not (cb_breq.value and w_bmode.value == "penalize"):
        _MROWS["essential_residue_satisfaction"][0].value = False
w_bmode.observe(_bmode_sync, names="value")

cb_creq = W.Checkbox(value=False, indent=False, layout=W.Layout(width="490px"),
                     description="Require AND/OR active-site rules (complex_requirements)")
creq_clauses = []    # ("single", t, d, row) or ("any_of", [(t, d, opt_row), ...], opts_box, group_box)
creq_box = W.VBox([])
def _creq_refresh(): creq_box.children = [c[-1] for c in creq_clauses]
def _creq_add_single(*_):
    t = W.Text(placeholder="A:TYR341", description="Must contact", style={"description_width": "90px"}, layout=W.Layout(width="250px"))
    d = W.Dropdown(options=["any contact"] + _ITYPES, value="any contact", layout=W.Layout(width="170px"))
    rm = W.Button(icon="trash", tooltip="Remove clause", layout=W.Layout(width="40px"))
    row = W.HBox([t, d, rm])
    entry = ("single", t, d, row)
    def _rm(_): creq_clauses.remove(entry); _creq_refresh()
    rm.on_click(_rm); creq_clauses.append(entry); _creq_refresh()
def _creq_add_anyof(*_):
    opts = []
    opts_box = W.VBox([])
    def _refresh_opts(): opts_box.children = [o[2] for o in opts]
    def _add_opt(*_):
        t = W.Text(placeholder="A:PHE295", description="OR", style={"description_width": "35px"}, layout=W.Layout(width="205px"))
        d = W.Dropdown(options=["any contact"] + _ITYPES, value="hydrogen_bond", layout=W.Layout(width="170px"))
        rm = W.Button(icon="trash", tooltip="Remove OR option", layout=W.Layout(width="40px"))
        orow = W.HBox([t, d, rm])
        oent = (t, d, orow)
        def _rmo(_):
            if len(opts) > 1: opts.remove(oent); _refresh_opts()
        rm.on_click(_rmo); opts.append(oent); _refresh_opts()
    b_o = W.Button(description="Add OR option", icon="plus", layout=W.Layout(width="140px"))
    b_o.on_click(_add_opt)
    rm_g = W.Button(description="Remove OR group", icon="trash", layout=W.Layout(width="155px"))
    hdr = W.HBox([W.HTML("<b>any_of</b> <span style='color:#888'>(match at least one)</span>"), rm_g])
    gbox = W.VBox([hdr, opts_box, b_o], layout=W.Layout(border="1px solid rgba(125,133,145,.35)", padding="6px", margin="4px 0"))
    entry = ("any_of", opts, opts_box, gbox)
    def _rmg(_): creq_clauses.remove(entry); _creq_refresh()
    rm_g.on_click(_rmg); _add_opt(); _add_opt(); creq_clauses.append(entry); _creq_refresh()
b_creq_single = W.Button(description="Add required contact", icon="plus", layout=W.Layout(width="180px"))
b_creq_anyof  = W.Button(description="Add any_of (OR) group", icon="plus", layout=W.Layout(width="190px"))
b_creq_single.on_click(_creq_add_single); b_creq_anyof.on_click(_creq_add_anyof)
_creq_add_single(); _creq_add_anyof()
creq_body = W.VBox([
    W.HTML(_GREY % "Every clause below must hold (<code>mandatory.all_of</code>). Use <code>any_of</code> groups for alternative pocket contacts. Mutually exclusive with simple <code>binding_requirements</code>."),
    creq_box, W.HBox([b_creq_single, b_creq_anyof]),
])

def _req_mutex_b(*_):
    if cb_breq.value and cb_creq.value: cb_creq.value = False
    wshow(breq_body, cb_breq.value); _bmode_sync()
def _req_mutex_c(*_):
    if cb_creq.value and cb_breq.value: cb_breq.value = False
    wshow(creq_body, cb_creq.value); _bmode_sync()
cb_breq.observe(_req_mutex_b, names="value"); wshow(breq_body, False)
cb_creq.observe(_req_mutex_c, names="value"); wshow(creq_body, False)
_bmode_sync()

def _rank_sync(*_):
    weighted = w_rank.value == "weighted_rank_sum"
    for _w in _WTS: wshow(_w, weighted)
    wshow(lex_box, w_rank.value == "lexicographic")
    rank_note.value = _GREY % {
        "single": "Ranks by exactly 1 ticked criterion.",
        "lexicographic": "Sorts by the first criterion and breaks exact ties with the next (needs ≥ 2 criteria).",
        "rank_sum": "Averages each compound's rank equally across ≥ 2 ticked criteria.",
        "weighted_rank_sum": "Averages ranks across ≥ 2 ticked criteria weighted by the numbers beside them (ratios only matter)."}[w_rank.value]
w_rank.observe(_rank_sync, names="value"); _rank_sync()

def _apply_preset(kind):
    cx = (w_src.value == _SRC_CX)
    for _k, (_cb, _wt) in _MROWS.items():
        _cb.value = False
    cb_imp.value = False; cb_pocket.value = False; cb_sim.value = False
    cb_breq.value = False; cb_creq.value = False
    w_prim.value = "docking_score"; t_lex.value = ""
    if kind == "affinity_only":
        w_rank.value = "single"
        if cx:
            _MROWS["hydrogen_bonds"][0].value = True; _MROWS["hydrogen_bonds"][1].value = 1.0
        else:
            _MROWS["docking_score"][0].value = True; _MROWS["docking_score"][1].value = 1.0
    elif kind == "affinity_hbonds":
        if cx:
            w_rank.value = "single"
            _MROWS["hydrogen_bonds"][0].value = True; _MROWS["hydrogen_bonds"][1].value = 1.0
        else:
            w_rank.value = "weighted_rank_sum"
            _MROWS["docking_score"][0].value = True; _MROWS["docking_score"][1].value = 0.6
            _MROWS["hydrogen_bonds"][0].value = True; _MROWS["hydrogen_bonds"][1].value = 0.4
    elif kind == "pocket_profile":
        w_rank.value = "weighted_rank_sum"
        if not cx:
            _MROWS["docking_score"][0].value = True; _MROWS["docking_score"][1].value = 0.25
            _MROWS["docking_score_per_heavy_atom"][0].value = True; _MROWS["docking_score_per_heavy_atom"][1].value = 0.10
        cb_imp.value = True; wt_imp.value = 0.20; cb_geo_imp.value = True
        if imp_rows and not imp_rows[0][0].value.strip():
            imp_rows[0][0].value = "A:PHE295"; imp_rows[0][1].value = "hydrogen_bond"; imp_rows[0][2].value = 2.0
        if len(imp_rows) > 1 and not imp_rows[1][0].value.strip():
            imp_rows[1][0].value = "A:TRP86"; imp_rows[1][1].value = "pi_stacking"; imp_rows[1][2].value = 1.0
        cb_pocket.value = True; wt_pocket.value = 0.15
        if not t_pocket.value.strip():
            t_pocket.value = "A:TYR72, A:TRP86, A:TYR124, A:TRP286, A:PHE295, A:TYR337, A:TYR341"
        cb_sim.value = True; wt_sim.value = 0.15; w_sim_src.value = "profile_csv"
        cb_breq.value = True; w_bmode.value = "penalize"
        if not t_bres.value.strip():
            t_bres.value = "A:PHE295 hydrogen_bond\nA:TRP86 pi_stacking"
        _MROWS["essential_residue_satisfaction"][0].value = True; _MROWS["essential_residue_satisfaction"][1].value = 0.15
        _target_acc.selected_index = 0
b_pre_only.on_click(lambda *_: _apply_preset("affinity_only"))
b_pre_hb.on_click(lambda *_: _apply_preset("affinity_hbonds"))
b_pre_full.on_click(lambda *_: _apply_preset("pocket_profile"))

cb_pose_rank = W.Checkbox(value=False, indent=False, layout=W.Layout(width="560px", max_width="100%"),
                          description="Also write a pose-level ranking (pose_level_ranking.csv)")
t_icsv = W.Text(value=OUT_DIR + "/interactions.csv", description="Interactions CSV", style=STY, layout=TW())
t_rcsv = W.Text(value=OUT_DIR + "/final_ranking.csv", description="Ranking CSV", style=STY, layout=TW())

def _build_ranking():
    """Build `ranking:` (+ optional `binding_requirements:` or `complex_requirements:`) -> ((ranking, req_key, req_val), None) or (None, why)."""
    import re as _re
    weighted = w_rank.value == "weighted_rank_sum"
    metrics = {}
    def add(name, wt, **body):
        wv = float(wt.value)
        if weighted and wv <= 0:
            raise ValueError(f"Weight for '{name}' must be > 0 (got {wv}).")
        metrics[name] = ({"weight": wv} if weighted else {}) | body
    cx = (w_src.value == _SRC_CX)
    _keys = ["hydrogen_bonds"] if cx else (
        ["docking_score", "docking_score_per_heavy_atom", "hydrogen_bonds"] + (
            ["cnn_score", "cnn_affinity", "minimized_affinity"] if w_eng.value == "gnina" else []
        )
    )
    picked = [k for k in _keys if _MROWS[k][0].value]
    try:
        for k in picked: add(k, _MROWS[k][1])
        if cb_imp.value:
            res = []
            for t, d, w, _row in imp_rows:
                if not t.value.strip(): continue
                rw = float(w.value)
                if rw <= 0: return None, "Per-residue weight must be > 0."
                e = {"residue": t.value.strip()}
                if d.value != "any contact": e["interaction"] = d.value
                if rw != 1.0: e["weight"] = rw
                res.append(e)
            if not res: return None, "'By important residues' is ticked but no residue is filled in. Type one (e.g. A:GLU166), or untick it."
            add("important_residue_coverage", wt_imp, residues=res, **({"geometry": {"enabled": True}} if cb_geo_imp.value else {}))
        if cb_pocket.value:
            pocket = [r for r in _re.split(r"[,\s]+", t_pocket.value.strip()) if r]
            if not pocket: return None, "'By pocket coverage' is ticked but no pocket residue is given. Type them (e.g. A:HIS41 A:CYS145), or untick it."
            add("binding_site_coverage", wt_pocket, residues=pocket)
        if cb_sim.value:
            if w_sim_src.value == "profile_csv":
                pf = t_prof.value.strip()
                if pf:
                    if not os.path.isfile(pf):
                        return None, "Curated profile CSV file not found: " + pf
                    prof_path = pf
                else:
                    if not t_prof_txt.value.strip():
                        return None, "'Curated profile CSV' is selected, but no CSV file or inline rows were provided."
                    os.makedirs(CONFIG_DIR, exist_ok=True)
                    prof_path = CONFIG_DIR + "/interaction_profile.csv"
                    with open(prof_path, "w", encoding="utf-8") as _pf:
                        _pf.write(t_prof_txt.value.strip() + "\n")
                add("interaction_similarity", wt_sim, reference_compound={"profile_csv": prof_path}, geometry={"enabled": False})
            else:
                if not os.path.isfile(t_bind.value.strip()): return None, "'By similarity to a known binder' needs the binder's pose file: upload it on the 'Known binder pose' row, or switch to Curated profile CSV."
                ref = {"pose": t_bind.value.strip()}
                if t_bchem.value.strip():
                    if not os.path.isfile(t_bchem.value.strip()): return None, "Binder chemistry file not found: " + t_bchem.value
                    ref["ligand_reference"] = t_bchem.value.strip()
                add("interaction_similarity", wt_sim, reference_compound=ref, **({"geometry": {"enabled": True}} if cb_geo_sim.value else {}))
        if _MROWS["essential_residue_satisfaction"][0].value:
            if not (cb_breq.value and w_bmode.value == "penalize"):
                return None, "'essential_residue_satisfaction' requires binding_requirements in 'penalize' mode."
            add("essential_residue_satisfaction", _MROWS["essential_residue_satisfaction"][1])
    except ValueError as exc:
        return None, str(exc)

    if not metrics:
        return None, "Tick at least one ranking criterion."
    if w_rank.value == "single" and len(metrics) != 1:
        return None, (f"Ranking strategy 'single' requires exactly 1 metric (you ticked {len(metrics)}: "
                      f"{', '.join(metrics)}). Untick extras or choose 'lexicographic' / 'rank_sum' / 'weighted_rank_sum'.")
    if w_rank.value in ("lexicographic", "rank_sum", "weighted_rank_sum") and len(metrics) < 2:
        return None, (f"Ranking strategy '{w_rank.value}' requires at least 2 metrics (you ticked {len(metrics)}). "
                      "Tick another criterion or switch Ranking to 'single'.")

    if w_rank.value == "lexicographic" and t_lex.value.strip():
        order = [tok.strip() for tok in _re.split(r"[,\s]+", t_lex.value.strip()) if tok.strip()]
        unknown = [tok for tok in order if tok not in metrics]
        if unknown:
            return None, f"Priority order names unticked/unknown metric(s): {', '.join(unknown)}. Ticked: {', '.join(metrics)}."
        ordered = {k: metrics[k] for k in order}
        for k, v in metrics.items():
            if k not in ordered: ordered[k] = v
        metrics = ordered

    if cb_breq.value and cb_creq.value:
        return None, "'binding_requirements' and 'complex_requirements' are mutually exclusive — enable at most one."

    req_key, req_val = None, None
    if cb_breq.value:
        erows = []
        for raw in t_bres.value.splitlines():
            toks = [t for t in _re.split(r"[\s,]+", raw.strip()) if t]
            if not toks: continue
            if len(toks) > 2:
                return None, f"Essential contact line '{raw.strip()}' has too many fields (use 'CHAIN:RES' or 'CHAIN:RES interaction')."
            item = {"residue": toks[0]}
            if len(toks) == 2:
                if toks[1] not in _ITYPES:
                    return None, f"Unknown interaction '{toks[1]}' on '{raw.strip()}'. Expected one of: {', '.join(_ITYPES)}."
                item["interaction"] = toks[1]
            erows.append(item)
        if not erows:
            return None, "'Require essential contacts' is ticked, but no residues were entered."
        req_key, req_val = "binding_requirements", {"enabled": True, "mode": w_bmode.value, "essential_residues": erows}
    elif cb_creq.value:
        all_of = []
        for c in creq_clauses:
            if c[0] == "single":
                rv = c[1].value.strip()
                if not rv: continue
                item = {"residue": rv}
                if c[2].value != "any contact": item["interaction"] = c[2].value
                all_of.append(item)
            else:
                any_opts = []
                for ot, od, _orow in c[1]:
                    rv = ot.value.strip()
                    if not rv: continue
                    oitem = {"residue": rv}
                    if od.value != "any contact": oitem["interaction"] = od.value
                    any_opts.append(oitem)
                if any_opts:
                    all_of.append({"any_of": any_opts})
        if not all_of:
            return None, "'Require AND/OR active-site rules' is ticked, but no residues were entered."
        req_key, req_val = "complex_requirements", {"enabled": True, "mandatory": {"all_of": all_of}}

    if cx:
        return ({"strategy": w_rank.value, "metrics": metrics}, req_key, req_val), None
    prim = w_prim.value or "docking_score"
    return ({"strategy": w_rank.value, "primary_metric": prim, "metrics": metrics}, req_key, req_val), None

def _write_ranking():
    import yaml
    built, why = _build_ranking()
    if why: return None, None, why
    cfg, req_key, req_val = built
    os.makedirs(CONFIG_DIR, exist_ok=True)
    p = CONFIG_DIR + "/ranking.yaml"
    doc = {"ranking": cfg}
    if req_key and req_val: doc[req_key] = req_val
    with open(p, "w") as f: yaml.safe_dump(doc, f, sort_keys=False)
    return doc, p, None

def _write_workflow_yaml():
    """Write a complete workflow_existing_docking.yaml for `dock2md validate-config --kind interactions`."""
    import yaml
    os.makedirs(CONFIG_DIR, exist_ok=True)
    p = CONFIG_DIR + "/workflow_existing_docking.yaml"
    doc = {}
    built, why = _build_ranking()
    if why: return None, None, why
    cfg, req_key, req_val = built
    if w_src.value == _SRC_CX:
        cblk = {"enabled": True, "path": t_cx.value}
        if t_cx_resname.value.strip():
            cblk["ligand_resname"] = t_cx_resname.value.strip()
        doc["complexes"] = cblk
        if t_rec.value.strip() and os.path.exists(t_rec.value.strip()):
            doc["receptor"] = t_rec.value.strip()
    elif w_src.value == _SRC_CSV:
        if t_rec.value.strip() and os.path.exists(t_rec.value.strip()):
            doc["receptor"] = t_rec.value.strip()
        doc["interactions_csv"] = {"enabled": True, "path": t_in_icsv.value}
    else:
        dblk = {"enabled": True, "receptor": t_rec.value, "path": t_dock.value}
        _rf = t_ref.value.strip()
        if _rf:
            dblk["ligand_dir" if os.path.isdir(_rf) else "ligand"] = _rf
        doc["docking"] = dblk
        doc["engine"] = w_eng.value
        if w_eng.value == "gnina" and gsc_val():
            doc["gnina_score"] = gsc_val()
        doc["pose"] = pose_val()
        if t_scores.value.strip():
            doc["scores_input"] = t_scores.value.strip()
        doc["complex_generation"] = {"include_hetatm": bool(w_het.value), "validate": bool(w_val_cx.value)}
        if _SEL[w_sel.value]:
            skey = {"top N": "top_n", "top %": "top_percent", "score cutoff": "score_threshold"}[w_sel.value]
            val = int(t_selv.value) if skey == "top_n" else float(t_selv.value)
            inner = {"enabled": True, ("threshold" if skey == "score_threshold" else "value"): val}
            doc["selection"] = {"enabled": True, skey: inner, "unit": w_unit.value}
    if req_key and req_val:
        doc[req_key] = req_val
    doc["ranking"] = {"enabled": True, **cfg}
    out_blk = {"interactions_csv": t_icsv.value, "final_ranking_csv": t_rcsv.value}
    if w_src.value == _SRC_POSES and keepc_dir():
        out_blk["keep_complexes"] = keepc_dir()
    if keepp_dir():
        out_blk["keep_plip_output"] = keepp_dir()
    doc["output"] = out_blk
    with open(p, "w") as f: yaml.safe_dump(doc, f, sort_keys=False)
    return doc, p, None

def _n_compounds(summary_csv):
    import csv as _csv
    if not os.path.exists(summary_csv): return 0
    with open(summary_csv, newline="") as fh:
        return sum(1 for r in _csv.DictReader(fh) if r.get("status") in ("ok", "zero_interactions"))

def _show_table(path, title, n=15, cols=None):
    try:
        import pandas as pd
        df = pd.read_csv(path)
        print("%s: %s  (%d rows; first %d shown)" % (title, path, len(df), min(n, len(df))))
        view = df[[c for c in cols if c in df.columns]] if cols else df
        view = view.dropna(axis=1, how="all")
        display(view.head(n).style.hide(axis="index").format(precision=3))
        return df
    except Exception:
        print(open(path).read()[:3000]); return None

def _show_interactions(path, n=20):
    """One line per compound/pose: score, interaction counts by type, residues."""
    try:
        import pandas as pd
        df = pd.read_csv(path)
    except Exception:
        return _show_table(path, "Interactions", n)
    print("Interactions: %s  (%d rows)" % (path, len(df)))
    if df.empty:
        print("  (no interactions found)"); return df
    for i, ((cid, pose), g) in enumerate(df.groupby(["identifier", "pose"], sort=False)):
        if i == n:
            print("  … %d more compound/pose groups in the CSV" % (df.groupby(["identifier", "pose"]).ngroups - n)); break
        counts = g["interaction_type"].value_counts()
        res = g.groupby(["protein_chain", "protein_resname", "protein_resnum"], sort=False)["interaction_type"] \
               .apply(lambda t: "/".join(sorted(set(t))))
        sn, sv = g["score_name"].iloc[0], g["score_value"].iloc[0]
        sc = "" if pd.isna(sn) or pd.isna(sv) else ", %s %s" % (sn, sv)
        print("  %s (pose %s%s): %s" % (cid, pose, sc, ", ".join("%s ×%d" % (k, v) for k, v in counts.items())))
        print("     residues: " + ", ".join("%s:%s%s (%s)" % (c, rn, int(ri), t) for (c, rn, ri), t in res.items()))
    return df

_PLIP_PAL = {
    "hydrogen_bond": ("H-Bond", "#1D5FD6"),
    "hydrophobic":   ("Hydrophobic", "#B87414"),
    "pi_stacking":   ("π-Stacking", "#1E824C"),
    "pi_cation":     ("π-Cation", "#7C3AED"),
    "salt_bridge":   ("Salt Bridge", "#C83E2B"),
    "halogen_bond":  ("Halogen", "#008080"),
    "water_bridge":  ("Water Bridge", "#0284C7"),
    "metal_complex": ("Metal", "#4F46E5"),
}

def _show_plip_3d(icsv_path, complexes_dir=None):
    """Render an interactive publication-style py3Dmol viewer for retained complexes + PLIP 3D coordinates."""
    import csv as _csv, math as _math, re as _re, subprocess, sys
    coords_path = icsv_path[:-4] + ".coordinates.csv" if icsv_path.endswith(".csv") else icsv_path + ".coordinates.csv"
    cdir = complexes_dir or WORKFLOW_STATE.get("complexes")
    if not (cdir and os.path.isdir(cdir)):
        return
    pdbs = sorted(glob.glob(os.path.join(cdir, "*.pdb")))
    if not pdbs:
        return
    coords = []
    if os.path.isfile(coords_path):
        with open(coords_path, newline="", encoding="utf-8", errors="replace") as fh:
            coords = list(_csv.DictReader(fh))
    try:
        import py3Dmol
    except ImportError:
        subprocess.run([sys.executable, "-m", "pip", "install", "-q", "py3Dmol"], capture_output=True)
        try:
            import py3Dmol
        except ImportError:
            print("ℹ Install py3Dmol to view interactive 3D PLIP contacts."); return

    pdb_map = {os.path.splitext(os.path.basename(p))[0]: p for p in pdbs[:40]}
    w_pick = W.Dropdown(options=list(pdb_map.keys()), value=next(iter(pdb_map)), description="3D Complex", style=STY, layout=MW())
    w_lbl  = W.Checkbox(value=True, indent=False, description="Labels", layout=W.Layout(width="85px"))
    w_dst  = W.Checkbox(value=True, indent=False, description="Dist (Å)", layout=W.Layout(width="95px"))
    w_rib  = W.Checkbox(value=True, indent=False, description="Ribbon", layout=W.Layout(width="90px"))
    w_dark = W.Checkbox(value=False, indent=False, description="Dark bg", layout=W.Layout(width="95px"))
    v_out  = W.Output()

    def _add_dashes(v, a, b, color, radius=0.09, dash=0.24, gap=0.16):
        dx, dy, dz = b[0] - a[0], b[1] - a[1], b[2] - a[2]
        tot = _math.sqrt(dx * dx + dy * dy + dz * dz)
        if tot < 0.05: return
        ux, uy, uz = dx / tot, dy / tot, dz / tot
        d, step = 0.0, dash + gap
        while d < tot:
            e = min(d + dash, tot)
            if e - d >= 0.04:
                v.addCylinder({"start": {"x": a[0] + ux * d, "y": a[1] + uy * d, "z": a[2] + uz * d},
                               "end": {"x": a[0] + ux * e, "y": a[1] + uy * e, "z": a[2] + uz * e},
                               "radius": radius, "color": color, "fromCap": 2, "toCap": 2})
            d += step

    def _render(*_):
        v_out.clear_output(wait=True)
        stem = w_pick.value
        m = _re.match(r"^(.+)_pose(\d+)_complex$", stem, _re.I)
        if m:
            cid, pnum = m.group(1), m.group(2)
            sub = [r for r in coords if str(r.get("identifier", "")) == cid and str(r.get("pose", "")) == pnum]
        else:
            sub = [r for r in coords if str(r.get("identifier", "")) == stem]
        bg = "#0B0F14" if w_dark.value else "#FFFFFF"
        v = py3Dmol.view(width=820, height=460)
        v.setBackgroundColor(bg)
        v.addModel(open(pdb_map[stem], encoding="utf-8", errors="replace").read(), "pdb", {"keepH": True})
        v.setStyle({}, {})
        if w_rib.value:
            v.setStyle({"hetflag": False}, {"cartoon": {"color": "#64748B" if w_dark.value else "#CBD5E1", "opacity": 0.55}})
        seen_res = set()
        for r in sub:
            ch, rn = str(r.get("protein_chain", "")).strip(), str(r.get("protein_resnum", "")).strip()
            if not rn: continue
            resi = int(rn) if _re.fullmatch(r"-?\d+", rn) else rn
            if (ch, rn) not in seen_res:
                seen_res.add((ch, rn))
                sel = {"hetflag": False, "resi": resi, "not": {"elem": "H"}}
                if ch: sel["chain"] = ch
                v.addStyle(sel, {"stick": {"radius": 0.17, "colorscheme": "grayCarbon" if w_dark.value else "default"}})
        v.setStyle({"hetflag": True, "not": {"elem": "H"}}, {"stick": {"radius": 0.22, "colorscheme": "cyanCarbon"}})
        labeled = set()
        for r in sub:
            try:
                lp = (float(r["ligand_x"]), float(r["ligand_y"]), float(r["ligand_z"]))
                pp = (float(r["protein_x"]), float(r["protein_y"]), float(r["protein_z"]))
            except (KeyError, TypeError, ValueError):
                continue
            itype = str(r.get("interaction_type", "")).lower()
            _, chex = _PLIP_PAL.get(itype, (itype, "#1D5FD6"))
            _add_dashes(v, lp, pp, chex)
            if w_dst.value:
                dist = _math.dist(lp, pp)
                mid = {"x": (lp[0] + pp[0]) / 2, "y": (lp[1] + pp[1]) / 2, "z": (lp[2] + pp[2]) / 2}
                v.addLabel(f"{dist:.2f} Å", {"position": mid, "fontSize": 10,
                           "fontColor": "#F8FAFC" if w_dark.value else "#14181F",
                           "backgroundColor": "#0F172A" if w_dark.value else "#FFFFFF",
                           "backgroundOpacity": 0.85, "borderColor": chex, "borderThickness": 1})
            rk = f"{r.get('protein_chain', '')}:{r.get('protein_resname', '')}{r.get('protein_resnum', '')}"
            if w_lbl.value and rk not in labeled:
                labeled.add(rk)
                v.addLabel(rk, {"position": {"x": pp[0], "y": pp[1] + 0.35, "z": pp[2]}, "fontSize": 11,
                           "fontColor": "#F8FAFC" if w_dark.value else "#14181F",
                           "backgroundColor": "#111827" if w_dark.value else "#FFFFFF", "backgroundOpacity": 0.9})
        v.zoomTo({"hetflag": True}); v.zoom(0.82)
        present_types = []
        for r in sub:
            it = str(r.get("interaction_type", "")).lower()
            if it and it not in present_types:
                present_types.append(it)
        import json as _json
        legend_items = [{"label": _PLIP_PAL.get(t, (t, "#1D5FD6"))[0], "hex": _PLIP_PAL.get(t, (t, "#1D5FD6"))[1]} for t in present_types]
        raw_html = v._make_html()
        m_id = _re.search(r"viewer_(\d+)", raw_html)
        vid = f"viewer_{m_id.group(1)}" if m_id else ""
        btn_id = f"d2m_png_{m_id.group(1)}" if m_id else "d2m_png_btn"
        dark_js = "true" if w_dark.value else "false"
        export_js = f"""
        <div style="margin-top:6px">
          <button id="{btn_id}" style="padding:4px 10px;font-size:12px;border:1px solid #888;border-radius:4px;cursor:pointer;background:{'#1E293B' if w_dark.value else '#F8FAFC'};color:{'#F8FAFC' if w_dark.value else '#14181F'}">
            ⬇ Download Figure PNG (with legend)
          </button>
        </div>
        <script>
        (function() {{
          var btn = document.getElementById("{btn_id}");
          if (!btn) return;
          btn.addEventListener("click", function() {{
            var viewer = window["{vid}"];
            if (!viewer || !viewer.pngURI) return;
            var rawUri = viewer.pngURI();
            var items = {_json.dumps(legend_items)};
            var dark = {dark_js};
            if (!items.length) {{
              var a0 = document.createElement("a"); a0.href = rawUri; a0.download = "dock2md_plip_3d_figure.png"; a0.click(); return;
            }}
            var img = new Image();
            img.onload = function() {{
              var sc = Math.max(1, window.devicePixelRatio || 1);
              var legH = Math.round(44 * sc);
              var c = document.createElement("canvas");
              c.width = img.width; c.height = img.height + legH;
              var ctx = c.getContext("2d");
              ctx.fillStyle = dark ? "#0B0F14" : "#FFFFFF";
              ctx.fillRect(0, 0, c.width, c.height);
              ctx.drawImage(img, 0, 0);
              ctx.strokeStyle = dark ? "#262E39" : "#DDD9CE";
              ctx.lineWidth = Math.max(1, Math.round(sc));
              ctx.beginPath(); ctx.moveTo(0, img.height + 0.5); ctx.lineTo(c.width, img.height + 0.5); ctx.stroke();
              var fs = Math.round(12 * sc);
              ctx.font = "500 " + fs + "px sans-serif";
              ctx.textBaseline = "middle";
              var cy = img.height + legH / 2, cx = Math.round(16 * sc);
              items.forEach(function(it) {{
                ctx.strokeStyle = it.hex; ctx.lineWidth = Math.max(2, Math.round(2.5 * sc));
                ctx.setLineDash([Math.round(5 * sc), Math.round(3 * sc)]);
                ctx.beginPath(); ctx.moveTo(cx, cy); ctx.lineTo(cx + Math.round(20 * sc), cy); ctx.stroke();
                ctx.setLineDash([]);
                cx += Math.round(26 * sc);
                ctx.fillStyle = dark ? "#E6E9EE" : "#14181F";
                ctx.fillText(it.label, cx, cy);
                cx += ctx.measureText(it.label).width + Math.round(18 * sc);
              }});
              var a = document.createElement("a"); a.href = c.toDataURL("image/png"); a.download = "dock2md_plip_3d_figure.png"; a.click();
            }};
            img.src = rawUri;
          }});
        }})();
        </script>
        """
        from IPython.display import HTML as _IPHTML
        with v_out: display(_IPHTML(raw_html + export_js))

    for _ctl in (w_pick, w_lbl, w_dst, w_rib, w_dark):
        _ctl.observe(_render, names="value")
    _render()
    legend_html = " &nbsp; ".join(
        f"<span style='display:inline-flex;align-items:center;gap:4px'><span style='display:inline-block;width:9px;height:9px;background:{hx}'></span>{lbl}</span>"
        for lbl, hx in _PLIP_PAL.values())
    display(W.VBox([
        section_header("3D PLIP interaction viewer"),
        W.HBox([w_pick, w_lbl, w_dst, w_rib, w_dark]),
        W.HTML(f"<div style='font-size:12px;color:#888;margin:2px 0 6px'>{legend_html}</div>"),
        v_out,
    ]))

out = W.Output()
b_run = W.Button(description="Analyze & rank", icon="play", button_style="success", layout=W.Layout(width="200px"))
_PHASES = ["Finding interactions (PLIP)", "Ranking"]
def _run_complexes():
    """PLIP + interaction-only ranking directly on Stage 4's complexes (`interactions --config`)."""
    import yaml
    cx = t_cx.value
    pdbs = glob.glob(os.path.join(cx, "*.pdb")) if os.path.isdir(cx) else []
    with out:
        if not pdbs:
            print("✗ No complexes in", cx, "\n  → Build them in Stage 4, or choose 'Docking poses from Stage 3' above."); return
        if any(p.endswith("_visual.pdb") for p in pdbs):
            print("✗ This folder holds viewing-only complexes (heavy atoms only), which PLIP cannot analyze\n"
                  "  reliably. Rebuild them in Stage 4 as MD-ready with reference chemistry, or use docking poses."); return
        built, why = _build_ranking()
        if why:
            print("✗", why); return
    cfg, req_key, req_val = built
    os.makedirs(CONFIG_DIR, exist_ok=True)
    cfg_path = CONFIG_DIR + "/interactions_complexes.yaml"
    cblk = {"enabled": True, "path": cx}
    if t_cx_resname.value.strip():
        cblk["ligand_resname"] = t_cx_resname.value.strip()
    doc = {
        "complexes": cblk,
        "ranking": {"enabled": True, **cfg},
        "output": {
            "interactions_csv": t_icsv.value,
            "final_ranking_csv": t_rcsv.value,
        },
    }
    if req_key and req_val:
        doc[req_key] = req_val
    if keepp_dir():
        doc["output"]["keep_plip_output"] = keepp_dir()
    if os.path.exists(t_rec.value):
        doc["receptor"] = t_rec.value
    with open(cfg_path, "w") as fh:
        yaml.safe_dump(doc, fh, sort_keys=False)
    prog = Progress("Stage 5 · Interactions & ranking", steps=_PHASES)
    with out: display(prog.widget())
    prog.start(_PHASES[0])
    ia = DOCK2MD + ["interactions", "--config", cfg_path, "--overwrite"]
    with out: rc = sh_stream(ia)
    prog.finish(ok=(rc == 0))
    if rc == 0:
        publish("interactions", t_icsv.value)
        if os.path.exists(t_rcsv.value):
            publish("ranking", t_rcsv.value)
        with out:
            print(); _show_interactions(t_icsv.value)
            _show_plip_3d(t_icsv.value, complexes_dir=cx)
            if os.path.exists(t_rcsv.value):
                print()
                df = _show_table(t_rcsv.value, "Ranking", 20, cols=_RANK_COLS)
                display(published_badge(t_rcsv.value))
                try:
                    if df is not None and len(df) and "compound_id" in df.columns:
                        tid = str(df.iloc[0]["compound_id"])
                        hit = complex_for(tid, cx)
                        if hit:
                            publish("top_complex", hit)
                            print("\n✓ The top hit’s complex is ready for MD (Stage 6):", hit)
                except Exception as exc:
                    print(f"⚠ Could not carry top hit complex to Stage 6: {exc}")
            else:
                display(published_badge(t_icsv.value))

_RANK_COLS = ["final_rank", "compound_id", "docking_score", "representative_pose", "docking_score_per_heavy_atom", "hydrogen_bonds",
              "key_contact_satisfaction", "binding_site_coverage", "fingerprint_similarity", "essential_residue_satisfaction",
              "interaction_eligibility_pass", "interaction_eligibility_failure_reason", "heavy_atom_count", "tie_break_reason"]
def _do_rank(icsv_override=None):
    """`rank --config <ranking.yaml>` on the interactions CSV; show the table. Returns True on success."""
    cfg, p, why = _write_ranking()
    if why:
        with out: print("✗", why)
        return False
    in_csv = icsv_override or t_icsv.value
    rk = DOCK2MD + ["rank", "--config", p, "--interactions", in_csv, "-o", t_rcsv.value,
                    "--engine", w_eng.value, "--overwrite"]
    if os.path.exists(t_rec.value): rk += ["--receptor", t_rec.value]
    if cb_pose_rank.value and w_src.value != _SRC_CX:
        rk += ["--pose-level-ranking-csv", os.path.join(os.path.dirname(t_rcsv.value), "pose_level_ranking.csv")]
    with out: rc = sh_stream(rk)
    if rc != 0: return False
    publish("ranking", t_rcsv.value)
    with out:
        print()
        df = _show_table(t_rcsv.value, "Ranking", 20, cols=_RANK_COLS)
        display(published_badge(t_rcsv.value))
        try:
            cdir = WORKFLOW_STATE.get("complexes")
            if df is not None and len(df) and "compound_id" in df.columns and cdir:
                tid = str(df.iloc[0]["compound_id"])
                hit = complex_for(tid, cdir)
                if hit:
                    publish("top_complex", hit)
                    print("\n✓ The top hit’s complex is ready for MD (Stage 6):", hit)
                    _rd = WORKFLOW_STATE.get("reference_dir")
                    _rr = [p for p in glob.glob(os.path.join(_rd, "*")) if _rd and
                           os.path.splitext(os.path.basename(p))[0].lower() == tid.lower()] if _rd else []
                    if _rr: publish("md_reference", _rr[0])
                else:
                    print("\nℹ Top hit:", tid, "→ build its complex in Stage 4 to run MD on it.")
        except Exception as exc:
            print(f"⚠ Could not carry top hit complex to Stage 6: {exc}")
    return True

def _on_run(_):
    out.clear_output()
    if w_src.value == _SRC_CX: return _run_complexes()
    if w_src.value == _SRC_CSV:
        in_csv = t_in_icsv.value.strip()
        summary = in_csv[:-4] + ".summary.csv" if in_csv.endswith(".csv") else in_csv + ".summary.csv"
        with out:
            if not (os.path.isfile(in_csv) and os.path.isfile(summary)):
                print("✗ Both interactions.csv and its companion interactions.summary.csv are required:\n  ", in_csv); return
        _do_rank(icsv_override=in_csv)
        with out: _show_plip_3d(in_csv)
        return
    with out:
        if not os.path.exists(t_dock.value):
            print("✗ Docking poses not found:", t_dock.value,
                  "\n  Run Stage 3 first, or upload docking output on the row above."); return
        if _need_reference():
            print("✗ These poses need a reference ligand: %s poses carry no bond orders and no ligands/ folder was found next to them."
                  "\n  → Give a folder with one <ID>.sdf per compound (or one .sdf/.mol2 for a single compound) on the 'Reference ligand(s)' row." % w_eng.value); return
        if _SEL[w_sel.value]:
            sel_v, sel_err = _parse_num(t_selv.value, "Pre-select Value", kind=(int if w_sel.value == "top N" else float))
            if sel_err or sel_v is None:
                print("✗", sel_err or "Enter a Pre-select value."); return
            if w_sel.value == "top N" and sel_v < 1:
                print("✗ Pre-select 'top N' must be at least 1."); return
            if w_sel.value == "top %" and not (0 < sel_v <= 100):
                print("✗ Pre-select 'top %' must be > 0 and <= 100."); return
        _cfg, _why = _build_ranking()      # check the ranking form BEFORE the slow PLIP step
        if _why: print("✗", _why); return
    prog = Progress("Stage 5 · Interactions & ranking", steps=_PHASES)
    with out: display(prog.widget())
    prog.start(_PHASES[0])
    ia = DOCK2MD + ["interactions", "-r", t_rec.value, "-d", t_dock.value,
                    "--engine", w_eng.value, "--pose", pose_val(), "-o", t_icsv.value, "--overwrite"]
    _rf = t_ref.value.strip()
    flag(ia, "--ligand-dir" if _rf and os.path.isdir(_rf) else "-l", _rf)
    flag(ia, "--gnina-score", gsc_val())
    flag(ia, "--include-hetatm", w_het.value, is_bool=True)
    if not w_val_cx.value:
        ia.append("--no-validate")
    if t_scores.value.strip():
        flag(ia, "--scores-input", t_scores.value.strip())
    if _SEL[w_sel.value]:
        v = t_selv.value
        ia += [_SEL[w_sel.value], str(int(v) if w_sel.value == "top N" else v),
               "--selection-unit", w_unit.value]
    flag(ia, "--keep-complexes", keepc_dir())
    flag(ia, "--keep-plip-output", keepp_dir())
    with out: rc = sh_stream(ia)
    if rc != 0:
        prog.finish(ok=False); return
    publish("interactions", t_icsv.value)
    if keepc_dir(): publish("complexes", keepc_dir())
    summary = t_icsv.value[:-4] + ".summary.csv" if t_icsv.value.endswith(".csv") else t_icsv.value + ".summary.csv"
    n = _n_compounds(summary)
    if n == 0:
        prog.finish(ok=False, task="No compound could be analyzed")
        with out:
            print("✗ No compound could be analyzed. The warnings above say why; the usual cause is that the poses have no\n"
                  "  3D chemistry: give a reference ligand above (a file, or a folder with one <ID>.sdf per compound).")
        return
    if n < 2:
        prog.finish(ok=True, task="Analysis done; ranking skipped (%d compound)" % n)
        with out:
            print("\nℹ Only one compound, so there is nothing to rank.")
            _show_interactions(t_icsv.value)
            _show_plip_3d(t_icsv.value, complexes_dir=keepc_dir())
            display(published_badge(t_icsv.value))
        return
    prog.step(_PHASES[1]); prog.update(_PHASES[1] + " ...")
    ok_rk = _do_rank()
    prog.finish(ok=ok_rk)
    if ok_rk:
        with out: _show_plip_3d(t_icsv.value, complexes_dir=keepc_dir())
b_run.on_click(lambda b: run_with_busy_guard(b, lambda: _on_run(b)))

b_rerank = W.Button(description="Re-rank only", icon="refresh", layout=W.Layout(width="165px"),
                    tooltip="Rank again with the criteria above, reusing the interactions CSV (PLIP is not repeated)")
def _on_rerank(_):
    out.clear_output()
    summary = t_icsv.value[:-4] + ".summary.csv" if t_icsv.value.endswith(".csv") else t_icsv.value + ".summary.csv"
    if not (os.path.exists(t_icsv.value) and os.path.exists(summary)):
        with out: print("✗ No interactions CSV to re-rank yet:", t_icsv.value, "\n  → Run 'Analyze & rank' once first."); return
    _do_rank()
b_rerank.on_click(lambda b: run_with_busy_guard(b, lambda: _on_rerank(b)))

t_yaml_edit = W.Textarea(value="", placeholder="Click 'Sync from form' or a refusal test button to inspect/edit workflow YAML...",
                         layout=W.Layout(width="98%", height="210px"))
_yaml_dirty = {"flag": False}
def _sync_yaml_editor(*_):
    import yaml
    doc, p, why = _write_workflow_yaml()
    if why:
        t_yaml_edit.value = f"# Form error: {why}\n"
        _yaml_dirty["flag"] = False
        return None
    t_yaml_edit.value = yaml.safe_dump(doc, sort_keys=False)
    _yaml_dirty["flag"] = False
    return p

def _inject_fault(kind):
    import re as _re
    if _sync_yaml_editor() is None:
        return
    txt = t_yaml_edit.value
    if kind == "complexes_ranking":
        import yaml
        _doc = yaml.safe_load(txt) or {}
        _doc["ranking"] = {
            "enabled": True,
            "strategy": "single",
            "primary_metric": "docking_score",
            "metrics": {"docking_score": {}},
        }
        txt = yaml.safe_dump(_doc, sort_keys=False)
    elif kind == "mistyped_residue":
        if "A:PHE295" in txt:
            txt = txt.replace("A:PHE295", "A:ALA295", 1)
        elif "binding_requirements:" in txt:
            txt = _re.sub(r"- residue:\s*\S+", "- residue: A:ALA295", txt, count=1)
        else:
            txt = txt.replace("\nranking:", "\nbinding_requirements:\n  enabled: true\n  mode: filter\n  essential_residues:\n    - residue: A:ALA295\n      interaction: hydrogen_bond\n\nranking:", 1)
    elif kind == "placeholder":
        if "binding_requirements:" in txt:
            txt = _re.sub(r"- residue:\s*\S+", "- residue: A:***", txt, count=1)
        else:
            txt = txt.replace("\nranking:", "\nbinding_requirements:\n  enabled: true\n  mode: filter\n  essential_residues:\n    - residue: A:***\n      interaction: hydrogen_bond\n\nranking:", 1)
    elif kind == "typo_key":
        txt = txt.replace("strategy:", "stratgey:", 1) if "strategy:" in txt else txt.replace("enabled:", "enabeld:", 1)
    t_yaml_edit.value = txt
    _yaml_dirty["flag"] = True
    _yaml_acc.selected_index = 0

b_ysync = W.Button(description="Sync from form", icon="refresh", layout=W.Layout(width="145px"))
b_f_res = W.Button(description="A:ALA295", layout=W.Layout(width="95px"), tooltip="Inject mistyped residue to verify load-time refusal")
b_f_ph  = W.Button(description="A:***", layout=W.Layout(width="80px"), tooltip="Inject unedited placeholder to verify load-time refusal")
b_f_key = W.Button(description="stratgey", layout=W.Layout(width="90px"), tooltip="Inject unknown YAML key to verify fail-loud schema check")
b_f_cxr = W.Button(description="Add ranking:", layout=W.Layout(width="120px"), tooltip="Inject ranking: into complexes: mode to verify refusal")
b_ysync.on_click(_sync_yaml_editor)
b_f_res.on_click(lambda *_: _inject_fault("mistyped_residue"))
b_f_ph.on_click(lambda *_: _inject_fault("placeholder"))
b_f_key.on_click(lambda *_: _inject_fault("typo_key"))
b_f_cxr.on_click(lambda *_: _inject_fault("complexes_ranking"))
def _on_yaml_edit_change(change):
    if change.get("new") != change.get("old"):
        _yaml_dirty["flag"] = True
t_yaml_edit.observe(_on_yaml_edit_change, names="value")
_yaml_acc = W.Accordion(children=[W.VBox([
    W.HBox([b_ysync, W.HTML("<span style='color:#888;margin:0 4px 0 10px;line-height:28px'>Test refusal:</span>"),
            b_f_res, b_f_ph, b_f_key, b_f_cxr]),
    t_yaml_edit,
])])
_yaml_acc.set_title(0, "Workflow YAML preview / edit & contract refusal tests (optional)")
_yaml_acc.selected_index = None

b_val = W.Button(description="Validate config", icon="check", layout=W.Layout(width="165px"),
                 tooltip="Run dock2md validate-config --kind interactions (validates edited YAML if modified)")
def _on_validate(_):
    out.clear_output()
    os.makedirs(CONFIG_DIR, exist_ok=True)
    p = CONFIG_DIR + "/workflow_existing_docking.yaml"
    if _yaml_dirty["flag"] and t_yaml_edit.value.strip() and not t_yaml_edit.value.lstrip().startswith("# Form error:"):
        with open(p, "w", encoding="utf-8") as _f:
            _f.write(t_yaml_edit.value)
    else:
        doc, p, why = _write_workflow_yaml()
        if why:
            with out: print("✗", why); return
    with out:
        rc = sh_stream(DOCK2MD + ["validate-config", "--kind", "interactions", p])
        if rc == 0: print("\n✓ Configuration passed Dock2MD load-time validation:", p)
b_val.on_click(lambda b: run_with_busy_guard(b, lambda: _on_validate(b)))

b_yaml = W.Button(description="Show workflow YAML", icon="eye", layout=W.Layout(width="195px"))
def _on_yaml(_):
    import yaml
    out.clear_output()
    doc, p, why = _write_workflow_yaml()
    with out:
        if why: print("✗", why)
        else:
            txt = yaml.safe_dump(doc, sort_keys=False)
            t_yaml_edit.value = txt
            _yaml_dirty["flag"] = False
            _yaml_acc.selected_index = 0
            print("Workflow YAML -> " + p + "\n"); print(txt)
b_yaml.on_click(_on_yaml)

rec_cx_note = W.HTML(_GREY % "Optional for complexes — needed only for residue, pocket, known-binder, or active-site requirement ranking.")
_poses_box = W.VBox([r_dock, gsc_w, r_ref, ccd_ref, ref_note, w_het, het_note, _build_acc,
                     section_header("Pose selection"), *pose_w, w_sel, sel_box])
_eng_row = W.HBox([w_eng])
_target_acc = W.Accordion(children=[W.VBox([
    W.HBox([cb_imp, wt_imp]), imp_body,
    W.HBox([cb_pocket, wt_pocket]), pocket_body,
    W.HBox([cb_sim, wt_sim]), sim_body,
    cb_breq, breq_body,
    cb_creq, creq_body,
    cb_pose_rank,
])])
_target_acc.set_title(0, "Target-specific ranking & active-site requirements (optional)")
_target_acc.selected_index = None
_rank_box = W.VBox([section_header("Ranking (skipped for a single compound)"),
                    presets_row,
                    W.HBox([w_rank, w_prim]), lex_box, rank_note,
                    row_score, row_eff, row_hb, gnina_box,
                    _target_acc])
b_switch = W.Button(description="Switch to docking poses", icon="exchange", layout=W.Layout(width="230px"))
def _switch(_): w_src.value = _SRC_POSES
b_switch.on_click(_switch)
def _src_sync(*_):
    cx  = w_src.value == _SRC_CX
    csv = w_src.value == _SRC_CSV
    wshow(cx_box, cx); wshow(csv_in_box, csv); wshow(rec_cx_note, cx)
    wshow(_eng_row, not cx); wshow(_poses_box, not cx and not csv)
    wshow(_rank_box, True); wshow(t_rcsv, True); wshow(b_rerank, not csv); wshow(t_icsv, not csv)
    wshow(w_prim, not cx)
    wshow(b_pre_only, not cx); wshow(b_pre_hb, not cx)
    wshow(row_score, not cx); wshow(row_eff, not cx)
    wshow(gnina_box, (not cx) and (w_eng.value == "gnina"))
    wshow(cb_pose_rank, not cx)
    if cx and not any((_MROWS["hydrogen_bonds"][0].value, cb_imp.value, cb_pocket.value, cb_sim.value,
                       _MROWS["essential_residue_satisfaction"][0].value)):
        _MROWS["hydrogen_bonds"][0].value = True
    wshow(b_switch, cx and bool(WORKFLOW_STATE.get("poses")))
    wshow(b_f_cxr, cx); wshow(b_f_res, True); wshow(b_f_ph, True); wshow(b_f_key, True)
    b_run.description = "Rank CSV" if csv else "Analyze & rank"
    for _w in keepc_w: wshow(_w, not cx and not csv)
    for _w in keepp_w: wshow(_w, not csv)
    wshow(retain_note, not csv)
    src_note.value = (
        "<span style='color:#888'>Runs PLIP directly on Stage 4's complexes and ranks by interaction criteria only "
        "(no docking score is stored in complex PDBs).</span>" if cx else
        "<span style='color:#888'>Skips reconstruction and PLIP completely to test ranking strategies, weights, curated profiles, and active-site rules on an existing <code>interactions.csv</code>.</span>" if csv else
        "<span style='color:#888'>Rebuilds each pose's complex, runs PLIP, then ranks the compounds.</span>")
w_src.observe(_src_sync, names="value")
display(W.VBox([
    form_ready(), section_header("Input"), w_src, src_note, b_switch, cx_box, csv_in_box, r_rec, rec_cx_note, _eng_row, _poses_box,
    _rank_box,
    section_header("Keep extra files (optional)"), retain_note, *keepc_w, *keepp_w,
    section_header("Output"), t_icsv, t_rcsv, _yaml_acc,
    W.HBox([b_run, b_rerank, b_val, b_yaml]), out,
]))
_src_sync()
''', {"__ENGINES_READ__": pylist(ENGINES_READ)})

# =============================================================================
md(r"""
---
# 🎞️ Stage 6 · Molecular dynamics
**Parameterize, solvate, equilibrate, and simulate one protein–ligand complex (or *apo* protein) with GROMACS or OpenMM.**

- **Auto-filled inputs:** **Stage 4b** pre-fills **Reference SDF**, and **Stages 4/5** pre-fill the top-ranked **Complex PDB** (requires an MD environment from **§4** and a GPU runtime).
- **Force fields:** **GAFF2** (AM1-BCC via ACPYPE) and **OpenFF** (Sage 2.2.0) pair with AMBER ff14SB + TIP3P water; **CHARMM36** uses CGenFF files or a CHARMM-GUI job.
- **Chemistry & receptor caveats:** ligand protonation and formal charges are preserved verbatim from **Reference SDF**. Verify the receptor beforehand — missing side-chain atoms halt preparation, and backbone chain gaps should be modeled before GROMACS MD.""")

codeui(r'''
#@title ▶ Stage 6 · Open form { display-mode: "form" }
#@markdown Pick **Engine → Mode → Force field**; only the inputs that choice needs appear,
#@markdown filled in from earlier stages. The Protocol fields show the package’s own defaults;
#@markdown usually you change only the run length (**Production**).
import os, yaml, glob, subprocess, threading, re, tarfile, zipfile
import ipywidgets as W
from IPython.display import display

_STY = {"description_width": "150px"}
def _TW(): return W.Layout(width="440px")   # path text fields (a factory: see NW above)
def _NW(): return W.Layout(width="240px")   # number fields

# ---- input rows use the shared, role-aware file_row (§5): auto-fill from the
#      previous stage + Upload-to-override that files by role.
# ---- top-level choices (the reactive drivers) --------------------------------
eng_note = W.HTML()
w_engine = W.Dropdown(options=["gromacs", "openmm"], value="gromacs",
                      description="Engine", style=_STY)
_MODE_PH = "— choose complex or apo —"
w_mode   = W.Dropdown(options=[_MODE_PH, "complex", "apo"], value=_MODE_PH, description="Mode", style=_STY, layout=W.Layout(width="360px", max_width="100%"))
# Force fields: GAFF2 / OpenFF / CHARMM36 on both engines. CHARMM36 (= CGenFF for the
# ligand, DD-167) has four input routes; OpenMM supports only the two CHARMM-GUI ones.
_FF_GROMACS = __FF_GROMACS__
_FF_OPENMM  = __FF_OPENMM__
w_ff     = W.Dropdown(options=_FF_GROMACS, value="GAFF2", description="Force field", style=_STY)
w_ident  = W.Text(value="LIG", description="Ligand/run name", style=_STY, layout=_TW())
w_cstyle = W.RadioButtons(options=["one complex PDB", "separate receptor + pose"],
                          value="one complex PDB", description="Complex input", style=_STY)
# CHARMM36 input routes = md_charmm.yaml's input modes (DD-167/DD-174).
_ROUTES = {"charmm_gui": "One CHARMM-GUI job (complex, PDB Reader)",
           "charmm_gui_split": "Two CHARMM-GUI jobs (receptor + ligand) + docked pose",
           "complex_cgenff": "Complex PDB + CGenFF .str/.mol2",
           "receptor_and_pose_cgenff": "Receptor + docked pose + CGenFF .str/.mol2"}
_ROUTES_OPENMM = ("charmm_gui", "charmm_gui_split")
w_route  = W.Dropdown(options=[(v, k) for k, v in _ROUTES.items()], value="charmm_gui",
                      description="CHARMM36 input", style=_STY, layout=W.Layout(width="560px", max_width="100%"))

# ---- input rows (built once; shown/hidden per the choices above) -------------
r_complex, t_complex = file_row("Complex PDB",   RECEPTOR_DIR + "/complex.pdb",   "top_complex", dest_dir=RECEPTOR_DIR)
r_ref,     t_ref     = file_row("Reference SDF", LIGAND_DIR   + "/reference.sdf", "md_reference", dest_dir=LIGAND_DIR)
r_recep,   t_recep   = file_row("Receptor (.pdb/.pdbqt)", RECEPTOR_DIR + "/receptor.pdb", "receptor", dest_dir=RECEPTOR_DIR)
r_pose,    t_pose    = file_row("Ligand pose or complex (.pdb)", DOCKING_DIR + "/pose.pdb", "top_complex", dest_dir=DOCKING_DIR)
r_apo,     t_apo     = file_row("Receptor (.pdb/.pdbqt)", RECEPTOR_DIR + "/receptor.pdb", "receptor", dest_dir=RECEPTOR_DIR)
r_str,     t_str     = file_row("CGenFF .str",   "", None, dest_dir=LIGAND_DIR)
r_mol2,    t_mol2    = file_row("CGenFF .mol2",  "", None, dest_dir=LIGAND_DIR)
r_ffdir,   t_ffdir   = file_row("CHARMM36 port (.ff dir)", "", None)
# GROMACS needs two separate downloads for CHARMM36 (docs/MD_CHARMM36_CGENFF_WORKFLOW.md
# §6): the CHARMM36 GROMACS port directory (MacKerell Lab) and the cgenff_charmm2gmx
# converter (Lemkul Lab; §4b can fetch it). OpenMM needs neither.
r_cg2g,    t_cg2g    = file_row("cgenff_charmm2gmx", "/content/tools/cgenff_charmm2gmx"
                                if os.path.isdir("/content/tools/cgenff_charmm2gmx") else "", None)
r_cgui,    t_cgui    = file_row("CHARMM-GUI job dir", "", None)
r_cgrec,   t_cgrec   = file_row("Receptor CHARMM-GUI job", "", None)
r_cglig,   t_cglig   = file_row("Ligand CHARMM-GUI job", "", None)
r_cgmol2,  t_cgmol2  = file_row("Ligand .mol2 (if >1)", "", None)
cgui_note = W.HTML("<span style='color:#888'>Upload the CHARMM-GUI download as it is (<code>.tgz</code>/<code>.zip</code>); "
                   "it is unpacked here. The receptor (PDB Reader) and ligand (Ligand Reader) jobs don't hold the "
                   "ligand's position, so the docked pose is needed too. You can also generate a clean MD-ready ligand <code>.sdf</code> for CHARMM-GUI Ligand Reader in <b>Stage 4b</b>.</span>")

# A CHARMM-GUI download is an archive; unpack it and point the row at the job folder
# (the one holding the job's own marker file).
_JOB_MARK = {id(t_cgui): "step1_pdbreader.pdb", id(t_cgrec): "step1_pdbreader.pdb", id(t_cglig): "ligandrm.pdb",
             id(t_ffdir): "forcefield.itp"}   # the CHARMM36 port .tgz unpacks the same way
def _unpack_job(ch):
    txt, path = ch["owner"], (ch["new"] or "").strip()
    if not (os.path.isfile(path) and path.lower().endswith((".tgz", ".tar.gz", ".tar", ".zip"))): return
    dest = os.path.join(WORKSPACE, "charmm_gui", re.sub(r"(\.tar)?\.(tgz|gz|tar|zip)$", "", os.path.basename(path)))
    if not os.path.isdir(dest):
        try:
            os.makedirs(dest)
            if path.lower().endswith(".zip"):
                with zipfile.ZipFile(path) as zf: zf.extractall(dest)
            else:
                with tarfile.open(path) as tf: tf.extractall(dest, filter="data")
        except Exception as e:   # corrupt/truncated upload: remove the half-extracted folder so a retry works
            shutil.rmtree(dest, ignore_errors=True)
            job_msg.value = (f"<span style='color:#c33'>✗ Could not unpack {os.path.basename(path)}: not a valid "
                             f".tgz/.zip (an incomplete upload?). Upload it again.</span>"); return
    hits = sorted(glob.glob(os.path.join(dest, "**", _JOB_MARK[id(txt)]), recursive=True), key=len)
    job_msg.value = ("" if hits else f"<span style='color:#c33'>✗ {os.path.basename(path)} has no "
                     f"{_JOB_MARK[id(txt)]}. Check that you uploaded the right download.</span>")
    if hits: txt.value = os.path.dirname(hits[0])
job_msg = W.HTML()
for _t in (t_cgui, t_cgrec, t_cglig, t_ffdir): _t.observe(_unpack_job, names="value")

# CGenFF: fill the .mol2 from the .str's folder when exactly one matches its name, and
# name that .mol2 as the reference chemistry if none was given (shown, never hidden).
def _cgenff_fill(ch):
    stem = os.path.splitext(os.path.basename(ch["new"] or ""))[0]
    if not stem or t_mol2.value.strip(): return
    m = glob.glob(os.path.join(os.path.dirname(ch["new"]), stem + "*.mol2"))
    if len(m) == 1: t_mol2.value = m[0]
t_str.observe(_cgenff_fill, names="value")
def _ref_from_mol2(ch):
    if ch["new"] and w_ff.value == "CHARMM36" and not os.path.isfile(t_ref.value): t_ref.value = ch["new"]
t_mol2.observe(_ref_from_mol2, names="value")

# GROMACS + CHARMM36 needs two external downloads (docs/MD_CHARMM36_CGENFF_WORKFLOW.md §6):
# the CHARMM36 GROMACS port (MacKerell Lab) and the cgenff_charmm2gmx converter (Lemkul Lab).
_C36_FF = "charmm36-feb2026_cgenff-5.0.ff"
b_c36 = W.Button(description="Get CHARMM36 files", icon="cloud-download", layout=W.Layout(width="200px"),
                 tooltip=f"Downloads {_C36_FF} (MacKerell Lab) and cgenff_charmm2gmx (Lemkul Lab) into /content/tools")
c36_msg = W.HTML()
def _get_c36(_):
    os.makedirs("/content/tools", exist_ok=True)
    c36_msg.value = "<span style='color:#888'>Downloading…</span>"
    ff = f"/content/tools/{_C36_FF}"
    _have = lambda d: os.path.isfile(os.path.join(d, "forcefield.itp"))   # a complete port, not a half-extracted one
    if _have(t_ffdir.value.strip()): ff = t_ffdir.value.strip()          # keep a port the user already gave
    elif not _have(ff):
        shutil.rmtree(ff, ignore_errors=True)
        subprocess.run(f"curl -sfL --connect-timeout 20 -m 180 -o /content/tools/c36.tgz 'http://mackerell.umaryland.edu/download.php?"
                       f"filename=CHARMM_ff_params_files/{_C36_FF}.tgz' && tar xzf /content/tools/c36.tgz -C /content/tools",
                       shell=True)
    cv = "/content/tools/cgenff_charmm2gmx"
    if not os.path.isdir(cv):
        subprocess.run(["git", "clone", "-q", "--depth", "1", "https://github.com/Lemkul-Lab/cgenff_charmm2gmx", cv])
    if _have(ff) and not _have(t_ffdir.value.strip()): t_ffdir.value = ff
    if os.path.isdir(cv):
        if not t_cg2g.value.strip(): t_cg2g.value = cv
        # Also on PATH: the package looks there first, and for the CHARMM-GUI routes it
        # does not pass the converter setting on (FINDINGS F-24).
        _py = os.path.join(cv, "cgenff_charmm2gmx.py")
        if os.path.isfile(_py):
            os.chmod(_py, 0o755)
            if not os.path.exists("/usr/local/bin/cgenff_charmm2gmx.py"): os.symlink(_py, "/usr/local/bin/cgenff_charmm2gmx.py")
    miss = [n for n, ok in ((_C36_FF, _have(ff)), ("cgenff_charmm2gmx", os.path.isdir(cv))) if not ok]
    c36_msg.value = ("<span style='color:#0a7'>✓ CHARMM36 port and converter ready.</span>" if not miss else
                     "<span style='color:#c33'>✗ Could not download " + ", ".join(miss) + ".</span>"
                     + (f" <span style='color:#888'>The MacKerell Lab server often refuses Colab: download "
                        f"<code>{_C36_FF}.tgz</code> from mackerell.umaryland.edu/charmm_ff.shtml and upload it "
                        f"on the port row below, as it is.</span>" if _C36_FF in miss else ""))
b_c36.on_click(_get_c36)
c36_note = W.HBox([b_c36, c36_msg])

# All rows live in the container permanently; we toggle each one's visibility
# (never swap children — re-added widgets don't reliably re-render in Colab,
# which is what broke apo->complex switching).
form_area = W.VBox([w_route, w_cstyle, r_complex, r_ref, r_recep, r_pose, r_apo,
                    r_str, r_mol2, r_cgui, r_cgrec, r_cglig, r_cgmol2, cgui_note, job_msg, c36_note, r_ffdir, r_cg2g])
def _show(w, on): w.layout.display = "" if on else "none"
def _sync_ff(*_):
    """Swap force-field options to match Engine and Mode, preserving valid selections."""
    base = _FF_OPENMM if w_engine.value == "openmm" else _FF_GROMACS
    opts = [f for f in base if not (w_engine.value == "openmm" and w_mode.value == "apo" and f == "CHARMM36")]
    if list(w_ff.options) != opts:
        cur = w_ff.value; w_ff.options = opts
        w_ff.value = cur if cur in opts else "GAFF2"
def _render(*_):
    job_msg.value = ""
    _sync_ff()
    apo    = w_mode.value == "apo"
    gmx    = w_engine.value == "gromacs"
    omm    = w_engine.value == "openmm"
    c36    = w_ff.value == "CHARMM36"
    ropts  = [(v, k) for k, v in _ROUTES.items() if gmx or k in _ROUTES_OPENMM]
    if list(w_route.options) != ropts:
        cur = w_route.value; w_route.options = ropts
        w_route.value = cur if cur in [k for _, k in ropts] else "charmm_gui"
    route  = w_route.value
    std    = (not apo) and not c36           # GAFF2/OpenFF complex inputs
    rc     = (not apo) and c36               # a CHARMM36 complex route is active
    one    = w_cstyle.value.startswith("one")
    _show(w_route,   rc)
    _show(w_cstyle,  std)
    _show(r_complex, (std and one) or (rc and route == "complex_cgenff"))
    _show(r_recep,   (std and not one) or (rc and route == "receptor_and_pose_cgenff"))
    _show(r_pose,    (std and not one) or (rc and route in ("receptor_and_pose_cgenff", "charmm_gui_split")))
    _show(r_ref,     std or (rc and route in ("complex_cgenff", "receptor_and_pose_cgenff")))
    _show(r_apo,     apo)
    _show(r_str,     rc and route in ("complex_cgenff", "receptor_and_pose_cgenff"))
    _show(r_mol2,    rc and route in ("complex_cgenff", "receptor_and_pose_cgenff"))
    _show(r_cgui,    rc and route == "charmm_gui")
    _show(r_cgrec,   rc and route == "charmm_gui_split")
    _show(r_cglig,   rc and route == "charmm_gui_split")
    _show(r_cgmol2,  rc and route == "charmm_gui_split")
    _show(cgui_note, rc and route in ("charmm_gui", "charmm_gui_split"))
    _show(r_ffdir,   c36 and gmx)
    _show(r_cg2g,    c36 and gmx and not apo)
    _show(c36_note,  c36 and gmx)
    _show(cpx_adv_box, not apo)
    _show(w_nt, not omm)
    for _k, _cbx in _an.items():
        _vis = True
        if apo and _k in ("sasa", "interaction_persistence", "ligand_com", "ligand_rmsd"): _vis = False
        if omm and _k in ("sasa", "thermodynamics"): _vis = False
        _show(_cbx, _vis)
    b_prep.disabled = (omm and c36)
    b_prep.tooltip = ("'md prepare' does not support OpenMM + CHARMM36 (use 'Build & Run MD' instead)"
                      if (omm and c36) else
                      "Build the solvated, neutralized system (<workspace>/prep/) without simulating")
for _w in (w_engine, w_mode, w_ff, w_cstyle, w_route): _w.observe(_render, names="value")
def _eng_sync(*_):
    eng_note.value = ("<span style='color:#888'>GROMACS is the reference engine. OpenMM is offered as a compatibility "
                      "check and has been validated less: treat an OpenMM result as one to confirm on GROMACS.</span>"
                      if w_engine.value == "openmm" else "")
w_engine.observe(_eng_sync, names="value"); _eng_sync()

# ---- protocol / solvation (collapsed; all optional, real defaults) -----------
p_prod  = W.FloatText(value=10.0,  description="Production (ns)",    style=_STY, layout=_NW())
p_temp  = W.FloatText(value=300.0, description="Temperature (K)",    style=_STY, layout=_NW())
p_press = W.FloatText(value=1.0,   description="Pressure (bar)",     style=_STY, layout=_NW())
p_nvt   = W.FloatText(value=100.0, description="NVT equil. (ps)",           style=_STY, layout=_NW())
p_npt   = W.FloatText(value=100.0, description="NPT equil. (ps)",           style=_STY, layout=_NW())
p_em    = W.IntText(  value=50000, description="Minimization steps",           style=_STY, layout=_NW())
p_dt    = W.FloatText(value=2.0,   description="Timestep (fs)",      style=_STY, layout=_NW())
p_traj  = W.FloatText(value=10.0,  description="Frame every (ps)", style=_STY, layout=_NW())
p_cons  = W.Dropdown(options=["h-bonds","all-bonds","none"], value="h-bonds", description="Constraints", style=_STY)
p_tcoup = W.Dropdown(options=["v-rescale","nose-hoover"], value="v-rescale", description="Thermostat", style=_STY)
p_pcoup = W.Dropdown(options=["c-rescale","parrinello-rahman"], value="c-rescale", description="Barostat", style=_STY)
s_box   = W.Dropdown(options=["cubic","dodecahedron","octahedron","triclinic"], value="cubic", description="Box type", style=_STY)
s_dist  = W.FloatText(value=1.2,  description="Box margin (nm)", style=_STY, layout=_NW())
# Salt: an explicit choice. The package default (md_standard.yaml) is 0.0 M =
# neutralise only; 0.15 M is offered as a preset, never applied implicitly.
_SALT = {"Neutralize only (0.0 M, package default)": 0.0, "Physiological (0.15 M)": 0.15, "Custom": None}
s_salt  = W.Dropdown(options=list(_SALT), value="Neutralize only (0.0 M, package default)",
                     description="Salt", style=_STY, layout=W.Layout(width="420px"))
s_ion   = W.FloatText(value=0.0,  description="Salt (M)",      style=_STY, layout=_NW())
# Ion species: NaCl or KCl, offered only where verified on a real run (GROMACS + GAFF2,
# 2026-09-27: genion took K and the run completed). Other force fields keep NaCl.
s_ions  = W.Dropdown(options=["NaCl", "KCl"], value="NaCl", description="Ions", style=_STY, layout=_NW())
def _salt_sync(*_):
    v = _SALT[s_salt.value]
    if v is not None: s_ion.value = v
    s_ion.disabled = v is not None
s_salt.observe(_salt_sync, names="value"); _salt_sync()
# OpenMM honours box type (cubic, dodecahedron, octahedron; it refuses triclinic), the box margin
# and the salt concentration, as GROMACS does (DD-267). The KCl choice stays GROMACS + GAFF2 only:
# it has only been verified there on a real run.
solv_note = W.HTML()
_BOXES = ["cubic", "dodecahedron", "octahedron", "triclinic"]
def _solv_sync(*_):
    omm = w_engine.value == "openmm"
    cur_box = s_box.value
    s_box.options = _BOXES[:3] if omm else _BOXES        # triclinic is refused on OpenMM
    s_box.value = cur_box if cur_box in s_box.options else "cubic"
    wshow(s_ions, not omm and w_ff.value == "GAFF2")
    solv_note.value = ("<span style='color:#888'>Counter-ions that neutralize the system are always added. "
                       "<b>Salt</b> adds bulk salt on top; the package default is none. "
                       + ("OpenMM sizes the box from the same margin as GROMACS, but counts the salt ions from the "
                          "water volume, so the ion numbers can differ slightly." if omm else "") + "</span>")
w_engine.observe(_solv_sync, names="value"); w_ff.observe(_solv_sync, names="value"); _solv_sync()
w_lres = W.Text(value="", description="Ligand resname", placeholder="auto-detect (or JZ4, A:JZ4:601)", style=_STY, layout=_TW())
w_hetpol = W.Dropdown(options=[("strip — drop non-water receptor heteroatoms (default)", "strip"),
                               ("refuse — stop if receptor contains cofactors/additives", "refuse")],
                      value="strip", description="Heteroatoms", style=_STY, layout=_TW())
cpx_adv_box = W.VBox([w_lres, w_hetpol, W.HTML("<span style='color:#888'>Set <b>Ligand resname</b> only if the complex PDB holds multiple HETATM residues; <b>Heteroatoms</b> controls whether non-water cofactors in derived receptors are stripped or refused.</span>")])
_adv = W.Accordion(children=[W.VBox([
    W.HBox([p_prod, p_temp, p_press]), W.HBox([p_nvt, p_npt, p_em]),
    W.HBox([p_dt, p_traj]), W.HBox([p_cons, p_tcoup]), W.HBox([p_pcoup]),
    W.HBox([s_box, s_dist]), W.HBox([s_salt, s_ion, s_ions]), solv_note,
    cpx_adv_box])])
_adv.set_title(0, "Protocol, water box & complex options (optional; package defaults)")
_adv.selected_index = None

# ---- analyses: all 12 of the package's DEFAULT_CAPABILITIES, on by default as
# ---- in a plain `md run` (dock2md.analysis_engine). Ligand-only ones are dropped
# ---- in apo; GROMACS-only ones (sasa, thermodynamics) are dropped on OpenMM.
def _cb(d): return W.Checkbox(value=True, description=d, indent=False, layout=W.Layout(width="300px"))
_an = {"rmsd": _cb("RMSD (structure drift)"),
       "rmsf": _cb("RMSF (residue flexibility)"),
       "radius_of_gyration": _cb("Radius of gyration (ligand; protein if apo)"),
       "dssp": _cb("Secondary structure (DSSP)"),
       "pca": _cb("PCA (main motions)"),
       "covariance": _cb("Covariance"),
       "dccm": _cb("Cross-correlation (DCCM)"),
       "thermodynamics": _cb("Thermodynamics (GROMACS only)"),
       "sasa": _cb("SASA (complex, GROMACS only)"),
       "interaction_persistence": _cb("Interaction persistence (complex)"),
       "ligand_rmsd": _cb("Ligand RMSD (complex)"),
       "ligand_com": _cb("Ligand drift, center of mass (complex)")}

# ---- execution ---------------------------------------------------------------
w_dev = W.Dropdown(options=["auto","gpu","cpu"], value="auto", description="Device", style=_STY)
dev_note = W.HTML()
def _dev_sync(*_):
    if w_engine.value == "gromacs":
        dev_note.value = ("<span style='color:#888'><b>auto</b> (recommended): GROMACS puts every calculation it "
                          "can on the GPU by itself. <b>gpu</b> forces the GPU (minimization keeps only short-range "
                          "forces there) and stops with an error on a GROMACS build without GPU support. "
                          "<b>cpu</b> keeps everything on the CPU.</span>")
    else:
        dev_note.value = ("<span style='color:#888'><b>auto</b> (recommended): OpenMM uses CUDA if it works, "
                          "otherwise another GPU platform, otherwise the CPU, and says which. <b>gpu</b> needs a "
                          "working CUDA or HIP platform and stops with an error if there is none. <b>cpu</b> forces "
                          "the CPU (small tests only). OpenMM needs complete chain ends in the receptor (e.g. OXT on "
                          "the last residue); GROMACS adds them itself.</span>")
w_dev.observe(_dev_sync, names="value"); w_engine.observe(_dev_sync, names="value"); _dev_sync()
w_nt  = W.IntText(value=2, description="CPU threads", style=_STY, layout=_NW())
# Rough production-time estimate, shown outside the collapsed protocol accordion. Rates were measured on
# 2026-11-10 with GAFF2 on a docked small-molecule complex (system size not recorded): GROMACS 1.7 ns/day on the
# 2-CPU runtime, 92.7 ns/day on a T4; OpenMM about 75 ns/day on the T4. A bigger system is slower, so this is a
# guide, not a promise.
_HAS_GPU = subprocess.run("nvidia-smi -L", shell=True, capture_output=True).returncode == 0
run_est = W.HTML()
def _fmt_dur(days):
    if days >= 1.5: return f"about {days:.0f} days" if days >= 10 else f"about {days:.1f} days"
    if days * 24 >= 1.5: return f"about {days * 24:.0f} hours"
    return f"about {max(days * 24 * 60, 1):.0f} minutes"
def _est_sync(*_):
    ns = max(p_prod.value, 0.0)
    on_gpu = _HAS_GPU and w_dev.value != "cpu"
    if on_gpu:
        rate = 75.0 if w_engine.value == "openmm" else 92.7
        run_est.value = (f"<span style='color:#888'><b>Estimated production time:</b> {_fmt_dur(ns / rate)} on a T4 GPU "
                         f"(about {rate:.0f} ns/day measured for a protein with one small ligand; larger systems are slower).</span>")
    else:
        days = ns / 1.7
        warn = days >= 0.25
        run_est.value = (f"<div style='color:{'#b45309' if warn else '#888'}'>"
                         f"{'&#9888; ' if warn else ''}<b>Estimated production time on this CPU runtime: {_fmt_dur(days)}</b> "
                         f"(about 1.7 ns/day measured on 2 CPUs with GROMACS; OpenMM CPU speed varies, and a T4 GPU does ~75–90 ns/day). "
                         + ("The default 10 ns is meant for a GPU: on a CPU runtime lower <b>Production (ns)</b> under "
                            "<i>Protocol and water box</i> first, or switch to a GPU runtime (Runtime &rarr; Change runtime type)."
                            if days >= 1 else "") + "</div>")
for _w in (p_prod, w_dev, w_engine): _w.observe(_est_sync, names="value")
_est_sync()
t_ws  = W.Text(value=RUN_DIR, description="Workspace", style=_STY, layout=_TW())
w_rep = W.IntText(value=1, description="Replicas", style=_STY, layout=_NW())
w_res = W.Checkbox(value=False, indent=False, layout=W.Layout(width="560px", max_width="100%"),
                   description="Resume an interrupted run in this workspace")
exec_note = W.HTML("<span style='color:#888'><b>Replicas</b>: independent repeats of the same prepared system with fresh starting velocities, in <code>replica_NN/</code>; run time grows in proportion (≥3 replicas is common practice). "
                   "<b>Resume</b>: skips finished stages and continues an interrupted one from its last checkpoint; it refuses if the receptor, ligand, force field or protocol changed. Keep the workspace on Drive (§7) to survive "
                   "a runtime reset. <b>Keep this browser tab open:</b> the cell stays busy until the run finishes.</span>")

# ---- build the config from the current widget state --------------------------
def _build_cfg():
    engine = w_engine.value
    if w_mode.value not in ("complex", "apo"):
        return None, None, "Choose a Mode (complex or apo) first."
    ffam = w_ff.value
    apo, route = w_mode.value == "apo", w_route.value
    # Engine/force-field guardrails -- mirror the package's own scope (md_charmm.yaml,
    # md_apo.yaml) so a bad combo is caught here, not as a backend error mid-run.
    if ffam == "CHARMM36":
        if engine == "openmm" and apo:
            return None, None, "CHARMM36 apo runs use GROMACS. Switch Engine to gromacs, or pick GAFF2/OpenFF."
        if engine == "openmm" and route not in _ROUTES_OPENMM:
            return None, None, "On OpenMM, CHARMM36 takes a CHARMM-GUI job (one or two). Switch Engine to gromacs for .str/.mol2 input."
        if engine == "gromacs" and not t_ffdir.value.strip():
            return None, None, "GROMACS + CHARMM36 needs the CHARMM36 port folder (the .ff folder). Fill in that row, or click Get CHARMM36 files."
    caps = [k for k, cb in _an.items() if cb.value]
    if w_mode.value == "apo":
        # ligand-required capabilities (analysis_engine._LIGAND_REQUIRED_CAPABILITIES)
        caps = [c for c in caps if c not in ("sasa", "interaction_persistence", "ligand_com", "ligand_rmsd")]
    if engine == "openmm":
        # These run gmx sasa / gmx energy, so the package refuses them on OpenMM
        # (DD-124; mirrors dock2md.md_workflow_config._GROMACS_ONLY_CAPABILITIES).
        caps = [c for c in caps if c not in ("sasa", "thermodynamics")]
    ff = {"family": ffam}
    if ffam == "CHARMM36":
        # DD-167 spelling (input: / force_field.charmm36:) -- never mixed with the old one.
        _ln = w_ident.value.strip()
        c36 = {"enabled": True}
        if not apo and route in ("complex_cgenff", "receptor_and_pose_cgenff"):   # CHARMM-GUI jobs name it themselves
            c36["ligand_name"] = _ln if (_ln.isalnum() and 1 <= len(_ln) <= 4) else "LIG"
        if engine == "gromacs":
            c36["ff_dir"] = t_ffdir.value.strip()
            if not apo and t_cg2g.value.strip(): c36["cgenff_charmm2gmx_script"] = t_cg2g.value.strip()
        ff = {"charmm36": c36}
    lrn = w_lres.value.strip()
    common = {"engine": engine, "force_field": ff,
              **({"heteroatoms": {"policy": w_hetpol.value}} if (not apo and w_hetpol.value != "strip") else {}),
              "protocol": {"production_length_ns": p_prod.value, "temperature_k": p_temp.value,
                           "pressure_bar": p_press.value, "nvt_length_ps": p_nvt.value,
                           "npt_length_ps": p_npt.value, "em_nsteps": p_em.value,
                           "timestep_fs": p_dt.value, "constraints": p_cons.value,
                           "trajectory_interval_ps": p_traj.value, "tcoupl": p_tcoup.value,
                           "pcoupl": p_pcoup.value, "pcoupltype": "isotropic"},
              "solvation": {"box": {"type": s_box.value, "distance_nm": s_dist.value},
                            "ions": {"concentration_m": s_ion.value,
                                     **({"positive": "K", "negative": "CL"}
                                        if engine == "gromacs" and ffam == "GAFF2" and s_ions.value == "KCl" else {})}},
              "analysis": {"capabilities": caps},
              "output": {"workspace": t_ws.value},
              "execution": {"replicas": max(1, int(w_rep.value)), "resume": bool(w_res.value)}}
    if ffam == "CHARMM36":
        _id = {"identifier": w_ident.value} if w_ident.value.strip() else {}
        if apo:
            # The DD-167 spelling (input.apo + force_field.charmm36) is refused by the loader
            # although md_apo.yaml documents it (FINDINGS F-18); the older spelling works.
            cfg = {"system": {"mode": "apo", **_id}, "receptor": t_apo.value,
                   **dict(common, force_field={"family": "CGenFF", "ff_dir": t_ffdir.value.strip()})}
            inp = None
        elif route == "charmm_gui":
            inp = {"charmm_gui": {"enabled": True, "directory": t_cgui.value, **_id,
                                  **({"ligand_resname": lrn} if lrn else {})}}
        elif route == "charmm_gui_split":
            inp = {"charmm_gui_split": {"enabled": True, "receptor_directory": t_cgrec.value,
                                        "ligand_directory": t_cglig.value, "pose": t_pose.value, **_id,
                                        **({"ligand_resname": lrn} if lrn else {})}}
            if t_cgmol2.value.strip():   # only when the ligand job holds more than one .mol2
                inp["charmm_gui_split"]["ligand_mol2"] = t_cgmol2.value.strip()
        elif route == "complex_cgenff":
            inp = {"complex_cgenff": {"enabled": True, "file": t_complex.value, "reference": t_ref.value,
                                      "str": t_str.value, "mol2": t_mol2.value, **_id,
                                      **({"resname": lrn} if lrn else {})}}
        else:
            inp = {"receptor_and_pose_cgenff": {"enabled": True, "receptor": t_recep.value, "pose": t_pose.value,
                                                "reference": t_ref.value, "str": t_str.value,
                                                "mol2": t_mol2.value, **_id,
                                                **({"resname": lrn} if lrn else {})}}
        if inp is not None: cfg = {"input": inp, **common}
    elif w_mode.value == "apo":
        cfg = {"system": {"mode": "apo", "identifier": w_ident.value}, "receptor": t_apo.value, **common}
    else:
        lig = {"identifier": w_ident.value, "reference": t_ref.value, **({"resname": lrn} if lrn else {})}
        if w_cstyle.value.startswith("one"):
            cfg = {"complex": t_complex.value, "ligand": lig, **common}
        else:
            lig["docked_complex"] = t_pose.value
            cfg = {"receptor": t_recep.value, "ligand": lig, **common}
    return cfg, f"{CONFIG_DIR}/md_setup.yaml", None

def _write_cfg():
    cfg, path, err = _build_cfg()
    if err: return None, None, err
    os.makedirs(CONFIG_DIR, exist_ok=True)
    with open(path, "w") as f: yaml.safe_dump(cfg, f, sort_keys=False)
    return cfg, path, None

out = W.Output()
b_yaml = W.Button(description="Show MD settings (YAML)", icon="eye", layout=W.Layout(width="250px"))
b_run  = W.Button(description="Build & Run MD", icon="play", button_style="success",
                  layout=W.Layout(width="200px"))
def _on_yaml(_):
    out.clear_output()
    with out:
        cfg, path, err = _write_cfg()
        if err: print("✗", err); return
        print("Generated MD config → " + path + "\n")
        print(yaml.safe_dump(cfg, sort_keys=False))
_MD_PHASES = ["Preparing system", "Energy minimization", "NVT equilibration",
              "NPT equilibration", "Production MD", "Trajectory analysis"]
_MD_MARK = [("minim", 1), ("nvt", 2), ("npt", 3), ("production", 4),
            ("analysis", 5), ("rmsd", 5), ("rmsf", 5)]
def _on_run(_):
    out.clear_output()
    cfg, path, err = _write_cfg()
    if err:
        with out: print("✗", err); return
    prog = Progress("Stage 6 · Molecular dynamics (%s, %s)" % (w_mode.value, w_ff.value),
                    steps=_MD_PHASES)
    with out: display(prog.widget())
    prog.start("Preparing system")
    _seen = {0}; _hint = {"cap": False}
    def _advance(line):
        low = line.lower()
        if "terminal capping group" in low: _hint["cap"] = True
        for kw, idx in _MD_MARK:
            if kw in low and idx not in _seen and idx >= prog.cur:
                _seen.add(idx); prog.step(_MD_PHASES[idx]); prog.update(_MD_PHASES[idx] + " ..."); break
    md_cmd = DOCK2MD + ["md", "run", path, "--device", w_dev.value]
    if w_engine.value == "gromacs":          # GROMACS mdrun's thread count; OpenMM ignores it
        md_cmd += ["--threads", str(w_nt.value)]   # (--nt is its deprecated alias)
    # Live progress (GROMACS only): poll the package's read-only `md progress`, which
    # parses the running stage's .log/.mdp, every 30 s into one status line.
    live, stop = W.HTML(), threading.Event()
    ws = cfg["output"]["workspace"]   # the run's own workspace, fixed at launch (the field may be edited meanwhile)
    def _poll():
        while not stop.wait(30):
            dirs = [d for d in [ws] + sorted(glob.glob(ws + "/replica_*")) if os.path.isdir(d + "/sim")]
            if not dirs: continue
            cur = max(dirs, key=lambda d: os.path.getmtime(d + "/sim"))
            try:
                r = subprocess.run(DOCK2MD + ["md", "progress", cur], capture_output=True, text=True, timeout=60,
                                   env=dict(os.environ, MPLBACKEND="Agg"))   # F-35: the inline backend is not importable here
            except Exception:
                continue
            f = dict(l.split(": ", 1) for l in r.stdout.splitlines() if ": " in l)
            if "Stage" not in f: continue
            where = f"{os.path.basename(cur)} · " if cur != ws else ""
            live.value = ("<span style='color:#555'>&#9201; " + where + f"{f['Stage']}: {f.get('Progress', '?')}"
                          + (f" · {f['Simulation']}" if "Simulation" in f else f" · {f['Steps']}" if f.get("Steps") else "")
                          + (f" · ETA {f['Stage ETA'].lstrip('~')}" if "Stage ETA" in f else "") + "</span>")
    if w_engine.value == "gromacs":
        with out: display(live)
        threading.Thread(target=_poll, daemon=True).start()
    try:
        with out:
            rc = sh_stream(md_cmd, on_line=_advance)
    finally:
        stop.set(); live.value = ""
    prog.finish(ok=(rc == 0))
    if rc != 0 and _hint["cap"]:
        with out:
            print("→ OpenMM needs complete chain ends: a residue at a chain terminus lacks its terminal\n"
                  "   atoms (e.g. OXT on the last residue). Use Engine = gromacs, which adds termini\n"
                  "   itself, or supply a receptor/complex whose chain ends are complete.")
    if rc == 0:
        WORKFLOW_STATE["md_workspace"] = ws      # Stage 7 shows this run by default (not the field, which may have been edited)
        with out: display(published_badge(ws + " (MD run outputs)"))
# `dock2md md prepare`: the same parameterization -> topology -> solvation -> ions as
# a run, then stop -- a ready-to-simulate .top/.gro under <workspace>/prep/ (for your own
# cluster, or to check the inputs on a CPU runtime before paying for a GPU).
b_prep = W.Button(description="Prepare only", icon="cubes", layout=W.Layout(width="160px"),
                  tooltip="Build the solvated, neutralized system (<workspace>/prep/) without simulating")
def _on_prep(_):
    out.clear_output()
    cfg, path, err = _write_cfg()
    if err:
        with out: print("✗", err); return
    ws = cfg["output"]["workspace"]   # the workspace this config was written with
    with out:
        rc = sh_stream(DOCK2MD + ["md", "prepare", path])
        if rc == 0:
            pf = sorted(glob.glob(os.path.join(ws, "prep", "*.top")) + glob.glob(os.path.join(ws, "prep", "*.gro")))
            print("✓ System prepared:", ", ".join(os.path.basename(f) for f in pf) or "(see prep/)", "in", ws + "/prep")
b_yaml.on_click(_on_yaml)
b_run.on_click(lambda b: run_with_busy_guard(b, lambda: _on_run(b)))
b_prep.on_click(lambda b: run_with_busy_guard(b, lambda: _on_prep(b)))

# everything past engine+mode lives in `body`, hidden until a Mode is chosen
body = W.VBox([
    section_header("Step 2 · Force field &amp; inputs"),
    W.HBox([w_ff]), w_ident,
    form_area, _adv, run_est,
    section_header("Analyses"),
    W.GridBox(list(_an.values()), layout=W.Layout(grid_template_columns="repeat(3, 300px)")),
    section_header("Execution"), W.HBox([w_dev, w_nt, t_ws]), dev_note, W.HBox([w_rep]), w_res, exec_note,
    W.HBox([b_yaml, b_prep, b_run]), out,
])
def _gate(*_):
    ready = w_mode.value in ("complex", "apo")
    body.layout.display = "" if ready else "none"
    if ready: _render()
w_mode.observe(_gate, names="value")
_gate()   # start collapsed: only engine + mode show until a mode is picked
display(W.VBox([
    form_ready("MD form ready. Choose Engine and Mode first."),
    section_header("Step 1 · Engine &amp; mode"),
    W.HTML("<span style='color:#888'><b>complex</b> = protein + ligand · <b>apo</b> = protein alone.</span>"),
    W.HBox([w_engine, w_mode]), eng_note,
    body,
]))
''', {"__FF_GROMACS__": pylist(FF_GROMACS), "__FF_OPENMM__": pylist(FF_OPENMM)})

# --- Stage 7 · MD ANALYSIS ----------------------------------------------------
md(r"""
---
# 📊 Stage 7 · MD analysis
**Inspect the summary metrics, plots, and 3D structures written by Stage 6 without recomputing the trajectory.**

- **Summary & contacts:** reports whether protein RMSD and radius of gyration reached a plateau in the second half of production, and highlights the most persistent protein–ligand contact by frame occupancy.
- **Units:** distances are in `nm` (`1 nm = 10 Å`); in complex simulations, radius of gyration is reported for the ligand rather than the protein.""")

code(r'''
#@title Stage 7 · MD run summary and plots { display-mode: "form" }
#@markdown Leave RUN_DIR_VIEW blank to show the last MD run from Stage 6, or give any folder
#@markdown that contains a `run_manifest.json`.
RUN_DIR_VIEW = ""  #@param {type:"string"}
import os, json, glob
if not RUN_DIR_VIEW.strip():
    RUN_DIR_VIEW = (globals().get("WORKFLOW_STATE") or {}).get("md_workspace", "/content/project/run")
mans = glob.glob(f"{RUN_DIR_VIEW}/**/run_manifest.json", recursive=True)
if not mans:
    print("✗ No finished MD run (run_manifest.json) found under", RUN_DIR_VIEW, "→ run Stage 6 (MD) first, or set RUN_DIR_VIEW to a run folder.")
else:
    m = json.load(open(sorted(mans)[0]))
    print("Run manifest:", sorted(mans)[0])
    print("  command     :", m.get("command"))
    prov = (m.get("provenance") or {})
    if prov.get("dependency_versions"):
        print("  key versions:", ", ".join(f"{k} {v}" for k, v in list(prov["dependency_versions"].items())[:6]))
    stage = m.get("md_stage") or {}
    an = stage.get("analysis") or stage.get("analyses") or {}
    if an:
        print("\n  Analyses:")
        print("   ", json.dumps(an, indent=2)[:1500])
    led = glob.glob(f"{RUN_DIR_VIEW}/**/md.ledger.csv", recursive=True)
    if led:
        import csv
        done = [r for r in csv.DictReader(open(sorted(led)[0])) if r.get("status") == "completed"]
        if done:
            print("  stages      :", " · ".join(f"{r['stage']} {float(r['wall_seconds'] or 0):.0f} s" for r in done))
    rep = glob.glob(f"{RUN_DIR_VIEW}/**/report.md", recursive=True)
    if rep:
        # Render the report's Summary section; the full report sits in a collapsed panel.
        import re, ipywidgets as W
        from IPython.display import Markdown, display
        txt = open(sorted(rep)[0]).read()
        sm = re.search(r"^## Summary\s*\n(.*?)(?=^## |\Z)", txt, re.S | re.M)
        display(Markdown("**Summary** (from `" + sorted(rep)[0] + "`)\n\n" + (sm.group(1).strip() if sm else "_no Summary section_")))
        full = W.Output()
        with full: display(Markdown(txt))
        acc = W.Accordion(children=[full]); acc.set_title(0, "Full analysis report"); acc.selected_index = None
        display(acc)
    # Figures: the package's own `md plot` (RMSD / RMSF / Rg / SASA / ligand RMSD), replicas overlaid.
    import subprocess
    from IPython.display import Image
    fig_dir = os.path.join(RUN_DIR_VIEW, "figures")
    for metric in ("rmsd", "rmsf", "radius_of_gyration", "sasa", "ligand_rmsd"):
        csvs = sorted(glob.glob(f"{RUN_DIR_VIEW}/**/analysis/{metric}.csv", recursive=True))
        if not csvs: continue
        old = sorted(glob.glob(os.path.join(fig_dir, metric, "*.png")))
        if old and os.path.getmtime(old[0]) > max(os.path.getmtime(c) for c in csvs):
            display(Image(filename=old[0], width=620)); continue   # already drawn from these data
        args = DOCK2MD + ["md", "plot", "--metric", metric, "--out", os.path.join(fig_dir, metric), "--figure", "png"]
        for c in csvs:
            rel = os.path.relpath(os.path.dirname(os.path.dirname(c)), RUN_DIR_VIEW)
            args += ["--series", f"{c}={'run' if rel == '.' else rel}"]
        r = subprocess.run([str(a) for a in args], capture_output=True, text=True,
                           env=dict(os.environ, MPLBACKEND="Agg"))   # Colab's inline backend breaks conda's matplotlib
        pngs = sorted(glob.glob(os.path.join(fig_dir, metric, "*.png")))
        if r.returncode == 0 and pngs: display(Image(filename=pngs[0], width=620))
        else: print(f"({metric} figure not drawn: {(r.stderr or r.stdout).strip().splitlines()[-1:] or ['no output']})")
''')

code(r'''
#@title Stage 7 · 3D structure viewer { display-mode: "form" }
#@markdown Shows any PDB file: a complex, an MD frame or a receptor. Leave PDB_TO_VIEW blank
#@markdown to show the complex lined up for MD (the top hit), or else the first saved complex.
PDB_TO_VIEW = ""  #@param {type:"string"}
import os, glob, subprocess
path = PDB_TO_VIEW.strip()
if not path:
    _ws = globals().get("WORKFLOW_STATE", {})
    _pub = _ws.get("complexes")
    _cands = [_ws["top_complex"]] if _ws.get("top_complex") else []
    _cands += sorted(glob.glob(os.path.join(_pub, "**", "*.pdb"), recursive=True)) if _pub else []
    if not _cands:
        _cands = sorted(glob.glob("/content/project/**/*.pdb", recursive=True), key=os.path.getmtime, reverse=True)
    path = _cands[0] if _cands else ""
if not path or not os.path.isfile(path):
    print("ℹ Nothing to show yet: " + (f"'{path}' does not exist." if path else "no PDB in the workspace.")
          + "\n  → Run Stage 4 (complexes) first, or set PDB_TO_VIEW to a .pdb file.")
else:
    try: import py3Dmol
    except ImportError:
        subprocess.run([sys.executable, "-m", "pip", "install", "-q", "py3Dmol"]); import py3Dmol
    print("Showing:", path)
    v = py3Dmol.view(width=820, height=520)
    v.addModel(open(path).read(), "pdb")
    v.setStyle({"cartoon": {"color": "spectrum"}})
    v.addStyle({"hetflag": True}, {"stick": {"radius": 0.2}})
    v.zoomTo({"hetflag": True}); v.show()
''')

# --- Stage 8 · MODEL-READY DATASET ---------------------------------------------
md(r"""
---
# 🧮 Stage 8 · Model-ready dataset *(optional)*
**Package results from Stages 5–7 into a single ML/QSAR-ready dataset folder without re-docking, re-simulating, or training.**

- **Outputs:** `compounds.csv` (one row per compound/pose with docking score, activity label, and Murcko scaffold), interaction-feature matrices, optional MD occupancy (`md_simulated`), and `DATASET_CARD.md`.
- **Label matching:** automatically matches on `molecule_chembl_id` (preferred) or `identifier`, or override in **Advanced** (`--label-id-column`).
- **Pharmacophore query (`--pharmacophore`):** experimental and disabled by default (not validated to outperform heavy-atom size in held-out screening); enable only for exploratory inspection.""")

codeui(r'''
#@title ▶ Stage 8 · Open form { display-mode: "form" }
import os, glob, json, time
import ipywidgets as W
from IPython.display import display, Markdown

r_icsv, t_icsv = file_row("Interactions CSV", OUT_DIR + "/interactions.csv", "interactions", dest_dir=OUT_DIR)
r_act,  t_act  = file_row("Actives CSV", "", "chembl_actives", dest_dir=OUT_DIR)
r_ina,  t_ina  = file_row("Inactives CSV", "", "chembl_inactives", dest_dir=OUT_DIR)
lab_note = W.HTML("<span style='color:#888'>Optional. ChEMBL CSVs from Stage 2 or any label CSV with <code>molecule_chembl_id</code>, <code>identifier</code>, or a custom column in Advanced (<code>--label-id-column</code>). Without them, compounds stay unlabeled.</span>")

_MD_NONE, _MD_DIR, _MD_CSV = "No MD", "MD runs folder", "Runs CSV (identifier,pose,workspace)"
_ws = (WORKFLOW_STATE.get("md_workspace") or "").rstrip("/")
def _inside(path, folder):
    """True when `path` is `folder` or lies under it."""
    p, f = os.path.abspath(path), os.path.abspath(folder)
    return p == f or p.startswith(f + os.sep)
_md_default = _ws if _ws and not _inside(_ws, RUN_DIR) else RUN_DIR
_has_md = bool(glob.glob(f"{_md_default}/**/run_manifest.json", recursive=True))
w_md   = W.Dropdown(options=[_MD_NONE, _MD_DIR, _MD_CSV], value=_MD_DIR if _has_md else _MD_NONE,
                    description="MD", style=STY, layout=W.Layout(width="420px", max_width="100%"))
r_md, t_md = file_row("→ path", _md_default if _has_md else "", None, dest_dir=CONFIG_DIR)
md_note = W.HTML()
def _md_sync(*_):
    mode = w_md.value
    show = mode != _MD_NONE
    wshow(r_md, show); wshow(md_note, show)
    if len(r_md.children) > 1:
        wshow(r_md.children[1], mode == _MD_CSV)
    if mode == _MD_CSV:
        if t_md.value.strip() == _md_default:
            t_md.value = ""
        t_md.placeholder = "/content/project/configs/md_runs.csv"
        md_note.value = "<span style='color:#888'>Path or upload a CSV with columns <code>identifier,pose,workspace</code> listing each finished MD workspace explicitly.</span>"
    elif mode == _MD_DIR:
        if not t_md.value.strip():
            t_md.value = _md_default
        t_md.placeholder = _md_default
        md_note.value = ("<span style='color:#888'>Folder of MD runs matched to poses via <code>complexes/</code> beside the interactions CSV; unfinished runs are skipped with a warning.</span>")
w_md.observe(_md_sync, names="value"); _md_sync()

cb_ph  = W.Checkbox(value=False, indent=False, layout=W.Layout(width="560px", max_width="100%"),
                    description="Also write experimental Pharmit pharmacophore query (pharmacophore.json)")
t_lidc = W.Text(value="", description="Label ID column", placeholder="auto (molecule_chembl_id / identifier)", style=STY, layout=TW())
r_fschema, t_fschema = file_row("Feature schema CSV", "", None, dest_dir=OUT_DIR)
_adv8 = W.Accordion(children=[W.VBox([t_lidc, r_fschema, W.HTML(
    "<span style='color:#888'><b>Label ID column</b> overrides CSV label matching (<code>--label-id-column</code>). "
    "<b>Feature schema CSV</b> locks columns to an earlier dataset's <code>feature_schema.csv</code> (<code>--feature-schema-input</code>).</span>")])])
_adv8.set_title(0, "Advanced (optional): label ID column · feature schema alignment")
_adv8.selected_index = None

t_out  = W.Text(value=OUT_DIR + "/model_dataset", description="Output", style=STY, layout=TW())
b_run  = W.Button(description="Build dataset", icon="play", button_style="success", layout=W.Layout(width="220px"))
out    = W.Output()

def _show_dataset(odir):
    import pandas as pd
    df = pd.read_csv(f"{odir}/compounds.csv", dtype=str, keep_default_na=False)
    p1 = df[df["pose"].isin(["1", ""])]
    lab = p1["activity_class"].replace("", "unlabeled").value_counts().to_dict()
    print(f"✓ {p1['identifier'].nunique()} compounds, {len(df)} rows; labels (pose 1): "
          + ", ".join(f"{k} {v}" for k, v in lab.items()))
    sim = df["md_simulated"].value_counts().to_dict() if "md_simulated" in df.columns else {}
    if "1" in sim or "0" in sim:
        print(f"  MD: {sim.get('1', 0)} of {len(df)} rows simulated (md_simulated = 1).")
    cols = [c for c in ("identifier", "pose", "status", "score_value", "activity_class", "pchembl_median",
                        "murcko_scaffold", "md_simulated") if c in df.columns]
    display(df[cols].head(10))
    acc = W.Accordion(children=[W.Output()]); acc.set_title(0, "Dataset card (DATASET_CARD.md)")
    acc.selected_index = None
    with acc.children[0]: display(Markdown(open(f"{odir}/DATASET_CARD.md").read()))
    display(acc)

def _on_run(_):
    out.clear_output()
    icsv, odir = t_icsv.value.strip(), t_out.value.strip().rstrip("/")
    with out:
        if not os.path.isfile(icsv):
            print("✗ Interactions CSV not found:", icsv, "\n  → Run Stage 5 first."); return
        if t_fschema.value.strip() and not os.path.isfile(t_fschema.value.strip()):
            print("✗ Feature schema CSV not found:", t_fschema.value); return
        _ins = [x for x in (icsv, t_act.value.strip(), t_ina.value.strip(), t_fschema.value.strip(),
                            t_md.value.strip() if w_md.value != _MD_NONE else "") if x]
        _ins.append(os.path.join(os.path.dirname(icsv), "complexes"))
        if any(_inside(x, odir) for x in _ins):
            print("✗ The output folder", odir, "contains an input of this build."
                  "\n  → Pick a separate folder, for example", OUT_DIR + "/model_dataset"); return
    args = DOCK2MD + ["export-dataset", "-i", icsv, "-o", odir]
    flag(args, "--actives", t_act.value.strip())
    flag(args, "--inactives", t_ina.value.strip())
    flag(args, "--label-id-column", t_lidc.value.strip())
    flag(args, "--feature-schema-input", t_fschema.value.strip())
    if w_md.value != _MD_NONE: flag(args, "--md-runs", t_md.value.strip())
    flag(args, "--pharmacophore", cb_ph.value, is_bool=True)
    if os.path.isdir(odir) and os.listdir(odir):
        _prev = os.path.join(os.path.dirname(odir), "previous_runs",
                             os.path.basename(odir) + "_" + time.strftime("%Y%m%d-%H%M%S"))
        os.makedirs(os.path.dirname(_prev), exist_ok=True); os.rename(odir, _prev)
        with out: print(f"ℹ The previous dataset was moved to {_prev}.")
    prog = Progress("Stage 8 · Model-ready dataset")
    with out: display(prog.widget())
    prog.start("Building the dataset ...")
    with out: rc = sh_stream(args)
    prog.finish(ok=(rc == 0))
    if rc != 0:
        cx = os.path.join(os.path.dirname(icsv), "complexes")
        if w_md.value == _MD_DIR and not os.path.isdir(cx):
            with out: print(f"→ No {cx}: build the complexes there in Stage 4 (its default), or tick "
                            "'Keep reconstructed complexes' in Stage 5, before running MD.")
        return
    publish("dataset", odir)
    with out:
        print(); _show_dataset(odir)
        display(published_badge(odir))
b_run.on_click(lambda b: run_with_busy_guard(b, lambda: _on_run(b)))

display(W.VBox([
    form_ready(), section_header("Input"), r_icsv,
    section_header("Activity labels (optional)"), r_act, r_ina, lab_note,
    section_header("MD occupancy (optional)"), w_md, r_md, md_note,
    _adv8,
    section_header("Output"), cb_ph, t_out, b_run, out,
]))
''')

# --- Stage 9 · DOWNLOAD --------------------------------------------------------
md(r"""
---
# 📦 Stage 9 · Download
**Bundle selected results, configuration files, and provenance into a single downloadable archive.**

- **Included provenance:** generates a **Reproducibility Card** (`reproducibility_card.md`/`.json`) listing the Dock2MD version/commit, RDKit/PLIP/Open Babel/docking/MD tool versions, GPU info, `configs/commands.log`, YAML configs, and `run_manifest.json` records.
- **Methods & citations:** each docking and MD folder also includes a methods-ready `PROVENANCE.md` and tool-specific `CITATION.txt`.""")

codeui(r'''
#@title ▶ Stage 9 · Open form { display-mode: "form" }
import os, re, json, glob, zipfile, subprocess, datetime, importlib
import ipywidgets as W
from IPython.display import display
NOTEBOOK_VERSION = "__NB_VERSION__"

_pub = lambda k: ((globals().get("WORKFLOW_STATE") or {}).get(k) or "").rstrip("/")
_uniq = lambda xs: [x for i, x in enumerate(xs) if x and os.path.exists(x)
                    and os.path.abspath(x) not in map(os.path.abspath, xs[:i])]
_TRAJ_EXTS = (".xtc", ".trr", ".dcd")
_md_roots = lambda: _uniq([RUN_DIR, _pub("md_workspace")])
_dock_pub_root = (lambda p: (os.path.dirname(p) if os.path.basename(p) == "poses" else p) if p else "")(_pub("poses"))
_CATS = {
    "Receptor / inputs":                             (_uniq([RECEPTOR_DIR, _pub("receptor")]), None),
    "Ligand library":                                (_uniq([LIGAND_DIR, _pub("ligands")]), None),
    "Docking output (poses, ligands, summary)":      (_uniq([DOCKING_DIR, _dock_pub_root, _pub("poses")]), None),
    "Reconstructed ligands (Stage 4b)":              (_uniq([RECON_LIG_DIR, _pub("md_reference")]), None),
    "ChEMBL curation (Stage 2)":                     (_uniq([os.path.join(WORKSPACE, "chembl"), os.path.dirname(_pub("chembl_actives")) if _pub("chembl_actives") else ""]), None),
    "Validation & rescoring (Stages 3b / 3c)":       (_uniq([os.path.join(OUT_DIR, "validation"), _pub("validation"), os.path.join(WORKSPACE, "rescoring"), _pub("rescoring")]), None),
    "CHARMM-GUI unpacked inputs":                    ([os.path.join(WORKSPACE, "charmm_gui")], None),
    "Complexes, interactions & ranking":             (_uniq([OUT_DIR, _pub("complexes"), _pub("top_complex"), _pub("interactions"), _pub("ranking")]), None),
    "MD run (configs, manifests, analysis — small)": (_md_roots(), lambda p: not p.lower().endswith(_TRAJ_EXTS)),
    "MD trajectories (large: .xtc / .trr / .dcd)":   (_md_roots(), lambda p: p.lower().endswith(_TRAJ_EXTS)),
    "Model-ready dataset (Stage 8)":                 (_uniq([OUT_DIR + "/model_dataset", _pub("dataset")]), None),
    "Settings & command log (YAML + commands.log)":  ([CONFIG_DIR], None),
}
def _files(spec):
    dirs, pred = spec
    for d in dirs:
        if os.path.isfile(d):
            if pred is None or pred(d): yield d
        else:
            for p in glob.glob(f"{d}/**/*", recursive=True):
                if os.path.isfile(p) and (pred is None or pred(p)): yield p
def _arc(p):   # path inside the zip: workspace-relative, or external/<absolute path>
    rel = os.path.relpath(p, WORKSPACE)
    return rel if not rel.startswith("..") else "external/" + p.lstrip("/")
def _stats(spec):
    fs = list(_files(spec))
    return len(fs), sum(os.path.getsize(p) for p in fs)

_rows, _boxes = [], {}
for _label, _spec in _CATS.items():
    _n, _sz = _stats(_spec)
    _default_on = (_n > 0) and not ("trajectories" in _label.lower() and _sz > 50_000_000)
    _cb = W.Checkbox(value=_default_on, description=_label, indent=False,
                     disabled=(_n == 0), layout=W.Layout(width="440px"))
    _boxes[_label] = (_cb, _spec)
    _hint = (f"<span style='color:#888'>{_n} files · {_sz/1e6:.1f} MB</span>"
             if _n else "<span style='color:#bbb'>empty</span>")
    _rows.append(W.HBox([_cb, W.HTML(_hint)]))
card_cb = W.Checkbox(value=True, description="Reproducibility Card (versions and settings; recommended)",
                     indent=False, layout=W.Layout(width="440px"))

def _write_card():
    def _v(mod):
        try:
            import importlib.metadata as _md
            return _md.version({"openff.toolkit": "openff-toolkit", "admet_ai": "admet-ai"}.get(mod, mod))
        except Exception: pass
        try: return getattr(importlib.import_module(mod), "__version__", "(installed)")
        except Exception: return None
    def _tool(cmd):
        r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
        return (r.stdout or r.stderr).strip().splitlines()[0] if r.returncode == 0 and (r.stdout or r.stderr).strip() else None
    try:
        import importlib.metadata as _m; dv = _m.version("dock2md")
    except Exception: dv = "unknown"
    gc = subprocess.run(["git","-C","/content/Dock2MD","rev-parse","--short","HEAD"],
                        capture_output=True, text=True).stdout.strip() or "unknown"
    configs   = sorted(glob.glob(f"{CONFIG_DIR}/*.y*ml"))
    cmd_log   = os.path.join(CONFIG_DIR, "commands.log")
    manifests = sorted(glob.glob(f"{WORKSPACE}/**/run_manifest.json", recursive=True))
    card = {"project": PROJECT_NAME,
            "generated": datetime.datetime.now().isoformat(timespec="seconds"),
            "notebook_version": NOTEBOOK_VERSION, "dock2md_version": dv, "dock2md_git_commit": gc,
            "environment": {m: _v(m) for m in ["rdkit","plip","openbabel","meeko","spyrmsd","admet_ai","chemprop",
                                               "openff.toolkit","openmmforcefields","MDAnalysis","openmm","scipy"]},
            "tools": {k: v for k, v in {"vina": _tool("vina --version"), "smina": _tool("smina --version"),
                                        "gnina": _tool("gnina --version"), "rbdock": _tool("rbdock --version"),
                                        "autodock4": _tool("autodock4 -v"), "acpype": _tool("acpype -v"),
                                        "gmx": _tool("gmx --version 2>/dev/null | grep -m1 'GROMACS version'")}.items() if v},
            "gpu": subprocess.run("nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null",
                                  shell=True, capture_output=True, text=True).stdout.strip() or "none",
            "configs": [os.path.relpath(c, WORKSPACE) for c in configs],
            "commands_log": (os.path.relpath(cmd_log, WORKSPACE) if os.path.isfile(cmd_log) else None),
            "run_manifests": [os.path.relpath(x, WORKSPACE) for x in manifests]}
    with open(f"{WORKSPACE}/reproducibility_card.json", "w") as f: json.dump(card, f, indent=2)
    lines = [f"# Dock2MD Reproducibility Card — {PROJECT_NAME}", "",
             f"- **Generated:** {card['generated']}", f"- **Notebook:** {NOTEBOOK_VERSION}",
             f"- **Dock2MD:** {dv}  (git `{gc}`)", f"- **GPU:** {card['gpu']}", "",
             "## Environment", *[f"- {k}: {v}" for k, v in card["environment"].items() if v],
             *[f"- {k}: {v}" for k, v in card["tools"].items()], "",
             "## Configs", *([f"- `{c}`" for c in card["configs"]] or ["- (none)"]), "",
             *([f"## Command log", f"- `{card['commands_log']}`", ""] if card["commands_log"] else []),
             "## Run manifests", *([f"- `{c}`" for c in card["run_manifests"]] or ["- (none)"]), "",
             "_Full provenance (dependency versions, tool URLs, stage timings) lives in each "
             "run_manifest.json; PROVENANCE.md beside it is the readable, methods-ready version._"]
    with open(f"{WORKSPACE}/reproducibility_card.md", "w") as f: f.write("\n".join(lines) + "\n")
    return card

out = W.Output()
b_all  = W.Button(description="Select all", icon="check-square-o", layout=W.Layout(width="130px"))
b_none = W.Button(description="Select none", icon="square-o", layout=W.Layout(width="140px"))
b_dl   = W.Button(description="Zip & download", icon="download", button_style="success",
                  layout=W.Layout(width="220px"))
def _set_all(v):
    for cb, _ in _boxes.values():
        if not cb.disabled: cb.value = v
b_all.on_click(lambda _: _set_all(True)); b_none.on_click(lambda _: _set_all(False))
def _on_dl(_):
    out.clear_output()
    with out:
        sel = [(l, spec) for l, (cb, spec) in _boxes.items() if cb.value and not cb.disabled]
        if not sel and not card_cb.value:
            print("✗ Nothing ticked. Tick at least one item above."); return
        if card_cb.value: _write_card()
        safe_proj = re.sub(r"[^A-Za-z0-9._-]+", "_", str(PROJECT_NAME).strip()).strip("_") or "project"
        zpath = f"/content/Dock2MD_{safe_proj}.zip"
        with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as z:
            _done = set()
            for _label, spec in sel:
                for p in _files(spec):
                    arc = _arc(p)
                    if arc not in _done: _done.add(arc); z.write(p, arc)
            if card_cb.value:
                for cf in ("reproducibility_card.json", "reproducibility_card.md"):
                    fp = os.path.join(WORKSPACE, cf)
                    if os.path.isfile(fp): z.write(fp, cf)
        print("Included:", ", ".join(l for l, _ in sel) + (", Reproducibility card" if card_cb.value else ""))
        print(f"✓ Zipped {zpath}  ({os.path.getsize(zpath)/1e6:.1f} MB). Your browser download starts now.")
        try:
            from google.colab import files
            files.download(zpath)
        except Exception as exc:
            print(f"ℹ Archive saved at {zpath} (browser download unavailable here: {exc}).")
b_dl.on_click(lambda b: run_with_busy_guard(b, lambda: _on_dl(b)))

display(W.VBox([
    section_header("Choose what to download <span style='font-family:inherit;font-weight:400;font-size:.75em;color:#888'>(empty categories are grayed out)</span>"),
    *_rows, card_cb,
    W.HBox([b_all, b_none, b_dl]), out,
]))
''', {"__NB_VERSION__": NOTEBOOK_VERSION})

md(r"""### 💾 Keeping results across sessions
Colab deletes everything in `/content` when the runtime resets. Download the zip above, or connect
Google Drive (§7) and set your output folders there. For long MD runs, set the Stage 6 **Workspace**
to a Drive folder and tick **Resume** to carry on after a disconnect.""")

md(r"""### 📚 Credits and citing
Dock2MD orchestrates external scientific software; please cite each tool used in your workflow if you publish. Each
docking and MD run writes a `CITATION.txt` beside its results with exact tool versions and references, which Stage 9
includes in your archive.

AutoDock Vina, Smina, GNINA, rDock and AutoDock4 (docking) · Meeko (ligand preparation) · RDKit and Open Babel
(chemistry) · PLIP (interactions) · GROMACS and OpenMM (MD) · ACPYPE with AmberTools, and OpenFF (ligand
parameters) · ADMET-AI (property prediction) · PyMOL (overlay figure) · condacolab (Colab setup).

ChEMBL data from Stage 2 are licensed CC BY-SA 3.0: credit ChEMBL when you share them. To cite Dock2MD itself, cite
the [Research Square preprint (doi:10.21203/rs.3.rs-11917977/v1)](https://doi.org/10.21203/rs.3.rs-11917977/v1),
archived software releases on [Zenodo (Concept DOI: 10.5281/zenodo.24650807)](https://doi.org/10.5281/zenodo.24650807),
or use [`CITATION.cff`](https://github.com/MUShakibbb/Dock2MD/blob/main/CITATION.cff). Documentation and browser
workbenches are at [https://dock2md.pages.dev](https://dock2md.pages.dev).""")

md(r"""
---
### ⌨️ Advanced · run any Dock2MD command
For options the forms don't cover: type any `dock2md` command with your own arguments.""")

code(r'''
#@title Run any `dock2md …` command { display-mode: "form" }
#@markdown Type what comes after `dock2md`. Examples: `md run --help` ·
#@markdown `run --config /content/project/configs/docking_workflow.yaml --overwrite`
ARGS = "--help"  #@param {type:"string"}
import shlex
sh_stream(DOCK2MD + shlex.split(ARGS), verbose=True)
''')

md(r"""<sub>Maintainers: this notebook is generated by `colab/build_notebook.py` — edit that
file and rebuild; hand edits here are overwritten.</sub>""")

# =============================================================================
nb = {"cells": cells,
      "metadata": {"colab": {"provenance": [], "toc_visible": True},
                   "kernelspec": {"name": "python3", "display_name": "Python 3"},
                   "language_info": {"name": "python"}},
      "nbformat": 4, "nbformat_minor": 0}
out = pathlib.Path(__file__).resolve().parent / "dock2md.ipynb"
out.write_text(json.dumps(nb, indent=1, ensure_ascii=False) + "\n")
print(f"wrote {out} with {len(cells)} cells (notebook {NOTEBOOK_VERSION})")
