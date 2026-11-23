"""Dev-only helpers for testing the Colab notebook on a live runtime.

Load in a scratch cell of the notebook (after §3 has cloned Dock2MD):

    %run /content/Dock2MD/colab/dev/devtools.py

Then:
    TITLES()                      list code cells of the built notebook
    RUN("§4 ")                    run one cell by title prefix, in this kernel
    ui = FORM("▶ Stage 3 ·")      run a form cell and return its widgets/locals
    ui["t_rec"].value = "..."; print(SUBMIT(ui))    fill the form, press Run, read its output
    STATE()                       what is installed / cloned on this runtime
    STACK()                       chemistry stack: rdkit/openbabel/plip source+version, pip check
    LOGS("rdkit|openbabel")       grep the §4/§4b install logs
    FILES("/content/project")     newest files written under a folder

Form output goes into ipywidgets Output areas, which are not readable through the
MCP bridge; judge a form run by the files it writes (FILES) or by calling
`sh_stream` directly.
"""
import json, os, re, subprocess, time

NB = os.environ.get("D2M_NOTEBOOK", "/content/Dock2MD/colab/dock2md.ipynb")


def _rebuild():
    # The builder is the source of truth: rebuild so cells match the checkout.
    subprocess.run(["python", "colab/build_notebook.py"], cwd=os.path.dirname(os.path.dirname(NB)),
                   capture_output=True, text=True)


def _cells():
    return [c for c in json.load(open(NB))["cells"] if c["cell_type"] == "code"]


def _title(src):
    m = re.search(r"#@title (.+?)(\{|$)", src, re.M)
    return m.group(1).strip() if m else src[:60].replace("\n", " ")


def TITLES(rebuild=False):
    if rebuild: _rebuild()
    for i, c in enumerate(_cells()):
        print(i, _title("".join(c["source"])))


def _src(prefix):
    hits = [c for c in _cells() if re.search(r"#@title\s*" + re.escape(prefix), "".join(c["source"]))]
    assert len(hits) == 1, f"{len(hits)} cells match {prefix!r}"
    return "".join(hits[0]["source"])


def RUN(prefix, patch=None, timed=True):
    """Run a built cell by its #@title prefix in the current kernel."""
    src = _src(prefix)
    if patch: src = patch(src)
    t = time.time()
    r = get_ipython().run_cell(src)  # noqa: F821 (IPython global)
    if timed: print(f"[{prefix.strip()} took {time.time() - t:.0f}s]")
    return r


def _dev_output_class():
    import ipywidgets as W
    class DevOut(W.Output):
        """An Output area that does not capture: everything a form prints while
        'inside' it goes to the running cell's own output (readable over MCP)."""
        def __enter__(self): return self
        def __exit__(self, *a): return False
        def clear_output(self, *a, **k): pass
    return DevOut


def FORM(prefix, tee=True):
    """Run a form cell with its locals exposed, so a test can fill and submit it.
    tee=True: the form's `out = W.Output()` area passes prints through to this cell."""
    def patch(s):
        s = s.replace("display(W.VBox([", "globals()['_UI'] = dict(locals()); display(W.VBox([", 1)
        if tee:
            get_ipython().user_ns["_DevOut"] = _dev_output_class()  # noqa: F821
            s = s.replace("out = W.Output()", "out = _DevOut()")
        return s
    RUN(prefix, patch=patch, timed=False)
    return get_ipython().user_ns["_UI"]  # noqa: F821


def SUBMIT(ui, handler="_on_run"):
    """Press a form's button and return everything it printed (collected, then
    returned in one piece: streamed widget output can stop syncing in a
    background browser tab)."""
    import io, contextlib
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        ui[handler](None)
    return buf.getvalue()


def W_(description, kind=None):
    """The most recently created live widget with this description (e.g. the field
    or button of a form displayed in its own cell). kind: optional class name."""
    import ipywidgets as W
    hits = [w for w in list(W.Widget.widgets.values())
            if getattr(w, "description", None) == description and (kind is None or type(w).__name__ == kind)]
    assert hits, f"no live widget described {description!r}"
    return hits[-1]


def CLICK(description):
    """Press a displayed form's button in place; its output lands in that form's own cell."""
    W_(description, "Button").click()


def _sh(cmd):
    return subprocess.run(cmd, shell=True, capture_output=True, text=True, executable="/bin/bash").stdout.strip()


def STATE():
    st = {"condacolab": os.path.exists("/usr/local/conda-meta"),
          "Dock2MD clone": _sh("git -C /content/Dock2MD log -1 --format='%h %s' 2>/dev/null") or None,
          "origin": _sh("git -C /content/Dock2MD remote get-url origin 2>/dev/null") or None,
          "dock2md CLI": _sh("command -v dock2md") or None,
          "GPU": _sh("nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null") or None}
    for k, v in st.items(): print(f"{k:14s} {v}")


def STACK():
    print(_sh("conda list 2>/dev/null | grep -iE '^(rdkit|librdkit|openbabel|plip|spyrmsd|libboost|vina) '"))
    print(_sh("python -c 'import rdkit; print(\"rdkit imported:\", rdkit.__version__, rdkit.__file__)'"))
    print(_sh("pip check 2>&1 | head -8"))


def LOGS(pattern, n=20):
    print(_sh(f"grep -iE '{pattern}' /content/install_logs/*.log | tail -{n}"))


def FILES(root, n=15):
    print(_sh(f"find {root} -type f -printf '%TT %s %p\\n' 2>/dev/null | sort | tail -{n}"))


print("devtools loaded:", NB)
