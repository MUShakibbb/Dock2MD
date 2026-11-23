"""
DD-419: an `MPLBACKEND` inherited from a Jupyter kernel must not kill the CLI.

A notebook kernel sets `MPLBACKEND=module://matplotlib_inline.backend_inline`
in its own environment, and every `!dock2md ...` cell or `subprocess.run`
from that kernel inherits it. When the Python that runs Dock2MD has no
`matplotlib_inline` (Colab's conda env, for one), matplotlib refuses the
value when it is first imported:

    ValueError: Key backend: 'module://matplotlib_inline.backend_inline'
    is not a valid value for backend

That is not limited to Dock2MD's own figure code (DD-373 already keeps a
figure failure from failing a finished run). On Colab an OpenMM `md run`
died after `param/` and `prep/` were written, inside
`openmm_backend.prepare` -> `openff.toolkit` -> `torchmetrics` ->
`matplotlib` (Colab finding F-35), a chain Dock2MD does not own.

Dock2MD draws figures to files only and selects `Agg` itself wherever it
plots (`analysis_figures.py`, `comparison_plots.py`), so a notebook display
backend is never what a Dock2MD process wants. The value is replaced with
`Agg` for this process (and the tools it starts) only when the module it
names cannot be found; a backend module that is importable is left alone.
Only the top-level package is looked up: `find_spec` of a dotted name would
import the parent package, and `matplotlib_inline` imports matplotlib.

`import dock2md.cli` does not load matplotlib, so calling this from `main()`
runs before the first import for every command and both invocation forms,
the placement DD-342 uses for the same reason. It also keeps the fix out of
the frozen `openmm_backend.py` / `md_run_orchestrator.py`.
"""

from __future__ import annotations

import importlib.util
import logging
import os
from typing import MutableMapping, Optional

logger = logging.getLogger(__name__)

_MPLBACKEND = "MPLBACKEND"
_MODULE_PREFIX = "module://"
_REPLACEMENT = "Agg"


def _module_is_findable(module: str) -> bool:
    top_level = module.split(".", 1)[0]
    if not top_level:
        return False
    try:
        return importlib.util.find_spec(top_level) is not None
    except (ImportError, ValueError):
        return False


def replace_unloadable_inherited_mplbackend(
    environ: Optional[MutableMapping[str, str]] = None,
) -> Optional[str]:
    """
    DD-419: set `MPLBACKEND=Agg` when the inherited value is a `module://`
    backend whose package this Python cannot find. Returns the replaced
    value, or None when nothing was changed. Safe to call repeatedly.
    """

    environ = os.environ if environ is None else environ
    value = environ.get(_MPLBACKEND)
    if not value or not value.startswith(_MODULE_PREFIX):
        return None
    if _module_is_findable(value[len(_MODULE_PREFIX):]):
        return None
    environ[_MPLBACKEND] = _REPLACEMENT
    logger.info(
        "MPLBACKEND=%s (inherited, typically from a notebook kernel) names a module this Python "
        "cannot import; using %s for this process. Dock2MD writes figures to files only.",
        value, _REPLACEMENT,
    )
    return value
