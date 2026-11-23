"""
Dock2MD

Protein-ligand complex reconstruction from molecular
docking results for visualization and molecular dynamics
workflows.

Deliberately minimal package-root surface -- see the Checkpoint-1/2
packaging audit: the previous curated re-export list (BuildEngine,
every model, every parser class, ...) had zero internal consumers
anywhere in this codebase (every internal reference already imports
from the specific module it needs, e.g. `from .engine import
BuildEngine`), and was never documented or tested as a public,
programmatic API. Re-exporting it here would freeze an API surface
nobody has actually decided to support yet.

Only `__version__`/`__author__` are exposed at the package root for
now. Every class/function that used to be re-exported here still
exists, unchanged, in its own module -- e.g.
`from dock2md.engine import BuildEngine` -- this file simply doesn't
re-export it at the package root until a deliberate, documented
programmatic API is decided.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from .constants import VERSION

__version__ = VERSION
__author__ = "Md Misbah Uddin Shakib"

__all__ = [
    "__version__",
    "__author__",
]
