"""
__main__.py

Module entry point for Dock2MD.

Allows Dock2MD to be executed using:

    python -m dock2md

The actual implementation (`main()`) lives in `cli.py`, shared with the
`dock2md` console-script entry point declared in pyproject.toml
(`[project.scripts] dock2md = "dock2md.cli:main"`) -- this file is a
thin shim so logging setup and interrupt/exception handling can never
drift between the two invocation forms.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import sys

from .cli import main

if __name__ == "__main__":
    sys.exit(main())
