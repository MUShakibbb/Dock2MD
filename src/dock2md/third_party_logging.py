"""
DD-342: drop one third-party log record the user cannot act on.

MDAnalysis's AMBER trajectory module logs, once, when it is first imported:

    WARNING: netCDF4 is not available. Writing AMBER ncdf files will be slow.

Dock2MD never writes AMBER ncdf files, so the message is pure noise. It
is also, after DD-338's `--quiet`, the only line a quiet GROMACS `md run`
prints to stderr (an OpenMM run prints two further MDAnalysis warnings,
DN-025), which makes the one unactionable line look like the one worth
reading.

Three properties of that record decide where the fix has to live:

* It is a *logging* record (`logging.getLogger("MDAnalysis.coordinates.
  AMBER").warning(...)`), not a `warnings` warning, so the fix is a
  `logging.Filter`, not `warnings.filterwarnings`.
* A logger's filters run only for records that logger itself originates.
  A filter on the parent `"MDAnalysis"` logger therefore never sees it;
  the filter has to sit on the child that emits.
* It is emitted at *import* time, inside an `except ImportError` at
  module level. A filter installed beside DD-068's `MDAnalysis -> WARNING`
  line in `md_run_orchestrator` would run after that import and miss it.

MDAnalysis is imported lazily, inside functions, by every analysis module,
and `import dock2md.cli` does not load it, so installing the filter from
`main()` right after logging is configured runs before the first import
for every command and for both invocation forms. That placement also keeps
the fix out of `md_run_orchestrator`, which `CLAUDE.md` section 5 freezes.

Only this one message is dropped. The logger's level is deliberately left
alone: DD-068 keeps MDAnalysis at WARNING precisely because other warnings
from that library can matter, and raising it to ERROR would hide them.
"""

from __future__ import annotations

import logging
import warnings

# The logger MDAnalysis emits the record on (see the module docstring for
# why the parent logger is the wrong place).
_NETCDF4_LOGGER = "MDAnalysis.coordinates.AMBER"

_NETCDF4_MESSAGE = "netCDF4 is not available. Writing AMBER ncdf files will be slow."

# DD-345: MDAnalysis announces a 3.0 behaviour change to anyone who reads a
# DCD, which every single-chain apo OpenMM run does. Dock2MD depends on
# neither behaviour. Matched as a prefix of the message, by category, so no
# other DeprecationWarning is touched. Deliberately NOT done here: the
# "PDB file is missing resid information" warning, which DN-025/DN-027 keep
# visible until the resid collapse of OpenMM's `system.pdb` is resolved.
_DCD_MESSAGE = "DCDReader currently makes independent timesteps"


class _NetCDF4NoticeFilter(logging.Filter):
    """Drops exactly the MDAnalysis netCDF4-not-installed record."""

    def filter(self, record: logging.LogRecord) -> bool:
        return not record.getMessage().startswith(_NETCDF4_MESSAGE)


def install_third_party_log_filters() -> None:
    """
    DD-342: install the filter above, once per process.

    Safe to call repeatedly (`main()` is re-entered by tests). Must run
    before the first `import MDAnalysis` to have any effect.
    """

    target = logging.getLogger(_NETCDF4_LOGGER)
    if not any(isinstance(existing, _NetCDF4NoticeFilter) for existing in target.filters):
        target.addFilter(_NetCDF4NoticeFilter())

    # DD-345: the `warnings`-module counterpart. Unlike the record above this
    # needs no import-time care -- a warning is filtered when it is raised.
    # `filterwarnings` replaces an identical existing entry, so this is
    # idempotent too.
    warnings.filterwarnings("ignore", message=_DCD_MESSAGE, category=DeprecationWarning)
