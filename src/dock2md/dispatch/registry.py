"""
registry.py

DD-143: name -> backend factory.

The extensibility claim of this checkpoint is concrete and testable:
adding a backend must require implementing `ExecutionBackend` and
registering it, with no edit to any existing module. This registry is
what makes that true. It is a plain dict with a decorator, not a
plugin system -- Dock2MD has two backends today and an entry-point
discovery mechanism would be infrastructure for a problem nobody has
yet. `register_backend` is public precisely so an out-of-tree backend
can be added without one.

Imports are lazy on purpose. A bare `dock2md run` resolves `local` and
must never pay to import an SSH transport it will not use.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from typing import Callable, Optional

from ..exceptions import BackendUnavailableError
from .backend import ExecutionBackend
from .profile import ExecutionProfile

BackendFactory = Callable[[ExecutionProfile, bool], ExecutionBackend]

_REGISTRY: dict[str, BackendFactory] = {}


def register_backend(name: str, factory: BackendFactory) -> None:
    """Register a backend factory under `name`. Later registration of the same name wins."""
    _REGISTRY[name] = factory


#
# Built-in backends, imported ONE AT A TIME and only when actually
# selected. A bare `dock2md run` resolves `local` and must not pay to
# import an SSH transport it will never use -- which also keeps the
# import graph of the default path provably unchanged.
#
_BUILTIN_MODULES = {
    "local": ("local_backend", "LocalBackend"),
    "ssh": ("ssh_backend", "SSHBackend"),
}


def available_backends() -> tuple[str, ...]:
    """Names only -- deliberately does not import anything to produce them."""
    return tuple(sorted(set(_REGISTRY) | set(_BUILTIN_MODULES)))


def _load_builtin(name: str) -> Optional[BackendFactory]:
    if name not in _BUILTIN_MODULES:
        return None
    module_name, class_name = _BUILTIN_MODULES[name]
    module = __import__(f"{__package__}.{module_name}", fromlist=[class_name])
    cls = getattr(module, class_name)
    factory: BackendFactory = lambda profile, detach: cls(profile, detach=detach)
    register_backend(name, factory)
    return factory


def resolve_backend(profile: ExecutionProfile, *, detach: bool = False) -> ExecutionBackend:
    """
    Build the backend a profile names.

    `profile.backend` has already been validated against the closed
    vocabulary by the loader, so an unknown name here means a
    registration problem (a third-party backend that failed to import),
    not a user typo -- and the message says so rather than blaming the
    profile.
    """
    factory: Optional[BackendFactory] = _REGISTRY.get(profile.backend) or _load_builtin(profile.backend)
    if factory is None:
        raise BackendUnavailableError(
            f"No execution backend is registered under {profile.backend!r}.",
            "This is an installation or plugin problem rather than a profile "
            "error -- the profile's value passed schema validation. Reinstall "
            "Dock2MD, or check that any third-party backend package is "
            "importable.",
            expected=" | ".join(available_backends()),
            found=profile.backend,
        )
    return factory(profile, detach)
