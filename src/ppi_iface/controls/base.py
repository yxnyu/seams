"""Control-arm protocol and registry.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

A control arm transforms the canonical record into a second record that is
rendered through the same serializers.  Each arm answers one specific
alternative explanation for a format effect, named in its own module.
"""

from __future__ import annotations

from typing import Any, Protocol, runtime_checkable

__all__ = [
    "CONTROL_REGISTRY",
    "ControlArm",
    "ControlFactory",
    "available_controls",
    "register_control",
]


@runtime_checkable
class ControlArm(Protocol):
    """Derives a comparison record from the full-geometry canonical record."""

    name: str
    question: str
    renders_all_formats: bool

    def build(self, canonical: dict[str, Any], seed: int) -> dict[str, Any]:
        """Return the control record for one sample."""


CONTROL_REGISTRY: dict[str, ControlArm] = {}


def register_control(arm: ControlArm) -> ControlArm:
    """Add a control arm to the registry, rejecting duplicate names."""
    if arm.name in CONTROL_REGISTRY:
        raise ValueError(f"control arm already registered: {arm.name}")
    CONTROL_REGISTRY[arm.name] = arm
    return arm


def ControlFactory(name: str) -> ControlArm:  # noqa: N802 - project factory convention
    """Look up a control arm by name.

    Raises:
        KeyError: for an unregistered name, listing what is available.
    """
    try:
        return CONTROL_REGISTRY[name]
    except KeyError as exc:
        raise KeyError(f"unknown control {name!r}; available: {sorted(CONTROL_REGISTRY)}") from exc


def available_controls() -> tuple[str, ...]:
    return tuple(sorted(CONTROL_REGISTRY))
