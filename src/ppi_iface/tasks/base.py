"""Task protocol and registry.

Layer: task-specific.

A task decides three things and nothing else: which samples exist, what is
being predicted, and which filters are specific to that prediction.  It hands
back :class:`QuerySpec` objects, which is all the interface-description half of
the harness ever sees.

Swapping the downstream task therefore touches this package only.  The anchor
selection, the KNN geometry, the four serializers and the three control arms do
not change, because none of them can observe which task produced a query.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Protocol, runtime_checkable

from ..acquire.skempi import DropLedger
from ..config import FilterConfig
from ..query import QuerySpec

__all__ = [
    "TASK_REGISTRY",
    "TaskFactory",
    "TaskSample",
    "TaskSpec",
    "available_tasks",
    "register_task",
]


@dataclass(frozen=True)
class TaskSample:
    """One query and its target.

    The two are kept in separate fields, and written to separate files, so that
    a target cannot reach a prompt by accident.
    """

    query: QuerySpec
    target: float
    extra: dict[str, Any] = field(default_factory=dict)

    def target_row(self, target_column: str) -> dict[str, Any]:
        return {"sample_id": self.query.sample_id, target_column: self.target, **self.extra}


@runtime_checkable
class TaskSpec(Protocol):
    """Defines a downstream prediction task over interface queries."""

    name: str
    target_kind: str  # "regression" or "binary"
    target_column: str
    question: str

    def load(
        self, source: Path, cfg: FilterConfig, **options: Any
    ) -> tuple[list[TaskSample], DropLedger]:
        """Return samples and a drop ledger accounting for what was removed."""

    def all_complex_ids(self, source: Path) -> set[str]:
        """Every complex the source defines, before any task filtering.

        Used only by the cluster calibration, which compares our cluster curve
        against a published one computed over a whole database.  Scoring that
        against a task-filtered subset reports a wrong difference silently, so
        the unfiltered set is asked for explicitly.
        """


TASK_REGISTRY: dict[str, TaskSpec] = {}


def register_task(task: TaskSpec) -> TaskSpec:
    """Add a task to the registry, rejecting duplicate names."""
    if task.name in TASK_REGISTRY:
        raise ValueError(f"task already registered: {task.name}")
    TASK_REGISTRY[task.name] = task
    return task


def TaskFactory(name: str) -> TaskSpec:  # noqa: N802 - project factory convention
    """Look up a task by name.

    Raises:
        KeyError: for an unregistered name, listing what is available.
    """
    try:
        return TASK_REGISTRY[name]
    except KeyError as exc:
        raise KeyError(f"unknown task {name!r}; available: {sorted(TASK_REGISTRY)}") from exc


def available_tasks() -> tuple[str, ...]:
    return tuple(sorted(TASK_REGISTRY))
