"""Downstream tasks: what is predicted, and from which labels.

Layer: task-specific.

Importing this package registers every task.  The rest of the harness is
task-agnostic, so adding a task here is the whole change needed to point the
same interface descriptions at a different question.

Registered:

==================  =========================================================
``ddg_regression``  binding free-energy change, from SKEMPI 2.0 measurements
``hotspot_alanine`` binary hotspot label, from alanine substitutions in SKEMPI
``external_labels`` any label TSV, the entry point for ASEdb / BID exports
==================  =========================================================
"""

from __future__ import annotations

from .base import (
    TASK_REGISTRY,
    TaskFactory,
    TaskSample,
    TaskSpec,
    available_tasks,
    register_task,
)
from .ddg_regression import SKEMPI_NUMBERING, DdgRegressionTask
from .external_labels import REQUIRED_COLUMNS, ExternalLabelTask
from .hotspot_alanine import DEFAULT_HOTSPOT_THRESHOLD, HotspotAlanineTask

__all__ = [
    "DEFAULT_HOTSPOT_THRESHOLD",
    "REQUIRED_COLUMNS",
    "SKEMPI_NUMBERING",
    "TASK_REGISTRY",
    "DdgRegressionTask",
    "ExternalLabelTask",
    "HotspotAlanineTask",
    "TaskFactory",
    "TaskSample",
    "TaskSpec",
    "available_tasks",
    "register_task",
]
