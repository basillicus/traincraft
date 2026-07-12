"""TrainCraft: modular MLIP dataset generation & MACE-centric active learning.

Importing the package registers all built-in plugins (sources, builders,
transforms, calculators, samplers, selectors) and exposes a curated API so the
pieces are usable standalone in your own scripts — the CLI is just a thin shell.
"""

from __future__ import annotations

from .calculators import make_calculator
from .config import TrainCraftConfig, load_config, loads_config
from .core import (
    Provenance,
    Result,
    Structure,
    Workspace,
    available,
    get,
    make_rng,
    register,
)
from .datasets import Dataset, read_frames, write_frames
from .geometry import build_geometries, build_geometry
from .labeling import label_frames, merge_shard_labels
from .orchestration import run_pipeline
from .sampling import run_sampling
from .selection import run_funnel
from .state import RunIndex, run_status
from .training import run_training
from .validation import ValidationResult, run_validation

__version__ = "0.1.0"

__all__ = [
    "Dataset",
    "Provenance",
    "Result",
    "RunIndex",
    "Structure",
    "TrainCraftConfig",
    "ValidationResult",
    "Workspace",
    "available",
    "build_geometries",
    "build_geometry",
    "get",
    "label_frames",
    "load_config",
    "loads_config",
    "make_calculator",
    "make_rng",
    "merge_shard_labels",
    "read_frames",
    "register",
    "run_funnel",
    "run_pipeline",
    "run_sampling",
    "run_status",
    "run_training",
    "run_validation",
    "write_frames",
]
