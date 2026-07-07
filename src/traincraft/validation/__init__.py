"""Validation: parity metrics + quality report for a trained model."""

from __future__ import annotations

from .validate import (
    REPORT_NAME,
    ValidationResult,
    load_reference_frames,
    resolve_calculator,
    run_validation,
)

__all__ = [
    "REPORT_NAME",
    "ValidationResult",
    "load_reference_frames",
    "resolve_calculator",
    "run_validation",
]
