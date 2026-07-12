"""Validation: parity metrics, quality report, and spectra for a trained model."""

from __future__ import annotations

from .dynamics import ProbeSeries, run_probe_md, stability_metrics
from .learning_curve import learning_curve
from .spectra import (
    ir_spectrum,
    power_spectrum,
    raman_spectra,
    sfg_spectrum,
    spectral_similarity,
    vdos,
)
from .validate import (
    REPORT_NAME,
    ValidationResult,
    load_reference_frames,
    resolve_calculator,
    run_validation,
    run_validation_science,
)

__all__ = [
    "REPORT_NAME",
    "ProbeSeries",
    "ValidationResult",
    "ir_spectrum",
    "learning_curve",
    "load_reference_frames",
    "power_spectrum",
    "raman_spectra",
    "resolve_calculator",
    "run_probe_md",
    "run_validation",
    "run_validation_science",
    "sfg_spectrum",
    "spectral_similarity",
    "stability_metrics",
    "vdos",
]
