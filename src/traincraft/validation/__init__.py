"""Validation: parity metrics, quality report, and spectra for a trained model."""

from __future__ import annotations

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
)

__all__ = [
    "REPORT_NAME",
    "ValidationResult",
    "ir_spectrum",
    "load_reference_frames",
    "power_spectrum",
    "raman_spectra",
    "resolve_calculator",
    "run_validation",
    "sfg_spectrum",
    "spectral_similarity",
    "vdos",
]
