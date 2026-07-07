"""Parity metrics: model predictions against reference labels (pure numpy).

Each function takes aligned reference/prediction collections and returns a flat
``{metric_name: float}`` dict (plus one nested per-element dict for forces).
The names are the contract: thresholds in ``[validation]`` and the quality
report refer to metrics by exactly these keys.
"""

from __future__ import annotations

import numpy as np


def _rmse(diff: np.ndarray) -> float:
    return float(np.sqrt(np.mean(np.square(diff))))


def _mae(diff: np.ndarray) -> float:
    return float(np.mean(np.abs(diff)))


def energy_metrics(ref: list[float], pred: list[float], n_atoms: list[int]) -> dict:
    """Total (eV) and size-intensive per-atom (eV/atom) energy errors."""
    diff = np.asarray(pred, dtype=float) - np.asarray(ref, dtype=float)
    per_atom = diff / np.asarray(n_atoms, dtype=float)
    return {
        "energy_rmse": _rmse(diff),
        "energy_mae": _mae(diff),
        "energy_rmse_per_atom": _rmse(per_atom),
        "energy_mae_per_atom": _mae(per_atom),
    }


def force_metrics(
    ref: list[np.ndarray], pred: list[np.ndarray], symbols: list[list[str]]
) -> dict:
    """Component-wise force errors (eV/Å), overall and grouped by element."""
    diffs = [
        np.asarray(p, dtype=float) - np.asarray(r, dtype=float)
        for r, p in zip(ref, pred, strict=True)
    ]
    all_components = np.concatenate([d.ravel() for d in diffs])
    by_element: dict[str, list[np.ndarray]] = {}
    for d, syms in zip(diffs, symbols, strict=True):
        for row, symbol in zip(d, syms, strict=True):
            by_element.setdefault(symbol, []).append(row)
    return {
        "forces_rmse": _rmse(all_components),
        "forces_mae": _mae(all_components),
        "forces_rmse_by_element": {
            el: _rmse(np.asarray(rows).ravel()) for el, rows in sorted(by_element.items())
        },
    }


def array_metrics(name: str, ref: list[np.ndarray], pred: list[np.ndarray]) -> dict:
    """Flattened component-wise errors for a tensor property (stress/dipole/…)."""
    diff = np.concatenate(
        [
            np.asarray(p, dtype=float).ravel() - np.asarray(r, dtype=float).ravel()
            for r, p in zip(ref, pred, strict=True)
        ]
    )
    return {f"{name}_rmse": _rmse(diff), f"{name}_mae": _mae(diff)}
