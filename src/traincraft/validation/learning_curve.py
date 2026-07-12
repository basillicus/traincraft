"""Learning curve: validation error vs training-set size.

The data-efficiency diagnostic: retrain the configured model on **nested**
random subsets of the training data and validate every point against one
**fixed holdout**, so the only thing varying along the curve is how much data
the model saw. Nested subsets (smaller ⊂ larger, one shuffle) isolate the
quantity effect from sampling noise; the holdout is split off once with the
trainer's own ``valid_fraction``/seed and is never trained on at any fraction.

This is an opt-in diagnostic command (k retrains = k× the training cost), not
a pipeline stage: no events, no cache keys — just
``<run>/validation/learning_curve.json`` and per-point model dirs under
``<run>/validation/learning_curve/``.
"""

from __future__ import annotations

import json
import logging
from pathlib import Path

from ..config.models import ValidationConfig
from ..core import make_rng
from ..training import run_training
from ..training.mace import _split
from .validate import resolve_calculator, run_validation

logger = logging.getLogger(__name__)

CURVE_NAME = "learning_curve.json"
DEFAULT_FRACTIONS = (0.125, 0.25, 0.5, 1.0)


def learning_curve(config, ws=None, *, fractions=DEFAULT_FRACTIONS) -> dict:
    """Train on nested subsets of the training frames; validate each on the
    same holdout; write and return the curve.

    Each point validates **its own trained model** (from the point's
    ``manifest.json``) — an explicit ``[validation.calculator]`` is ignored
    here, since a fixed external model would make the curve flat by
    construction. Parity metrics only: thresholds and the stability/spectra
    probes don't apply per point.
    """
    # Deferred: stages imports validation at module load (cycle otherwise).
    from ..orchestration.stages import _training_frames, workspace_for

    if config.training is None:
        raise ValueError("learning-curve needs a [training] section to retrain from")
    fractions = sorted({float(f) for f in fractions})
    if not fractions or fractions[0] <= 0.0 or fractions[-1] > 1.0:
        raise ValueError(f"fractions must lie in (0, 1], got {fractions}")

    ws = ws or workspace_for(config)
    frames = _training_frames(config, ws)
    if len(frames) < 4:
        raise ValueError(
            f"learning curve needs a few frames to subset ({len(frames)} found)"
        )

    seed = config.training.seed if config.training.seed is not None else (config.run.seed or 0)
    train, holdout = _split(frames, config.training.valid_fraction, seed)
    order = make_rng(config.run.seed or 0).permutation(len(train))

    vcfg = (config.validation or ValidationConfig()).model_copy(
        update={"calculator": None, "thresholds": {}, "stability": None, "spectra": None}
    )

    points: list[dict] = []
    for fraction in fractions:
        n = max(1, round(fraction * len(train)))
        if points and n == points[-1]["n_train"]:
            continue  # rounding collision on a small dataset
        subset = [train[i] for i in order[:n]]
        job = ws.job("validation", "learning_curve", f"n{n:05d}")
        logger.info("learning curve: training on %d/%d frames -> %s", n, len(train), job.dir)
        run_training(subset, config.training, job)
        calc_cfg = resolve_calculator(vcfg, Path(job.dir) / "manifest.json")
        result = run_validation(holdout, calc_cfg, vcfg, out_dir=None)
        points.append({
            "fraction": fraction,
            "n_train": n,
            "dir": str(job.dir),
            "metrics": result.metrics,
        })

    curve = {
        "n_frames": len(frames),
        "n_holdout": len(holdout),
        "seed": seed,
        "valid_fraction": config.training.valid_fraction,
        "fractions": fractions,
        "points": points,
    }
    out = ws.subdir("validation") / CURVE_NAME
    out.write_text(json.dumps(curve, indent=2))
    curve["path"] = str(out)
    return curve
