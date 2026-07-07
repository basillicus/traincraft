"""DFT labeling stage — the expensive step the selection funnel protects.

Runs *after* selection on the chosen frames: attaches a (DFT) calculator and
computes energy/forces/stress, plus dipole and polarizability when the calculator
declares them. Each labeled frame is tagged ``origin="dft_labeled"`` with its
level of theory, so the costly data stays cleanly separable from the cheap,
ML-generated points.

At scale, partial success is the *normal* outcome: SCF non-convergence, walltime
kills and bad initial guesses are routine. So failures are isolated per frame —
``on_error="skip"`` (the default) quarantines the failed frame's input, records
the error in the manifest, and keeps going; ``"raise"`` aborts on first failure.
If every frame fails, the stage raises regardless (an empty artifact would only
hide a broken setup).

Each frame is computed in its own sub-directory (``frame_0000/`` …) so file-IO
calculators (FHI-aims, QE) don't clobber one another, and each writes a
``result.json`` receipt plus its ``labeled.extxyz`` on success. A rerun reuses
completed frames whose receipt matches the current frame + level of theory, and
retries failed ones — so a crashed or partially failed labeling run resumes
instead of recomputing everything.
"""

from __future__ import annotations

import hashlib
import json
import logging
import time
from pathlib import Path

import numpy as np

from .calculators import make_calculator
from .core import Structure
from .datasets.io import read_frames, write_frames

logger = logging.getLogger(__name__)


def _level_of_theory(calc_cfg) -> dict:
    data = calc_cfg.model_dump()
    return {"calculator": data.pop("type"), **data}


def _fingerprint(s: Structure, level: dict, extra_props: list[str]) -> str:
    """What a frame's label depends on: its geometry and the level of theory."""
    blob = json.dumps(
        {"hash": s.hash, "level": level, "props": sorted(extra_props)},
        sort_keys=True,
        default=str,
    ).encode()
    return hashlib.sha256(blob).hexdigest()[:16]


def _write_result(frame_dir: Path, record: dict) -> None:
    (frame_dir / "result.json").write_text(json.dumps(record, indent=2))


def _reuse(frame_dir: Path, fingerprint: str) -> Structure | None:
    """The frame's previous result, if it succeeded under the same fingerprint."""
    result_file = frame_dir / "result.json"
    labeled_file = frame_dir / "labeled.extxyz"
    if not (result_file.exists() and labeled_file.exists()):
        return None
    try:
        record = json.loads(result_file.read_text())
    except json.JSONDecodeError:
        return None
    if record.get("status") != "ok" or record.get("fingerprint") != fingerprint:
        return None
    frames = read_frames(labeled_file)
    return frames[0] if frames else None


def _compute(atoms, calc, calc_cfg, extra_props: list[str]) -> dict:
    atoms.calc = calc
    props: dict = {
        "energy": float(atoms.get_potential_energy()),
        "forces": np.asarray(atoms.get_forces()),
    }
    if atoms.cell.rank == 3 and atoms.get_pbc().any():
        try:
            props["stress"] = np.asarray(atoms.get_stress())
        except Exception:  # calc/system may not support stress
            logger.debug("calculator %s produced no stress", calc_cfg.type)
    if "dipole" in extra_props:
        props["dipole"] = np.asarray(atoms.get_dipole_moment())
    if "polarizability" in extra_props:
        pol = getattr(calc, "results", {}).get("polarizability")
        if pol is not None:
            props["polarizability"] = np.asarray(pol)
    return props


def label_frames(
    frames: list[Structure], calc_cfg, *, out_dir=None, on_error: str = "skip"
) -> list[Structure]:
    """Label ``frames`` with ``calc_cfg``; return new ``dft_labeled`` Structures.

    ``out_dir`` (a directory) enables per-frame work dirs, per-frame resume, and
    a ``manifest.json`` recording the level of theory, the property set, and any
    failures. ``on_error="skip"`` drops failed frames (quarantining their input
    for inspection); ``"raise"`` propagates the first failure.
    """
    if on_error not in ("skip", "raise"):
        raise ValueError(f"on_error must be 'skip' or 'raise', not {on_error!r}")
    calc = make_calculator(calc_cfg)
    extra_props = list(getattr(calc_cfg, "properties", []) or [])
    level = _level_of_theory(calc_cfg)
    out_dir = Path(out_dir) if out_dir is not None else None

    labeled: list[Structure] = []
    failures: list[dict] = []
    n_reused = 0
    t0 = time.perf_counter()
    for i, s in enumerate(frames):
        fingerprint = _fingerprint(s, level, extra_props)
        frame_dir = None
        if out_dir is not None:
            frame_dir = out_dir / f"frame_{i:04d}"
            previous = _reuse(frame_dir, fingerprint)
            if previous is not None:
                labeled.append(previous)
                n_reused += 1
                logger.info("labeled %d/%d (reused previous result)", i + 1, len(frames))
                continue
            frame_dir.mkdir(parents=True, exist_ok=True)
            if hasattr(calc, "directory"):
                calc.directory = str(frame_dir)

        atoms = s.to_ase(with_properties=False)
        t_frame = time.perf_counter()
        try:
            props = _compute(atoms, calc, calc_cfg, extra_props)
        except Exception as exc:
            if on_error == "raise":
                raise
            error = f"{type(exc).__name__}: {exc}"
            failures.append({"frame": i, "error": error})
            logger.warning("frame %d/%d failed, skipping: %s", i + 1, len(frames), error)
            if frame_dir is not None:
                write_frames(frame_dir / "input.extxyz", [s])
                _write_result(
                    frame_dir, {"status": "failed", "fingerprint": fingerprint, "error": error}
                )
            continue

        new = s.copy()
        new.properties = props
        new.provenance.origin = "dft_labeled"
        new.provenance.calculator = calc_cfg.type
        new.provenance.level_of_theory = level
        labeled.append(new)
        if frame_dir is not None:
            write_frames(frame_dir / "labeled.extxyz", [new])
            _write_result(
                frame_dir,
                {
                    "status": "ok",
                    "fingerprint": fingerprint,
                    "wall_seconds": round(time.perf_counter() - t_frame, 2),
                },
            )
        logger.info("labeled %d/%d (E = %.4f eV)", i + 1, len(frames), props["energy"])

    if frames and not labeled:
        raise RuntimeError(
            f"labeling failed for all {len(frames)} frames "
            f"(first error: {failures[0]['error']})"
        )

    if out_dir is not None:
        manifest = {
            "level_of_theory": level,
            "calculator": calc_cfg.type,
            "properties": ["energy", "forces", "stress", *extra_props],
            "n_frames": len(labeled),
            "n_attempted": len(frames),
            "n_failed": len(failures),
            "n_reused": n_reused,
            "failures": failures,
            "on_error": on_error,
            "wall_seconds": round(time.perf_counter() - t0, 2),
            "origin": "dft_labeled",
        }
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2))

    return labeled
