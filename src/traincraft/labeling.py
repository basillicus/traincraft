"""DFT labeling stage — the expensive step the selection funnel protects.

Runs *after* selection on the chosen frames: attaches a (DFT) calculator and
computes energy/forces/stress, plus dipole and polarizability when the calculator
declares them. Each labeled frame is tagged ``origin="dft_labeled"`` with its
level of theory, so the costly data stays cleanly separable from the cheap,
ML-generated points.

At scale, partial success is the *normal* outcome: SCF non-convergence, walltime
kills and bad initial guesses are routine. So failures are isolated per frame —
``on_error="skip"`` (the default) quarantines the failed frame's input, records
the error, and keeps going; ``"raise"`` aborts on first failure. If every frame
fails, the stage raises regardless (an empty artifact would only hide a broken
setup).

Bookkeeping is sized for Lustre-scale runs (10^5–10^6 frames): a fixed set of
**append-only files** instead of a directory per frame, so the file count stays
O(1) in the number of frames (plus one debug snapshot per *failure*):

    receipts.jsonl   one line per attempt (fingerprint, status, wall time, error)
                     — doubles as a live progress feed for ``traincraft status``
    done.extxyz      labeled frames journaled as they complete (the resume cache)
    failed.extxyz    quarantined inputs of failed frames
    work/            single reusable scratch dir for file-IO calculators
                     (FHI-aims, QE), wiped between frames
    failed/frame_N/  snapshot of ``work/`` taken only when a frame fails

A rerun reuses journaled frames whose fingerprint (geometry + level of theory)
still matches and retries the rest — a crashed or partially failed labeling run
resumes instead of recomputing everything. ``done.extxyz`` is a pure cache:
deleting it is always safe and only costs recomputation.
"""

from __future__ import annotations

import hashlib
import json
import logging
import shutil
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from .calculators import make_calculator
from .core import Structure
from .datasets.io import read_frames, write_frames

logger = logging.getLogger(__name__)

RECEIPTS_NAME = "receipts.jsonl"
JOURNAL_NAME = "done.extxyz"
QUARANTINE_NAME = "failed.extxyz"
_FP_KEY = "label_fp"  # fingerprint carried inside journal/quarantine frames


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


def _append_receipt(out_dir: Path, record: dict) -> None:
    record = {"ts": datetime.now(timezone.utc).isoformat(timespec="seconds"), **record}
    with (out_dir / RECEIPTS_NAME).open("a") as fh:
        fh.write(json.dumps(record) + "\n")


def _journal_cache(out_dir: Path) -> dict[str, Structure]:
    """Previously labeled frames by fingerprint (empty if no/unreadable journal)."""
    journal = out_dir / JOURNAL_NAME
    if not journal.exists():
        return {}
    try:
        frames = read_frames(journal)
    except Exception:  # truncated by a crash mid-write: recompute, don't die
        logger.warning("unreadable labeling journal %s; recomputing all frames", journal)
        return {}
    cache: dict[str, Structure] = {}
    for s in frames:
        fp = s.properties.pop(_FP_KEY, None)
        if fp:
            cache[str(fp)] = s
    return cache


def _clear_dir(path: Path) -> None:
    for child in path.iterdir():
        if child.is_dir() and not child.is_symlink():
            shutil.rmtree(child)
        else:
            child.unlink()


def _quarantine(out_dir: Path, work_dir: Path | None, i: int, s: Structure, fp: str) -> None:
    q = s.copy()
    q.properties = {**q.properties, _FP_KEY: fp}
    write_frames(out_dir / QUARANTINE_NAME, [q], append=True)
    if work_dir is not None and any(work_dir.iterdir()):
        shutil.copytree(work_dir, out_dir / "failed" / f"frame_{i:05d}", dirs_exist_ok=True)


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


def merge_shard_labels(
    frames: list[Structure], calc_cfg, *, out_dir
) -> tuple[list[Structure], dict]:
    """Assemble sharded labeling results for ``frames``; never computes.

    Shard jobs (``label_frames`` into ``shard_XX/`` dirs — one single-writer
    dir each) leave per-shard journals; this walks the input frames in order,
    takes journal hits by fingerprint, and records misses as failures with the
    error recovered from the shard's receipts. A miss is *not* recomputed here
    — the merge runs in a small allocation, and the retry path is rerunning
    the failed shards (their journals make that incremental). Returns
    ``(labeled, manifest)`` and writes ``manifest.json``.
    """
    out_dir = Path(out_dir)
    extra_props = list(getattr(calc_cfg, "properties", []) or [])
    level = _level_of_theory(calc_cfg)

    shard_dirs = sorted(d for d in out_dir.glob("shard_*") if d.is_dir())
    if not shard_dirs:
        raise RuntimeError(f"no shard_* dirs under {out_dir}; did the shard jobs run?")
    cache: dict[str, Structure] = {}
    errors: dict[str, str] = {}
    for d in shard_dirs:
        cache.update(_journal_cache(d))
        receipts = d / RECEIPTS_NAME
        if not receipts.exists():
            continue
        for line in receipts.read_text().splitlines():
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            if rec.get("status") == "failed":
                errors[rec.get("fp")] = rec.get("error", "unknown")
            elif rec.get("status") == "ok":  # a later retry succeeded
                errors.pop(rec.get("fp"), None)

    labeled: list[Structure] = []
    failures: list[dict] = []
    for i, s in enumerate(frames):
        fp = _fingerprint(s, level, extra_props)
        hit = cache.get(fp)
        if hit is not None:
            labeled.append(hit.copy())
        else:
            failures.append(
                {
                    "frame": i,
                    "error": errors.get(
                        fp, "missing from every shard journal (shard job incomplete?)"
                    ),
                }
            )
    if frames and not labeled:
        raise RuntimeError(
            f"no shard produced a single labeled frame out of {len(frames)} "
            f"(first error: {failures[0]['error']})"
        )

    manifest = {
        "level_of_theory": level,
        "calculator": calc_cfg.type,
        "properties": ["energy", "forces", "stress", *extra_props],
        "n_frames": len(labeled),
        "n_attempted": len(frames),
        "n_failed": len(failures),
        "n_reused": 0,
        "n_shards": len(shard_dirs),
        "failures": failures,
        "origin": "dft_labeled",
        "files": {
            "receipts": f"shard_*/{RECEIPTS_NAME}",
            "journal": f"shard_*/{JOURNAL_NAME}",
            "quarantine": f"shard_*/{QUARANTINE_NAME}",
        },
    }
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2))
    return labeled, manifest


def label_frames(
    frames: list[Structure], calc_cfg, *, out_dir=None, on_error: str = "skip"
) -> list[Structure]:
    """Label ``frames`` with ``calc_cfg``; return new ``dft_labeled`` Structures.

    ``out_dir`` (a directory) enables the append-only bookkeeping described in
    the module docstring: per-frame receipts, the resume journal, quarantine of
    failed inputs, and a ``manifest.json`` recording the level of theory, the
    property set, and any failures. ``on_error="skip"`` drops failed frames;
    ``"raise"`` propagates the first failure.
    """
    if on_error not in ("skip", "raise"):
        raise ValueError(f"on_error must be 'skip' or 'raise', not {on_error!r}")
    calc = make_calculator(calc_cfg)
    extra_props = list(getattr(calc_cfg, "properties", []) or [])
    level = _level_of_theory(calc_cfg)
    out_dir = Path(out_dir) if out_dir is not None else None

    cache: dict[str, Structure] = {}
    work_dir: Path | None = None
    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        cache = _journal_cache(out_dir)
        work_dir = out_dir / "work"
        work_dir.mkdir(exist_ok=True)
        if hasattr(calc, "directory"):
            calc.directory = str(work_dir)

    labeled: list[Structure] = []
    failures: list[dict] = []
    n_reused = 0
    t0 = time.perf_counter()
    for i, s in enumerate(frames):
        fingerprint = _fingerprint(s, level, extra_props)
        previous = cache.get(fingerprint)
        if previous is not None:
            labeled.append(previous.copy())
            n_reused += 1
            logger.info("labeled %d/%d (reused journaled result)", i + 1, len(frames))
            continue

        if work_dir is not None:
            _clear_dir(work_dir)
        atoms = s.to_ase(with_properties=False)
        t_frame = time.perf_counter()
        try:
            props = _compute(atoms, calc, calc_cfg, extra_props)
        except Exception as exc:
            error = f"{type(exc).__name__}: {exc}"
            if out_dir is not None:
                _quarantine(out_dir, work_dir, i, s, fingerprint)
                _append_receipt(
                    out_dir, {"i": i, "fp": fingerprint, "status": "failed", "error": error}
                )
            if on_error == "raise":
                raise
            failures.append({"frame": i, "error": error})
            logger.warning("frame %d/%d failed, skipping: %s", i + 1, len(frames), error)
            continue

        new = s.copy()
        new.properties = props
        new.provenance.origin = "dft_labeled"
        new.provenance.calculator = calc_cfg.type
        new.provenance.level_of_theory = level
        labeled.append(new)
        if out_dir is not None:
            journaled = new.copy()
            journaled.properties = {**props, _FP_KEY: fingerprint}
            write_frames(out_dir / JOURNAL_NAME, [journaled], append=True)
            _append_receipt(
                out_dir,
                {
                    "i": i,
                    "fp": fingerprint,
                    "status": "ok",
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
            "files": {
                "receipts": RECEIPTS_NAME,
                "journal": JOURNAL_NAME,
                "quarantine": QUARANTINE_NAME,
            },
        }
        (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2))

    return labeled
