"""Pipeline as discrete, resumable stages over workspace artifacts.

Each stage reads the latest upstream artifact, does its work, and writes its own
artifact — so a stage can run **standalone** (e.g. inside a container on an HPC
node) and the next stage picks up from disk. This is what the Slurm executor
dispatches as separate, dependency-chained jobs; the local engine just calls them
in order in one process.

Artifacts (under the run workspace):
    geometry -> structures/initial.extxyz      (N seed structures)
    sample   -> candidates/candidates.extxyz   (every seed sampled, pooled)
    select   -> selected/selected.extxyz
    label    -> labeled_dft/labeled.extxyz     (+ manifest.json, receipts.jsonl)
    dataset  -> <dataset.path>/ (a Dataset)
    train    -> model/ (mace_run_train: <name>.model + manifest.json)

**Staleness (smart caching).** Every artifact gets a sidecar ``<artifact>.key``
holding a hash of the inputs that produced it: the stage's own config section
(plus the run seed where it matters) **and the upstream stage's key**. On a
rerun a stage is skipped only if its artifact exists *and* that key still
matches. Because each key folds in the upstream key, editing the geometry config
changes the geometry key, which changes the sample key, which changes the select
key, and so on — so exactly the affected stages (and everything downstream)
recompute, while unrelated/expensive stages stay cached. ``force=True`` ignores
the keys and recomputes regardless.
"""

from __future__ import annotations

import functools
import hashlib
import json
import logging
import time
from pathlib import Path

import numpy as np

from ..calculators import make_calculator
from ..config import TrainCraftConfig
from ..core import Workspace
from ..datasets import Dataset, read_frames, write_frames
from ..geometry import build_geometries
from ..labeling import label_frames, merge_shard_labels
from ..sampling import run_sampling
from ..selection import run_funnel
from ..state import log_event
from ..training import run_training
from ..validation import REPORT_NAME, load_reference_frames, resolve_calculator, run_validation

logger = logging.getLogger(__name__)

# Stages in pipeline order. dataset is terminal for frames; train consumes the
# dataset (or labelled frames) and emits a model; validate consumes the model +
# reference frames and emits a quality report.
STAGE_ORDER = ("geometry", "sample", "select", "label", "dataset", "train", "validate")
_PRODUCERS = ("geometry", "sample", "select", "label")
_ARTIFACT = {
    "geometry": ("structures", "initial.extxyz"),
    "sample": ("candidates", "candidates.extxyz"),
    "select": ("selected", "selected.extxyz"),
    "label": ("labeled_dft", "labeled.extxyz"),
}


def workspace_for(config: TrainCraftConfig) -> Workspace:
    return Workspace(Path(config.run.outdir) / config.run.name)


def enabled_stages(config: TrainCraftConfig) -> list[str]:
    """Stages actually requested by the config (geometry is always present)."""
    stages = ["geometry"]
    for name, section in (
        ("sample", config.sampling),
        ("select", config.selection),
        ("label", config.labeling),
        ("dataset", config.dataset),
        ("train", config.training),
        ("validate", config.validation),
    ):
        if section is not None:
            stages.append(name)
    return stages


def _artifact_path(ws: Workspace, stage: str) -> Path:
    sub, name = _ARTIFACT[stage]
    return ws.root / sub / name


def _latest_upstream_path(ws: Workspace, stage: str) -> Path | None:
    """Path of the most recent existing producer artifact before ``stage``."""
    idx = _PRODUCERS.index(stage) if stage in _PRODUCERS else len(_PRODUCERS)
    for upstream in reversed(_PRODUCERS[:idx]):
        path = _artifact_path(ws, upstream)
        if path.exists():
            return path
    return None


def _latest_upstream(ws: Workspace, stage: str):
    """Frames from the most recent existing artifact before ``stage``."""
    path = _latest_upstream_path(ws, stage)
    if path is None:
        raise FileNotFoundError(
            f"stage {stage!r} has no upstream artifact in {ws.root}; run earlier stages first"
        )
    return read_frames(path)


# --- staleness keys ("receipts") -------------------------------------------

def _dump(model) -> dict | None:
    """A JSON-able, deterministic snapshot of a config sub-model (or None)."""
    return model.model_dump(mode="json") if model is not None else None


def _hash(payload) -> str:
    blob = json.dumps(payload, sort_keys=True, default=str).encode()
    return hashlib.sha256(blob).hexdigest()[:16]


def _stage_inputs(config, stage: str) -> dict:
    """The config that determines a stage's output (its own section + seed)."""
    seed = config.run.seed
    return {
        "geometry": {"geometry": _dump(config.geometry), "seed": seed},
        "sample": {
            "sampling": _dump(config.sampling),
            "calculator": _dump(config.calculator),
            "seed": seed,
        },
        "select": {"selection": _dump(config.selection), "seed": seed},
        "label": {"labeling": _dump(config.labeling)},
        "dataset": {"dataset": _dump(config.dataset)},
        "train": {"training": _dump(config.training)},
        "validate": {"validation": _dump(config.validation)},
    }[stage]


def _key_file(artifact: Path) -> Path:
    return artifact.with_name(artifact.name + ".key")


def _read_key(artifact: Path) -> str | None:
    kf = _key_file(artifact)
    return kf.read_text().strip() if kf.exists() else None


def _write_key(artifact: Path, key: str) -> None:
    _key_file(artifact).write_text(key)


def _upstream_key(config, ws: Workspace, stage: str) -> str | None:
    """Key of the artifact this stage consumes (None if it has no producer yet)."""
    if stage == "train" and config.dataset is not None:
        return _read_key(Dataset(ws.root / config.dataset.path).path)
    if stage == "validate":
        # The report depends on the model under test: the train stage's manifest
        # when one ran, else the frames artifact the fallback comparison uses.
        if config.training is not None:
            return _read_key(ws.root / "model" / "manifest.json")
        if config.dataset is not None:
            return _read_key(Dataset(ws.root / config.dataset.path).path)
    path = _latest_upstream_path(ws, stage)
    return _read_key(path) if path is not None else None


def _stage_key(config, ws: Workspace, stage: str) -> str:
    """Hash of this stage's own inputs folded together with its upstream key."""
    return _hash({"self": _stage_inputs(config, stage), "up": _upstream_key(config, ws, stage)})


def _fresh(artifact: Path, key: str) -> bool:
    """True if the artifact exists and was produced with this exact key."""
    return artifact.exists() and _read_key(artifact) == key


# --- individual stages ------------------------------------------------------

def _emit(ws: Workspace, stage: str, event: str, **data) -> None:
    log_event(ws.root, stage, event, **data)


def _instrumented(fn):
    """Emit a ``failed`` event (then re-raise) when a stage dies."""
    stage = fn.__name__.removeprefix("stage_")

    @functools.wraps(fn)
    def wrapper(config, ws, force=False, **kwargs):
        try:
            return fn(config, ws, force=force, **kwargs)
        except Exception as exc:
            _emit(ws, stage, "failed", error=f"{type(exc).__name__}: {exc}")
            raise

    return wrapper


@_instrumented
def stage_geometry(config, ws, force=False):
    out = _artifact_path(ws, "geometry")
    key = _stage_key(config, ws, "geometry")
    if not force and _fresh(out, key):
        logger.info("geometry: up to date, skipping (%s)", out)
        _emit(ws, "geometry", "skipped", artifact=str(out))
        return read_frames(out)
    if config.geometry is None:
        raise ValueError("config has no [geometry] section: nothing to build")
    _emit(ws, "geometry", "start")
    t0 = time.perf_counter()
    structures = build_geometries(config.geometry)
    ws.subdir("structures")
    write_frames(out, structures)
    _write_key(out, key)
    _emit(ws, "geometry", "done", n_frames=len(structures),
          wall_seconds=round(time.perf_counter() - t0, 2), artifact=str(out))
    return structures


@_instrumented
def stage_sample(config, ws, force=False):
    if config.sampling is None:
        return _latest_upstream(ws, "sample")
    out = _artifact_path(ws, "sample")
    key = _stage_key(config, ws, "sample")
    if not force and _fresh(out, key):
        logger.info("sample: up to date, skipping (%s)", out)
        _emit(ws, "sample", "skipped", artifact=str(out))
        return read_frames(out)
    if config.calculator is None:
        raise ValueError("[sampling] needs a [calculator]")
    seeds = _latest_upstream(ws, "sample")
    calc = make_calculator(config.calculator)
    _emit(ws, "sample", "start", n_in=len(seeds))
    t0 = time.perf_counter()
    candidates: list = []
    for i, seed in enumerate(seeds):
        # Every seed structure is sampled; each gets its own sampler job dir so
        # trajectory artifacts don't collide. Seeds number 10s-100s (conformers,
        # replicas) — frame-scale fan-out (100k+) must shard per worker instead.
        job = ws.job("candidates") if len(seeds) == 1 else ws.job("candidates", f"seed_{i:03d}")
        candidates.extend(run_sampling(seed, calc, job, config.sampling))
    write_frames(out, candidates)
    _write_key(out, key)
    _emit(ws, "sample", "done", n_frames=len(candidates),
          wall_seconds=round(time.perf_counter() - t0, 2), artifact=str(out))
    return candidates


@_instrumented
def stage_select(config, ws, force=False):
    if config.selection is None:
        return _latest_upstream(ws, "select")
    out = _artifact_path(ws, "select")
    key = _stage_key(config, ws, "select")
    if not force and _fresh(out, key):
        logger.info("select: up to date, skipping (%s)", out)
        _emit(ws, "select", "skipped", artifact=str(out))
        return read_frames(out)
    _emit(ws, "select", "start")
    t0 = time.perf_counter()
    selected = run_funnel(_latest_upstream(ws, "select"), config.selection)
    ws.subdir("selected")
    write_frames(out, selected)
    _write_key(out, key)
    _emit(ws, "select", "done", n_frames=len(selected),
          wall_seconds=round(time.perf_counter() - t0, 2), artifact=str(out))
    return selected


def label_shard(config, ws, shard: tuple[int, int]):
    """One labeling shard: label frames ``[i::n]`` into its own journal dir.

    Deliberately *not* instrumented and writing no events, no ``labeled.extxyz``
    and no ``.key``: N shard tasks run concurrently and ``events.jsonl`` has a
    single-writer contract — the shard's ``receipts.jsonl`` is its progress
    record, and only the merge step publishes the stage artifact.
    """
    if config.labeling is None:
        raise ValueError("--shard needs a [labeling] section")
    i, n = shard
    if not 0 <= i < n:
        raise ValueError(f"shard index {i} out of range for {n} shards")
    # Round-robin split: DFT cost often trends along the trajectory, so
    # contiguous chunks would load-balance badly.
    frames = _latest_upstream(ws, "label")[i::n]
    job = ws.job("labeled_dft", f"shard_{i:02d}")
    logger.info("labeling shard %d/%d: %d frames -> %s", i, n, len(frames), job.dir)
    return label_frames(
        frames,
        config.labeling.calculator,
        out_dir=job.dir,
        on_error=config.labeling.on_error,
    )


@_instrumented
def stage_label(config, ws, force=False, merge_shards=False):
    if config.labeling is None:
        return _latest_upstream(ws, "label")
    out = _artifact_path(ws, "label")
    key = _stage_key(config, ws, "label")
    if not force and _fresh(out, key):
        logger.info("label: up to date, skipping (%s)", out)
        _emit(ws, "label", "skipped", artifact=str(out))
        return read_frames(out)
    job = ws.job("labeled_dft")
    frames = _latest_upstream(ws, "label")
    _emit(ws, "label", "start", n_in=len(frames))
    t0 = time.perf_counter()
    if merge_shards:
        labeled, manifest = merge_shard_labels(
            frames, config.labeling.calculator, out_dir=job.dir
        )
    else:
        labeled = label_frames(
            frames,
            config.labeling.calculator,
            out_dir=job.dir,
            on_error=config.labeling.on_error,
        )
        manifest = json.loads((job.dir / "manifest.json").read_text())
    write_frames(out, labeled)
    _write_key(out, key)
    _emit(ws, "label", "done", n_frames=len(labeled), n_failed=manifest["n_failed"],
          n_reused=manifest["n_reused"],
          wall_seconds=round(time.perf_counter() - t0, 2), artifact=str(out))
    return labeled


@_instrumented
def stage_dataset(config, ws, force=False):
    frames = _latest_upstream(ws, "dataset")
    if config.dataset is None:
        return frames
    ds = Dataset(ws.root / config.dataset.path)
    key = _stage_key(config, ws, "dataset")
    if not force and _fresh(ds.path, key):
        logger.info("dataset: up to date, skipping (%s)", ds.path)
        _emit(ws, "dataset", "skipped", artifact=str(ds.path))
        return frames
    _emit(ws, "dataset", "start")
    t0 = time.perf_counter()
    ds.append(frames)
    ds.write()
    _write_key(ds.path, key)
    logger.info("dataset written: %s (%d frames)", ds.path, len(ds))
    _emit(ws, "dataset", "done", n_frames=len(ds),
          wall_seconds=round(time.perf_counter() - t0, 2), artifact=str(ds.path))
    return frames


@_instrumented
def stage_train(config, ws, force=False):
    if config.training is None:
        return _latest_upstream(ws, "train")
    job = ws.job("model")
    manifest = job.dir / "manifest.json"
    key = _stage_key(config, ws, "train")
    if not force and _fresh(manifest, key):
        logger.info("train: up to date, skipping (%s)", manifest)
        _emit(ws, "train", "skipped", artifact=str(manifest))
        return _training_frames(config, ws)
    frames = _training_frames(config, ws)
    _emit(ws, "train", "start", n_in=len(frames))
    t0 = time.perf_counter()
    result = run_training(frames, config.training, job)
    _write_key(manifest, key)
    logger.info(
        "trained '%s' on %d frames (model: %s)",
        config.training.name, result.n_train, result.model_path,
    )
    _emit(ws, "train", "done", n_frames=result.n_train,
          wall_seconds=round(time.perf_counter() - t0, 2), artifact=str(result.model_path))
    return frames


def _training_frames(config, ws) -> list:
    """Frames to train on: the dataset artifact if built, else the latest upstream."""
    if config.dataset is not None:
        ds_path = Dataset(ws.root / config.dataset.path).path
        if ds_path.exists():
            return read_frames(ds_path)
    return _latest_upstream(ws, "train")


@_instrumented
def stage_validate(config, ws, force=False):
    if config.validation is None:
        return _latest_upstream(ws, "validate")
    out = ws.root / "validation" / REPORT_NAME
    key = _stage_key(config, ws, "validate")
    if not force and _fresh(out, key):
        logger.info("validate: up to date, skipping (%s)", out)
        _emit(ws, "validate", "skipped", artifact=str(out))
        return _validation_frames(config, ws)
    frames = _validation_frames(config, ws)
    calc_cfg = resolve_calculator(config.validation, ws.root / "model" / "manifest.json")
    _emit(ws, "validate", "start", n_in=len(frames))
    t0 = time.perf_counter()
    result = run_validation(frames, calc_cfg, config.validation, out_dir=ws.root / "validation")
    _write_key(out, key)
    verdict = {True: "passed", False: "FAILED", None: "no thresholds set"}[result.passed]
    logger.info(
        "validated %d frames (%s): %s", result.n_frames, verdict, result.report_path
    )
    _emit(ws, "validate", "done", n_frames=result.n_frames, passed=result.passed,
          wall_seconds=round(time.perf_counter() - t0, 2), artifact=str(out))
    return frames


def _validation_frames(config, ws) -> list:
    """Reference frames: test_file > training holdout (valid.xyz) > upstream."""
    v = config.validation
    if v.test_file:
        return load_reference_frames(v.test_file)
    valid_xyz = ws.root / "model" / "valid.xyz"
    if config.training is not None and valid_xyz.exists():
        return load_reference_frames(valid_xyz)
    return _training_frames(config, ws)


_DISPATCH = {
    "geometry": stage_geometry,
    "sample": stage_sample,
    "select": stage_select,
    "label": stage_label,
    "dataset": stage_dataset,
    "train": stage_train,
    "validate": stage_validate,
}


def run_stage(
    name: str,
    config,
    ws=None,
    *,
    force=False,
    shard: tuple[int, int] | None = None,
    merge_shards: bool = False,
):
    """Run a single named stage (seeding RNG so standalone runs are reproducible).

    ``shard=(i, n)`` labels the i-th of n frame shards into its own journal dir;
    ``merge_shards`` assembles those shards into the stage artifact. Both apply
    to the ``label`` stage only.
    """
    if name not in _DISPATCH:
        raise ValueError(f"unknown stage {name!r}; choose from {STAGE_ORDER}")
    if (shard is not None or merge_shards) and name != "label":
        raise ValueError("--shard/--merge-shards apply to the 'label' stage only")
    if shard is not None and merge_shards:
        raise ValueError("--shard and --merge-shards are mutually exclusive")
    ws = ws or workspace_for(config)
    if config.run.seed is not None:
        np.random.seed(config.run.seed)
    if shard is not None:
        return label_shard(config, ws, shard)
    if merge_shards:
        return stage_label(config, ws, force=force, merge_shards=True)
    return _DISPATCH[name](config, ws, force=force)
