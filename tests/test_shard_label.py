"""Sharded labeling: --shard I:N tasks + --merge-shards assembly."""

from __future__ import annotations

import json

import pytest

from traincraft.config.models import (
    CrystalBuilder,
    EmtCalc,
    GeometryConfig,
    LabelingConfig,
    MdSampling,
    RunConfig,
    SelectionConfig,
    TrainCraftConfig,
)
from traincraft.datasets.io import read_frames
from traincraft.orchestration.stages import run_stage
from traincraft.state import read_events


def _cfg(tmp_path, name):
    return TrainCraftConfig(
        run=RunConfig(name=name, outdir=str(tmp_path), seed=1),
        geometry=GeometryConfig(
            builder=CrystalBuilder(
                name="Cu", crystalstructure="fcc", a=3.6, cubic=True, supercell=(2, 2, 2)
            )
        ),
        calculator=EmtCalc(),
        sampling=MdSampling(temperature=300.0, steps=30, interval=10),
        selection=SelectionConfig(budget=4),
        labeling=LabelingConfig(calculator=EmtCalc()),
    )


def _prepare(tmp_path, name):
    cfg = _cfg(tmp_path, name)
    for s in ("geometry", "sample", "select"):
        run_stage(s, cfg)
    return cfg


def test_sharded_equals_serial(tmp_path):
    serial = _prepare(tmp_path, "serial")
    sharded = _prepare(tmp_path, "sharded")

    serial_frames = run_stage("label", serial)

    run_stage("label", sharded, shard=(0, 2))
    run_stage("label", sharded, shard=(1, 2))
    run_dir = tmp_path / "sharded"
    # shard tasks publish nothing: no artifact, no .key, no label events
    assert not (run_dir / "labeled_dft" / "labeled.extxyz").exists()
    assert (run_dir / "labeled_dft" / "shard_00" / "done.extxyz").exists()
    assert (run_dir / "labeled_dft" / "shard_01" / "receipts.jsonl").exists()
    assert not [e for e in read_events(run_dir) if e["stage"] == "label"]

    merged = run_stage("label", sharded, merge_shards=True)

    assert len(merged) == len(serial_frames)
    assert {s.hash for s in merged} == {s.hash for s in serial_frames}
    for m, s in zip(
        sorted(merged, key=lambda x: x.hash),
        sorted(serial_frames, key=lambda x: x.hash),
        strict=True,
    ):
        assert m.properties["energy"] == pytest.approx(s.properties["energy"])

    # the merge publishes artifact + key + events, like a serial label run
    out = run_dir / "labeled_dft" / "labeled.extxyz"
    assert out.exists() and out.with_suffix(".extxyz.key").exists()
    events = [e["event"] for e in read_events(run_dir) if e["stage"] == "label"]
    assert events == ["start", "done"]
    manifest = json.loads((run_dir / "labeled_dft" / "manifest.json").read_text())
    assert manifest["n_shards"] == 2
    assert manifest["n_failed"] == 0
    assert len(read_frames(out)) == len(serial_frames)


def test_missing_shard_becomes_failures_not_recompute(tmp_path):
    cfg = _prepare(tmp_path, "gappy")
    run_stage("label", cfg, shard=(0, 2))  # shard 1 never runs

    merged = run_stage("label", cfg, merge_shards=True)
    manifest = json.loads((tmp_path / "gappy" / "labeled_dft" / "manifest.json").read_text())
    assert manifest["n_failed"] > 0
    assert manifest["n_failed"] + len(merged) == manifest["n_attempted"]
    assert all("missing from every shard journal" in f["error"] for f in manifest["failures"])


def test_shard_rerun_reuses_journal(tmp_path):
    cfg = _prepare(tmp_path, "rerun")
    run_stage("label", cfg, shard=(0, 2))
    run_stage("label", cfg, shard=(0, 2))  # e.g. a requeued array task
    manifest = json.loads(
        (tmp_path / "rerun" / "labeled_dft" / "shard_00" / "manifest.json").read_text()
    )
    assert manifest["n_reused"] == manifest["n_attempted"]
    assert manifest["n_failed"] == 0


def test_shard_flags_are_label_only(tmp_path):
    cfg = _prepare(tmp_path, "guard")
    with pytest.raises(ValueError, match="label"):
        run_stage("sample", cfg, shard=(0, 2))
    with pytest.raises(ValueError, match="mutually exclusive"):
        run_stage("label", cfg, shard=(0, 2), merge_shards=True)
    with pytest.raises(ValueError, match="out of range"):
        run_stage("label", cfg, shard=(2, 2))
