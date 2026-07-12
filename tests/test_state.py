"""Run-state layer: event logs, status folding, and the SQLite run index."""

from __future__ import annotations

import json

import pytest

from traincraft import RunIndex, run_pipeline, run_status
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
from traincraft.state import EVENTS_NAME, log_event, read_events


def _config(tmp_path, name="evrun", **overrides):
    kwargs = dict(
        run=RunConfig(name=name, outdir=str(tmp_path), seed=1),
        geometry=GeometryConfig(
            builder=CrystalBuilder(
                name="Cu", crystalstructure="fcc", a=3.6, cubic=True, supercell=(2, 2, 2)
            )
        ),
        calculator=EmtCalc(),
        sampling=MdSampling(temperature=300.0, steps=30, interval=10),
        selection=SelectionConfig(budget=2),
        labeling=LabelingConfig(calculator=EmtCalc()),
    )
    kwargs.update(overrides)
    return TrainCraftConfig(**kwargs)


def test_log_and_read_events_roundtrip(tmp_path):
    log_event(tmp_path, "geometry", "start")
    log_event(tmp_path, "geometry", "done", n_frames=1, wall_seconds=0.1)
    events = read_events(tmp_path)
    assert [e["event"] for e in events] == ["start", "done"]
    assert events[1]["n_frames"] == 1
    assert all("ts" in e for e in events)


def test_read_events_skips_torn_lines(tmp_path):
    log_event(tmp_path, "sample", "start")
    with (tmp_path / EVENTS_NAME).open("a") as fh:
        fh.write('{"stage": "sample", "ev')  # crash mid-write
    assert len(read_events(tmp_path)) == 1


def test_run_status_empty(tmp_path):
    assert run_status(tmp_path)["status"] == "empty"


def test_run_status_folds_stage_lifecycle(tmp_path):
    log_event(tmp_path, "run", "start", engine="local", stages=["geometry", "sample"])
    log_event(tmp_path, "geometry", "start")
    log_event(tmp_path, "geometry", "done", n_frames=1, wall_seconds=0.1)
    log_event(tmp_path, "sample", "start")

    st = run_status(tmp_path)
    assert st["status"] == "running"
    assert st["engine"] == "local"
    assert st["stages"]["geometry"]["state"] == "done"
    assert st["stages"]["sample"]["state"] == "running"
    assert st["last_stage"] == "sample"

    log_event(tmp_path, "sample", "done", n_frames=5, wall_seconds=0.2)
    assert run_status(tmp_path)["status"] == "completed"


def test_run_status_failed_and_recovered(tmp_path):
    log_event(tmp_path, "run", "start", engine="local", stages=["geometry"])
    log_event(tmp_path, "geometry", "start")
    log_event(tmp_path, "geometry", "failed", error="ValueError: boom")
    st = run_status(tmp_path)
    assert st["status"] == "failed"
    assert "boom" in st["stages"]["geometry"]["error"]

    # a successful rerun supersedes the failure — including its error text
    log_event(tmp_path, "geometry", "start")
    log_event(tmp_path, "geometry", "done", n_frames=1)
    st = run_status(tmp_path)
    assert st["status"] == "completed"
    assert "error" not in st["stages"]["geometry"]


def test_run_status_label_progress_from_receipts(tmp_path):
    log_event(tmp_path, "run", "start", engine="slurm", stages=["label"])
    log_event(tmp_path, "label", "start", n_in=100)
    receipts = tmp_path / "labeled_dft"
    receipts.mkdir()
    lines = [
        {"ts": "2099-01-01T00:00:00+00:00", "i": i, "status": "ok" if i else "failed"}
        for i in range(4)
    ]
    (receipts / "receipts.jsonl").write_text("\n".join(json.dumps(x) for x in lines) + "\n")

    st = run_status(tmp_path)
    assert st["stages"]["label"]["progress"] == {"n_done": 3, "n_failed": 1}


def test_submitted_event_reads_as_queued(tmp_path):
    log_event(tmp_path, "run", "start", engine="slurm", stages=["geometry", "sample"])
    log_event(tmp_path, "geometry", "submitted", job_id="101", host="leonardo")
    log_event(tmp_path, "sample", "submitted", job_id="102", host="leonardo")

    st = run_status(tmp_path)
    assert st["status"] == "queued"
    assert st["stages"]["geometry"]["state"] == "queued"
    assert st["stages"]["geometry"]["job_id"] == "101"


def test_start_keeps_job_id_from_submitted(tmp_path):
    log_event(tmp_path, "run", "start", engine="slurm", stages=["geometry"])
    log_event(tmp_path, "geometry", "submitted", job_id="101")
    log_event(tmp_path, "geometry", "start")

    st = run_status(tmp_path)
    assert st["status"] == "running"
    geo = st["stages"]["geometry"]
    assert geo["state"] == "running"
    assert geo["job_id"] == "101"  # accumulated, not replaced
    assert geo["started"] is not None

    log_event(tmp_path, "geometry", "done", n_frames=1)
    assert run_status(tmp_path)["status"] == "completed"


def test_label_progress_sums_shard_receipts(tmp_path):
    log_event(tmp_path, "run", "start", engine="slurm", stages=["label"])
    log_event(tmp_path, "label", "submitted", job_id="7")  # sharded: no start yet
    for shard, statuses in enumerate([("ok", "ok"), ("ok", "failed")]):
        d = tmp_path / "labeled_dft" / f"shard_{shard:02d}"
        d.mkdir(parents=True)
        lines = [
            {"ts": "2099-01-01T00:00:00+00:00", "i": i, "status": s}
            for i, s in enumerate(statuses)
        ]
        (d / "receipts.jsonl").write_text("\n".join(json.dumps(x) for x in lines) + "\n")

    st = run_status(tmp_path)
    assert st["stages"]["label"]["state"] == "queued"
    assert st["stages"]["label"]["progress"] == {"n_done": 3, "n_failed": 1}


def test_pipeline_emits_events_and_completes(tmp_path):
    cfg = _config(tmp_path)
    run_pipeline(cfg)
    run_dir = tmp_path / "evrun"
    assert (run_dir / EVENTS_NAME).exists()

    st = run_status(run_dir)
    assert st["status"] == "completed"
    assert st["planned"] == ["geometry", "sample", "select", "label"]
    assert all(st["stages"][s]["state"] == "done" for s in st["planned"])
    assert st["stages"]["label"]["n_failed"] == 0

    # rerun: everything cached, still reads as completed
    run_pipeline(cfg)
    st = run_status(run_dir)
    assert st["status"] == "completed"
    assert all(st["stages"][s]["state"] == "cached" for s in st["planned"])


def test_pipeline_failure_recorded(tmp_path, monkeypatch):
    def _explode(*a, **k):
        raise RuntimeError("no calculator today")

    monkeypatch.setattr("traincraft.orchestration.stages.run_sampling", _explode)
    cfg = _config(tmp_path, name="evfail")
    with pytest.raises(RuntimeError, match="no calculator today"):
        run_pipeline(cfg)

    st = run_status(tmp_path / "evfail")
    assert st["status"] == "failed"
    assert st["stages"]["sample"]["state"] == "failed"
    assert "no calculator today" in st["stages"]["sample"]["error"]


def test_run_index_refresh_and_list(tmp_path):
    run_pipeline(_config(tmp_path, name="run_a"))
    run_pipeline(_config(tmp_path, name="run_b"))

    index = RunIndex(tmp_path)
    assert index.refresh() == 2
    assert index.refresh() == 0  # nothing changed since
    names = {st["name"] for st in index.runs()}
    assert names == {"run_a", "run_b"}
    assert all(st["status"] == "completed" for st in index.runs())

    # index is a disposable cache: delete and it rebuilds
    index.path.unlink()
    assert RunIndex(tmp_path).refresh() == 2


def test_run_index_drops_vanished_runs(tmp_path):
    import shutil

    run_pipeline(_config(tmp_path, name="run_a"))
    index = RunIndex(tmp_path)
    index.refresh()
    shutil.rmtree(tmp_path / "run_a")
    index.refresh()
    assert index.runs() == []
