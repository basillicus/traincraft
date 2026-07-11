"""The watch loop: sacct polling, silent-death events, remote-state ingest."""

from __future__ import annotations

import json

import pytest

from traincraft.orchestration.watch import _aggregate, watch
from traincraft.state import log_event, read_events


def _submitted_run(run_dir, *, stages=("geometry",), host=None, remote_dir=None, jobs=None):
    jobs = jobs or {s: str(1001 + i) for i, s in enumerate(stages)}
    extra = {}
    if host:
        extra = {"host": host, "remote_dir": remote_dir}
    log_event(run_dir, "run", "start", engine="slurm", stages=list(stages), jobs=jobs, **extra)
    for s, jid in jobs.items():
        log_event(run_dir, s, "submitted", job_id=jid, host=host)
    return jobs


def test_aggregate_matrix():
    assert _aggregate([]) == "queued"  # accounting lag
    assert _aggregate(["PENDING"]) == "queued"
    assert _aggregate(["RUNNING", "COMPLETED"]) == "running"
    assert _aggregate(["COMPLETED", "COMPLETED"]) == "completed"
    assert _aggregate(["COMPLETED", "OUT_OF_MEMORY"]) == "dead:OUT_OF_MEMORY"
    assert _aggregate(["CANCELLED"]) == "dead:CANCELLED"
    assert _aggregate(["PENDING", "COMPLETED"]) == "queued"


def test_silent_death_records_failed_once(fake_bin, tmp_path):
    run_dir = tmp_path / "run"
    _submitted_run(run_dir)
    (fake_bin / "sacct.out").write_text("1001|FAILED|1:0\n")

    assert watch(run_dir, once=True, echo=lambda *_: None) == "failed"
    # a second pass must not duplicate the failure
    assert watch(run_dir, once=True, echo=lambda *_: None) == "failed"

    failed = [e for e in read_events(run_dir) if e["event"] == "failed"]
    assert len(failed) == 1
    assert failed[0]["stage"] == "geometry"
    assert failed[0]["slurm_state"] == "FAILED"
    assert failed[0]["job_id"] == "1001"


def test_pending_run_is_in_progress(fake_bin, tmp_path):
    run_dir = tmp_path / "run"
    _submitted_run(run_dir)
    (fake_bin / "sacct.out").write_text("1001|PENDING|0:0\n")

    assert watch(run_dir, once=True, echo=lambda *_: None) == "in-progress"
    assert not [e for e in read_events(run_dir) if e["event"] == "failed"]


def test_array_job_aggregates_elements(fake_bin, tmp_path):
    run_dir = tmp_path / "run"
    _submitted_run(run_dir, stages=("label",), jobs={"label": "2000"})
    (fake_bin / "sacct.out").write_text("2000_0|COMPLETED|0:0\n2000_1|OUT_OF_MEMORY|0:125\n")

    assert watch(run_dir, once=True, echo=lambda *_: None) == "failed"
    failed = [e for e in read_events(run_dir) if e["event"] == "failed"]
    assert failed[0]["slurm_state"] == "OUT_OF_MEMORY"


def test_remote_ingest_dedups_and_completes(fake_bin, tmp_path):
    remote = tmp_path / "remote-run"
    log_event(remote, "geometry", "start")
    log_event(remote, "geometry", "done", n_frames=3)
    shard = remote / "labeled_dft" / "shard_00"
    shard.mkdir(parents=True)
    (shard / "receipts.jsonl").write_text(
        json.dumps({"ts": "2099-01-01T00:00:00+00:00", "i": 0, "status": "ok"}) + "\n"
    )

    run_dir = tmp_path / "mirror-run"
    _submitted_run(run_dir, host="cluster", remote_dir=str(remote))
    (fake_bin / "sacct.out").write_text("1001|COMPLETED|0:0\n")

    assert watch(run_dir, once=True, echo=lambda *_: None) == "completed"
    n_lines = len((run_dir / "events.jsonl").read_text().splitlines())
    # re-watching pulls the same remote events again without duplicating them
    assert watch(run_dir, once=True, echo=lambda *_: None) == "completed"
    assert len((run_dir / "events.jsonl").read_text().splitlines()) == n_lines
    assert (run_dir / "labeled_dft" / "receipts.jsonl").read_text().count('"ok"') == 1

    states = {e["stage"]: e["event"] for e in read_events(run_dir) if e["stage"] != "run"}
    assert states["geometry"] == "done"


def test_watch_needs_a_submitted_run(tmp_path):
    run_dir = tmp_path / "run"
    log_event(run_dir, "geometry", "start")
    with pytest.raises(ValueError, match="no submitted Slurm jobs"):
        watch(run_dir, once=True)


def test_merge_job_failure_lands_on_label_stage(fake_bin, tmp_path):
    run_dir = tmp_path / "run"
    _submitted_run(
        run_dir, stages=("label",), jobs={"label": "3000", "label_merge": "3001"}
    )
    (fake_bin / "sacct.out").write_text("3000|COMPLETED|0:0\n3001|TIMEOUT|0:0\n")

    assert watch(run_dir, once=True, echo=lambda *_: None) == "failed"
    failed = [e for e in read_events(run_dir) if e["event"] == "failed"]
    assert failed[0]["stage"] == "label"
    assert failed[0]["slurm_state"] == "TIMEOUT"
