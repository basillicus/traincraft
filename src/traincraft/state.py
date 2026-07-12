"""Run state: append-only event logs + a disposable SQLite index.

Every stage appends one JSON line to ``<run>/events.jsonl`` when it starts,
finishes, is skipped (cache hit), or fails; the runner adds run-level events
(engine, planned stages). That file is the **source of truth** for a run's
state: one small file per run whose size scales with the number of *stages*,
never with the number of frames the run labels.

Why this split (and not SQLite everywhere): on HPC the stage processes run on
compute nodes against Lustre/NFS, where SQLite's POSIX-lock-based concurrency
is exactly what network filesystems get wrong (silent corruption). Appends to
one file per run need no locking — and stage jobs are dependency-chained, so
there is never more than one writer at a time anyway.

The cross-run index (``<outdir>/index.db``) is a **cache**: SQLite, written
only by the CLI/service on the login node (single writer), refreshed lazily
from whichever event logs changed since the last look. Deleting it is always
safe — the next ``traincraft runs`` rebuilds it from the event logs.
"""

from __future__ import annotations

import json
import logging
import sqlite3
from datetime import datetime, timezone
from pathlib import Path

logger = logging.getLogger(__name__)

EVENTS_NAME = "events.jsonl"
INDEX_NAME = "index.db"

_STAGE_STATE = {
    "submitted": "queued",  # handed to a scheduler; job_id in the event data
    "start": "running",
    "done": "done",
    "skipped": "cached",
    "failed": "failed",
}


def log_event(run_dir: str | Path, stage: str, event: str, **data) -> None:
    """Append one event record to the run's log (best-effort: never raises OSError)."""
    record = {
        "ts": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "stage": stage,
        "event": event,
        **data,
    }
    try:
        run_dir = Path(run_dir)
        run_dir.mkdir(parents=True, exist_ok=True)
        with (run_dir / EVENTS_NAME).open("a") as fh:
            fh.write(json.dumps(record, default=str) + "\n")
    except OSError:  # state logging must never kill the science
        logger.warning("could not append to %s", run_dir / EVENTS_NAME, exc_info=True)


def read_events(run_dir: str | Path) -> list[dict]:
    """All events of a run, oldest first (empty if the run has no log)."""
    path = Path(run_dir) / EVENTS_NAME
    if not path.exists():
        return []
    events = []
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            events.append(json.loads(line))
        except json.JSONDecodeError:  # torn write at a crash: skip the line
            logger.debug("skipping malformed event line in %s", path)
    return events


def _label_progress(run_dir: Path, since_ts: str | None) -> dict | None:
    """Live per-frame counts for a running label stage, from receipts.jsonl."""
    from .labeling import RECEIPTS_NAME  # local import: avoid cycle at module load

    label_dir = run_dir / "labeled_dft"
    # Serial labeling appends to one receipts file; sharded labeling to one per
    # shard dir (bounded by worker count, never per frame).
    paths = [label_dir / RECEIPTS_NAME, *sorted(label_dir.glob(f"shard_*/{RECEIPTS_NAME}"))]
    n_ok = n_failed = seen = 0
    for path in paths:
        if not path.exists():
            continue
        seen += 1
        for line in path.read_text().splitlines():
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            if since_ts and rec.get("ts", "") < since_ts:
                continue  # receipts from an earlier attempt
            if rec.get("status") == "ok":
                n_ok += 1
            elif rec.get("status") == "failed":
                n_failed += 1
    if not seen:
        return None
    return {"n_done": n_ok, "n_failed": n_failed}


def run_status(run_dir: str | Path) -> dict:
    """Fold a run's event log into its current status.

    Returns ``{"name", "status", "engine", "planned", "stages": {stage: {...}},
    "started", "updated"}`` where ``status`` is one of ``empty | queued |
    running | failed | completed | partial`` (queued: submitted to a scheduler,
    nothing running yet; partial: some stages done, plan unknown or unfinished,
    nothing currently running).
    """
    run_dir = Path(run_dir)
    events = read_events(run_dir)
    stages: dict[str, dict] = {}
    engine = None
    planned: list[str] | None = None
    started = updated = None

    for e in events:
        ts = e.get("ts")
        started = started or ts
        updated = ts or updated
        name, ev = e.get("stage"), e.get("event")
        data = {k: v for k, v in e.items() if k not in ("stage", "event", "ts")}
        if name == "run":
            engine = data.get("engine", engine)
            planned = data.get("stages", planned)
            continue
        if ev in _STAGE_STATE:
            # Accumulate, never replace: a "start" must not drop the job_id
            # recorded by an earlier "submitted" event.
            st = stages.setdefault(name, {})
            if ev in ("submitted", "start"):
                # A new attempt supersedes an earlier failure of this stage.
                st.pop("error", None)
                st.pop("slurm_state", None)
            st.update(data)
            st["state"] = _STAGE_STATE[ev]
            if ev == "start":
                st["started"] = ts

    # Sharded labeling emits no "start" until the merge job, so live progress
    # is also relevant while the stage is only queued (shards may be running).
    label = stages.get("label")
    if label is not None and label["state"] in ("queued", "running"):
        progress = _label_progress(run_dir, label.get("started"))
        if progress is not None:
            label["progress"] = progress

    states = [st["state"] for st in stages.values()]
    if not stages:
        status = "empty"
    elif "failed" in states:
        status = "failed"
    elif "running" in states:
        status = "running"
    elif "queued" in states:
        status = "queued"
    elif planned and all(
        stages.get(p, {}).get("state") in ("done", "cached") for p in planned
    ):
        status = "completed"
    elif planned:
        status = "partial"
    else:  # no plan recorded (standalone stage runs): all seen stages finished
        status = "partial"

    last_stage = next(reversed(stages), None)
    return {
        "name": run_dir.name,
        "dir": str(run_dir),
        "status": status,
        "engine": engine,
        "planned": planned,
        "stages": stages,
        "last_stage": last_stage,
        "started": started,
        "updated": updated,
    }


class RunIndex:
    """SQLite index over every run below ``outdir`` — a disposable cache.

    ``refresh()`` re-derives rows only for runs whose ``events.jsonl`` changed
    since the last refresh, and drops rows whose run directories vanished.
    Only ever open this on the submit/login side (single writer); compute jobs
    write event logs, never the index.
    """

    def __init__(self, outdir: str | Path):
        self.outdir = Path(outdir)
        self.path = self.outdir / INDEX_NAME

    def _connect(self) -> sqlite3.Connection:
        con = sqlite3.connect(self.path)
        con.execute(
            """CREATE TABLE IF NOT EXISTS runs (
                   dir TEXT PRIMARY KEY, name TEXT, status TEXT, last_stage TEXT,
                   engine TEXT, started TEXT, updated TEXT,
                   events_mtime REAL, detail TEXT)"""
        )
        return con

    def refresh(self) -> int:
        """Sync the index with the event logs on disk; return #rows updated."""
        con = self._connect()
        try:
            known = dict(con.execute("SELECT dir, events_mtime FROM runs"))
            seen, updated = set(), 0
            for events in sorted(self.outdir.glob(f"*/{EVENTS_NAME}")):
                run_dir = events.parent
                seen.add(str(run_dir))
                mtime = events.stat().st_mtime
                if known.get(str(run_dir)) == mtime:
                    continue
                st = run_status(run_dir)
                con.execute(
                    "REPLACE INTO runs VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
                    (
                        str(run_dir), st["name"], st["status"], st["last_stage"],
                        st["engine"], st["started"], st["updated"],
                        mtime, json.dumps(st),
                    ),
                )
                updated += 1
            gone = set(known) - seen
            if gone:
                con.executemany(
                    "DELETE FROM runs WHERE dir = ?", [(d,) for d in gone]
                )
            con.commit()
            return updated
        finally:
            con.close()

    def runs(self) -> list[dict]:
        """All indexed runs, most recently updated first."""
        con = self._connect()
        try:
            rows = con.execute(
                "SELECT detail FROM runs ORDER BY updated DESC, name"
            ).fetchall()
            return [json.loads(detail) for (detail,) in rows]
        finally:
            con.close()
