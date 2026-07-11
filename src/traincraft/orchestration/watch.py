"""Follow a submitted Slurm run: ingest remote state, catch silent job deaths.

The scheduler advances the DAG (afterok chaining) — this loop only *observes*
and *records*. Each pass: pull the remote ``events.jsonl`` into the local
mirror (exact-line dedup, idempotent), mirror the labeling receipts for live
progress, poll ``sacct`` for every submitted job, and append a ``failed``
event for any job the queue killed before its stage process could log one
(OOM, TIMEOUT, node failure, a dependency cancel). Because such a job is
dead, there is provably no concurrent writer on the mirror file — the state
layer's single-writer-per-file invariant holds in both SSH and login-node
mode.

Re-entrant by construction: all state comes from ``events.jsonl``, so any
invocation — including two racing ones — converges on the same picture. The
multi-cluster follow-up slots into the *act* step of the pass (submit the
next stage elsewhere, move data); the loop shape stays the same.
"""

from __future__ import annotations

import logging
import time
from pathlib import Path

from ..state import EVENTS_NAME, log_event, read_events, run_status
from .transport import Transport

logger = logging.getLogger(__name__)

# sacct states that mean the job is gone and will not write anything further.
_DEAD = {
    "FAILED", "CANCELLED", "TIMEOUT", "OUT_OF_MEMORY", "NODE_FAIL",
    "BOOT_FAIL", "DEADLINE", "PREEMPTED",
}
_STAGE_TERMINAL = {"done", "cached", "failed"}


def poll_jobs(transport: Transport, job_ids: list[str]) -> dict[str, str]:
    """Queue state per submitted job id: ``queued|running|completed|dead:<STATE>``.

    Uses ``sacct`` (covers finished jobs, unlike squeue). A job array's parent
    id aggregates its element rows: dead if any element died and all are
    terminal, running if any runs, completed only when every element is.
    Ids unknown to sacct (accounting lag) read as ``queued``.
    """
    if not job_ids:
        return {}
    res = transport.run(
        ["sacct", "-X", "--parsable2", "--noheader",
         "--format=JobID,State,ExitCode", "-j", ",".join(job_ids)],
        check=False,
    )
    if res.returncode != 0:
        raise RuntimeError(f"sacct failed: {res.stderr.strip() or res.stdout.strip()!r}")

    rows: dict[str, list[str]] = {}
    for line in res.stdout.splitlines():
        parts = line.split("|")
        if len(parts) < 2 or not parts[0]:
            continue
        parent = parts[0].split("_")[0].split(".")[0]
        state = parts[1].split()[0]  # "CANCELLED by 1234" -> "CANCELLED"
        rows.setdefault(parent, []).append(state)
    return {jid: _aggregate(rows.get(jid, [])) for jid in job_ids}


def _aggregate(states: list[str]) -> str:
    if not states:
        return "queued"  # not in accounting yet
    if any(s == "RUNNING" for s in states):
        return "running"
    dead = [s for s in states if s in _DEAD]
    if all(s in _DEAD or s == "COMPLETED" for s in states):
        return f"dead:{dead[0]}" if dead else "completed"
    return "queued"


def ingest_remote_events(transport: Transport, remote_dir: str, run_dir: Path) -> int:
    """Merge the remote ``events.jsonl`` into the local mirror; count new lines.

    Exact-line dedup makes this idempotent, and the remote file is only ever
    appended to, so re-pulling is always safe.
    """
    tmp = run_dir / (EVENTS_NAME + ".remote")
    if not transport.pull(f"{remote_dir}/{EVENTS_NAME}", tmp):
        return 0
    local = run_dir / EVENTS_NAME
    seen = set(local.read_text().splitlines()) if local.exists() else set()
    new = [
        line for line in tmp.read_text().splitlines()
        if line.strip() and line not in seen
    ]
    if new:
        with local.open("a") as fh:
            fh.write("\n".join(new) + "\n")
    tmp.unlink()
    return len(new)


def pull_label_receipts(transport: Transport, remote_dir: str, run_dir: Path) -> None:
    """Mirror the labeling receipts (serial file + shard files) for live progress."""
    res = transport.shell(
        f"cat {remote_dir}/labeled_dft/receipts.jsonl "
        f"{remote_dir}/labeled_dft/shard_*/receipts.jsonl 2>/dev/null",
        check=False,
    )
    if res.stdout:
        dest = run_dir / "labeled_dft"
        dest.mkdir(exist_ok=True)
        (dest / "receipts.jsonl").write_text(res.stdout)


def _run_meta(run_dir: Path) -> tuple[str | None, str | None, dict[str, str]]:
    """host, remote_dir, {stage: job_id} from the latest run start event."""
    host = remote = None
    jobs: dict[str, str] = {}
    for e in read_events(run_dir):
        if e.get("stage") == "run" and e.get("event") == "start" and e.get("jobs"):
            host, remote, jobs = e.get("host"), e.get("remote_dir"), e["jobs"]
    return host, remote, jobs


def watch(
    run_dir: str | Path,
    *,
    interval: float = 60.0,
    once: bool = False,
    echo=print,
) -> str:
    """Poll until every planned stage is terminal; returns the final status.

    Returns ``completed`` / ``failed`` when the run is over, or
    ``in-progress`` (only with ``once=True``).
    """
    run_dir = Path(run_dir)
    host, remote_dir, jobs = _run_meta(run_dir)
    if not jobs:
        raise ValueError(f"{run_dir} has no submitted Slurm jobs to watch")
    transport = Transport(host=host)
    last_seen: dict[str, str] = {}

    while True:
        if host and remote_dir:
            ingest_remote_events(transport, remote_dir, run_dir)
            pull_label_receipts(transport, remote_dir, run_dir)

        st = run_status(run_dir)
        queue = poll_jobs(transport, list(jobs.values()))
        for name, job_id in jobs.items():
            stage = "label" if name == "label_merge" else name
            q = queue.get(job_id, "queued")
            stage_state = st["stages"].get(stage, {}).get("state")
            if q.startswith("dead:") and stage_state not in _STAGE_TERMINAL:
                slurm_state = q.split(":", 1)[1]
                # The job is dead and its stage never logged a terminal event:
                # the queue killed it (OOM/timeout/cancel) — record that here,
                # the only writer left.
                log_event(
                    run_dir, stage, "failed",
                    error=f"slurm: {slurm_state}", slurm_state=slurm_state, job_id=job_id,
                )
        st = run_status(run_dir)

        for stage, info in st["stages"].items():
            state = info["state"]
            if last_seen.get(stage) != state:
                suffix = ""
                if state == "failed" and info.get("error"):
                    suffix = f"  ({info['error']})"
                progress = info.get("progress")
                if progress:
                    suffix = f"  ({progress['n_done']} done / {progress['n_failed']} failed)"
                echo(f"{stage:<10} {state}{suffix}")
                last_seen[stage] = state

        planned = st["planned"] or list(st["stages"])
        if planned and all(
            st["stages"].get(p, {}).get("state") in _STAGE_TERMINAL for p in planned
        ):
            echo(f"run {st['status']}")
            return st["status"]
        if once:
            return "in-progress"
        time.sleep(interval)
