"""Shared service operations — plain functions over the library API.

Both the HTTP app (``service/app.py``) and the MCP server
(``service/mcp_server.py``) are thin wrappers around these functions, so the
two surfaces expose exactly the same capabilities and cannot drift. Everything
here is dependency-free (no fastapi/mcp imports) and returns JSON-able dicts.

The service is **local-first**: it reads the same on-disk state the CLI reads
(``events.jsonl`` per run + stage manifests), so it needs no daemon or database
beside the runs directory itself.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

from ..config import load_config, loads_config
from ..orchestration import submit_slurm
from ..orchestration.stages import enabled_stages, workspace_for
from ..state import RunIndex, run_status
from ..validation import REPORT_NAME

_MANIFESTS = {
    "label": ("labeled_dft", "manifest.json"),
    "train": ("model", "manifest.json"),
}


def _run_dir(outdir: str | Path, name: str) -> Path:
    """Resolve a run name below ``outdir``, refusing path escapes."""
    if not name or "/" in name or "\\" in name or name in (".", ".."):
        raise FileNotFoundError(f"not a run name: {name!r}")
    run_dir = Path(outdir) / name
    if not run_dir.is_dir():
        raise FileNotFoundError(f"no run named {name!r} under {outdir}")
    return run_dir


def list_runs(outdir: str | Path) -> list[dict]:
    """Every run under ``outdir`` (index refreshed first), newest first."""
    index = RunIndex(outdir)
    index.refresh()
    return [
        {k: st.get(k) for k in ("name", "status", "last_stage", "engine", "started", "updated")}
        for st in index.runs()
    ]


def get_run(outdir: str | Path, name: str) -> dict:
    """Full per-stage status of one run, straight from its event log."""
    return run_status(_run_dir(outdir, name))


def get_events(outdir: str | Path, name: str) -> list[dict]:
    """The raw event log of one run (oldest first)."""
    from ..state import read_events

    return read_events(_run_dir(outdir, name))


def get_report(outdir: str | Path, name: str) -> dict:
    """The run's validation ``quality_report.json`` (metrics, checks, passed)."""
    path = _run_dir(outdir, name) / "validation" / REPORT_NAME
    if not path.exists():
        raise FileNotFoundError(f"run {name!r} has no quality report (no validate stage yet)")
    return json.loads(path.read_text())


def get_manifest(outdir: str | Path, name: str, stage: str) -> dict:
    """A stage's ``manifest.json`` (stages that write one: label, train)."""
    if stage not in _MANIFESTS:
        raise FileNotFoundError(
            f"stage {stage!r} writes no manifest; choose from {sorted(_MANIFESTS)}"
        )
    sub, fname = _MANIFESTS[stage]
    path = _run_dir(outdir, name) / sub / fname
    if not path.exists():
        raise FileNotFoundError(f"run {name!r} has no {stage} manifest yet")
    return json.loads(path.read_text())


def validate_config_text(text: str) -> dict:
    """Validate a TOML config string; never raises.

    Returns ``{"valid": bool, "name", "stages", "errors"}`` — the same check as
    ``traincraft validate``, but on config *text* so callers need no file.
    """
    try:
        cfg = loads_config(text)
    except Exception as exc:
        return {"valid": False, "name": None, "stages": [], "errors": str(exc)}
    return {
        "valid": True,
        "name": cfg.run.name,
        "stages": enabled_stages(cfg),
        "errors": None,
    }


def read_config(config_path: str | Path) -> dict:
    """The workspace config file's current text. Returns ``{"path", "toml"}``."""
    path = Path(config_path)
    if not path.is_file():
        raise FileNotFoundError(f"no config file at {path}")
    return {"path": str(path), "toml": path.read_text()}


def write_config(config_path: str | Path, text: str) -> dict:
    """Replace the config file with ``text`` — but only if it validates.

    Returns the validation result plus ``saved``. An invalid config is never
    written (the caller keeps its draft), so the file on disk always loads.
    """
    result = validate_config_text(text)
    if result["valid"]:
        _write_atomic(Path(config_path), text)
    return {"saved": result["valid"], **result}


def patch_config(config_path: str | Path, updates: dict) -> dict:
    """Apply dotted-key ``updates`` to the config file, preserving everything else.

    ``{"sampling.temperature": 400.0}`` rewrites just that key through tomlkit,
    so comments and formatting survive — this is how widget edits become config
    edits. Missing intermediate tables are created. The patched text is
    validated and only written when valid; it is returned either way so the
    caller can show what the edit produced.
    """
    import tomlkit

    path = Path(config_path)
    if not path.is_file():
        raise FileNotFoundError(f"no config file at {path}")
    doc = tomlkit.parse(path.read_text())
    for dotted, value in updates.items():
        node = doc
        *parents, leaf = dotted.split(".")
        for part in parents:
            if part not in node:
                node[part] = tomlkit.table()
            node = node[part]
        node[leaf] = value
    text = tomlkit.dumps(doc)
    result = validate_config_text(text)
    if result["valid"]:
        _write_atomic(path, text)
    return {"saved": result["valid"], "toml": text, **result}


def _write_atomic(path: Path, text: str) -> None:
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(text)
    tmp.replace(path)


def submit_config(config_path: str | Path, *, force: bool = False) -> dict:
    """Start the pipeline for a config file; return immediately.

    Slurm configs are submitted as dependency-chained jobs; anything else runs
    as a **detached local process** (output to ``<run>/local.log``). Either way
    progress is observable through the run's event log (``get_run``).
    """
    config_path = Path(config_path).resolve()
    cfg = load_config(config_path)
    ws = workspace_for(cfg)

    if cfg.orchestration is not None and cfg.orchestration.engine == "slurm":
        jobs = submit_slurm(cfg, str(config_path))
        return {
            "run": cfg.run.name,
            "dir": str(ws.root),
            "engine": "slurm",
            "jobs": {j.stage: j.job_id for j in jobs},
        }

    cmd = [sys.executable, "-m", "traincraft.cli", "run", str(config_path)]
    if force:
        cmd.append("--force")
    log = ws.root / "local.log"
    with log.open("ab") as fh:
        proc = subprocess.Popen(
            cmd, stdout=fh, stderr=subprocess.STDOUT, start_new_session=True
        )
    return {
        "run": cfg.run.name,
        "dir": str(ws.root),
        "engine": "local",
        "pid": proc.pid,
        "log": str(log),
    }
