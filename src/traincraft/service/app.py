"""HTTP API over a runs directory (FastAPI) — the workbench/agent read surface.

Thin: every endpoint is one call into ``service/core.py``. Start it with
``traincraft serve [OUTDIR]``; interactive docs live at ``/docs`` (OpenAPI).

Security model: **localhost tool, no auth** — it exposes run results and can
start pipelines from server-side config paths. Bind it to 127.0.0.1 (the
default) or put a real gateway in front; never expose it raw to a network.
"""

# NOTE: no `from __future__ import annotations` here — FastAPI must resolve
# the request-model annotations at runtime, and stringified locals break that.
from pathlib import Path

from pydantic import BaseModel

from .. import __version__
from . import core


class ConfigText(BaseModel):
    toml: str


class Submission(BaseModel):
    config_path: str
    force: bool = False


def create_app(outdir: "str | Path" = "runs"):
    try:
        from fastapi import FastAPI, HTTPException
    except ImportError as exc:  # pragma: no cover
        raise ImportError(
            "the HTTP service needs fastapi — install with: pixi install -e service"
        ) from exc

    outdir = Path(outdir)
    app = FastAPI(
        title="TrainCraft",
        version=__version__,
        description=f"Run state, quality reports and pipeline submission over `{outdir}`.",
    )

    def _found(fn, *args):
        try:
            return fn(*args)
        except FileNotFoundError as exc:
            raise HTTPException(status_code=404, detail=str(exc)) from exc

    @app.get("/runs")
    def runs() -> list[dict]:
        """All runs with their current status (index refreshed lazily)."""
        return core.list_runs(outdir)

    @app.get("/runs/{name}")
    def run_detail(name: str) -> dict:
        """Per-stage status of one run, from its event log."""
        return _found(core.get_run, outdir, name)

    @app.get("/runs/{name}/events")
    def run_events(name: str) -> list[dict]:
        """The raw event log (oldest first)."""
        return _found(core.get_events, outdir, name)

    @app.get("/runs/{name}/report")
    def quality_report(name: str) -> dict:
        """The validation quality report (metrics, threshold checks, passed)."""
        return _found(core.get_report, outdir, name)

    @app.get("/runs/{name}/manifest/{stage}")
    def stage_manifest(name: str, stage: str) -> dict:
        """A stage's manifest.json (label, train)."""
        return _found(core.get_manifest, outdir, name, stage)

    @app.post("/config/validate")
    def validate_config(body: ConfigText) -> dict:
        """Validate TOML config text (same check as `traincraft validate`)."""
        return core.validate_config_text(body.toml)

    @app.post("/runs")
    def submit(body: Submission) -> dict:
        """Start the pipeline for a server-side config file; returns immediately."""
        try:
            return core.submit_config(body.config_path, force=body.force)
        except FileNotFoundError as exc:
            raise HTTPException(status_code=404, detail=str(exc)) from exc
        except Exception as exc:  # bad config, unloadable sections, …
            raise HTTPException(status_code=422, detail=str(exc)) from exc

    return app
