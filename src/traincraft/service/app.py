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


class ConfigPatch(BaseModel):
    updates: dict


class Constraints(BaseModel):
    indices: "list[int] | None" = None
    elements: "list[str] | None" = None
    fragments: "list[int] | None" = None
    below_z: "float | None" = None


class Submission(BaseModel):
    config_path: str
    force: bool = False


def create_app(outdir: "str | Path" = "runs", config_path: "str | Path | None" = None):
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

    @app.get("/runs/{name}/frames")
    def run_frames(name: str, stage: str = "selected") -> dict:
        """One data stage's structures + properties as a chemiscope dataset.

        ``stage`` is one of ``seeds|candidates|selected|labeled``. The payload is
        chemiscope's own JSON, so it drives the workbench viewer and also opens
        directly on chemiscope.org.
        """
        return _found(core.get_frames, outdir, name, stage)

    @app.get("/runs/{name}/frame-stages")
    def run_frame_stages(name: str) -> list[str]:
        """Which data stages of the run have frames on disk (funnel order)."""
        return _found(core.frame_stages, outdir, name)

    @app.post("/config/validate")
    def validate_config(body: ConfigText) -> dict:
        """Validate TOML config text (same check as `traincraft validate`)."""
        return core.validate_config_text(body.toml)

    def _config_file() -> Path:
        if config_path is None:
            raise HTTPException(
                status_code=404,
                detail="serve was started without --config; config editing is disabled",
            )
        return Path(config_path)

    @app.get("/config")
    def get_config() -> dict:
        """The workspace config file's text (`traincraft serve --config PATH`)."""
        return _found(core.read_config, _config_file())

    @app.put("/config")
    def put_config(body: ConfigText) -> dict:
        """Replace the config file; invalid TOML is rejected, never written."""
        return core.write_config(_config_file(), body.toml)

    @app.post("/config/patch")
    def patch_config(body: ConfigPatch) -> dict:
        """Apply dotted-key updates (comment-preserving, via tomlkit)."""
        return _found(core.patch_config, _config_file(), body.updates)

    @app.post("/config/constraints")
    def set_constraints(body: Constraints) -> dict:
        """Upsert/clear the geometry constraints transform (freeze picked atoms).

        The workbench's atom picker posts the selected ``indices`` (and/or
        ``elements``/``fragments``/``below_z``); an empty body clears them.
        """
        config = _config_file()
        return _found(
            lambda: core.set_constraints(
                config,
                indices=body.indices,
                elements=body.elements,
                fragments=body.fragments,
                below_z=body.below_z,
            )
        )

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
