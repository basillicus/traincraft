"""MCP server — the same operations as the HTTP app, as agent tools.

Runs on stdio via ``traincraft mcp [OUTDIR]``. Register with an MCP client,
e.g. Claude Code:

    claude mcp add traincraft -- pixi run -e service traincraft mcp /path/to/runs

Tool docstrings are the agent's only manual — they state what each tool
returns *and* how to act on it (e.g. never call a model good without reading
its quality report).
"""

from __future__ import annotations

from pathlib import Path

from . import core


def create_mcp(outdir: str | Path = "runs", config_path: str | Path | None = None):
    try:
        from mcp.server.fastmcp import FastMCP
    except ImportError as exc:  # pragma: no cover
        raise ImportError(
            "the MCP server needs the mcp package — install with: pixi install -e service"
        ) from exc

    outdir = Path(outdir)
    server = FastMCP(
        "traincraft",
        instructions=(
            "TrainCraft generates MLIP training datasets and fine-tunes MACE "
            f"models. These tools operate on the runs directory `{outdir}`. "
            "Judge a trained model ONLY by its quality report "
            "(quality_report tool) — never from training logs alone."
        ),
    )

    @server.tool()
    def list_runs() -> list[dict]:
        """List every TrainCraft run with its status (running/completed/failed/…),
        last active stage, engine and timestamps. Start here to find a run."""
        return core.list_runs(outdir)

    @server.tool()
    def run_status(name: str) -> dict:
        """Per-stage status of one run: state (pending/running/done/cached/failed),
        frame counts, wall times, errors, and live labeling progress. Use this to
        answer 'where is my run?' — do not parse logs."""
        return core.get_run(outdir, name)

    @server.tool()
    def quality_report(name: str) -> dict:
        """The run's validation quality report: RMSE/MAE per property,
        per-element force errors, threshold checks and the overall pass/fail.
        Read this before making ANY claim about a trained model's quality, and
        report the metrics + verdict to the user."""
        return core.get_report(outdir, name)

    @server.tool()
    def stage_manifest(name: str, stage: str) -> dict:
        """A stage's manifest.json. stage='label' → level of theory + counts
        (n_attempted/n_failed/n_reused) + per-frame errors; stage='train' → the
        exact rendered training command, heads, and split sizes."""
        return core.get_manifest(outdir, name, stage)

    @server.tool()
    def list_frame_stages(name: str) -> list[str]:
        """Which data stages of a run have structures on disk, funnel order
        (seeds → candidates → selected → labeled). Use this to see how far the
        funnel got before asking for frames."""
        return core.frame_stages(outdir, name)

    @server.tool()
    def frames(name: str, stage: str = "selected") -> dict:
        """One data stage's structures + properties as a chemiscope dataset
        (stage = seeds|candidates|selected|labeled). Heavy — it includes every
        atom's coordinates; for a quick sense of a run prefer quality_report or
        list_frame_stages, and reach for this when you need the actual geometries
        or the per-frame property values (energy, fmax, origin)."""
        return core.get_frames(outdir, name, stage)

    @server.tool()
    def validate_config(toml_text: str) -> dict:
        """Validate TrainCraft TOML config text without running anything.
        Returns {valid, name, stages, errors}. ALWAYS validate before submitting;
        fix every error rather than guessing at field names."""
        return core.validate_config_text(toml_text)

    @server.tool()
    def read_config() -> dict:
        """The workspace config file's text ({path, toml}), when the server was
        started with one. Read it before proposing any config change."""
        if config_path is None:
            raise FileNotFoundError("the server was started without a config file")
        return core.read_config(config_path)

    @server.tool()
    def patch_config(updates: dict) -> dict:
        """Apply dotted-key updates to the workspace config file, preserving
        comments and formatting (e.g. {"sampling.temperature": 400.0}). The
        result is validated and only written when valid; returns the new text
        either way. Prefer this over rewriting the whole file."""
        if config_path is None:
            raise FileNotFoundError("the server was started without a config file")
        return core.patch_config(config_path, updates)

    @server.tool()
    def set_constraints(
        indices: list[int] | None = None,
        elements: list[str] | None = None,
        fragments: list[int] | None = None,
        below_z: float | None = None,
    ) -> dict:
        """Freeze atoms in the seed geometry by upserting the constraints
        transform (indices | elements | fragments | below_z, OR-ed). Rewrites the
        existing block in place, preserving other transforms and comments; call
        with no selector to clear. Prefer this over hand-editing transforms."""
        if config_path is None:
            raise FileNotFoundError("the server was started without a config file")
        return core.set_constraints(
            config_path, indices=indices, elements=elements, fragments=fragments, below_z=below_z
        )

    @server.tool()
    def submit_run(config_path: str, force: bool = False) -> dict:
        """Start the pipeline for a config FILE PATH (Slurm if configured, else a
        detached local process) and return immediately. Confirm with the user
        before submitting anything expensive (DFT labeling, MACE training).
        Track progress afterwards with run_status."""
        return core.submit_config(config_path, force=force)

    return server
