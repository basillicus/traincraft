"""TrainCraft command-line interface (thin shell over the public API)."""

from __future__ import annotations

import logging
from pathlib import Path

import typer

from .config import dump_starter_config, load_config
from .core import available
from .orchestration import STAGE_ORDER, run_pipeline, run_stage, submit_slurm
from .state import RunIndex, run_status

app = typer.Typer(
    add_completion=False,
    help="TrainCraft: modular MLIP dataset generation & active learning.",
)


def _setup_logging() -> None:
    logging.basicConfig(
        level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s"
    )


@app.command()
def run(
    config: Path = typer.Argument(..., exists=True, readable=True),
    force: bool = typer.Option(
        False, "--force", "-f",
        help="recompute every stage, ignoring cached artifacts (a clean slate)",
    ),
) -> None:
    """Run the workflow in CONFIG. Routes to Slurm if [orchestration].engine="slurm".

    Stages are cached: a stage reruns only if its config (or an upstream stage)
    changed since the last run. Pass --force to recompute everything regardless.
    """
    _setup_logging()
    cfg = load_config(config)
    if cfg.orchestration is not None and cfg.orchestration.engine == "slurm":
        jobs = submit_slurm(cfg, str(config))
        typer.echo("Submitted Slurm pipeline:")
        for job in jobs:
            jid = f" (job {job.job_id})" if job.job_id else ""
            typer.echo(f"  {job.stage}: {job.script}{jid}")
        return
    summary = run_pipeline(cfg, force=force)
    typer.echo("Done:")
    for key, value in summary.items():
        typer.echo(f"  {key}: {value}")


@app.command()
def submit(
    config: Path = typer.Argument(..., exists=True, readable=True),
    dry_run: bool = typer.Option(False, "--dry-run", help="write sbatch scripts but don't submit"),
) -> None:
    """Render + submit the workflow as dependency-chained Slurm jobs (Apptainer)."""
    _setup_logging()
    cfg = load_config(config)
    if cfg.orchestration is None or cfg.orchestration.slurm is None:
        typer.echo("CONFIG has no [orchestration.slurm] section")
        raise typer.Exit(code=1)
    jobs = submit_slurm(cfg, str(config), dry_run=dry_run)
    verb = "Rendered" if dry_run else "Submitted"
    typer.echo(f"{verb} {len(jobs)} stage(s):")
    for job in jobs:
        dep = f" after {job.depends_on}" if job.depends_on else ""
        jid = f" (job {job.job_id})" if job.job_id else ""
        typer.echo(f"  {job.stage}{dep}: {job.script}{jid}")


@app.command()
def stage(
    name: str = typer.Argument(..., help=f"one of: {', '.join(STAGE_ORDER)}"),
    config: Path = typer.Argument(..., exists=True, readable=True),
    force: bool = typer.Option(False, "--force", help="recompute even if the artifact exists"),
) -> None:
    """Run a single pipeline stage standalone (reads/writes workspace artifacts).

    This is what the Slurm executor dispatches as separate jobs; each stage picks
    up the previous stage's artifact from the run workspace.
    """
    _setup_logging()
    cfg = load_config(config)
    frames = run_stage(name, cfg, force=force)
    typer.echo(f"stage '{name}': {len(frames)} frames")


@app.command()
def validate(config: Path = typer.Argument(..., exists=True, readable=True)) -> None:
    """Validate CONFIG and print the resolved stages."""
    cfg = load_config(config)
    stages = [
        name
        for name in (
            "geometry", "calculator", "sampling", "selection",
            "labeling", "dataset", "training", "validation",
        )
        if getattr(cfg, name) is not None
    ]
    typer.echo("OK: config is valid")
    typer.echo(f"  run: {cfg.run.name}")
    typer.echo(f"  stages: {', '.join(stages) or '(none)'}")


@app.command()
def new(path: Path = typer.Argument(...)) -> None:
    """Write a starter config to PATH."""
    if path.exists():
        typer.echo(f"refusing to overwrite existing file: {path}")
        raise typer.Exit(code=1)
    path.write_text(dump_starter_config())
    typer.echo(f"wrote starter config: {path}")


@app.command()
def runs(outdir: Path = typer.Argument("runs", help="runs root (the [run].outdir)")) -> None:
    """List all runs under OUTDIR with their current status.

    Backed by the SQLite index (<outdir>/index.db), refreshed lazily from each
    run's events.jsonl. The index is a cache: deleting it is always safe.
    """
    if not outdir.is_dir():
        typer.echo(f"no such directory: {outdir}")
        raise typer.Exit(code=1)
    index = RunIndex(outdir)
    index.refresh()
    entries = index.runs()
    if not entries:
        typer.echo(f"no runs found under {outdir}")
        return
    typer.echo(f"{'RUN':<24} {'STATUS':<10} {'LAST STAGE':<12} {'UPDATED':<20} ENGINE")
    for st in entries:
        typer.echo(
            f"{st['name']:<24} {st['status']:<10} {st['last_stage'] or '-':<12} "
            f"{st['updated'] or '-':<20} {st['engine'] or '-'}"
        )


@app.command()
def status(run_dir: Path = typer.Argument(..., help="a run directory (e.g. runs/<name>)")) -> None:
    """Per-stage status of one run, read from its events.jsonl."""
    st = run_status(run_dir)
    if st["status"] == "empty":
        typer.echo(f"no run state recorded in {run_dir} (no events.jsonl)")
        raise typer.Exit(code=1)
    typer.echo(f"run: {st['name']}  [{st['status']}]  engine={st['engine'] or '-'}")
    names = st["planned"] or [n for n in STAGE_ORDER if n in st["stages"]]
    for name in names:
        stage = st["stages"].get(name)
        if stage is None:
            typer.echo(f"  {name:<10} pending")
            continue
        parts = [stage["state"]]
        if "n_frames" in stage:
            parts.append(f"{stage['n_frames']} frames")
        if stage.get("n_failed"):
            parts.append(f"{stage['n_failed']} failed")
        if "passed" in stage:
            parts.append({True: "passed", False: "FAILED", None: "no thresholds"}[stage["passed"]])
        if "wall_seconds" in stage:
            parts.append(f"{stage['wall_seconds']}s")
        if "progress" in stage:
            p = stage["progress"]
            parts.append(f"{p['n_done']} done / {p['n_failed']} failed so far")
        if "error" in stage:
            parts.append(stage["error"])
        typer.echo(f"  {name:<10} {'  '.join(parts)}")


@app.command()
def serve(
    outdir: Path = typer.Argument("runs", help="runs root to serve"),
    host: str = typer.Option("127.0.0.1", help="bind address (keep it local: no auth)"),
    port: int = typer.Option(8137, help="port"),
) -> None:
    """Serve the HTTP API over OUTDIR (OpenAPI docs at /docs).

    Needs the service extras (pixi install -e service). Localhost tool with no
    auth — don't expose it raw to a network.
    """
    try:
        import uvicorn

        from .service import create_app
    except ImportError:
        typer.echo("the HTTP service needs fastapi + uvicorn: pixi install -e service")
        raise typer.Exit(code=1) from None
    _setup_logging()
    uvicorn.run(create_app(outdir), host=host, port=port)


@app.command()
def mcp(outdir: Path = typer.Argument("runs", help="runs root the tools operate on")) -> None:
    """Run the MCP server on stdio (agent tool access to runs/reports/submission).

    Register with e.g. Claude Code:
    claude mcp add traincraft -- pixi run -e service traincraft mcp /path/to/runs
    """
    try:
        from .service import create_mcp
    except ImportError:
        typer.echo("the MCP server needs the mcp package: pixi install -e service")
        raise typer.Exit(code=1) from None
    create_mcp(outdir).run()


@app.command()
def plugins() -> None:
    """List registered plugins by kind."""
    for kind in (
        "source", "builder", "transform", "calculator", "sampler", "selector", "trainer",
    ):
        typer.echo(f"{kind}: {', '.join(available(kind)) or '(none)'}")


if __name__ == "__main__":  # pragma: no cover
    app()
