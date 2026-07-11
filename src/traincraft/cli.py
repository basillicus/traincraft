"""TrainCraft command-line interface (thin shell over the public API).

Help text uses typer's rich mode: commands are grouped into workflow panels
(author → run → inspect → serve) and each command carries a usage example.
Literal TOML section names must be written ``\\[section]`` in help strings or
rich eats them as markup tags.
"""

from __future__ import annotations

import json
import logging
from pathlib import Path

import typer
from rich.console import Console
from rich.table import Table

from .config import dump_starter_config, load_config
from .core import available
from .orchestration import STAGE_ORDER, run_pipeline, run_stage, submit_slurm
from .state import RunIndex, run_status

_AUTHOR = "1 · Author & check configs"
_RUN = "2 · Run the pipeline"
_INSPECT = "3 · Inspect runs"
_SERVE = "4 · Agents & services"

app = typer.Typer(
    add_completion=False,
    rich_markup_mode="rich",
    help="""[b]TrainCraft[/] — modular MLIP dataset generation & MACE-centric active learning.

One TOML config drives the whole pipeline
[cyan]geometry → sample → select → label → dataset → train → validate[/]
and stages cache their artifacts: rerunning a config only redoes what changed.

[b]A typical session[/]

\b
  [cyan]traincraft new my_run.toml[/]        start from a commented template
  [cyan]traincraft validate my_run.toml[/]   catch errors before spending compute
  [cyan]traincraft run my_run.toml[/]        run it (local, or Slurm if configured)
  [cyan]traincraft status runs/my_run[/]     where is it? what failed?

Docs & config schema: [link]https://basillicus.github.io/traincraft[/link]
""",
)

_console = Console()

_STATUS_STYLE = {
    "completed": "green",
    "running": "yellow",
    "queued": "magenta",
    "failed": "bold red",
    "partial": "cyan",
    "empty": "dim",
}
_STAGE_STYLE = {
    "done": "green",
    "cached": "dim green",
    "running": "yellow",
    "queued": "magenta",
    "failed": "bold red",
    "pending": "dim",
}


def _setup_logging() -> None:
    logging.basicConfig(
        level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s"
    )


# --- 1 · author & check ------------------------------------------------------

@app.command(rich_help_panel=_AUTHOR)
def new(
    path: Path = typer.Argument(..., help="where to write the .toml (must not exist)"),
) -> None:
    """Write a commented starter config to PATH.

    The template covers every major section with sane defaults — delete what
    you don't need (only the sections present in the file run).

    [b]Example[/]

    \b
      [cyan]traincraft new my_run.toml && $EDITOR my_run.toml[/]
    """
    if path.exists():
        typer.echo(f"refusing to overwrite existing file: {path}")
        raise typer.Exit(code=1)
    path.write_text(dump_starter_config())
    typer.echo(f"wrote starter config: {path}")


@app.command(rich_help_panel=_AUTHOR)
def validate(
    config: Path = typer.Argument(..., exists=True, readable=True, help="the .toml to check"),
) -> None:
    """Validate CONFIG and show which stages it will run — costs nothing.

    Catches typos, wrong field names and type errors with pydantic's full
    message. Always run this before anything expensive.

    [b]Example[/]

    \b
      [cyan]traincraft validate my_run.toml[/]
      OK: config is valid
        run: my_run
        stages: geometry, calculator, sampling, selection, labeling
    """
    cfg = load_config(config)
    stages = [
        name
        for name in (
            "geometry", "calculator", "sampling", "selection",
            "labeling", "dataset", "training", "validation",
        )
        if getattr(cfg, name) is not None
    ]
    _console.print("[green]OK[/]: config is valid")
    typer.echo(f"  run: {cfg.run.name}")
    typer.echo(f"  stages: {', '.join(stages) or '(none)'}")


@app.command(rich_help_panel=_AUTHOR)
def plugins() -> None:
    """List every registered plugin, grouped by kind.

    What's listed depends on the active environment — e.g. [cyan]smiles[/] and
    [cyan]surface_packing[/] appear only in the science env (RDKit + Packmol),
    [cyan]mace[/] only where mace-torch is installed.
    """
    for kind in (
        "source", "builder", "transform", "calculator", "sampler", "selector", "trainer",
    ):
        names = ", ".join(available(kind)) or "(none)"
        _console.print(f"[b cyan]{kind:<11}[/] {names}")


# --- 2 · run ------------------------------------------------------------------

@app.command(rich_help_panel=_RUN)
def run(
    config: Path = typer.Argument(..., exists=True, readable=True, help="the .toml to run"),
    force: bool = typer.Option(
        False, "--force", "-f",
        help="recompute every stage, ignoring cached artifacts (a clean slate)",
    ),
) -> None:
    """Run the whole workflow in CONFIG (the main command).

    Stages are cached: a stage reruns only if its own config — or anything
    upstream of it — changed since the last run, so editing one section and
    rerunning recomputes exactly the affected stages. Routes to Slurm instead
    when the config sets \\[orchestration] [cyan]engine = "slurm"[/].

    [b]Examples[/]

    \b
      [cyan]traincraft run my_run.toml[/]            run / resume
      [cyan]traincraft run my_run.toml --force[/]    recompute everything
      [cyan]pixi run -e mace traincraft run t.toml[/]  with MACE on the path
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


@app.command(rich_help_panel=_RUN)
def stage(
    name: str = typer.Argument(..., help=f"one of: {', '.join(STAGE_ORDER)}"),
    config: Path = typer.Argument(..., exists=True, readable=True, help="the .toml to use"),
    force: bool = typer.Option(False, "--force", help="recompute even if the artifact exists"),
    shard: str = typer.Option(
        None, "--shard", metavar="I:N",
        help="label only: this task labels the I-th of N frame shards",
    ),
    merge_shards: bool = typer.Option(
        False, "--merge-shards", help="label only: assemble shard results into the artifact"
    ),
) -> None:
    """Run one pipeline stage standalone; upstream artifacts come from disk.

    This is what the Slurm executor dispatches as separate jobs — and how you
    train or validate against artifacts you already have. Sharded labeling
    ([cyan]--shard I:N[/] per task, then one [cyan]--merge-shards[/]) is what
    a `shards = N` label stage renders as a job array.

    [b]Example — train on an existing dataset[/]

    \b
      [cyan]pixi run -e mace traincraft stage train my_run.toml[/]
    """
    _setup_logging()
    parsed_shard = None
    if shard is not None:
        try:
            i, n = (int(x) for x in shard.split(":"))
            parsed_shard = (i, n)
        except ValueError:
            typer.echo(f"--shard must look like 'I:N' (got {shard!r})")
            raise typer.Exit(code=2) from None
    cfg = load_config(config)
    frames = run_stage(name, cfg, force=force, shard=parsed_shard, merge_shards=merge_shards)
    typer.echo(f"stage '{name}': {len(frames)} frames")


@app.command(rich_help_panel=_RUN)
def submit(
    config: Path = typer.Argument(..., exists=True, readable=True, help="the .toml to submit"),
    dry_run: bool = typer.Option(False, "--dry-run", help="write sbatch scripts but don't submit"),
) -> None:
    """Render + submit CONFIG as dependency-chained Slurm jobs (Apptainer).

    Needs an \\[orchestration.slurm] section. Use [cyan]--dry-run[/] to inspect
    the rendered sbatch scripts (under [cyan]runs/<name>/slurm/[/]) before
    spending queue time.

    [b]Example[/]

    \b
      [cyan]traincraft submit my_run.toml --dry-run[/]
    """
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
    if not dry_run and cfg.orchestration.slurm.host:
        typer.echo(f"follow it with: traincraft watch {config}")


_WATCH_EXIT = {"completed": 0, "failed": 1, "in-progress": 3}


@app.command(rich_help_panel=_RUN)
def watch(
    target: Path = typer.Argument(
        ..., exists=True, help="the submitted .toml, or the run directory itself"
    ),
    interval: float = typer.Option(60.0, "--interval", help="seconds between polls"),
    once: bool = typer.Option(False, "--once", help="one pass: refresh state, then exit"),
) -> None:
    """Follow a submitted Slurm run until it finishes (Ctrl-C is safe).

    Polls the scheduler (over ssh when the cluster profile has a [cyan]host[/]),
    pulls the run's remote events + labeling receipts into the local run dir,
    and records queue-level deaths (OOM, timeout, cancel) that the stage
    process itself never got to log. Re-entrant: run it again any time.

    Exit code: 0 completed, 1 failed, 3 still in progress (with --once).

    [b]Example[/]

    \b
      [cyan]traincraft watch my_run.toml --interval 120[/]
    """
    from .orchestration.watch import watch as watch_run

    _setup_logging()
    if target.is_dir():
        run_dir = target
    else:
        cfg = load_config(target)
        run_dir = Path(cfg.run.outdir) / cfg.run.name
    try:
        outcome = watch_run(run_dir, interval=interval, once=once, echo=_console.print)
    except ValueError as exc:
        typer.echo(str(exc))
        raise typer.Exit(code=1) from exc
    raise typer.Exit(code=_WATCH_EXIT.get(outcome, 1))


# --- 3 · inspect ---------------------------------------------------------------

@app.command(rich_help_panel=_INSPECT)
def runs(
    outdir: Path = typer.Argument("runs", help="runs root (the \\[run] outdir)"),
    as_json: bool = typer.Option(False, "--json", help="machine-readable output"),
) -> None:
    """List all runs under OUTDIR with their current status.

    Backed by the SQLite index ([cyan]<outdir>/index.db[/]), refreshed lazily
    from each run's event log — fast even with thousands of runs. The index is
    a disposable cache: deleting it is always safe.

    [b]Example[/]

    \b
      [cyan]traincraft runs[/]              the default runs/ directory
      [cyan]traincraft runs --json | jq[/]  for scripts
    """
    if not outdir.is_dir():
        typer.echo(f"no such directory: {outdir}")
        raise typer.Exit(code=1)
    index = RunIndex(outdir)
    index.refresh()
    entries = index.runs()
    if as_json:
        typer.echo(json.dumps(entries, indent=2))
        return
    if not entries:
        typer.echo(f"no runs found under {outdir}")
        return
    table = Table(box=None, header_style="bold")
    for col in ("RUN", "STATUS", "LAST STAGE", "UPDATED", "ENGINE"):
        table.add_column(col)
    for st in entries:
        table.add_row(
            st["name"],
            f"[{_STATUS_STYLE.get(st['status'], 'white')}]{st['status']}[/]",
            st["last_stage"] or "-",
            st["updated"] or "-",
            st["engine"] or "-",
        )
    _console.print(table)


@app.command(rich_help_panel=_INSPECT)
def status(
    run_dir: Path = typer.Argument(..., help="a run directory (e.g. runs/<name>)"),
    as_json: bool = typer.Option(False, "--json", help="machine-readable output"),
) -> None:
    """Per-stage status of one run: state, counts, timings, errors.

    Reads the run's event log ([cyan]events.jsonl[/]) — works from any login
    node, no daemon needed. While labeling runs, live frame counts are shown
    from [cyan]receipts.jsonl[/].

    [b]Example[/]

    \b
      [cyan]traincraft status runs/my_run[/]
      run: my_run  \\[running]  engine=slurm
        geometry   done  1 frames  0.4s
        label      running  231 done / 4 failed so far
    """
    st = run_status(run_dir)
    if st["status"] == "empty":
        typer.echo(f"no run state recorded in {run_dir} (no events.jsonl)")
        raise typer.Exit(code=1)
    if as_json:
        typer.echo(json.dumps(st, indent=2))
        return
    style = _STATUS_STYLE.get(st["status"], "white")
    _console.print(
        f"run: [b]{st['name']}[/]  [{style}]\\[{st['status']}][/]  engine={st['engine'] or '-'}"
    )
    names = st["planned"] or [n for n in STAGE_ORDER if n in st["stages"]]
    for name in names:
        stage = st["stages"].get(name)
        state = stage["state"] if stage else "pending"
        parts: list[str] = []
        if stage:
            if "n_frames" in stage:
                parts.append(f"{stage['n_frames']} frames")
            if stage.get("n_failed"):
                parts.append(f"{stage['n_failed']} failed")
            if "passed" in stage:
                parts.append(
                    {True: "passed", False: "FAILED", None: "no thresholds"}[stage["passed"]]
                )
            if "wall_seconds" in stage:
                parts.append(f"{stage['wall_seconds']}s")
            if "progress" in stage:
                p = stage["progress"]
                parts.append(f"{p['n_done']} done / {p['n_failed']} failed so far")
            if "error" in stage:
                parts.append(stage["error"])
        _console.print(
            f"  {name:<10} [{_STAGE_STYLE.get(state, 'white')}]{state}[/]  "
            + "  ".join(parts),
            highlight=False,
        )


# --- 4 · agents & services -----------------------------------------------------

@app.command(rich_help_panel=_SERVE)
def serve(
    outdir: Path = typer.Argument("runs", help="runs root to serve"),
    host: str = typer.Option("127.0.0.1", help="bind address (keep it local: no auth)"),
    port: int = typer.Option(8137, help="port"),
) -> None:
    """Serve the HTTP API over OUTDIR (OpenAPI docs at /docs).

    Same operations as the CLI's inspect commands plus config validation and
    submission — for dashboards and scripts. Needs the service extras
    ([cyan]pixi install -e service[/]). [b red]No auth[/] — keep it on
    localhost or behind a real gateway.
    """
    try:
        import uvicorn

        from .service import create_app
    except ImportError:
        typer.echo("the HTTP service needs fastapi + uvicorn: pixi install -e service")
        raise typer.Exit(code=1) from None
    _setup_logging()
    uvicorn.run(create_app(outdir), host=host, port=port)


@app.command(rich_help_panel=_SERVE)
def mcp(
    outdir: Path = typer.Argument("runs", help="runs root the tools operate on"),
) -> None:
    """Run the MCP server on stdio — the same operations as agent tools.

    [b]Register with Claude Code[/]

    \b
      [cyan]claude mcp add traincraft -- pixi run -e service traincraft mcp /abs/path/to/runs[/]
    """
    try:
        from .service import create_mcp
    except ImportError:
        typer.echo("the MCP server needs the mcp package: pixi install -e service")
        raise typer.Exit(code=1) from None
    create_mcp(outdir).run()


if __name__ == "__main__":  # pragma: no cover
    app()
