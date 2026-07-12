"""Slurm + Apptainer executor: the same stages as dependency-chained HPC jobs.

For each enabled stage it renders an ``sbatch`` script that ``apptainer exec``s
the right image and runs ``traincraft stage <name> CONFIG``. The scripts are
chained with ``--dependency=afterok`` so the pipeline runs as a DAG on the
cluster. The science is untouched — this only wires the stage functions to Slurm.

Image map (overridable per stage in ``[orchestration.slurm.stages.*]``):
    sample -> traincraft-mlip.sif  (GPU/Booster, --nv)
    train  -> traincraft-mlip.sif  (GPU/Booster, --nv)
    others -> traincraft-core.sif  (CPU)

Two orthogonal axes make this portable across clusters (``[orchestration.slurm]``):

* ``runtime`` — ``apptainer`` (our images) or ``native`` (binaries already on the
  host: site modules / conda / EasyBuild). ``native`` drops the container wrapper,
  so the same DAG runs on machines where bind-mounting our images is awkward
  (e.g. Cray, where the site MPI/binaries are the path of least resistance).
* ``mpi`` — the Slurm MPI plugin for the multi-node DFT launch: ``pmix`` for
  InfiniBand+Slurm (Leonardo), ``cray_shasta`` for Cray/Slingshot (LUMI has no
  pmix), ``pmi2`` as a portable fallback. There is no universal MPI plugin —
  ``srun --mpi=list`` on the target cluster is the ground truth.

The ``label`` stage runs ``traincraft`` in the *core* image (or natively) but
injects the DFT engine command (``TRAINCRAFT_AIMS_COMMAND`` / ``TRAINCRAFT_PW_COMMAND``)
so the heavy MPI binary launches under ``srun --mpi=<plugin>`` — keeping the
calculator plugins container-agnostic (DESIGN §20.3). With ``runtime=apptainer``
the command wraps FHI-aims in ``traincraft-dft.sif`` and Quantum ESPRESSO in
``traincraft-qe.sif``; with ``runtime=native`` it calls the bare binary. Both are
fully overridable via ``[orchestration.slurm].aims_command``/``pw_command``.
"""

from __future__ import annotations

import logging
import re
import shlex
import shutil
from dataclasses import dataclass, field
from pathlib import Path

from ..config import TrainCraftConfig
from ..core import Workspace
from ..state import log_event
from .stages import enabled_stages, workspace_for
from .transport import Transport, transport_for

logger = logging.getLogger(__name__)

_DEFAULT_IMAGE = {
    "geometry": "traincraft-core.sif",
    "sample": "traincraft-mlip.sif",
    "select": "traincraft-core.sif",
    "label": "traincraft-core.sif",
    "dataset": "traincraft-core.sif",
    "train": "traincraft-mlip.sif",
    "validate": "traincraft-mlip.sif",  # inference against the trained model
}
_DEFAULT_GPUS = {"sample": 1, "train": 1, "validate": 1}

_JOB_ID_RE = re.compile(r"Submitted batch job (\d+)")


@dataclass
class StageJob:
    stage: str
    script: Path
    depends_on: str | None = None  # name of the stage this one waits for
    job_id: str | None = field(default=None)


def _bind_flags(binds: list[str]) -> str:
    return "".join(f" --bind {b}" for b in binds)


def _launch_prefix(mpi: str) -> str:
    """``srun`` with the cluster's MPI plugin (omitted when ``mpi='none'``)."""
    return "srun" if mpi == "none" else f"srun --mpi={mpi}"


def _dft_command(binary: str, image: str, slurm, runtime: str, mpi: str) -> str:
    """Compose the injected DFT engine command for the requested runtime.

    apptainer: ``srun --mpi=<plugin> apptainer exec <binds> <sif> <binary>``
    native:    ``srun --mpi=<plugin> <binary>``  (binary from host modules/conda)
    """
    prefix = _launch_prefix(mpi)
    if runtime == "native":
        return f"{prefix} {binary}"
    return f"{prefix} apptainer exec{_bind_flags(slurm.binds)} {slurm.sif_dir}/{image} {binary}"


def _stage_exec(stage, image, runtime, gpus, slurm, config_path, extra_args="") -> str:
    """The line that runs ``traincraft stage`` — wrapped in our image or bare."""
    inner = f"traincraft stage {stage} {config_path}{extra_args}"
    if runtime == "native":
        return inner
    nv = " --nv" if gpus else ""
    return f"apptainer exec{nv}{_bind_flags(slurm.binds)} {slurm.sif_dir}/{image} {inner}"


def _sbatch_header(
    stage, st, slurm, run_name, run_root: str, array: int | None = None
) -> list[str]:
    log = "%A_%a" if array else "%j"  # array tasks get per-element logs
    lines = [
        "#!/bin/bash",
        f"#SBATCH --job-name={run_name}-{stage}",
        f"#SBATCH --output={run_root}/slurm/{stage}-{log}.out",
        f"#SBATCH --error={run_root}/slurm/{stage}-{log}.err",
        f"#SBATCH --nodes={st.nodes}",
        f"#SBATCH --time={st.time}",
    ]
    if array:
        lines.append(f"#SBATCH --array=0-{array - 1}")
    if slurm.account:
        lines.append(f"#SBATCH --account={slurm.account}")
    if st.partition:
        lines.append(f"#SBATCH --partition={st.partition}")
    if st.ntasks is not None:
        lines.append(f"#SBATCH --ntasks={st.ntasks}")
    if st.cpus_per_task is not None:
        lines.append(f"#SBATCH --cpus-per-task={st.cpus_per_task}")
    gpus = st.gpus if st.gpus is not None else _DEFAULT_GPUS.get(stage)
    if gpus:
        lines.append(f"#SBATCH --gpus={gpus}")
    if st.mem:
        lines.append(f"#SBATCH --mem={st.mem}")
    if st.qos:
        lines.append(f"#SBATCH --qos={st.qos}")
    lines.extend(f"#SBATCH {extra}" for extra in st.extra_sbatch)
    return lines


def render_sbatch(
    stage: str,
    config: TrainCraftConfig,
    ws: Workspace,
    config_path: str,
    *,
    run_root: str | None = None,
    job_key: str | None = None,
    array: int | None = None,
    extra_args: str = "",
) -> str:
    """Render one stage's sbatch script.

    ``run_root`` is the run directory *as seen by the job* — the remote run
    dir in SSH mode; defaults to the local workspace root. ``job_key`` names
    the job and selects its ``stages.<key>`` overrides when it differs from
    the executed stage (the label merge job runs ``stage label`` under the
    key ``label_merge``). ``array`` renders a job array of that many tasks;
    ``extra_args`` is appended to the ``traincraft stage`` line.
    """
    from ..config.models import SlurmStage

    run_root = run_root or str(ws.root)
    job_key = job_key or stage
    slurm = config.orchestration.slurm
    st = slurm.stages.get(job_key, SlurmStage())
    image = st.image or _DEFAULT_IMAGE.get(job_key) or _DEFAULT_IMAGE[stage]
    gpus = st.gpus if st.gpus is not None else _DEFAULT_GPUS.get(job_key)
    runtime = st.runtime or slurm.runtime
    mpi = st.mpi or slurm.mpi
    binds = _bind_flags(slurm.binds)

    body = ["", "set -euo pipefail"]
    body += [f"module load {m}" for m in slurm.modules]
    body += list(slurm.pre_commands)
    body += list(st.pre_commands)
    body += [f'export {k}="{v}"' for k, v in slurm.env.items()]
    body += [f'export {k}="{v}"' for k, v in st.env.items()]

    # The merge job assembles shard journals and never runs a DFT binary.
    if stage == "label" and "--merge-shards" not in extra_args:
        if slurm.aims_command:
            aims = slurm.aims_command.format(binds=binds, sif_dir=slurm.sif_dir, mpi=mpi)
        else:
            aims = _dft_command("aims.x", slurm.aims_image, slurm, runtime, mpi)
        if slurm.pw_command:
            pw = slurm.pw_command.format(binds=binds, sif_dir=slurm.sif_dir, mpi=mpi)
        else:
            pw = _dft_command("pw.x", slurm.qe_image, slurm, runtime, mpi)
        body.append(f'export TRAINCRAFT_AIMS_COMMAND="{aims}"')
        body.append(f'export TRAINCRAFT_PW_COMMAND="{pw}"')

    exec_line = _stage_exec(stage, image, runtime, gpus, slurm, config_path, extra_args)
    body += ["", exec_line, ""]

    header = _sbatch_header(job_key, st, slurm, config.run.name, run_root, array=array)
    return "\n".join(header + body) + "\n"


def render(
    config: TrainCraftConfig,
    config_path: str,
    ws: Workspace | None = None,
    *,
    run_root: str | None = None,
) -> list[StageJob]:
    """Write one sbatch script per enabled stage; return the dependency-chained plan.

    Scripts always land in the local ``slurm/`` dir; ``run_root``/``config_path``
    are the paths *the jobs* use, which differ from local ones in SSH mode.
    """
    if config.orchestration is None or config.orchestration.slurm is None:
        raise ValueError("slurm executor needs an [orchestration.slurm] section")
    ws = ws or workspace_for(config)
    slurm = config.orchestration.slurm
    for name, st in slurm.stages.items():
        if st.shards and st.shards > 1 and name != "label":
            raise ValueError(f"'shards' applies to the label stage only, not {name!r}")
    slurm_dir = ws.subdir("slurm")

    jobs: list[StageJob] = []
    prev: str | None = None

    def add(stage: str, filename: str, **render_kw) -> None:
        nonlocal prev
        text = render_sbatch(stage, config, ws, config_path, run_root=run_root, **render_kw)
        path = slurm_dir / filename
        path.write_text(text)
        key = render_kw.get("job_key", stage)
        jobs.append(StageJob(stage=key, script=path, depends_on=prev))
        prev = key

    label_st = slurm.stages.get("label")
    shards = label_st.shards if label_st else None
    for stage in enabled_stages(config):
        if stage == "label" and shards and shards > 1:
            # A job array of shard tasks (afterok on the array id waits for
            # every element), then a small merge job publishing the artifact.
            add("label", "label.sbatch", array=shards,
                extra_args=f" --shard ${{SLURM_ARRAY_TASK_ID}}:{shards}")
            add("label", "label-merge.sbatch", job_key="label_merge",
                extra_args=" --merge-shards")
        else:
            add(stage, f"{stage}.sbatch")
    return jobs


def _parse_job_id(stdout: str) -> str:
    match = _JOB_ID_RE.search(stdout)
    if not match:
        raise RuntimeError(f"could not parse job id from sbatch output: {stdout!r}")
    return match.group(1)


def _sbatch_chain(
    jobs: list[StageJob],
    transport: Transport,
    ws: Workspace,
    slurm,
    *,
    script_path,
) -> None:
    """Submit the rendered jobs afterok-chained, emitting a ``submitted`` event each.

    ``--kill-on-invalid-dep=yes`` keeps a failed upstream from leaving the rest
    of the chain PENDING (DependencyNeverSatisfied) forever.
    """
    prev_id: str | None = None
    for job in jobs:
        cmd = ["sbatch", "--kill-on-invalid-dep=yes"]
        if prev_id is not None:
            cmd.append(f"--dependency=afterok:{prev_id}")
        cmd.append(script_path(job))
        out = transport.run(cmd)
        job.job_id = prev_id = _parse_job_id(out.stdout)
        logger.info("submitted %s as job %s (after %s)", job.stage, job.job_id, job.depends_on)
        # The merge job is bookkeeping for the label stage — attribute its
        # submission there so status never shows a phantom "label_merge" stage.
        stage = "label" if job.stage == "label_merge" else job.stage
        extra = {"role": "merge"} if job.stage == "label_merge" else {}
        log_event(ws.root, stage, "submitted", job_id=job.job_id, host=slurm.host, **extra)


def submit(
    config: TrainCraftConfig,
    config_path: str,
    ws: Workspace | None = None,
    *,
    dry_run: bool = False,
) -> list[StageJob]:
    """Render scripts and (unless ``dry_run``) submit them with afterok chaining.

    With ``[orchestration.slurm] host`` set, everything scheduler-side runs over
    SSH: the run dir lives at ``remote_root/<run.name>`` on the cluster, a
    resolved config snapshot and the input files are shipped there, and the
    local run dir becomes a mirror (scripts, submission events, pulled state).
    """
    if config.orchestration is None or config.orchestration.slurm is None:
        raise ValueError("slurm executor needs an [orchestration.slurm] section")
    ws = ws or workspace_for(config)
    slurm = config.orchestration.slurm
    if slurm.host is not None:
        return _submit_remote(config, ws, dry_run=dry_run)

    jobs = render(config, str(Path(config_path).resolve()), ws)
    if dry_run or shutil.which("sbatch") is None:
        if not dry_run:
            logger.warning(
                "sbatch not found; wrote scripts to %s without submitting", ws.root / "slurm"
            )
        return jobs

    _sbatch_chain(jobs, Transport(), ws, slurm, script_path=lambda j: str(j.script))
    log_event(
        ws.root, "run", "start",
        engine="slurm",
        # the merge job is label-stage bookkeeping, not a planned stage
        stages=[j.stage for j in jobs if j.stage != "label_merge"],
        jobs={j.stage: j.job_id for j in jobs},
    )
    return jobs


def _submit_remote(
    config: TrainCraftConfig, ws: Workspace, *, dry_run: bool
) -> list[StageJob]:
    """SSH-mode submission: ship snapshot + inputs, sbatch on the login node."""
    slurm = config.orchestration.slurm
    transport = transport_for(slurm)

    if dry_run:
        # No SSH round-trips: render against the unresolved root for inspection.
        remote_root = slurm.remote_root.rstrip("/")
    else:
        # $SCRATCH/~ expand on the REMOTE shell, exactly once, at submit time
        # (sbatch does not expand variables in #SBATCH directives).
        out = transport.shell(f"echo {slurm.remote_root}")
        remote_root = out.stdout.strip().rstrip("/")
        if not remote_root:
            raise RuntimeError(f"could not resolve remote_root {slurm.remote_root!r}")

    remote_dir = f"{remote_root}/{config.run.name}"
    remote_cfg = f"{remote_dir}/config.toml"
    jobs = render(config, remote_cfg, ws, run_root=remote_dir)
    if dry_run:
        return jobs

    transport.shell(
        f"mkdir -p {shlex.quote(remote_dir + '/slurm')} {shlex.quote(remote_dir + '/inputs')}"
    )
    snapshot = _ship_config(config, transport, remote_dir, remote_root)
    mirror_cfg = ws.root / "config.remote.toml"
    mirror_cfg.write_text(snapshot)
    transport.push(mirror_cfg, remote_cfg)
    for job in jobs:
        transport.push(job.script, f"{remote_dir}/slurm/{job.script.name}")

    _sbatch_chain(
        jobs, transport, ws, slurm,
        script_path=lambda j: f"{remote_dir}/slurm/{j.script.name}",
    )
    log_event(
        ws.root, "run", "start",
        engine="slurm",
        # the merge job is label-stage bookkeeping, not a planned stage
        stages=[j.stage for j in jobs if j.stage != "label_merge"],
        jobs={j.stage: j.job_id for j in jobs},
        host=slurm.host,
        remote_dir=remote_dir,
    )
    logger.info("submitted on %s; follow it with: traincraft watch %s", slurm.host, ws.root)
    return jobs


def _ship_config(
    config: TrainCraftConfig, transport: Transport, remote_dir: str, remote_root: str
) -> str:
    """Build + return the TOML snapshot the remote jobs load; push its input files.

    The snapshot must be self-contained on the cluster: ``run.outdir`` points at
    the resolved remote root, ``profile`` is stripped (the profile file does not
    exist over there), ``host``/``remote_root`` are stripped (remote jobs are
    local to the cluster), and every locally-existing input file is pushed to
    ``inputs/`` and referenced by a relative path (the loader resolves it
    against the config's own directory). Paths that do not exist locally are
    passed through untouched — they are assumed to be cluster-valid.
    """
    from ..config.loader import dumps_config

    cfg = config
    shipped: dict[str, str] = {}  # basename -> original path (duplicate guard)

    def ship(value: str) -> str | None:
        p = Path(value)
        if not p.is_file():
            return None
        if p.name in shipped and shipped[p.name] != str(p):
            raise ValueError(
                f"input files {shipped[p.name]!r} and {p!r} would collide as "
                f"inputs/{p.name} on the cluster; rename one"
            )
        shipped[p.name] = str(p)
        transport.push(p, f"{remote_dir}/inputs/{p.name}")
        return f"inputs/{p.name}"

    if cfg.geometry is not None:
        geom_updates: dict = {}
        src = cfg.geometry.source
        if src is not None and getattr(src, "path", None):
            if (rel := ship(src.path)) is not None:
                geom_updates["source"] = src.model_copy(update={"path": rel})
        builder = cfg.geometry.builder
        if builder is not None and getattr(builder, "file", None):
            if (rel := ship(builder.file)) is not None:
                geom_updates["builder"] = builder.model_copy(update={"file": rel})
        if geom_updates:
            cfg = cfg.model_copy(update={"geometry": cfg.geometry.model_copy(update=geom_updates)})

    if cfg.validation is not None and cfg.validation.test_file:
        if (rel := ship(cfg.validation.test_file)) is not None:
            cfg = cfg.model_copy(
                update={"validation": cfg.validation.model_copy(update={"test_file": rel})}
            )

    cfg = cfg.model_copy(update={"run": cfg.run.model_copy(update={"outdir": remote_root})})
    slurm_clean = cfg.orchestration.slurm.model_copy(
        update={"profile": None, "host": None, "remote_root": None}
    )
    cfg = cfg.model_copy(
        update={"orchestration": cfg.orchestration.model_copy(update={"slurm": slurm_clean})}
    )
    return dumps_config(cfg)
