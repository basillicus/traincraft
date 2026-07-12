"""SSH-mode submission: snapshot shipping, remote paths, submitted events."""

from __future__ import annotations

import pytest
from ase.build import bulk
from ase.io import write

from traincraft.config import load_config
from traincraft.config.models import (
    FileSource,
    GeometryConfig,
    OrchestrationConfig,
    RunConfig,
    SlurmConfig,
    TrainCraftConfig,
)
from traincraft.orchestration import submit_slurm
from traincraft.state import read_events


def _remote_cfg(tmp_path, monkeypatch):
    """A geometry-only run submitted from a 'VM' to a tmp-path 'cluster'."""
    scratch = tmp_path / "cluster-scratch"
    scratch.mkdir()
    monkeypatch.setenv("MYSCRATCH", str(scratch))
    seed = tmp_path / "seed.extxyz"
    write(seed, bulk("Cu", "fcc", a=3.6))
    mirror = tmp_path / "mirror"
    cfg = TrainCraftConfig(
        run=RunConfig(name="rrun", outdir=str(mirror)),
        geometry=GeometryConfig(source=FileSource(path=str(seed))),
        orchestration=OrchestrationConfig(
            engine="slurm",
            slurm=SlurmConfig(host="cluster", remote_root="$MYSCRATCH/tcruns", account="ACC_1"),
        ),
    )
    return cfg, scratch, mirror


def test_host_requires_remote_root():
    with pytest.raises(ValueError, match="requires 'remote_root'"):
        SlurmConfig(host="cluster")


def test_remote_submit_ships_and_submits(fake_bin, tmp_path, monkeypatch):
    cfg, scratch, mirror = _remote_cfg(tmp_path, monkeypatch)
    jobs = submit_slurm(cfg, "ignored.toml")

    remote_dir = scratch / "tcruns" / "rrun"
    # remote side: run dir, shipped snapshot, inputs, scripts
    assert (remote_dir / "config.toml").is_file()
    assert (remote_dir / "inputs" / "seed.extxyz").is_file()
    assert (remote_dir / "slurm" / "geometry.sbatch").is_file()

    # the job got a real id from (fake) sbatch, run over ssh
    assert jobs[0].job_id == "1001"
    sbatch_log = (fake_bin / "sbatch.log").read_text()
    assert "--kill-on-invalid-dep=yes" in sbatch_log
    assert str(remote_dir / "slurm" / "geometry.sbatch") in sbatch_log

    # scripts reference the REMOTE run dir, resolved (no unexpanded $MYSCRATCH)
    script = (remote_dir / "slurm" / "geometry.sbatch").read_text()
    assert f"#SBATCH --output={remote_dir}/slurm/geometry-%j.out" in script
    assert f"traincraft stage geometry {remote_dir}/config.toml" in script
    assert "$MYSCRATCH" not in script

    # mirror side: local copy of scripts + snapshot + submission events
    assert (mirror / "rrun" / "slurm" / "geometry.sbatch").is_file()
    assert (mirror / "rrun" / "config.remote.toml").is_file()
    events = read_events(mirror / "rrun")
    sub = [e for e in events if e["event"] == "submitted"]
    assert [(e["stage"], e["job_id"], e["host"]) for e in sub] == [("geometry", "1001", "cluster")]
    run = [e for e in events if e["stage"] == "run"][0]
    assert run["host"] == "cluster"
    assert run["remote_dir"] == str(remote_dir)
    assert run["jobs"] == {"geometry": "1001"}


def test_shipped_snapshot_round_trips_on_the_cluster(fake_bin, tmp_path, monkeypatch):
    cfg, scratch, _ = _remote_cfg(tmp_path, monkeypatch)
    submit_slurm(cfg, "ignored.toml")

    remote_dir = scratch / "tcruns" / "rrun"
    loaded = load_config(remote_dir / "config.toml")
    # outdir points at the resolved remote root → same run dir on the cluster
    assert loaded.run.outdir == str(scratch / "tcruns")
    assert loaded.run.name == "rrun"
    # input path rewritten to the shipped copy and resolved against the config dir
    assert loaded.geometry.source.path == str(remote_dir / "inputs" / "seed.extxyz")
    # no profile/host/remote_root: remote jobs are local to the cluster
    assert loaded.orchestration.slurm.profile is None
    assert loaded.orchestration.slurm.host is None
    assert loaded.orchestration.slurm.remote_root is None
    assert loaded.orchestration.slurm.account == "ACC_1"


def test_remote_dry_run_renders_without_ssh(fake_bin, tmp_path, monkeypatch):
    cfg, scratch, mirror = _remote_cfg(tmp_path, monkeypatch)
    jobs = submit_slurm(cfg, "ignored.toml", dry_run=True)

    assert all(j.job_id is None for j in jobs)
    assert not (fake_bin / "sbatch.log").exists()  # nothing touched the "cluster"
    assert not any(scratch.iterdir())
    script = (mirror / "rrun" / "slurm" / "geometry.sbatch").read_text()
    assert "$MYSCRATCH/tcruns/rrun" in script  # unresolved, for inspection only


def test_sharded_submit_keeps_merge_out_of_planned_stages(fake_bin, tmp_path, monkeypatch):
    from traincraft.config.models import EmtCalc, LabelingConfig, SlurmStage
    from traincraft.state import run_status

    cfg, _, mirror = _remote_cfg(tmp_path, monkeypatch)
    cfg = cfg.model_copy(update={"labeling": LabelingConfig(calculator=EmtCalc())})
    cfg.orchestration.slurm.stages["label"] = SlurmStage(shards=2)
    submit_slurm(cfg, "ignored.toml")

    events = read_events(mirror / "rrun")
    run = [e for e in events if e["stage"] == "run"][0]
    # the merge job is polled (jobs) but never planned (stages): a finished
    # run must read "completed" without a phantom label_merge stage
    assert "label_merge" in run["jobs"]
    assert "label_merge" not in run["stages"]
    sub = [e for e in events if e["event"] == "submitted"]
    assert {e["stage"] for e in sub} == {"geometry", "label"}
    assert [e.get("role") for e in sub if e["stage"] == "label"] == [None, "merge"]
    assert "label_merge" not in run_status(mirror / "rrun")["stages"]


def test_local_submit_still_uses_local_paths_and_gets_ids(fake_bin, tmp_path, monkeypatch):
    cfg, _, mirror = _remote_cfg(tmp_path, monkeypatch)
    local = cfg.model_copy(
        update={
            "orchestration": OrchestrationConfig(
                engine="slurm", slurm=SlurmConfig(account="ACC_1")
            )
        }
    )
    jobs = submit_slurm(local, "myconfig.toml")
    assert jobs[0].job_id == "1001"
    script = (mirror / "rrun" / "slurm" / "geometry.sbatch").read_text()
    assert f"#SBATCH --output={mirror}/rrun/slurm/geometry-%j.out" in script
    events = read_events(mirror / "rrun")
    assert [e["event"] for e in events] == ["submitted", "start"]
    assert events[0]["host"] is None
