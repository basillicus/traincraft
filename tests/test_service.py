"""Service layer: shared core operations + the FastAPI and MCP wrappers.

Core tests run in every env; the HTTP/MCP tests skip unless the `service`
extras are installed (run them with `pixi run -e service test`).
"""

from __future__ import annotations

import pytest

from traincraft import run_pipeline
from traincraft.config.models import (
    CrystalBuilder,
    EmtCalc,
    GeometryConfig,
    LabelingConfig,
    MdSampling,
    RunConfig,
    SelectionConfig,
    TrainCraftConfig,
    ValidationConfig,
)
from traincraft.service import core

_CONFIG_TOML = """
[run]
name = "svc"
seed = 1
outdir = "{outdir}"

[geometry.builder]
type = "crystal"
name = "Cu"
crystalstructure = "fcc"
a = 3.6
cubic = true
supercell = [2, 2, 2]

[calculator]
type = "emt"

[sampling]
type = "md"
temperature = 300.0
steps = 30
interval = 10

[selection]
budget = 2

[labeling.calculator]
type = "emt"

[validation.calculator]
type = "emt"

[validation.thresholds]
forces_rmse = 0.05
"""


@pytest.fixture(scope="module")
def runs_root(tmp_path_factory):
    """One completed run (with validation) under a shared outdir."""
    outdir = tmp_path_factory.mktemp("runs")
    cfg = TrainCraftConfig(
        run=RunConfig(name="svc", outdir=str(outdir), seed=1),
        geometry=GeometryConfig(
            builder=CrystalBuilder(
                name="Cu", crystalstructure="fcc", a=3.6, cubic=True, supercell=(2, 2, 2)
            )
        ),
        calculator=EmtCalc(),
        sampling=MdSampling(temperature=300.0, steps=30, interval=10),
        selection=SelectionConfig(budget=2),
        labeling=LabelingConfig(calculator=EmtCalc()),
        validation=ValidationConfig(
            calculator=EmtCalc(), thresholds={"forces_rmse": 0.05}
        ),
    )
    run_pipeline(cfg)
    return outdir


# --- core operations ---------------------------------------------------------

def test_list_runs(runs_root):
    runs = core.list_runs(runs_root)
    assert [r["name"] for r in runs] == ["svc"]
    assert runs[0]["status"] == "completed"


def test_get_run_and_events(runs_root):
    st = core.get_run(runs_root, "svc")
    assert st["status"] == "completed"
    assert st["stages"]["validate"]["passed"] is True
    events = core.get_events(runs_root, "svc")
    assert events[0]["stage"] == "run"


def test_get_report(runs_root):
    report = core.get_report(runs_root, "svc")
    assert report["passed"] is True
    assert "forces_rmse" in report["metrics"]


def test_get_manifest(runs_root):
    manifest = core.get_manifest(runs_root, "svc", "label")
    assert manifest["n_failed"] == 0
    with pytest.raises(FileNotFoundError, match="no manifest"):
        core.get_manifest(runs_root, "svc", "geometry")


def test_unknown_run_raises(runs_root):
    with pytest.raises(FileNotFoundError):
        core.get_run(runs_root, "nope")


def test_run_name_cannot_escape_outdir(runs_root):
    for name in ("../svc", "a/b", "..", ""):
        with pytest.raises(FileNotFoundError):
            core.get_run(runs_root, name)


def test_validate_config_text(tmp_path):
    result = core.validate_config_text(_CONFIG_TOML.format(outdir=tmp_path))
    assert result["valid"] is True
    assert result["name"] == "svc"
    assert result["stages"] == ["geometry", "sample", "select", "label", "validate"]

    bad = core.validate_config_text("[geometry.builder]\ntype = 'no_such_builder'\n")
    assert bad["valid"] is False
    assert "no_such_builder" in bad["errors"]


def test_submit_config_local_detaches(tmp_path, monkeypatch):
    calls = {}

    class _Proc:
        pid = 4242

    def _popen(cmd, **kwargs):
        calls["cmd"] = cmd
        calls["kwargs"] = kwargs
        return _Proc()

    monkeypatch.setattr(core.subprocess, "Popen", _popen)
    config = tmp_path / "svc.toml"
    config.write_text(_CONFIG_TOML.format(outdir=tmp_path / "runs"))

    out = core.submit_config(config, force=True)
    assert out["engine"] == "local"
    assert out["pid"] == 4242
    assert calls["cmd"][-3:] == ["run", str(config), "--force"]
    assert calls["kwargs"]["start_new_session"] is True


# --- HTTP app (needs fastapi) ------------------------------------------------

def _client(runs_root):
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient

    from traincraft.service import create_app

    return TestClient(create_app(runs_root))


def test_http_endpoints(runs_root):
    client = _client(runs_root)
    assert client.get("/runs").json()[0]["name"] == "svc"
    assert client.get("/runs/svc").json()["status"] == "completed"
    assert client.get("/runs/svc/report").json()["passed"] is True
    assert client.get("/runs/svc/manifest/label").json()["n_failed"] == 0
    assert client.get("/runs/nope").status_code == 404
    assert client.get("/runs/svc/manifest/geometry").status_code == 404

    ok = client.post("/config/validate", json={"toml": "[run]\nname = 'x'\n"})
    assert ok.json()["valid"] is True


# --- MCP server (needs mcp) --------------------------------------------------

def test_mcp_tools_mirror_core(runs_root):
    pytest.importorskip("mcp")
    import asyncio

    from traincraft.service import create_mcp

    server = create_mcp(runs_root)
    tools = {t.name for t in asyncio.run(server.list_tools())}
    assert tools == {
        "list_runs", "run_status", "quality_report",
        "stage_manifest", "validate_config", "submit_run",
    }
