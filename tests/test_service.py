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


def test_frame_stages(runs_root):
    # every stage of a full run wrote frames, in funnel order
    assert core.frame_stages(runs_root, "svc") == ["seeds", "candidates", "selected", "labeled"]


def test_get_frames_chemiscope_shape(runs_root):
    ds = core.get_frames(runs_root, "svc", "selected")
    assert set(ds) == {"meta", "structures", "properties"}
    n = len(ds["structures"])
    assert n == 2  # selection budget

    s0 = ds["structures"][0]
    assert s0["size"] == len(s0["names"]) == len(s0["x"]) == len(s0["y"]) == len(s0["z"])
    assert len(s0["cell"]) == 9  # periodic Cu supercell carries a cell

    props = ds["properties"]
    # always-present axes, plus energies/forces from the EMT-labeled frames
    assert {"index", "n_atoms", "origin", "energy", "energy_per_atom", "fmax"} <= set(props)
    assert all(len(p["values"]) == n for p in props.values())
    assert props["origin"]["values"][0] in ("ml_sampled", "generated")


def test_get_frames_seeds_has_no_energy(runs_root):
    # geometry seeds are unlabeled: axes exist so the map still renders, but no
    # energy/fmax until a calculator has touched them
    props = core.get_frames(runs_root, "svc", "seeds")["properties"]
    assert {"index", "n_atoms", "origin"} <= set(props)
    assert "energy" not in props and "fmax" not in props


def test_get_frames_rejects_bad_stage_and_missing(runs_root, tmp_path):
    with pytest.raises(FileNotFoundError, match="unknown data stage"):
        core.get_frames(runs_root, "svc", "bogus")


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


# --- config file read/write/patch ---------------------------------------------

@pytest.fixture()
def config_file(tmp_path):
    path = tmp_path / "config.toml"
    path.write_text(
        "# my workspace\n" + _CONFIG_TOML.format(outdir=(tmp_path / "runs").as_posix())
    )
    return path


def test_read_config(config_file):
    out = core.read_config(config_file)
    assert out["path"] == str(config_file)
    assert out["toml"].startswith("# my workspace")
    with pytest.raises(FileNotFoundError):
        core.read_config(config_file.parent / "nope.toml")


def test_write_config_rejects_invalid(config_file):
    before = config_file.read_text()
    out = core.write_config(config_file, "[geometry.builder]\ntype = 'nope'\n")
    assert out["saved"] is False and out["valid"] is False
    assert config_file.read_text() == before  # invalid text never lands on disk

    ok = core.write_config(config_file, before.replace('name = "svc"', 'name = "svc2"'))
    assert ok["saved"] is True and ok["name"] == "svc2"
    assert 'name = "svc2"' in config_file.read_text()


def test_patch_config_preserves_comments(config_file):
    out = core.patch_config(config_file, {"sampling.temperature": 450.0, "run.seed": 7})
    assert out["saved"] is True
    text = config_file.read_text()
    assert text.startswith("# my workspace")  # tomlkit keeps comments/format
    assert "temperature = 450.0" in text
    assert "seed = 7" in text

    bad = core.patch_config(config_file, {"selection.budget": "not a number"})
    assert bad["saved"] is False and bad["valid"] is False
    assert "temperature = 450.0" in config_file.read_text()  # file untouched


def test_set_constraints_upsert_and_clear(config_file):
    # append a constraints transform for the picked atoms
    out = core.set_constraints(config_file, indices=[0, 3, 5])
    assert out["saved"] is True
    text = config_file.read_text()
    assert text.startswith("# my workspace")  # comments preserved
    assert 'type = "constraints"' in text and "indices = [0, 3, 5]" in text

    # a second call rewrites the same block in place (no duplicate), swapping
    # the selector and dropping the old one
    out = core.set_constraints(config_file, below_z=6.0)
    text = config_file.read_text()
    assert text.count('type = "constraints"') == 1
    assert "below_z = 6.0" in text and "indices" not in text

    # empty selection clears the block
    core.set_constraints(config_file)
    assert 'type = "constraints"' not in config_file.read_text()


def test_set_constraints_missing_file(tmp_path):
    with pytest.raises(FileNotFoundError):
        core.set_constraints(tmp_path / "nope.toml", indices=[0])


# --- HTTP app (needs fastapi) ------------------------------------------------

def _client(runs_root, config_path=None):
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient

    from traincraft.service import create_app

    return TestClient(create_app(runs_root, config_path=config_path))


def test_http_endpoints(runs_root):
    client = _client(runs_root)
    assert client.get("/runs").json()[0]["name"] == "svc"
    assert client.get("/runs/svc").json()["status"] == "completed"
    assert client.get("/runs/svc/report").json()["passed"] is True
    assert client.get("/runs/svc/manifest/label").json()["n_failed"] == 0
    assert client.get("/runs/nope").status_code == 404
    assert client.get("/runs/svc/manifest/geometry").status_code == 404

    assert client.get("/runs/svc/frame-stages").json() == [
        "seeds", "candidates", "selected", "labeled",
    ]
    frames = client.get("/runs/svc/frames", params={"stage": "selected"}).json()
    assert len(frames["structures"]) == 2 and "energy" in frames["properties"]
    assert client.get("/runs/svc/frames", params={"stage": "bogus"}).status_code == 404

    ok = client.post("/config/validate", json={"toml": "[run]\nname = 'x'\n"})
    assert ok.json()["valid"] is True

    # config editing is disabled unless serve was given --config
    assert client.get("/config").status_code == 404


def test_http_config_endpoints(runs_root, config_file):
    client = _client(runs_root, config_path=config_file)

    got = client.get("/config").json()
    assert got["toml"].startswith("# my workspace")

    patched = client.post("/config/patch", json={"updates": {"run.seed": 9}}).json()
    assert patched["saved"] is True
    assert "seed = 9" in client.get("/config").json()["toml"]

    put = client.put("/config", json={"toml": got["toml"]}).json()
    assert put["saved"] is True

    con = client.post("/config/constraints", json={"indices": [1, 2]}).json()
    assert con["saved"] is True
    assert 'type = "constraints"' in client.get("/config").json()["toml"]
    client.post("/config/constraints", json={})  # clear
    assert 'type = "constraints"' not in client.get("/config").json()["toml"]


# --- MCP server (needs mcp) --------------------------------------------------

def test_mcp_tools_mirror_core(runs_root):
    pytest.importorskip("mcp")
    import asyncio

    from traincraft.service import create_mcp

    server = create_mcp(runs_root)
    tools = {t.name for t in asyncio.run(server.list_tools())}
    assert tools == {
        "list_runs", "run_status", "quality_report", "stage_manifest",
        "list_frame_stages", "frames",
        "validate_config", "read_config", "patch_config", "set_constraints", "submit_run",
    }
