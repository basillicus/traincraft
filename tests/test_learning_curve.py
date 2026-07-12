"""Learning curve: nested subsets, fixed holdout, curve artifact, CLI."""

from __future__ import annotations

import json
import sys

import pytest
from ase.io import read as ase_read
from typer.testing import CliRunner

from traincraft import label_frames, write_frames
from traincraft.cli import app
from traincraft.config.models import (
    CrystalBuilder,
    EmtCalc,
    GeometryConfig,
    MaceCalc,
    MaceTrainer,
    RunConfig,
    TrainCraftConfig,
)
from traincraft.core import Workspace
from traincraft.training.mace import TRAIN_COMMAND_ENV
from traincraft.validation import learning_curve
from traincraft.validation import validate as validate_mod

# Stands in for mace_run_train: writes the .model file the trainer looks for.
_FAKE_TRAINER = """\
import sys
from pathlib import Path
argv = sys.argv
model_dir = argv[argv.index("--model_dir") + 1]
name = argv[argv.index("--name") + 1]
Path(model_dir, name + ".model").write_text("dummy")
"""


@pytest.fixture
def fake_training(tmp_path, monkeypatch):
    """Fake mace_run_train + route the resulting MaceCalc to EMT."""
    script = tmp_path / "fake_mace_run_train.py"
    script.write_text(_FAKE_TRAINER)
    monkeypatch.setenv(TRAIN_COMMAND_ENV, f"{sys.executable} {script}")

    real = validate_mod.make_calculator

    def fake(cfg):
        if isinstance(cfg, MaceCalc):
            from ase.calculators.emt import EMT

            return EMT()
        return real(cfg)

    monkeypatch.setattr(validate_mod, "make_calculator", fake)


def _seeded_run(tmp_path, n_frames=8) -> TrainCraftConfig:
    """A run dir with labeled frames already in place of the label artifact."""
    from traincraft.geometry import build_geometry

    cfg = TrainCraftConfig(
        run=RunConfig(name="lc", outdir=str(tmp_path), seed=1),
        geometry=GeometryConfig(
            builder=CrystalBuilder(name="Cu", crystalstructure="fcc", a=3.6, cubic=True)
        ),
        training=MaceTrainer(valid_fraction=0.25, seed=3, max_num_epochs=1),
    )
    frames = []
    for i in range(n_frames):
        s = build_geometry(cfg.geometry)
        s.atoms.rattle(0.03, seed=i)
        frames.append(s)
    ws = Workspace(tmp_path / "lc")
    write_frames(ws.subdir("labeled_dft") / "labeled.extxyz", label_frames(frames, EmtCalc()))
    return cfg


def _positions(path):
    return {atoms.positions.tobytes() for atoms in ase_read(path, index=":")}


def test_learning_curve_nested_subsets_fixed_holdout(tmp_path, fake_training):
    cfg = _seeded_run(tmp_path)
    curve = learning_curve(cfg, fractions=(0.34, 1.0))

    assert curve["n_frames"] == 8
    assert curve["n_holdout"] == 2  # valid_fraction 0.25 of 8
    assert [p["n_train"] for p in curve["points"]] == [2, 6]

    # every point scored against the same holdout with its own trained model
    for point in curve["points"]:
        # ~0 up to the extxyz text round-trip of the stored labels
        assert point["metrics"]["energy_rmse"] == pytest.approx(0.0, abs=1e-6)

    # nested: the small subset's frames all appear in the large one
    small = _positions(tmp_path / "lc/validation/learning_curve/n00002/train.xyz")
    large = _positions(tmp_path / "lc/validation/learning_curve/n00006/train.xyz")
    assert small < large

    on_disk = json.loads((tmp_path / "lc/validation/learning_curve.json").read_text())
    assert on_disk["points"] == curve["points"]


def test_learning_curve_dedups_rounding_collisions(tmp_path, fake_training):
    cfg = _seeded_run(tmp_path)
    curve = learning_curve(cfg, fractions=(0.1, 0.15))  # both round to n=1
    assert [p["n_train"] for p in curve["points"]] == [1]


def test_learning_curve_guards():
    cfg = TrainCraftConfig(
        run=RunConfig(name="x", outdir="runs"),
        geometry=GeometryConfig(builder=CrystalBuilder(name="Cu", crystalstructure="fcc", a=3.6)),
    )
    with pytest.raises(ValueError, match=r"\[training\] section"):
        learning_curve(cfg)
    cfg = cfg.model_copy(update={"training": MaceTrainer()})
    with pytest.raises(ValueError, match=r"fractions must lie"):
        learning_curve(cfg, fractions=(0.5, 1.5))
    with pytest.raises(ValueError, match=r"fractions must lie"):
        learning_curve(cfg, fractions=())


def test_learning_curve_cli(tmp_path, fake_training):
    _seeded_run(tmp_path)
    config = tmp_path / "lc.toml"
    config.write_text(
        f'[run]\nname = "lc"\noutdir = "{tmp_path}"\nseed = 1\n\n'
        '[geometry.builder]\ntype = "crystal"\nname = "Cu"\n'
        'crystalstructure = "fcc"\na = 3.6\ncubic = true\n\n'
        '[training]\ntype = "mace"\nvalid_fraction = 0.25\nseed = 3\n'
    )
    runner = CliRunner()
    result = runner.invoke(app, ["learning-curve", str(config), "--fractions", "0.5,1.0"])
    assert result.exit_code == 0, result.output
    assert "wrote" in result.output and "learning_curve.json" in result.output

    bad = runner.invoke(app, ["learning-curve", str(config), "--fractions", "half"])
    assert bad.exit_code == 2
