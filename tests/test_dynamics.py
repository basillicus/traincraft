"""NVE probe MD: conservation metrics, the explosion guard, property capture."""

from __future__ import annotations

import numpy as np
import pytest
from ase.calculators.calculator import Calculator, all_changes

from traincraft import label_frames
from traincraft.config.models import (
    CrystalBuilder,
    EmtCalc,
    GeometryConfig,
    StabilityConfig,
    ValidationConfig,
)
from traincraft.geometry import build_geometry
from traincraft.validation import dynamics as dyn_mod
from traincraft.validation import run_probe_md, run_validation_science, stability_metrics


def _cu_atoms():
    return build_geometry(
        GeometryConfig(builder=CrystalBuilder(name="Cu", crystalstructure="fcc", a=3.6, cubic=True))
    ).atoms


class PointChargeDielectric(Calculator):
    """Test stand-in for a dielectric MLIP: analytic dipole + polarizability."""

    implemented_properties = ["energy", "dipole"]

    def calculate(self, atoms=None, properties=None, system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        pos = self.atoms.get_positions()
        charges = np.linspace(-1.0, 1.0, len(self.atoms))
        self.results["energy"] = 0.0
        self.results["dipole"] = charges @ pos
        self.results["polarizability"] = np.eye(3) * (1.0 + 0.1 * np.sin(pos.sum()))


def _probe(atoms=None, **overrides):
    from ase.calculators.emt import EMT

    kwargs = dict(
        temperature=300.0, timestep=1.0, equilibration_steps=20,
        steps=100, sample_every=2, seed=7,
    )
    kwargs.update(overrides)
    return run_probe_md(atoms if atoms is not None else _cu_atoms(), EMT(), **kwargs)


def test_nve_probe_conserves_energy():
    series = _probe()
    assert series.completed and series.aborted_at is None
    assert series.dt_fs == 2.0
    assert len(series.energy) == 51  # samples at 0, 2, ..., 100
    assert series.velocities.shape == (51, series.n_atoms, 3)

    m = stability_metrics(series)
    assert m["nve_aborted"] == 0.0
    assert m["nve_temp_mean"] > 0.0
    # EMT + Velocity-Verlet at 1 fs conserves energy to well under this
    assert m["nve_drift_mev_per_atom_ps"] < 5.0
    assert m["nve_energy_std_mev_per_atom"] < 1.0


def test_nve_probe_is_seeded():
    a = _probe(steps=20)
    b = _probe(steps=20)
    assert np.array_equal(a.energy, b.energy)
    assert np.array_equal(a.velocities, b.velocities)


def test_explosion_guard_aborts_cleanly(monkeypatch):
    monkeypatch.setattr(dyn_mod, "MAX_FORCE_EV_A", 1e-9)
    series = _probe(equilibration_steps=5)
    assert not series.completed
    assert series.aborted_at == 0  # rattled cell trips a zero tolerance at once
    assert stability_metrics(series)["nve_aborted"] == 1.0
    assert "nve_drift_mev_per_atom_ps" not in stability_metrics(series)


def test_property_capture_along_the_run():
    series = _probe(
        steps=20, prop_calc=PointChargeDielectric(),
        capture=("dipole", "polarizability"),
    )
    assert series.dipole.shape == (11, 3)
    assert series.polarizability.shape == (11, 3, 3)
    assert not np.allclose(series.dipole, series.dipole[0])  # it moves


def test_missing_property_is_a_hard_error():
    from ase.calculators.emt import EMT

    with pytest.raises(ValueError, match="no dipole"):
        _probe(steps=10, prop_calc=EMT(), capture=("dipole",))
    with pytest.raises(ValueError, match=r"results\['polarizability'\]"):
        _probe(steps=10, prop_calc=EMT(), capture=("polarizability",))


# --- run_validation_science: stability folded into the quality report ----------

def test_validation_science_reports_nve_metrics(tmp_path):
    base = _cu_atoms()
    frames = []
    for i in range(2):
        s = build_geometry(
            GeometryConfig(
                builder=CrystalBuilder(name="Cu", crystalstructure="fcc", a=3.6, cubic=True)
            )
        )
        s.atoms.rattle(0.02, seed=i)
        frames.append(s)
    frames = label_frames(frames, EmtCalc())
    assert len(base) == len(frames[0].atoms)

    cfg = ValidationConfig(
        calculator=EmtCalc(),
        stability=StabilityConfig(steps=40, equilibration_steps=10, n_structures=2),
        thresholds={"nve_aborted": 0.0, "nve_drift_mev_per_atom_ps": 50.0},
    )
    result = run_validation_science(frames, EmtCalc(), cfg, out_dir=tmp_path)
    assert result.passed is True
    assert result.metrics["nve_aborted"] == 0.0
    assert "energy_rmse" in result.metrics  # parity still there

    report = result.report
    assert len(report["stability"]["probes"]) == 2
    assert {c["metric"] for c in report["checks"]} == {
        "nve_aborted", "nve_drift_mev_per_atom_ps",
    }
    assert result.report_path is not None and result.report_path.exists()


def test_validation_science_without_probes_matches_plain(tmp_path):
    frames = label_frames(
        [build_geometry(GeometryConfig(builder=CrystalBuilder(
            name="Cu", crystalstructure="fcc", a=3.6, cubic=True)))],
        EmtCalc(),
    )
    cfg = ValidationConfig(calculator=EmtCalc(), thresholds={"energy_rmse": 1.0})
    result = run_validation_science(frames, EmtCalc(), cfg, out_dir=tmp_path)
    assert result.passed is True
    assert "stability" not in result.report
    assert result.metrics["energy_rmse"] == pytest.approx(0.0, abs=1e-10)
