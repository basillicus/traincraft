"""MD probes for validation: NVE stability and property time series for spectra.

``run_probe_md`` drives short MLIP MD the way spectroscopy needs it: Langevin
(NVT) equilibration to the target temperature, then **NVE (Velocity-Verlet)
production** — a thermostat would distort the very dynamics (line widths,
energy drift) the probe is measuring. Along production it records energies,
temperature, velocities, and optionally dipole/polarizability evaluated by a
separate property calculator (the dielectric model need not be the model
driving the MD).

An exploding trajectory is detected by a force/energy guard and aborts the
production loop cleanly — a model that cannot survive dynamics is exactly the
result (``nve_completed = 0``), not an exception.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass

import numpy as np
from ase import units
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary
from ase.md.verlet import VelocityVerlet

logger = logging.getLogger(__name__)

#: Guard limits: a healthy MLIP trajectory stays far below these.
MAX_FORCE_EV_A = 50.0


@dataclass
class ProbeSeries:
    """Time series recorded along one NVE production run.

    ``dt_fs`` is the *sampling* interval (timestep x sample_every); velocities
    are in Å/fs. ``dipole``/``polarizability`` are None unless captured.
    """

    dt_fs: float
    time_fs: np.ndarray
    energy: np.ndarray  # total (potential + kinetic), eV
    temperature: np.ndarray  # K
    velocities: np.ndarray  # (n_samples, n_atoms, 3), Å/fs
    masses: np.ndarray
    symbols: list[str]
    dipole: np.ndarray | None = None  # (n_samples, 3)
    polarizability: np.ndarray | None = None  # (n_samples, 3, 3)
    completed: bool = True
    aborted_at: int | None = None  # production step where the guard fired

    @property
    def n_atoms(self) -> int:
        return len(self.masses)


def _capture_properties(atoms, prop_calc, capture: tuple[str, ...]) -> dict:
    """Evaluate dipole/polarizability on the current positions.

    Follows the calculator read contracts established in labeling: dipole via
    ``atoms.get_dipole_moment()``, polarizability via
    ``calc.results["polarizability"]`` (no ASE getter exists). A requested
    property the calculator cannot produce is a hard error — a gap in the
    time series would silently corrupt every spectrum built from it.
    """
    snap = atoms.copy()
    snap.calc = prop_calc
    out: dict = {}
    if "dipole" in capture:
        try:
            out["dipole"] = np.asarray(snap.get_dipole_moment(), dtype=float)
        except Exception as exc:
            raise ValueError(
                f"the property calculator produced no dipole ({exc}); spectra "
                "needing the dipole (ir, sfg) require a dipole-capable model"
            ) from exc
    if "polarizability" in capture:
        if "dipole" not in capture:  # trigger a calculation without the getter
            try:
                snap.get_potential_energy()
            except Exception:
                pass
        pol = getattr(snap.calc, "results", {}).get("polarizability")
        if pol is None:
            raise ValueError(
                "the property calculator exposed no results['polarizability']; "
                "spectra needing it (raman, sfg) require a polarizability-capable "
                "model (e.g. a trained AtomicDielectricMACE)"
            )
        out["polarizability"] = np.asarray(pol, dtype=float).reshape(3, 3)
    return out


def run_probe_md(atoms, calc, *, temperature: float, timestep: float,
                 equilibration_steps: int, steps: int, sample_every: int = 1,
                 prop_calc=None, capture: tuple[str, ...] = (),
                 seed: int | None = None) -> ProbeSeries:
    """NVT-equilibrate then NVE-run ``atoms`` under ``calc``; sample the series.

    ``timestep`` in fs. ``prop_calc``/``capture`` request dipole and/or
    polarizability evaluation each sample (see ``_capture_properties``).
    """
    atoms = atoms.copy()
    atoms.calc = calc
    rng = np.random.default_rng(seed)
    MaxwellBoltzmannDistribution(atoms, temperature_K=temperature, rng=rng)
    Stationary(atoms)  # no center-of-mass drift polluting the velocity ACF

    if equilibration_steps > 0:
        nvt = Langevin(atoms, timestep=timestep * units.fs,
                       temperature_K=temperature, friction=0.02, rng=rng)
        nvt.run(equilibration_steps)

    nve = VelocityVerlet(atoms, timestep=timestep * units.fs)
    time_fs: list[float] = []
    energy: list[float] = []
    temp: list[float] = []
    velocities: list[np.ndarray] = []
    props: dict[str, list] = {key: [] for key in capture}
    completed, aborted_at = True, None

    step = 0
    while True:
        e_pot = atoms.get_potential_energy()
        f_max = float(np.abs(atoms.get_forces()).max())
        if not np.isfinite(e_pot) or f_max > MAX_FORCE_EV_A:
            logger.warning(
                "NVE probe aborted at step %d (max |F| = %.1f eV/Å)", step, f_max
            )
            completed, aborted_at = False, step
            break
        time_fs.append(step * timestep)
        energy.append(float(e_pot + atoms.get_kinetic_energy()))
        temp.append(float(atoms.get_temperature()))
        velocities.append(atoms.get_velocities() * units.fs)  # -> Å/fs
        if prop_calc is not None and capture:
            for key, value in _capture_properties(atoms, prop_calc, capture).items():
                props[key].append(value)
        step += sample_every
        if step > steps:
            break
        nve.run(sample_every)

    return ProbeSeries(
        dt_fs=timestep * sample_every,
        time_fs=np.asarray(time_fs),
        energy=np.asarray(energy),
        temperature=np.asarray(temp),
        velocities=np.asarray(velocities),
        masses=atoms.get_masses().copy(),
        symbols=atoms.get_chemical_symbols(),
        dipole=np.asarray(props["dipole"]) if props.get("dipole") else None,
        polarizability=(
            np.asarray(props["polarizability"])
            if props.get("polarizability") else None
        ),
        completed=completed,
        aborted_at=aborted_at,
    )


def stability_metrics(series: ProbeSeries) -> dict:
    """Flat NVE-conservation metrics for the quality report.

    ``nve_drift_mev_per_atom_ps`` is the |slope| of a linear fit to the total
    energy (the standard NVE health number); the std is of the detrended
    residuals (fluctuation, not drift). All thresholdable via ``value <= limit``
    — hence ``nve_aborted`` (0 = survived) rather than a "completed" flag.
    """
    metrics = {
        "nve_aborted": 0.0 if series.completed else 1.0,
        "nve_temp_mean": float(series.temperature.mean()) if len(series.temperature) else 0.0,
    }
    if len(series.energy) >= 2:
        e_mev = series.energy / series.n_atoms * 1000.0
        t_ps = series.time_fs / 1000.0
        slope, intercept = np.polyfit(t_ps, e_mev, 1)
        metrics["nve_drift_mev_per_atom_ps"] = float(abs(slope))
        metrics["nve_energy_std_mev_per_atom"] = float(
            np.std(e_mev - (slope * t_ps + intercept))
        )
    return metrics
