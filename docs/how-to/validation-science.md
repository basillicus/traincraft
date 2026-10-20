# Validation Science: NVE Probe, Spectra, Learning Curves

Parity metrics (RMSE/MAE against reference labels) tell you the model
interpolates; they don't tell you it will **survive dynamics** or **reproduce
observables**. Three tools close that gap, and all of them write into the same
`validation/quality_report.json`, so their numbers threshold exactly like
parity metrics — including as convergence criteria for the future
active-learning loop.

## NVE stability probe

Add a `[validation.stability]` section and the `validate` stage runs short MD
with the model under test: Langevin equilibration to `temperature`, then
**NVE (Velocity-Verlet) production** — no thermostat to hide a broken
potential-energy surface.

```toml
[validation.stability]
steps = 2000                # NVE production steps
timestep = 1.0              # fs
temperature = 300.0
equilibration_steps = 500
n_structures = 1            # probe the first N reference frames; worst case reported

[validation]
thresholds = { nve_aborted = 0.0, nve_drift_mev_per_atom_ps = 1.0 }
```

Metrics folded into the report (thresholdable, `value <= limit`):

| Metric | Meaning |
|---|---|
| `nve_aborted` | `1.0` if any probe trajectory exploded (force/energy guard) — threshold at `0.0` |
| `nve_drift_mev_per_atom_ps` | \|slope\| of total energy vs time — the standard NVE health number |
| `nve_energy_std_mev_per_atom` | detrended energy fluctuation |
| `nve_temp_mean` | mean production temperature (K) |

An exploding trajectory is a **result** (`nve_aborted = 1`), not a crash: the
run completes and the report shows why the model failed.

## Spectra from MLIP-driven MD (VDOS, IR, Raman, SFG)

A `[validation.spectra]` section reconstructs vibrational spectra from one
production trajectory via time-correlation functions: velocities → VDOS,
dipole → IR, polarizability → Raman (VV/VH/depolarization), and the
dipole–polarizability cross-correlation → the resonant SFG response.

```toml
[validation.spectra]
which = ["vdos", "ir", "raman"]      # any of vdos | ir | raman | sfg
temperature = 300.0
timestep = 0.5                       # fs — resolve the fastest mode (H stretches!)
equilibration_steps = 2000
steps = 20000                        # production; longer = sharper lines
laser_wavelength = 532.0             # nm, Raman prefactor
qcf = "harmonic"                     # quantum correction: harmonic|standard|schofield|none

# the dielectric model evaluating dipole/polarizability along the trajectory
[validation.spectra.calculator]
type = "mace"
model_path = "runs/dielectric/model/mace_model.model"
model_type = "DipoleMACE"            # MACE calculator class for dielectric models

# optional: reference spectra -> <name>_spectral_error metrics
[validation.spectra.reference]
ir = "experiment_ir.dat"             # two columns: freq_cm1  intensity
raman = "dft_raman.dat"
```

What lands in `runs/<name>/validation/spectra/`: one two-column `.dat` per
spectrum (`vdos.dat` + per-element `vdos_<El>.dat`, `ir.dat`, `raman_vv.dat`,
`raman_vh.dat`, `raman_unpolarized.dat`, `raman_depolarization.dat`,
`raman_iso.dat`, `raman_aniso.dat`, `sfg_re.dat`, `sfg_im.dat`,
`sfg_abs2.dat`), plus `spectra.json` (parameters, peak tables, metrics). Set
`save_series = true` to also keep the raw time series (`series.npz`).

Practical guidance:

- **Which model computes what.** The model under test drives the MD (energy/
  forces). Dipole/polarizability come from `[validation.spectra.calculator]` —
  typically a separately trained dielectric MACE (`AtomicDipolesMACE` /
  `AtomicDielectricMACE` heads, loaded with `model_type`). If omitted, the
  model under test is asked for those properties directly (works only for
  models with dielectric heads). VDOS needs neither.
- **MD length sets resolution.** The frequency resolution is roughly
  `1 / (correlation window)`: 20 000 steps × 0.5 fs → 10 ps → ~3 cm⁻¹ grid
  before broadening. Aim for at least ~10× the period of your slowest mode.
- **Timestep sets the ceiling.** The Nyquist limit is `1/(2·dt)`: 0.5 fs
  covers ~33 000 cm⁻¹ — fine; 4 fs caps at ~4 200 cm⁻¹ — too close to O–H
  stretches for comfort.
- **`qcf`** applies a quantum correction on top of the derivative-ACF spectra
  (which already correspond to the *harmonic* correction, hence
  `harmonic` = default and a no-op). Change it only if you know which
  convention your reference uses.
- **SFG** is surface-specific: pick the χ⁽²⁾ component with `sfg_component`
  (default `"xxz"` = the ssp geometry with the surface normal along z) and
  keep your slab's normal along z. The sign of `sfg_im.dat` carries the net
  orientation of each mode.
- **References** are compared after Gaussian broadening (`broadening`, cm⁻¹)
  and normalization on a common grid over `freq_range`; each contributes
  `<name>_spectral_error = 1 − cosine similarity` (0 = same shape) — this is
  the "spectral error" convergence criterion. Stick spectra (e.g. harmonic
  DFT output) work as references: both sides go through the same broadening.

Slurm note: the spectra MD runs *inside* the `validate` job
(`traincraft-mlip.sif`, 1 GPU by default) — size `stages.validate.time`
accordingly.

## SERS (surface-enhanced Raman): what is and isn't computable

SERS enhancement has two parts, and it's important to be honest about which
one an MD/TCF tool can give you:

- **Chemical enhancement** (adsorption-induced changes of the polarizability)
  is captured *implicitly*: train the dielectric model on DFT
  dipoles/polarizabilities of the **molecule + metal cluster/slab** system,
  then run `raman` spectra of the adsorbed geometry. The difference to the
  gas-phase spectrum *is* the chemical enhancement.
- **Electromagnetic enhancement** (the plasmonic 10⁴–10⁸ factor) is classical
  electrodynamics of the nanostructure (Mie/BEM/FDTD) — TrainCraft does not
  compute it. If you have an enhancement profile from such a tool (or an
  empirical one), point `enhancement_file` at a two-column
  `freq_cm1 enhancement` file: it is interpolated onto the Raman grid and
  multiplied onto the VV/VH/unpolarized spectra, written as
  `raman_*_enhanced.dat`.

```toml
[validation.spectra]
which = ["raman"]
enhancement_file = "em_enhancement.dat"   # from your EM solver, or empirical
```

## Learning curve: error vs training-set size

How data-efficient is your setup — and is more data still buying accuracy?

```bash
pixi run -e mace traincraft learning-curve my_run.toml --fractions 0.125,0.25,0.5,1.0
```

The command retrains the `[training]` model on **nested** random subsets of
the training frames (smaller ⊂ larger — one shuffle, seeded by `[run].seed`)
and validates every point against **one fixed holdout** (split off once with
the trainer's `valid_fraction`; never trained on at any fraction). Each point
validates its own trained model. Results:
`runs/<name>/validation/learning_curve.json` with
`points: [{fraction, n_train, metrics{...}}, ...]`, plus per-point model dirs
under `validation/learning_curve/`.

It retrains once per fraction — run it where training runs (a GPU allocation);
it is a diagnostic command, not a pipeline stage, so it never touches the
stage cache. A curve still steep at 100% of your data says "label more"; a
flat one says the model, not the data, is the limit.
