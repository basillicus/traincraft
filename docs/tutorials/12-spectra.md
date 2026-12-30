# Tutorial 12 · Vibrational Spectra from MD

**What you'll learn:** how TrainCraft turns one molecular-dynamics trajectory
into a vibrational density of states (VDOS) and IR, Raman and SFG spectra; what
each output file is; how to choose the MD length and timestep; and how to turn
"does my model reproduce the spectrum?" into a number you can threshold.

**Prerequisites:** [Tutorial 1](01-first-dataset.md) (the spine). The first
example below needs nothing else. IR, Raman and SFG additionally need a model
that predicts dipoles and polarizabilities — see
[Tutorial 10](10-training.md#multi-head-dipole-and-polarizability) for the
training side and [Tutorial 13](13-dielectric-labels.md) for the labels.

---

## Quickstart: a phonon spectrum with zero extra dependencies

The VDOS only needs velocities, so any calculator works. This config builds a
copper cell, labels three frames with EMT, and then runs the spectra probe:

```toml title="cu_vdos.toml"
[run]
name = "cu_vdos"
seed = 1

[geometry.builder]
type = "crystal"
name = "Cu"
crystalstructure = "fcc"
a = 3.61
cubic = true
supercell = [2, 2, 2]

[calculator]
type = "emt"

[sampling]
type = "md"
temperature = 300.0
steps = 100
interval = 20
timestep = 2.0

[selection]
budget = 3

[labeling.calculator]
type = "emt"

[validation.calculator]     # the "model under test" that drives the MD
type = "emt"

[validation.spectra]
which = ["vdos"]
temperature = 300.0
timestep = 2.0              # fs — copper phonons are slow, 2 fs is plenty
equilibration_steps = 500
steps = 4000                # 8 ps of NVE production
freq_range = [0.0, 400.0]   # cm^-1 written to disk
broadening = 5.0
```

```bash
traincraft run cu_vdos.toml
```

The result is in `runs/cu_vdos/validation/spectra/`:

```
vdos.dat        # two columns: freq_cm1  intensity
vdos_Cu.dat     # the same, per element
spectra.json    # parameters, peak table, metrics
```

`spectra.json` lists the strongest peaks; for this run they sit between about
130 and 220 cm⁻¹, inside copper's phonon band (which ends near 240 cm⁻¹).

Plot it with a few lines:

```python
import numpy as np
import matplotlib.pyplot as plt

nu, intensity = np.loadtxt("runs/cu_vdos/validation/spectra/vdos.dat", unpack=True)
plt.plot(nu, intensity)
plt.xlabel("wavenumber (cm$^{-1}$)")
plt.ylabel("VDOS (arb. units)")
plt.show()
```

---

## The mental model

Every spectrum here comes from the same recipe: record a quantity along the
trajectory, correlate it with itself at a later time, and Fourier-transform
that correlation function.

```mermaid
graph LR
    MD["NVE trajectory<br/>(model under test)"] --> S["time series<br/>v(t), μ(t), α(t)"]
    S --> D["time derivative<br/>μ̇(t), α̇(t)"]
    D --> C["correlation function<br/>C(τ) = ⟨x(0)·x(τ)⟩"]
    C --> W["window + Fourier transform"]
    W --> P["physical prefactor<br/>(Bose, laser, QCF)"]
    P --> OUT["spectrum I(ν)"]
```

A mode that oscillates at frequency ν makes the correlation function oscillate
at ν, which becomes a peak at ν after the transform. Its *width* comes from how
fast the oscillation loses memory (lifetime, anharmonicity, the environment) —
information a harmonic frequency calculation does not have.

| Spectrum | Time series | Correlation function | What it shows |
|---|---|---|---|
| VDOS | velocities **v** (mass-weighted) | ⟨**v**(0)·**v**(τ)⟩ | every vibration, no selection rules |
| IR | cell dipole **μ** | ⟨**μ̇**(0)·**μ̇**(τ)⟩ | modes that change the dipole |
| Raman | cell polarizability **α** (3×3) | ⟨α̇(0):α̇(τ)⟩ | modes that change the polarizability |
| SFG | **α** and **μ** | ⟨α̇ᵢⱼ(τ) μ̇ₖ(0)⟩ | modes at an interface (needs broken inversion symmetry) |

Two models are involved, and they may be different files:

```mermaid
graph TD
    A["model under test<br/>energy + forces"] -->|drives| MD["MD trajectory"]
    B["dielectric model<br/>dipole + polarizability"] -->|evaluated on each frame| MD
    MD --> V["VDOS"]
    MD --> I["IR / Raman / SFG"]
```

The model under test moves the atoms. The dielectric model (set in
`[validation.spectra.calculator]`) only *looks* at each frame and reports μ and
α. If you leave that section out, the model under test is asked for both.

---

## The full section

```toml
[validation.spectra]
which = ["vdos", "ir", "raman", "sfg"]
temperature = 300.0
timestep = 0.5                  # fs
equilibration_steps = 2000      # Langevin, discarded
steps = 20000                   # NVE production
sample_every = 1                # record every Nth step
laser_wavelength = 532.0        # nm — Raman prefactor
sfg_component = "xxz"           # which χ(2) element
qcf = "harmonic"                # quantum correction
freq_range = [0.0, 4000.0]      # cm^-1 written and compared
broadening = 10.0               # cm^-1, for the similarity metric only

[validation.spectra.calculator] # the dielectric model
type = "mace"
model_path = "runs/dielectric/model/dielectric.model"
model_type = "DipoleMACE"       # check the class name against your MACE version
```

Every field is described in the
[config reference](../reference/config.md#validationspectra).

### What gets written

| File | Content |
|---|---|
| `vdos.dat`, `vdos_<El>.dat` | total and per-element density of states |
| `ir.dat` | IR absorption lineshape |
| `raman_iso.dat`, `raman_aniso.dat` | isotropic and anisotropic Raman invariants |
| `raman_vv.dat`, `raman_vh.dat` | polarized and depolarized Raman (isotropic sample) |
| `raman_unpolarized.dat` | VV + VH |
| `raman_depolarization.dat` | VH / VV at each frequency |
| `raman_zz.dat` | lab-frame α_zz spectrum (oriented samples, [SERS](14-sers.md)) |
| `sfg_im.dat`, `sfg_re.dat`, `sfg_abs2.dat` | Im χ⁽²⁾, Re χ⁽²⁾, \|χ⁽²⁾\|² |
| `spectra.json` | settings, the ten strongest peaks per spectrum, metrics |

All intensities are in arbitrary units: the frequency and temperature
dependence is physical, the overall scale is not. Compare shapes and relative
peak heights, not absolute numbers.

---

## Choosing the MD parameters

Three numbers decide what the spectrum can show.

**Timestep sets the highest frequency.** A signal sampled every Δt can only
represent frequencies up to the Nyquist limit, `1/(2·Δt)`. Δt here is the
*sampling* interval, `timestep × sample_every`.

| Sampling interval | Nyquist limit | Good for |
|---|---|---|
| 0.5 fs | 33 400 cm⁻¹ | anything with hydrogen |
| 1 fs | 16 700 cm⁻¹ | most systems |
| 2 fs | 8 300 cm⁻¹ | heavy atoms, no X–H stretch |
| 4 fs | 4 200 cm⁻¹ | too close to O–H stretches (3 700 cm⁻¹) |

The timestep must also keep the MD itself stable — for hydrogen-containing
systems that means 0.5 fs regardless of Nyquist.

**Trajectory length sets the resolution.** The correlation function is kept
out to half the trajectory, so two peaks closer than roughly

```
Δν ≈ 1 / (c · steps · timestep / 2)
```

cannot be separated. 20 000 steps of 0.5 fs give a 5 ps window and about
7 cm⁻¹; the Cu example above (4000 × 2 fs) gives about 8 cm⁻¹.

**Length also sets the noise.** One trajectory of a small cell is a single
sample of a thermal ensemble. If peak heights change between two runs with
different `[run] seed`, the trajectory is too short — lengthen it before
tuning anything else.

```mermaid
graph LR
    Q1{"Fastest mode<br/>you care about?"} -->|"X–H stretch"| A1["timestep 0.5 fs"]
    Q1 -->|"heavy atoms only"| A2["timestep 1–2 fs"]
    A1 --> Q2{"Narrowest feature<br/>to resolve?"}
    A2 --> Q2
    Q2 -->|"~10 cm⁻¹"| B1["≥ 5 ps production"]
    Q2 -->|"~2 cm⁻¹"| B2["≥ 20 ps production"]
```

---

## Reading the Raman files

The polarizability tensor is split into its isotropic part
`a = Tr(α)/3` and the traceless remainder `β`. For a sample with no preferred
orientation (liquid, gas, powder) the two measurable spectra are

```
I_VV ∝ pref · ( S_iso + 2/15 · S_aniso )      incident ∥ detected polarization
I_VH ∝ pref · ( 1/10 · S_aniso )              incident ⊥ detected polarization
pref = (ν_L − ν)⁴ / ν · 1 / (1 − e^(−hcν/kT))
```

where `S_iso` and `S_aniso` are the spectra of `ȧ` and `β̇`, and ν_L is the
laser wavenumber from `laser_wavelength`.

The **depolarization ratio** VH/VV tells you the symmetry of a mode: close to
0 for a totally symmetric (breathing) mode, exactly 3/4 for a
non-totally-symmetric one.

!!! warning "VV and VH assume an isotropic sample"
    The 2/15 and 1/10 weights come from averaging over all orientations. For a
    slab, a monolayer or anything else with a fixed orientation, that average
    does not apply — use `raman_zz.dat` (the α_zz component with no averaging)
    and keep the direction you care about along z.

---

## Reading the SFG files

Sum-frequency generation only gives a signal where inversion symmetry is
broken, which makes it a probe of interfaces. Build the slab with its normal
along z and choose the tensor element:

| `sfg_component` | Polarization combination | Pairs |
|---|---|---|
| `"xxz"` (default) | ssp | α_xx with μ_z |
| `"xzx"` | sps | α_xz with μ_x |
| `"zzz"` | part of ppp | α_zz with μ_z |

`sfg_im.dat` is the absorptive lineshape: a peak at each resonance, whose
**sign** tells you which way the oscillating dipole points along z on average.
Compare this file with a phase-resolved (heterodyne) measurement.
`sfg_abs2.dat` is what a conventional intensity measurement sees.

!!! note "A slab has two surfaces"
    A symmetric slab in vacuum has two opposite interfaces whose signals
    cancel. Either make the two sides different, or record μ and α for one
    half of the slab only and feed those series to the Python API below.

---

## Quantum corrections (`qcf`)

Classical MD puts the same energy in every mode; a quantum system does not.
The correction factor rescales intensities with frequency, never positions.

| `qcf` | Use it when |
|---|---|
| `harmonic` (default) | almost always — the standard for IR and Raman |
| `standard`, `schofield` | you are matching a reference that used that convention |
| `none` | you want the raw classical lineshape |

Peak *positions* are still classical: an O–H stretch from classical MD sits
somewhat too high compared to experiment, because nuclear quantum effects are
missing from the dynamics itself. No `qcf` setting fixes that.

---

## Turning a spectrum into a pass/fail number

Give a reference spectrum (experiment, or MD with the reference method) and
each one adds a metric to `quality_report.json`:

```toml
[validation.spectra.reference]
ir = "experiment_ir.dat"        # two columns: freq_cm1  intensity
raman = "harmonic_raman.dat"

[validation.spectra]
reference_sticks = ["raman"]    # this file is a list of lines, not a curve

[validation]
thresholds = { ir_spectral_error = 0.15, raman_spectral_error = 0.25 }
```

Both spectra are put on a common grid over `freq_range`, broadened with a
Gaussian of width `broadening`, and compared:

```
<name>_spectral_error = 1 − cosine similarity      0 = identical shape
```

Two details matter:

- A **sampled curve** (the default) is interpolated, so its grid may be uneven
  or coarser than yours. A **stick spectrum** — a list of frequencies and
  intensities, such as the output of a harmonic calculation — must be named in
  `reference_sticks`; otherwise it would be interpolated as if it were a curve.
- Set `freq_range` to the region you actually trust. For Raman, start above
  the low-frequency wing (for example `[200, 4000]`): the prefactor grows
  steeply towards zero frequency and that wing can dominate the score.

The reference that Raman is compared against is `raman_unpolarized.dat`; for
SFG it is `sfg_im.dat`.

---

## Using the library directly

Everything above is a thin wrapper around pure-numpy functions in
`traincraft.validation.spectra`. They take arrays and a timestep, so you can
feed them a trajectory from any source:

```python
import numpy as np
from traincraft.validation.spectra import (
    C_CM_PER_FS, find_peaks, ir_spectrum, raman_spectra,
)

dt = 0.5                                    # fs between samples
t = np.arange(40_000) * dt
omega = 2 * np.pi * C_CM_PER_FS             # rad/fs per cm^-1

# a toy dipole with two modes; replace with your (n_steps, 3) series
dipole = np.zeros((len(t), 3))
dipole[:, 2] = np.cos(omega * 1600.0 * t) + 0.3 * np.cos(omega * 3400.0 * t)

nu, ir = ir_spectrum(dipole, dt, temperature=300.0)
print(find_peaks(nu, ir)[:2])               # peaks at ~1600 and ~3400 cm^-1

# Raman takes an (n_steps, 3, 3) polarizability series
# out = raman_spectra(alpha, dt, temperature=300.0, laser_wavelength=532.0)
# out["freq"], out["vv"], out["vh"], out["zz"], out["depolarization"]
```

Set `save_series = true` in `[validation.spectra]` to keep the raw series as
`spectra/series.npz` and re-analyse them without re-running the MD.

---

## Troubleshooting

!!! failure "The property calculator produced no dipole / polarizability"
    The model set in `[validation.spectra.calculator]` (or the model under
    test) has no dielectric head. Train one
    ([Tutorial 10](10-training.md#multi-head-dipole-and-polarizability)) or
    drop `ir`, `raman` and `sfg` from `which`.

!!! failure "`spectra_md_aborted = 1` and no `.dat` files"
    The MD exploded. That is a result about the model, not a crash: run the
    [NVE stability probe](../how-to/validation-science.md#nve-stability-probe)
    and fix the potential before looking at spectra.

!!! failure "Peaks are broad, noisy or change between runs"
    The trajectory is too short. Increase `steps`; averaging several seeds
    with the Python API is the next step.

!!! failure "The IR spectrum sits on a noisy, flat background"
    The dipole of a periodic cell is only defined up to a jump: it changes
    abruptly when a charged atom crosses the cell boundary, and each jump adds
    broadband noise. Plot the dipole series (`save_series = true`) to check,
    and use a dielectric model that predicts a continuous dipole.

---

## Summary

| You want | Set |
|---|---|
| Phonons / all vibrations | `which = ["vdos"]` — any model |
| IR | `"ir"` + a model with a dipole head |
| Raman of a liquid or powder | `"raman"` → `raman_vv`, `raman_vh` |
| Raman of an oriented layer | `"raman"` → `raman_zz` |
| Interface spectrum | `"sfg"` + `sfg_component` |
| A convergence number | `[validation.spectra.reference]` + a threshold |

**Next:** [Tutorial 13](13-dielectric-labels.md) shows how to compute the
dipole and polarizability labels the dielectric model is trained on.
