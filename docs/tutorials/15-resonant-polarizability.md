# Tutorial 15 · Resonant Raman & SERS with a Learned Polarizability

**What you'll learn:** when the static polarizability is not enough, why
time-dependent DFT (TDDFT) along a trajectory is unaffordable, how a machine
learning model replaces it, and how to run that workflow with the pieces
TrainCraft already has.

**Prerequisites:** [Tutorial 13](13-dielectric-labels.md) (static labels) and
[Tutorial 14](14-sers.md) (SERS).

---

## When the static polarizability is not enough

The polarizability depends on the frequency of the light. Far from any
electronic excitation it is nearly constant, and the static value (ω = 0)
used in Tutorials 12–14 is a good stand-in. Close to an excitation it grows
sharply and becomes complex:

```mermaid
graph LR
    subgraph far ["Laser far below any excitation"]
        direction TB
        F1["α(ω_L) ≈ α(0)"] --> F2["static labels are fine<br/>(Tutorials 13–14)"]
    end
    subgraph near ["Laser approaching an excitation"]
        direction TB
        N1["α(ω_L) grows, mode-selectively"] --> N2["label α at the laser<br/>frequency (this tutorial)"]
    end
    subgraph on ["Laser on the excitation"]
        direction TB
        O1["α(ω_L) is complex and<br/>dominated by one state"] --> O2["beyond this approach<br/>(see Limits)"]
    end
```

For SERS this matters more often than for ordinary Raman: binding to a metal
creates **charge-transfer excitations** between molecule and metal that can
lie in the visible, right where the laser is. Modes that couple to such a
state are enhanced selectively — the resonant part of the chemical
enhancement.

A quick test: compute α for one geometry at ω = 0 and at your laser
frequency. If they differ by a few percent, stay with static labels. If they
differ by tens of percent or more, read on.

---

## Why brute force does not work

A converged spectrum needs α at every sampled MD step. The numbers below are
rough orders of magnitude, not benchmarks:

| | Frames | Cost per frame | Total |
|---|---|---|---|
| TDDFT along the trajectory | 40 000 (20 ps at 0.5 fs) | one frequency-dependent response calculation | weeks to months of cluster time for a molecule on a metal cluster |
| Learned α(ω_L) | 500–3000 labels, then 40 000 model evaluations | the same per label; ~milliseconds per evaluation | set by the labels: 10–100 × less |

The physics that makes this work: at a fixed laser frequency, α(ω_L) is a
smooth function of the atomic positions, just like the static polarizability
or the energy. Anything smooth in the positions can be learned from a few
hundred to a few thousand examples.

---

## The approach

**Nothing new has to be learned by the software.** A frequency-dependent
polarizability at one fixed frequency is a 3×3 tensor per frame — exactly
what the `polarizability` head already trains on. Only the *labels* change.

```mermaid
graph TD
    A["MD frames of the<br/>adsorbed system"] --> B["select a few hundred<br/>diverse frames"]
    B --> C["TDDFT: α(ω_L) per frame<br/>(external code)"]
    C --> D["attach as the<br/>polarizability label"]
    D --> E["train a dielectric model<br/>= α(ω_L; positions)"]
    E --> F["long MD with the<br/>energy/force model"]
    F --> G["evaluate the learned α(ω_L)<br/>on every frame"]
    G --> H["Raman / SERS spectrum<br/>at that laser wavelength"]
    E -.->|"learning curve says<br/>not converged"| B
```

Step by step:

**1 · Choose the laser frequency and keep it fixed.** The model is valid for
that one frequency. A second laser line is a second set of labels and a
second model.

**2 · Select frames.** Take them from MD of the adsorbed system at the target
temperature and let the [selection funnel](08-selection-funnel.md) pick a
diverse few hundred.

**3 · Label with a frequency-dependent response calculation** at ω_L, using a
finite excited-state lifetime (damping) so the result stays finite near
resonance. TrainCraft does not drive these calculations; run them with the
code you have and collect one tensor per frame. See
[what to compute the labels with](#what-to-compute-the-labels-with).

**4 · Attach and train** exactly as in
[Tutorial 13](13-dielectric-labels.md#attaching-labels-computed-elsewhere):

```python
import numpy as np
from traincraft import read_frames, write_frames

frames = read_frames("runs/sers_run/dataset.extxyz")

# alphas_at_laser[i]: real part of α(ω_L) for frame i, shape (3, 3), Å^3
for frame, alpha in zip(frames, alphas_at_laser):
    frame.properties["polarizability"] = np.asarray(alpha)

write_frames("runs/sers_run/dataset.extxyz", frames)
```

```toml
[training]
type  = "mace"
name  = "alpha_532nm"            # name the model after its laser line
heads = ["polarizability"]
```

**5 · Run the spectrum** with that model and the *same* laser wavelength:

```toml
[validation.spectra]
which = ["raman"]
laser_wavelength = 532.0          # the frequency the labels were computed at
enhancement_file = "em_enhancement.dat"

[validation.spectra.calculator]
type = "mace"
model_path = "runs/sers_run/model/alpha_532nm.model"
model_type = "DipoleMACE"         # check against your MACE version
```

**6 · Check convergence** with a
[learning curve](../how-to/validation-science.md#learning-curve-error-vs-training-set-size).
If the polarizability error is still falling, label more frames.

---

## Making the labels cheaper

Three ideas reduce the TDDFT bill further. They combine.

### Δ-learning

Label *all* frames with the cheap static polarizability and only a subset
with TDDFT. Train one model on the static values and a second on the
difference:

```
α(ω_L) = α_static + Δ          Δ = α_TDDFT(ω_L) − α_static
```

The difference is smaller and smoother than α itself, so it needs fewer
expensive labels.

```python
# both models trained as above; combine their predictions per frame
alpha_laser = alpha_static_model + delta_model
```

TrainCraft's spectra stage takes a single dielectric model. With two
models, run the MD yourself, keep the frames, evaluate both models on each
frame, and pass the summed series to
`traincraft.validation.spectra.raman_spectra`
([Tutorial 12](12-spectra.md#using-the-library-directly)).

### Approximate excited-state methods for the labels

Full TDDFT is not the only way to get a frequency-dependent response:

| Method | Relative cost (order of magnitude) | Notes |
|---|---|---|
| Linear-response TDDFT with damping | 1 | the reference |
| Simplified TDDFT (sTDA / sTD-DFT) | ~10⁻² | approximate integrals; good for large molecules |
| Tight-binding TDDFT | ~10⁻³ | semi-empirical; check against TDDFT for your system |
| Real-time TDDFT | one propagation gives **all** frequencies | efficient if you want several laser lines |

Whichever you pick, validate it against full TDDFT on a handful of frames
before labeling the whole set.

### Active learning

Label a first batch, train, then spend the next labels where the model is
least certain. The spectral-error metric of
[Tutorial 12](12-spectra.md#turning-a-spectrum-into-a-passfail-number) is the
natural stopping criterion: stop when the spectrum no longer changes.

---

## What to compute the labels with

Look for a **frequency-dependent (dynamic) polarizability with finite
lifetime (damping)** in your code — often named "damped response" or
"complex polarization propagator". The requirements are:

- it can be evaluated at one chosen frequency without solving for hundreds
  of excited states,
- it accepts a damping parameter (typically 0.1 eV for molecule–metal
  systems),
- it runs on a finite cluster model (molecule + Ag₂₀ / Au₂₀), since the
  periodic-metal problem of [Tutorial 13](13-dielectric-labels.md#molecules-on-metals)
  applies here too.

Molecular quantum-chemistry packages provide this; it is the standard route
in the SERS simulation literature (reviewed in Jensen, Aikens & Schatz,
*Chem. Soc. Rev.* **37**, 1061 (2008)). The static-polarizability inputs of
Tutorial 13 do **not** carry over: FHI-aims `DFPT`, QE `ph.x` and VASP
`LEPSILON` as shown there are zero-frequency calculations.

---

## Limits

- **One model per laser line.** The frequency is baked into the labels.
- **Real part only.** With damping, α(ω_L) is complex. TrainCraft's Raman
  functions take a real tensor. Below resonance the imaginary part is small
  and the real part is a good description; on resonance it is not.
- **The method itself assumes "near", not "on", resonance.** Computing Raman
  from how α(ω_L) changes with geometry is the *Placzek* (short-time)
  approximation. Exactly on an electronic resonance the excited-state
  dynamics matter and a different theory is needed.
- **Cluster models.** Charge-transfer excitation energies between a molecule
  and a small metal cluster depend on the cluster size and strongly on the
  functional; semi-local functionals place them too low. Range-separated
  hybrids are the usual remedy.
- **The electromagnetic part is unchanged.** The plasmon enhancement still
  comes from the profile of [Tutorial 14](14-sers.md#building-the-enhancement-profile).

---

## Further reading

Learned polarizabilities for Raman spectra — the approach this tutorial
applies to the frequency-dependent case:

- N. Raimbault, A. Grisafi, M. Ceriotti, M. Rossi, "Using Gaussian process
  regression to simulate the vibrational Raman spectra of molecular
  crystals", *New J. Phys.* **21**, 105001 (2019).
- G. M. Sommers, M. F. Calegari Andrade, L. Zhang, H. Wang, R. Car, "Raman
  spectrum and polarizability of liquid water from deep neural networks",
  *Phys. Chem. Chem. Phys.* **22**, 10592 (2020).

Electronic-structure methods for SERS:

- L. Jensen, C. M. Aikens, G. C. Schatz, "Electronic structure methods for
  studying surface-enhanced Raman scattering", *Chem. Soc. Rev.* **37**, 1061
  (2008).

---

## Summary

| Question | Answer |
|---|---|
| Do I need this? | Only if α at the laser frequency differs clearly from the static α |
| What does the model learn? | α(ω_L) as a function of the atomic positions, at one fixed ω_L |
| What changes in TrainCraft? | Nothing — the labels are different, the workflow is the same |
| What do I run outside TrainCraft? | The frequency-dependent response calculations |
| Where does it stop working? | Exactly on resonance, and for more than one laser line per model |
