# Tutorial 14 · Surface-Enhanced Raman (SERS)

**What you'll learn:** what makes a SERS spectrum different from an ordinary
Raman spectrum, which parts TrainCraft computes and which you bring from
elsewhere, how to build an electromagnetic enhancement profile, and how to
read the `raman_zz*.dat` files.

**Prerequisites:** [Tutorial 12](12-spectra.md) (Raman from MD) and
[Tutorial 13](13-dielectric-labels.md) (polarizabilities of molecules on
metals).

---

## Three ingredients

A molecule near a metal nanostructure scatters up to 10⁶–10¹⁰ times more
Raman light than the free molecule, and with different relative peak heights.
Three separate effects are responsible:

```mermaid
graph TD
    SERS["SERS spectrum"] --> CH["1 · Chemical enhancement<br/>bonding to the metal changes<br/>how α responds to vibrations"]
    SERS --> SEL["2 · Surface selection rule<br/>the local field points along<br/>the surface normal"]
    SERS --> EM["3 · Electromagnetic enhancement<br/>the plasmon amplifies the<br/>incoming and scattered light"]
    CH --> T1["in the dielectric model<br/>(trained on molecule + metal)"]
    SEL --> T2["raman_zz.dat"]
    EM --> T3["enhancement_file<br/>(from an EM solver)"]
```

| Ingredient | Size | Where it comes from in TrainCraft |
|---|---|---|
| Chemical | 10–10³ | the dielectric model, if trained on the adsorbed system |
| Selection rule | changes *which* peaks appear | `raman_zz.dat` |
| Electromagnetic | 10⁴–10⁸ and more | a profile **you supply** |

TrainCraft does the first two. The third is classical electrodynamics of the
nanostructure and has nothing to do with the molecular dynamics; it enters as
a multiplicative profile.

### 1 · Chemical enhancement

When a molecule binds to a metal, charge can flow between them as the
molecule vibrates. That changes dα/dQ — the quantity Raman intensity is made
of — for some modes much more than for others.

There is nothing to switch on. Train the dielectric model on polarizabilities
of the **molecule + metal** system ([Tutorial 13](13-dielectric-labels.md)),
run Raman on the adsorbed geometry, and the effect is in the result. Comparing
with a run of the free molecule shows it directly.

### 2 · The surface selection rule

A metal surface screens electric fields parallel to it and reinforces the
perpendicular one. Close to the surface, both the driving field and the
radiating dipole are therefore along the normal, and only one component of
the polarizability tensor matters:

```
I_SERS(ν) ∝ pref(ν) · FT⟨ α̇_zz(0) α̇_zz(τ) ⟩ · g(ν)
```

A mode that modulates α_zz is strong; a mode that only modulates in-plane
components is invisible. This is why SERS relative intensities carry
information about how the molecule is oriented on the surface.

`raman_zz.dat` is exactly that quantity without the enhancement `g`. It is
always written when `raman` is requested. The orientationally averaged files
(`raman_vv`, `raman_vh`, `raman_unpolarized`) are the wrong quantity for an
adsorbate with a fixed orientation.

!!! warning "The surface normal must be along z"
    TrainCraft's slab builders already put the normal along z. If you import
    a structure, rotate it first.

### 3 · Electromagnetic enhancement

Light at the laser frequency ν_L drives the plasmon of the nanostructure,
and the local field at the molecule is larger than the incoming one by a
factor `|E_loc/E₀|`. The same happens to the scattered light at ν_L − ν. The
intensity gains both factors, squared:

```
g(ν) = |E_loc(ν_L) / E₀|² · |E_loc(ν_L − ν) / E₀|²
```

For small Raman shifts the two factors are nearly equal, giving the familiar
`|E|⁴` rule. For large shifts they are not — a C–H stretch at 3000 cm⁻¹
scatters at a frequency well away from the laser, where the plasmon may
enhance much less. That frequency dependence is what the profile carries.

---

## Building the enhancement profile

The profile is a two-column text file: Raman shift in cm⁻¹, and `g`.

### A quick estimate: the small sphere

For a metal sphere much smaller than the wavelength, the field at the point
on the surface along the polarization direction is

```
E_loc / E₀ = 1 + 2 (ε − ε_m) / (ε + 2 ε_m)
```

with ε(ω) the metal's dielectric function and ε_m that of the surrounding
medium. It peaks where `Re ε = −2 ε_m`, the dipolar plasmon resonance.

```python title="make_enhancement.py"
import numpy as np

EV_PER_CM1 = 1.239841984e-4

def drude(energy_ev, eps_inf=3.7, plasma_ev=9.17, damping_ev=0.021):
    """Drude dielectric function. Defaults: a rough fit for silver in the
    red and near-infrared. For real work, interpolate tabulated optical
    constants instead (e.g. Johnson & Christy, Phys. Rev. B 6, 4370 (1972))."""
    return eps_inf - plasma_ev**2 / (energy_ev**2 + 1j * damping_ev * energy_ev)

def field_enhancement(energy_ev, eps_medium=1.0):
    """|E_loc/E0|^2 at the pole of a small sphere (quasi-static limit)."""
    eps = drude(energy_ev)
    return np.abs(1.0 + 2.0 * (eps - eps_medium) / (eps + 2.0 * eps_medium)) ** 2

laser_nm = 532.0
nu_laser = 1.0e7 / laser_nm                        # cm^-1
shift = np.linspace(0.0, 4000.0, 401)              # Raman shift, cm^-1

g = (field_enhancement(nu_laser * EV_PER_CM1)
     * field_enhancement((nu_laser - shift) * EV_PER_CM1))

np.savetxt("em_enhancement.dat", np.column_stack([shift, g]),
           header="freq_cm1 enhancement")
```

With these parameters `g` is about 170 at zero shift and 140 at 4000 cm⁻¹
for a 532 nm laser — a single small sphere far from its resonance is a weak
enhancer. Tuning the laser towards the resonance raises it by orders of
magnitude.

### Real substrates

The large SERS factors come from **hot spots**: nanometre gaps between
particles, sharp tips, rough films. No closed formula covers those; compute
the local field with an electrodynamics solver and tabulate it at ν_L and
across ν_L − ν.

| Geometry | Method | Typical tools |
|---|---|---|
| Single sphere, core–shell | Mie theory (exact) | any Mie code |
| Arbitrary particle shape, dimers | boundary elements | MNPBEM |
| Periodic arrays, films, tips | finite-difference time domain | MEEP |
| Sub-nanometre gaps | quantum-corrected or TDDFT models | research codes |

Whatever the tool, the output TrainCraft needs is the same two columns.

!!! note "An empirical profile is fine too"
    If you only want to compare relative peak heights with an experiment,
    a smooth profile fitted to the substrate's measured extinction spectrum
    is a common and defensible choice.

---

## Running it

```toml title="sers.toml (validation part)"
[validation.spectra]
which = ["raman"]
temperature = 300.0
timestep = 0.5
equilibration_steps = 2000
steps = 40000
laser_wavelength = 532.0              # must match the profile
enhancement_file = "em_enhancement.dat"
freq_range = [200.0, 3500.0]

[validation.spectra.calculator]       # trained on molecule + metal
type = "mace"
model_path = "runs/dielectric/model/dielectric.model"
model_type = "DipoleMACE"             # check against your MACE version
```

The MD starts from the first reference frame, so that frame should be the
adsorbed molecule on the slab ([Tutorial 3](03-surfaces.md) builds one).

```mermaid
graph LR
    G["adsorbate on slab<br/>(normal ∥ z)"] --> MD["MD with the<br/>energy/force model"]
    MD --> A["α(t) from the<br/>dielectric model"]
    A --> ZZ["raman_zz.dat"]
    P["em_enhancement.dat"] --> X(("×"))
    ZZ --> X
    X --> OUT["raman_zz_enhanced.dat<br/>= the SERS spectrum"]
```

### The output files

| File | What it is | Use it for |
|---|---|---|
| `raman_zz.dat` | α_zz spectrum, no enhancement | selection rule only; compare with the free molecule |
| **`raman_zz_enhanced.dat`** | `raman_zz` × profile | **the SERS spectrum** of an oriented adsorbate |
| `raman_vv_enhanced.dat`, `raman_vh_enhanced.dat`, `raman_unpolarized_enhanced.dat` | orientational averages × profile | randomly oriented scatterers, e.g. molecules on colloids tumbling in solution |

The `*_enhanced.dat` files exist only when `enhancement_file` is set. Each is
its plain counterpart multiplied, point by point, by the profile interpolated
onto the Raman grid. A profile that is constant across the spectrum changes
nothing but the scale.

### Seeing each effect separately

Three runs isolate the three ingredients:

| Run | Geometry | File to read | Shows |
|---|---|---|---|
| A | free molecule | `raman_unpolarized.dat` | the ordinary Raman spectrum |
| B | molecule on the slab | `raman_zz.dat` | chemical effect + selection rule |
| C | as B, with a profile | `raman_zz_enhanced.dat` | all three |

Peaks that grow from A to B but are present in both point to the chemical
effect; peaks that vanish in B are in-plane modes removed by the selection
rule; the change from B to C is the plasmon's frequency dependence.

---

## What this does not include

- **Hot-spot geometry.** The profile is one number per frequency. A real
  substrate has a distribution of hot spots; the measured spectrum is an
  average dominated by the strongest few.
- **Field gradients.** In a nanometre gap the field varies over the size of
  the molecule, which can make normally forbidden modes appear. The α_zz
  picture assumes a uniform local field.
- **Resonance with electronic transitions.** If the laser is close to a
  molecular or charge-transfer excitation, intensities depend on the
  frequency-dependent polarizability, not the static one.
  [Tutorial 15](15-resonant-polarizability.md) covers that case.
- **Absolute enhancement factors.** Intensities are in arbitrary units;
  compare shapes and ratios.

---

## Summary

| Step | What you do |
|---|---|
| 1 | Label polarizabilities of the molecule + metal system ([Tutorial 13](13-dielectric-labels.md)) |
| 2 | Train the dielectric model ([Tutorial 10](10-training.md)) |
| 3 | Build `em_enhancement.dat` for your substrate and laser |
| 4 | Run `[validation.spectra]` with `which = ["raman"]` and `enhancement_file` |
| 5 | Read `raman_zz_enhanced.dat` |

**Next:** [Tutorial 15](15-resonant-polarizability.md) — what to do when the
laser is close to an electronic resonance.
