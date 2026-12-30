# Tutorial 13 · Dipole & Polarizability Labels

**What you'll learn:** how to compute the dipole **μ** and polarizability **α**
that a dielectric model is trained on — for molecules, insulating solids and
polymers, molecules on metal clusters, and metal slabs — with starting inputs
for **FHI-aims, Quantum ESPRESSO, CP2K and VASP**, and how to attach the
results to a TrainCraft dataset.

**Prerequisites:** [Tutorial 10](10-training.md) (training, and the
dipole/polarizability heads) and [Tutorial 12](12-spectra.md) (what the labels
are used for).

!!! warning "Treat the inputs on this page as starting templates"
    The electronic-structure inputs below show the keywords that matter for
    each method. They were written from each code's documented keywords and
    were **not executed** while writing this tutorial. Check them against the
    manual of the version you run, and converge cutoffs, k-points and basis
    sets for your own system before labeling a dataset.

---

## What you are computing

An electric field **E** distorts the electron cloud and changes the dipole:

```
μ(E) = μ₀ + α · E + …            α_ij = ∂μ_i / ∂E_j
```

- **μ₀** (a vector) is what IR spectroscopy sees change during a vibration.
- **α** (a symmetric 3×3 tensor) is what Raman spectroscopy sees change.

A dielectric model learns how both depend on the atomic positions. It needs
them for the *same frames* you label with energies and forces.

There are two ways to get α, and every code offers at least one:

```mermaid
graph TD
    A["polarizability α"] --> B["linear response (DFPT)<br/>one run, all 9 components"]
    A --> C["finite field<br/>several SCF runs at ±E"]
    B --> B1["needs a band gap<br/>molecules, insulators, polymers"]
    C --> C1["works wherever the system<br/>can hold a static field"]
    C1 --> C2["molecules and clusters: any direction"]
    C1 --> C3["metal slabs: surface normal only"]
```

**Linear response (DFPT)** solves for the first-order change of the orbitals
directly. It is the cleanest route but assumes a gap between occupied and
empty states.

**Finite field** applies a small field and differentiates numerically:

```
α_ij ≈ [ μ_i(+E_j) − μ_i(−E_j) ] / (2 E_j)
```

Six extra SCF runs give the full tensor (two per direction); two give one
column.

### Which route for which system

```mermaid
graph TD
    S{"What is the system?"} -->|"molecule, cluster<br/>(no periodicity)"| M["DFPT polarizability<br/>or finite field"]
    S -->|"insulating crystal,<br/>polymer, liquid"| I["periodic DFPT<br/>(dielectric tensor → α)"]
    S -->|"molecule on a<br/>metal cluster"| MC["DFPT / finite field<br/>on the finite cluster"]
    S -->|"molecule on a<br/>periodic metal slab"| MS["finite field along z<br/>→ α_zz only"]
```

| System | Method | Components | Cost per frame |
|---|---|---|---|
| Molecule | DFPT, or finite field | all | ~3–10 × SCF |
| Insulating solid, polymer | periodic DFPT | all | ~5–20 × SCF |
| Molecule + metal cluster | DFPT, or finite field | all | ~5–10 × SCF, large basis |
| Molecule + metal slab | finite field along the normal | α_zz | 2–3 × SCF |

### Units

Keep one convention across the whole dataset. This tutorial uses **e·Å** for
dipoles and **Å³** for polarizabilities.

| From | To | Multiply by |
|---|---|---|
| bohr³ (atomic units of α) | Å³ | 0.148185 |
| Debye | e·Å | 0.208194 |
| e·Å² / V (finite field: e·Å over V/Å) | Å³ | 14.39964 |
| a.u. of field | V/Å | 51.42207 |

TrainCraft's spectra are in arbitrary units, so a wrong *global* factor only
rescales them. Mixed units *within* a dataset silently ruin the model.

---

## Molecules

The easy case: no periodicity, a clear gap, every method works.

=== "FHI-aims"

    ```text title="control.in"
    xc                 pbe
    relativistic       atomic_zora scalar
    sc_accuracy_rho    1E-6
    output             dipole
    DFPT               polarizability
    ```

    One `aims.x` run gives energy, forces, dipole and the polarizability
    tensor. Polarizabilities need diffuse basis functions: use at least
    `tight` species defaults.

    Finite-field alternative (one run per field direction and sign):

    ```text title="control.in (field along +z)"
    xc                 pbe
    relativistic       atomic_zora scalar
    output             dipole
    homogeneous_field  0.0 0.0 0.01      # V/Å, non-periodic systems only
    ```

=== "Quantum ESPRESSO"

    QE is a plane-wave code, so the molecule sits in a large vacuum box
    (Γ point only, `assume_isolated` to remove the interaction between
    images).

    ```text title="pw.in — step 1: ground state"
    &CONTROL
      calculation = 'scf'
      prefix      = 'mol'
      outdir      = './tmp'
      tprnfor     = .true.
    /
    &SYSTEM
      ibrav = 1, celldm(1) = 30.0
      nat = 3, ntyp = 2
      ecutwfc = 80.0, ecutrho = 640.0
      occupations     = 'fixed'
      assume_isolated = 'mt'
    /
    &ELECTRONS
      conv_thr = 1.0d-10
    /
    ATOMIC_SPECIES
      O 15.999 O.pbe-n-kjpaw_psl.1.0.0.UPF
      H  1.008 H.pbe-kjpaw_psl.1.0.0.UPF
    K_POINTS gamma
    ATOMIC_POSITIONS angstrom
      ...
    ```

    ```text title="ph.in — step 2: response to a field"
    &INPUTPH
      prefix = 'mol'
      outdir = './tmp'
      epsil  = .true.       ! dielectric response
      trans  = .false.      ! no phonons needed
      tr2_ph = 1.0d-14
    /
    0.0 0.0 0.0
    ```

    ```bash
    pw.x < pw.in > pw.out && ph.x < ph.in > ph.out
    ```

    `ph.out` reports the dielectric tensor and, from it, the polarizability
    of the cell contents.

=== "CP2K"

    ```text title="polar.inp (the parts that matter)"
    &FORCE_EVAL
      METHOD Quickstep
      &DFT
        BASIS_SET_FILE_NAME  BASIS_MOLOPT
        POTENTIAL_FILE_NAME  GTH_POTENTIALS
        &MGRID
          CUTOFF     500
          REL_CUTOFF 60
        &END MGRID
        &QS
          EPS_DEFAULT 1.0E-12
        &END QS
        &POISSON
          PERIODIC NONE
          POISSON_SOLVER WAVELET
        &END POISSON
        &SCF
          EPS_SCF 1.0E-7
          &OT
            PRECONDITIONER FULL_ALL
            MINIMIZER DIIS
          &END OT
        &END SCF
        &XC
          &XC_FUNCTIONAL PBE
          &END XC_FUNCTIONAL
        &END XC
        &PRINT
          &MOMENTS             ! the dipole
            PERIODIC .FALSE.
          &END MOMENTS
        &END PRINT
      &END DFT
      &PROPERTIES
        &LINRES
          EPS 1.0E-8
          PRECONDITIONER FULL_ALL
          &POLAR               ! the polarizability tensor
            DO_RAMAN .TRUE.
          &END POLAR
        &END LINRES
      &END PROPERTIES
      &SUBSYS
        &CELL
          ABC 15.0 15.0 15.0
          PERIODIC NONE
        &END CELL
        ...
      &END SUBSYS
    &END FORCE_EVAL
    ```

    Linear response in CP2K requires the orbital-transformation (`&OT`)
    solver, which in turn requires a gap.

=== "VASP"

    VASP applies a finite field along one cell axis at a time, with a dipole
    correction that cancels the interaction between periodic images.

    ```text title="INCAR (field along z)"
    PREC   = Accurate
    ENCUT  = 520
    EDIFF  = 1E-7
    ISMEAR = 0
    SIGMA  = 0.02
    EFIELD = 0.02          ! eV/Å
    IDIPOL = 3             ! field and dipole correction along the 3rd axis
    LDIPOL = .TRUE.
    DIPOL  = 0.5 0.5 0.5   ! centre of the molecule, in direct coordinates
    ```

    Run it with `EFIELD = +0.02`, `−0.02` (and `0` for the plain dipole),
    read the dipole moment from `OUTCAR`, and differentiate. Repeat with
    `IDIPOL = 1` and `2` for the other two columns.

---

## Insulating solids, polymers and liquids

A periodic system has no "dipole of the cell" in the simple sense, so codes
report the response as the **electronic dielectric tensor** ε∞. Convert it to
the polarizability of the cell contents:

```
bulk (filled cell):        α = V · (ε∞ − 1) / (4π)

slab or layer in vacuum, normal along z:
   in-plane:               α_xx = V · (ε_xx − 1) / (4π)
   out-of-plane:           α_zz = V · (1 − 1/ε_zz) / (4π)
```

with V the cell volume in Å³. The slab formulas matter: a cell that is half
vacuum has a dielectric tensor that depends on how much vacuum you added, but
α does not.

```python
import numpy as np

def cell_polarizability(eps, volume, vacuum_axis=None):
    """Dielectric tensor -> polarizability of the cell contents (Å^3).

    eps: 3x3 electronic dielectric tensor; volume in Å^3. vacuum_axis: 0/1/2
    for a slab or layer with vacuum along that axis, None for a filled cell.
    Assumes the vacuum axis is a principal axis of eps.
    """
    eps = np.asarray(eps, dtype=float)
    alpha = volume * (eps - np.eye(3)) / (4.0 * np.pi)
    if vacuum_axis is not None:
        k = vacuum_axis
        alpha[k, :] = alpha[:, k] = 0.0
        alpha[k, k] = volume * (1.0 - 1.0 / eps[k, k]) / (4.0 * np.pi)
    return alpha
```

=== "FHI-aims"

    ```text title="control.in"
    xc                 pbe
    relativistic       atomic_zora scalar
    k_grid             4 4 4
    sc_accuracy_rho    1E-6
    DFPT               dielectric
    ```

=== "Quantum ESPRESSO"

    The same two steps as for the molecule, with a real k-point grid and no
    `assume_isolated`:

    ```text title="pw.in (differences only)"
    &SYSTEM
      ...
      occupations = 'fixed'        ! an insulator: no smearing
    /
    K_POINTS automatic
      4 4 4 0 0 0
    ```

    ```text title="ph.in"
    &INPUTPH
      prefix = 'solid'
      outdir = './tmp'
      epsil  = .true.
      trans  = .false.
      tr2_ph = 1.0d-14
    /
    0.0 0.0 0.0
    ```

    `ph.x` stops with an error if the system is metallic — `epsil` is only
    defined with a gap.

=== "CP2K"

    The molecular input with a periodic cell and the periodic (Berry-phase)
    form of the dipole operator:

    ```text title="polar.inp (differences only)"
    &DFT
      &POISSON
        PERIODIC XYZ
      &END POISSON
    &END DFT
    &PROPERTIES
      &LINRES
        &POLAR
          DO_RAMAN .TRUE.
          PERIODIC_DIPOLE_OPERATOR .TRUE.
        &END POLAR
      &END LINRES
    &END PROPERTIES
    &SUBSYS
      &CELL
        ABC 20.0 20.0 20.0
        PERIODIC XYZ
      &END CELL
    &END SUBSYS
    ```

    CP2K works at the Γ point, so use a cell large enough to be converged
    without k-points. This is the practical choice for amorphous polymers and
    liquids of several hundred atoms.

=== "VASP"

    ```text title="INCAR"
    PREC     = Accurate
    ENCUT    = 520
    EDIFF    = 1E-8
    ISMEAR   = 0
    SIGMA    = 0.05
    LREAL    = .FALSE.
    LEPSILON = .TRUE.      ! DFPT dielectric tensor and Born charges
    ```

    The tensor is in `OUTCAR` under `MACROSCOPIC STATIC DIELECTRIC TENSOR`.
    Use the block that includes local-field effects.

!!! tip "Polymer surfaces"
    A molecule on a polymer is an insulating system, so this section applies
    unchanged: build the slab with vacuum along z, run periodic DFPT, convert
    with `vacuum_axis=2`. The polymer's own Raman signal will be much larger
    than the adsorbate's — label and simulate the bare polymer too, and look
    at the difference. A polymer has no plasmon, so there is no
    electromagnetic enhancement: this is ordinary Raman (or SFG), not SERS.

---

## Molecules on metals

Metals are the hard case, because a metal has no band gap:

- **DFPT assumes a gap.** `ph.x` with `epsil`, VASP's `LEPSILON` and CP2K's
  linear response are not defined for a metallic system.
- **In-plane, the static response is unbounded.** Free electrons move until
  they cancel an in-plane field completely. The in-plane polarizability of a
  periodic metal slab is not a finite number.
- **Along the surface normal it is well defined.** A field along z just
  shifts the screening charge at the two surfaces.

That leaves two models, with different strengths:

```mermaid
graph LR
    subgraph clusterModel ["Cluster model"]
        direction TB
        C1["molecule on Ag₂₀ / Au₂₀"] --> C2["finite system:<br/>full 3×3 tensor"]
        C2 --> C3["artefacts: discrete levels,<br/>cluster-size dependence"]
    end
    subgraph slabModel ["Slab model"]
        direction TB
        S1["molecule on a periodic slab"] --> S2["finite field along z:<br/>α_zz only"]
        S2 --> S3["matches the periodic MD;<br/>no cluster artefacts"]
    end
```

α_zz is exactly the component that the SERS surface selection rule needs
([Tutorial 14](14-sers.md)), so the slab model loses less than it seems.

### Cluster model

Cut the molecule plus a metal cluster out of the surface (Ag₂₀ and Au₂₀ are
the standard choices) and treat it as a large molecule: the
[molecule inputs](#molecules) apply. Three things change:

- Use a small electronic smearing or level broadening to converge the SCF;
  the cluster has many nearly degenerate levels.
- Check that the polarizability does not change qualitatively when you go to
  the next cluster size.
- Hybrid functionals reduce the spurious low-energy charge-transfer states
  that semi-local functionals produce between the molecule and the cluster.

### Slab model: finite field along the normal

Apply a field along z through the vacuum, with a dipole correction, at +E
and −E:

```
α_zz = [ μ_z(+E) − μ_z(−E) ] / (2E)
```

=== "Quantum ESPRESSO"

    ```text title="pw.in (the parts that matter)"
    &CONTROL
      calculation = 'scf'
      tprnfor  = .true.
      tefield  = .true.        ! sawtooth potential
      dipfield = .true.        ! dipole correction
    /
    &SYSTEM
      ...
      occupations = 'smearing'
      smearing    = 'mv'
      degauss     = 0.02
      edir    = 3              ! field along the 3rd cell vector
      emaxpos = 0.90           ! sawtooth maximum: must lie in the vacuum
      eopreg  = 0.10           ! width of the reversed-slope region
      eamp    = 0.001          ! field strength in a.u. (= 0.0514 V/Å)
    /
    ```

    With `dipfield`, `pw.out` prints the dipole along `edir` at the end of
    the SCF. Run with `eamp = +0.001` and `−0.001`.

=== "VASP"

    ```text title="INCAR"
    PREC   = Accurate
    ENCUT  = 450
    EDIFF  = 1E-7
    ISMEAR = 1
    SIGMA  = 0.2
    EFIELD = 0.05          ! eV/Å, along IDIPOL
    IDIPOL = 3
    LDIPOL = .TRUE.
    DIPOL  = 0.5 0.5 0.5   ! centre of the slab, direct coordinates
    ```

    Read the z dipole moment from `OUTCAR`; run with both signs of `EFIELD`.

=== "CP2K"

    The ingredients are a metallic SCF (diagonalization with smearing and
    mixing instead of `&OT`), `SURFACE_DIPOLE_CORRECTION` with
    `SURF_DIP_DIR Z` in `&DFT`, a linear potential along z in
    `&DFT/&EXTERNAL_POTENTIAL`, and `&PRINT/&MOMENTS` for the dipole. CP2K is
    rarely the convenient choice for metal slabs; if you have the option,
    use one of the other two codes here.

=== "FHI-aims"

    `homogeneous_field` is for non-periodic systems, so with FHI-aims use the
    [cluster model](#cluster-model) instead.

The slab polarizability is dominated by the metal. What a spectrum needs is
how α_zz **changes** as the adsorbate vibrates, and that change is the same
whether or not you subtract the bare slab — so label the full system.

!!! warning "Sanity checks for a finite-field run"
    - α_zz must be positive. If it is not, you have the sign convention of
      the dipole or the field backwards — conventions differ between codes.
    - Halve the field and recompute a few frames. If α changes by more than a
      percent or two, the field is too strong (non-linear response) or too
      weak (numerical noise).
    - The sawtooth maximum and the dipole-correction plane must be in the
      vacuum, never inside the slab or the molecule.

!!! note "Training on α_zz alone"
    A dielectric model with a polarizability head expects the full tensor.
    Whether your MACE version can be trained on a single component is
    something to check before generating a slab-only dataset; the cluster
    model avoids the question because it gives all nine components.

---

## A finite-field helper

The differentiation is the same for every code. Write one function that
returns the dipole for a given field, then:

```python
import numpy as np

E_ANG3_PER_E_ANG2_V = 14.39964548   # (e·Å)/(V/Å) -> Å^3

def finite_field_polarizability(dipole_in_field, field=0.01):
    """Central-difference polarizability in Å^3.

    dipole_in_field(E) must run the calculation with the field vector E
    (V/Å) and return the dipole (e·Å). Six calls.
    """
    alpha = np.zeros((3, 3))
    for j in range(3):
        e = np.zeros(3)
        e[j] = field
        alpha[:, j] = (dipole_in_field(e) - dipole_in_field(-e)) / (2 * field)
    return alpha * E_ANG3_PER_E_ANG2_V
```

`dipole_in_field` is where the code-specific part lives: write the input
with the field, run the binary, parse the dipole.

---

## Getting the labels into TrainCraft

### What the built-in labelers do today

| Labeler | Dipole | Polarizability |
|---|---|---|
| `fhi_aims` | yes | **requested, but not read back** |
| `qe` | yes | not wired (`ph.x` is a second binary) |

!!! warning "FHI-aims: the polarizability is not stored yet"
    With `properties = ["polarizability"]` the `fhi_aims` labeler adds the
    `DFPT` keyword to `control.in`, so the calculation is done — but the
    result is not parsed from the output, and the frame is labeled without
    it. The labeling log says so for each frame. Until that is wired, read
    the tensor from each `aims.out` yourself and attach it as shown below.
    CP2K and VASP have no built-in labeler: run them yourself and attach the
    results the same way.

### Attaching labels computed elsewhere

A TrainCraft dataset is a list of frames, each with a `properties`
dictionary. Any code, any workflow: compute μ and α for the frames, then

```python
import numpy as np
from traincraft import read_frames, write_frames

frames = read_frames("runs/my_run/dataset.extxyz")   # already has E and F

# dipoles[i]: shape (3,), e·Å   polarizabilities[i]: shape (3, 3), Å^3
# — from your own parser, in the same order as the frames
for frame, mu, alpha in zip(frames, dipoles, polarizabilities):
    frame.properties["dipole"] = np.asarray(mu)
    frame.properties["polarizability"] = np.asarray(alpha)

write_frames("runs/my_run/dataset.extxyz", frames)    # back into the run
```

The training stage reads the run's dataset file, so writing the labels back
in place is all it takes. Add the matching heads (see
[Tutorial 10](10-training.md#multi-head-dipole-and-polarizability)) and run
only that stage:

```toml
[training]
type  = "mace"
name  = "dielectric"
heads = ["dipole", "polarizability"]
```

```bash
traincraft stage train my_run.toml
```

```mermaid
graph LR
    F["selected frames<br/>(extxyz)"] --> DFT["your DFT code<br/>μ and α per frame"]
    DFT --> ATT["attach to<br/>frame.properties"]
    ATT --> DS["dataset.extxyz<br/>(E, F, μ, α)"]
    DS --> TR["[training]<br/>heads = dipole, polarizability"]
    TR --> M["dielectric model"]
    M --> SP["[validation.spectra.calculator]"]
```

---

## How many labels, and of what

- **Label configurations from MD at the target temperature**, not just
  minima: a spectrum depends on how μ and α change along real trajectories.
- **Start with a few hundred frames** and use the
  [learning curve](../how-to/validation-science.md#learning-curve-error-vs-training-set-size)
  to see whether more data still helps.
- **Use the same functional and basis for all frames.** A dielectric model
  cannot average over inconsistent levels of theory.
- **Polarizabilities converge more slowly with basis set** than energies:
  they need diffuse functions (atom-centred codes) or a high cutoff and a
  large box (plane waves).

---

## Summary

| System | Route | Codes with a direct input above |
|---|---|---|
| Molecule | DFPT or finite field | FHI-aims, QE, CP2K, VASP |
| Insulating solid, polymer, liquid | periodic DFPT → ε∞ → α | FHI-aims, QE, CP2K, VASP |
| Molecule on a metal cluster | as a molecule | FHI-aims, CP2K |
| Molecule on a metal slab | finite field along z → α_zz | QE, VASP |

**Next:** [Tutorial 14](14-sers.md) uses these labels for surface-enhanced
Raman spectra.
