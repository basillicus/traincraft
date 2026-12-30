"""Vibrational spectra from MD time series: VDOS, IR, Raman, SFG (pure numpy).

Time-correlation-function (TCF) route: a property recorded along an MD
trajectory (velocities, dipole, polarizability) is autocorrelated, windowed,
and Fourier-transformed into a spectrum. Everything here is a pure function of
numpy arrays plus the timestep — no ASE, no I/O — so the physics is testable
against synthetic signals.

Formulas follow the standard published theory (independent implementation,
no prior code consulted):

- IR and Raman from time-*derivative* ACFs with the ``(nu_L - nu)^4 / nu``
  Stokes prefactor and Bose factor: Thomas, Brehm, Fligg, Vöhringer &
  Kirchner, Phys. Chem. Chem. Phys. 15, 6608 (2013).
- Raman VV/VH decomposition into isotropic/anisotropic invariants:
  Berne & Pecora, *Dynamic Light Scattering* (Wiley, 1976), ch. 3.
- Quantum correction factors: Ramírez, López-Ciudad, Kumar & Marx,
  J. Chem. Phys. 121, 3973 (2004).
- SFG resonant chi^(2) from the dipole-polarizability cross-TCF:
  Morita & Hynes, J. Phys. Chem. B 106, 673 (2002).

Conventions: time series enter with a timestep ``dt_fs`` in femtoseconds;
frequency axes are wavenumbers in cm^-1; intensities are in arbitrary units
(the physically meaningful frequency- and temperature-dependence is included,
constant dimensional prefactors are not). The derivative-ACF spectrum already
corresponds to the *harmonic* quantum correction of the position-ACF spectrum,
so ``qcf="harmonic"`` is the identity and other choices are applied as ratios.

Time derivatives are forward differences; their known frequency response
``sinc^2(omega*dt/2)`` is divided out of every derivative spectrum, so
intensities do not depend on the sampling interval (bounded: the correction
is at most (pi/2)^2 at the Nyquist frequency).
"""

from __future__ import annotations

import numpy as np

C_CM_PER_FS = 2.99792458e-5  # speed of light [cm/fs]: nu[cm^-1] = f[1/fs] / c
C2_CM_K = 1.4387768775  # second radiation constant hc/k_B [cm K]: u = C2*nu/T

QCF_KINDS = ("harmonic", "standard", "schofield", "none")
_AXES = {"x": 0, "y": 1, "z": 2}


# --- correlation functions ----------------------------------------------------

def _flat(x) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    if x.shape[0] < 8:
        raise ValueError(f"time series too short for a spectrum ({x.shape[0]} steps)")
    return x.reshape(x.shape[0], -1)


def autocorrelation(x, max_lag: int | None = None) -> np.ndarray:
    """Unbiased ACF ``C(tau) = <x(t) . x(t+tau)>``, summed over component axes.

    FFT-based (Wiener-Khinchin) with zero padding, so it is exact and O(n log n).
    """
    x = _flat(x)
    n = x.shape[0]
    max_lag = min(max_lag or n // 2, n)
    m = 1 << (2 * n - 1).bit_length()
    f = np.fft.rfft(x, n=m, axis=0)
    acf = np.fft.irfft(np.abs(f) ** 2, n=m, axis=0)[:max_lag].sum(axis=1)
    return acf / (n - np.arange(max_lag))


def cross_correlation(a, b, max_lag: int | None = None) -> np.ndarray:
    """Unbiased cross-TCF ``C(tau) = <a(t) . b(t+tau)>`` (b lags a), summed
    over component axes. ``a`` and ``b`` must share the time axis length."""
    a, b = _flat(a), _flat(b)
    if a.shape != b.shape:
        raise ValueError(f"mismatched series shapes {a.shape} vs {b.shape}")
    n = a.shape[0]
    max_lag = min(max_lag or n // 2, n)
    m = 1 << (2 * n - 1).bit_length()
    fa = np.fft.rfft(a, n=m, axis=0)
    fb = np.fft.rfft(b, n=m, axis=0)
    ccf = np.fft.irfft(fa.conj() * fb, n=m, axis=0)[:max_lag].sum(axis=1)
    return ccf / (n - np.arange(max_lag))


def _one_sided_ft(tcf: np.ndarray, dt_fs: float, pad: int = 4):
    """Complex one-sided FT ``int_0^T C(tau) e^{+i w tau} W(tau) dtau`` of a
    Hann-windowed TCF, zero-padded ``pad``x for a smooth grid.

    Returns ``(nu_cm1, ft)``; for an ACF (even in tau) the physical power
    spectrum is ``ft.real`` (half the two-sided transform). The tau=0 sample
    carries half weight (trapezoid rule): at full weight it would add a flat
    ``C(0)*dt/2`` pedestal to the real part.
    """
    L = len(tcf)
    window = np.hanning(2 * L)[L:]  # decaying half: 1 at tau=0, -> 0 at tau=L
    windowed = tcf * window
    windowed[0] *= 0.5
    ft = np.conj(np.fft.rfft(windowed, n=L * pad)) * dt_fs
    nu = np.fft.rfftfreq(L * pad, d=dt_fs) / C_CM_PER_FS
    return nu, ft


def power_spectrum(x, dt_fs: float, *, max_lag: int | None = None, pad: int = 4):
    """Power spectrum of a time series: FT of its windowed ACF -> ``(nu, I)``."""
    nu, ft = _one_sided_ft(autocorrelation(x, max_lag), dt_fs, pad)
    return nu, ft.real


def _ddt(x, dt_fs: float) -> np.ndarray:
    """Forward-difference time derivative along axis 0 (n-1 samples)."""
    return np.diff(np.asarray(x, dtype=float), axis=0) / dt_fs


def _ddt_gain(nu_cm1: np.ndarray, dt_fs: float) -> np.ndarray:
    """Factor undoing the forward-difference attenuation in a spectrum of
    ``_ddt`` series: ``1 / sinc^2(omega*dt/2)``, 1 at nu=0."""
    half = np.pi * C_CM_PER_FS * np.asarray(nu_cm1, dtype=float) * dt_fs
    with np.errstate(divide="ignore", invalid="ignore"):
        gain = (half / np.sin(half)) ** 2
    return np.where(half > 0, gain, 1.0)


# --- quantum correction factors -----------------------------------------------

def _qcf(u: np.ndarray, kind: str) -> np.ndarray:
    """Q(u) with u = beta*hbar*omega, mapping classical to quantum lineshape."""
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        q = {
            "none": np.ones_like(u),
            "harmonic": u / (1.0 - np.exp(-u)),
            "standard": 2.0 / (1.0 + np.exp(-u)),
            "schofield": np.exp(u / 2.0),
        }[kind]
    return np.where(u > 0, q, 1.0)  # every QCF -> 1 as u -> 0


def qcf_ratio(nu_cm1, temperature: float, kind: str = "harmonic") -> np.ndarray:
    """Correction applied on top of a derivative-ACF spectrum.

    The classical derivative-ACF spectrum equals the harmonic-QCF result, so
    ``kind="harmonic"`` returns 1 and other kinds return ``Q_kind/Q_harmonic``
    (Ramírez et al., J. Chem. Phys. 121, 3973 (2004))."""
    if kind not in QCF_KINDS:
        raise ValueError(f"unknown qcf {kind!r} (choose from {QCF_KINDS})")
    u = C2_CM_K * np.asarray(nu_cm1, dtype=float) / float(temperature)
    return _qcf(u, kind) / _qcf(u, "harmonic")


def _bose_stokes(nu_cm1: np.ndarray, temperature: float) -> np.ndarray:
    """Stokes detailed-balance factor ``n(nu)+1 = 1/(1 - e^{-u})`` (0 at nu=0)."""
    u = C2_CM_K * nu_cm1 / float(temperature)
    with np.errstate(divide="ignore", invalid="ignore"):
        f = 1.0 / (1.0 - np.exp(-u))
    return np.where(u > 0, f, 0.0)


# --- spectra --------------------------------------------------------------------

def vdos(velocities, masses, dt_fs: float, *, symbols=None,
         max_lag: int | None = None, pad: int = 4):
    """Vibrational density of states: mass-weighted velocity ACF spectrum.

    ``velocities``: (n_steps, n_atoms, 3); ``masses``: (n_atoms,) in any unit.
    Returns ``(nu_cm1, {"total": I, <element>: I, ...})`` — per-element curves
    only when ``symbols`` is given.
    """
    v = np.asarray(velocities, dtype=float)
    w = np.sqrt(np.asarray(masses, dtype=float))[None, :, None]
    nu, total = power_spectrum(v * w, dt_fs, max_lag=max_lag, pad=pad)
    curves = {"total": total}
    if symbols is not None:
        for el in sorted(set(symbols)):
            mask = np.asarray([s == el for s in symbols])
            _, curves[el] = power_spectrum(
                (v * w)[:, mask, :], dt_fs, max_lag=max_lag, pad=pad
            )
    return nu, curves


def ir_spectrum(dipole, dt_fs: float, temperature: float, *, qcf: str = "harmonic",
                max_lag: int | None = None, pad: int = 4):
    """IR absorption lineshape from the dipole-derivative ACF (arb. units).

    ``A(nu) ∝ FT<mu_dot(0).mu_dot(tau)>``, the harmonic-QCF form of the
    absorption coefficient (Thomas et al., PCCP 15, 6608 (2013))."""
    nu, spec = power_spectrum(_ddt(dipole, dt_fs), dt_fs, max_lag=max_lag, pad=pad)
    return nu, spec * _ddt_gain(nu, dt_fs) * qcf_ratio(nu, temperature, qcf)


def raman_spectra(polarizability, dt_fs: float, temperature: float, *,
                  laser_wavelength: float = 532.0, qcf: str = "harmonic",
                  max_lag: int | None = None, pad: int = 4) -> dict:
    """Stokes Raman spectra from the polarizability-derivative TCFs.

    The tensor is split into the isotropic invariant ``a = Tr(alpha)/3`` and
    the traceless anisotropic part ``beta``; with the full-contraction spectra
    ``S_iso = FT<a_dot a_dot>`` and ``S_beta = FT<beta_dot : beta_dot>``:

        I_VV ∝ pref * (S_iso + 2/15 S_beta),  I_VH ∝ pref * S_beta/10
        pref = (nu_L - nu)^4 / nu * (n(nu)+1)

    (Berne & Pecora ch. 3; prefactor as in Thomas et al., PCCP 2013. The
    weights are for the full contraction ``beta:beta``; the textbook 4/45 and
    1/15 apply to the anisotropy invariant ``gamma^2 = 3/2 beta:beta``.)
    The VV/VH split is an orientational average, so it assumes an isotropic
    sample (liquid, gas, powder) — not an oriented slab or adsorbate layer.
    Returns ``{"freq", "iso", "aniso", "vv", "vh", "unpolarized",
    "depolarization", "zz"}``; the depolarization ratio ``VH/VV`` -> 3/4 for
    purely anisotropic modes. ``laser_wavelength`` in nm.

    ``zz`` is the lab-frame spectrum ``pref * FT<alpha_dot_zz alpha_dot_zz>``
    with no orientational average: the quantity an oriented sample shows for
    light polarized along z. With the surface normal along z it is the
    surface-selection-rule Raman spectrum of an adsorbate on a metal, i.e.
    the one an electromagnetic SERS enhancement applies to (Moskovits,
    Rev. Mod. Phys. 57, 783 (1985)).
    """
    alpha = np.asarray(polarizability, dtype=float)
    if alpha.ndim != 3 or alpha.shape[1:] != (3, 3):
        raise ValueError(f"polarizability series must be (n, 3, 3), got {alpha.shape}")
    a = np.trace(alpha, axis1=1, axis2=2) / 3.0
    beta = alpha - a[:, None, None] * np.eye(3)
    nu, s_iso = power_spectrum(_ddt(a, dt_fs), dt_fs, max_lag=max_lag, pad=pad)
    _, s_beta = power_spectrum(_ddt(beta, dt_fs), dt_fs, max_lag=max_lag, pad=pad)
    _, s_zz = power_spectrum(_ddt(alpha[:, 2, 2], dt_fs), dt_fs, max_lag=max_lag, pad=pad)

    nu_laser = 1.0e7 / float(laser_wavelength)  # nm -> cm^-1
    with np.errstate(divide="ignore", invalid="ignore"):
        pref = (nu_laser - nu) ** 4 / nu
    pref = np.where(nu > 0, pref, 0.0)
    pref *= _bose_stokes(nu, temperature) * qcf_ratio(nu, temperature, qcf)
    pref *= _ddt_gain(nu, dt_fs)

    iso, aniso = pref * s_iso, pref * s_beta
    vv = iso + (2.0 / 15.0) * aniso
    vh = aniso / 10.0
    with np.errstate(divide="ignore", invalid="ignore"):
        depol = np.where(vv > 0, vh / vv, 0.0)
    return {
        "freq": nu, "iso": iso, "aniso": aniso, "vv": vv, "vh": vh,
        "unpolarized": vv + vh, "depolarization": depol, "zz": pref * s_zz,
    }


def sfg_spectrum(polarizability, dipole, dt_fs: float, temperature: float, *,
                 component: str = "xxz", qcf: str = "harmonic",
                 max_lag: int | None = None, pad: int = 4) -> dict:
    """Resonant SFG susceptibility chi^(2)_ijk from the cross-TCF
    ``V(tau) = <alpha_dot_ij(tau) mu_dot_k(0)>``:

        chi^(2)(w) ∝ (i/w) int_0^inf V(tau) e^{i w tau} dtau

    This is the velocity form of the classical response
    ``(i w / kT) int_0^inf <alpha(tau) mu(0)> e^{i w tau} dtau`` of Morita &
    Hynes, J. Phys. Chem. B 106, 673 (2002), integrated by parts twice; the
    two differ only by the real, frequency-independent ``<alpha mu>/kT``.

    ``component``: three axis letters, e.g. ``"xxz"`` (the ssp geometry with
    the surface normal along z) — alpha_xx paired with mu_z. Returns
    ``{"freq", "re", "im", "abs2"}``. ``im`` is the absorptive lineshape (a
    peak at each resonance) and its sign carries the net orientation of the
    mode, which is the surface-specific information; ``re`` is dispersive.
    """
    if len(component) != 3 or any(c not in _AXES for c in component):
        raise ValueError(f"sfg component must be three of x/y/z, got {component!r}")
    i, j, k = (_AXES[c] for c in component)
    alpha = np.asarray(polarizability, dtype=float)[:, i, j]
    mu = np.asarray(dipole, dtype=float)[:, k]
    ccf = cross_correlation(_ddt(mu, dt_fs), _ddt(alpha, dt_fs), max_lag)
    nu, ft = _one_sided_ft(ccf, dt_fs, pad)
    with np.errstate(divide="ignore", invalid="ignore"):
        chi = np.where(nu > 0, 1j * ft / nu, 0.0)
    chi = chi * _ddt_gain(nu, dt_fs) * qcf_ratio(nu, temperature, qcf)
    return {"freq": nu, "re": chi.real, "im": chi.imag, "abs2": np.abs(chi) ** 2}


# --- comparison ------------------------------------------------------------------

def broaden(freq, intensity, *, lo: float, hi: float, sigma: float,
            sticks: bool = False) -> tuple:
    """Put a spectrum onto a uniform grid over ``[lo, hi]`` and convolve with
    a Gaussian of width ``sigma`` (cm^-1). Returns ``(grid, curve)``.

    A sampled curve (the default) is interpolated onto the grid, so the result
    does not depend on how densely or evenly it was sampled; a stick spectrum
    (``sticks=True``: discrete lines, e.g. harmonic frequencies) is binned,
    each line keeping its full intensity. Both sides of a comparison must pass
    through this transform for the similarity metric to be fair."""
    freq = np.asarray(freq, dtype=float)
    intensity = np.asarray(intensity, dtype=float)
    step = sigma / 4.0
    edges = np.arange(lo, hi + step, step)
    centers = (edges[:-1] + edges[1:]) / 2.0
    if sticks:
        mask = (freq >= lo) & (freq <= hi)
        hist, _ = np.histogram(freq[mask], bins=edges, weights=intensity[mask])
    else:
        order = np.argsort(freq)
        hist = np.interp(centers, freq[order], intensity[order], left=0.0, right=0.0)
    tail = np.arange(0.0, 4.0 * sigma + step, step)
    kernel = np.exp(-0.5 * (np.concatenate([-tail[:0:-1], tail]) / sigma) ** 2)
    curve = np.convolve(hist, kernel, mode="same")
    return centers, curve


def spectral_similarity(freq_a, int_a, freq_b, int_b, *, lo: float = 0.0,
                        hi: float = 4000.0, sigma: float = 10.0,
                        sticks_a: bool = False, sticks_b: bool = False) -> float:
    """Cosine similarity of two Gaussian-broadened spectra on a common grid.
    ``sticks_a``/``sticks_b`` mark a side as a stick spectrum (see ``broaden``).

    1.0 = identical shapes (scale-invariant), 0.0 = no overlap; signed spectra
    (e.g. Im chi^(2)) may go negative. Report ``1 - similarity`` as an error
    so ``value <= limit`` thresholds apply."""
    _, a = broaden(freq_a, int_a, lo=lo, hi=hi, sigma=sigma, sticks=sticks_a)
    _, b = broaden(freq_b, int_b, lo=lo, hi=hi, sigma=sigma, sticks=sticks_b)
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    if na == 0.0 or nb == 0.0:
        return 0.0
    return float(np.dot(a, b) / (na * nb))


def find_peaks(freq, intensity, *, min_rel_height: float = 0.05) -> list[dict]:
    """Local maxima above ``min_rel_height * max``, strongest first — the
    peak table recorded in ``spectra.json`` (not a fitting routine)."""
    freq = np.asarray(freq, dtype=float)
    y = np.asarray(intensity, dtype=float)
    if len(y) < 3 or y.max() <= 0:
        return []
    idx = np.flatnonzero((y[1:-1] > y[:-2]) & (y[1:-1] >= y[2:])) + 1
    idx = idx[y[idx] >= min_rel_height * y.max()]
    order = np.argsort(y[idx])[::-1]
    return [
        {"freq_cm1": float(freq[i]), "height": float(y[i])} for i in idx[order]
    ]
