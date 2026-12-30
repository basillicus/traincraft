"""Spectra library: TCFs and spectra checked against synthetic signals."""

from __future__ import annotations

import numpy as np
import pytest

from traincraft.validation.spectra import (
    C_CM_PER_FS,
    autocorrelation,
    broaden,
    cross_correlation,
    find_peaks,
    ir_spectrum,
    power_spectrum,
    qcf_ratio,
    raman_spectra,
    sfg_spectrum,
    spectral_similarity,
    vdos,
)

N, DT = 4096, 1.0  # steps, fs -> ~4 cm^-1 grid resolution after 4x padding
NU0 = 1000.0  # cm^-1


def _cos(nu_cm1: float, n: int = N, dt: float = DT, phase: float = 0.0) -> np.ndarray:
    omega = 2.0 * np.pi * C_CM_PER_FS * nu_cm1  # rad/fs
    return np.cos(omega * np.arange(n) * dt + phase)


def _peak(freq, intensity, lo=200.0):
    """Peak position above ``lo`` (the Rayleigh wing is noise-amplified)."""
    mask = freq > lo
    return freq[mask][np.argmax(intensity[mask])]


def test_autocorrelation_unbiased_on_constant():
    acf = autocorrelation(np.ones((64, 3)), max_lag=16)
    assert np.allclose(acf, 3.0)  # <x.x> = 3 for a constant unit 3-vector


def test_autocorrelation_of_cosine():
    acf = autocorrelation(_cos(NU0), max_lag=200)
    assert acf[0] == pytest.approx(0.5, rel=1e-2)  # <cos^2> = 1/2
    period_fs = 1.0 / (C_CM_PER_FS * NU0)
    assert acf[int(round(period_fs))] == pytest.approx(0.5, rel=0.05)


def test_short_series_rejected():
    with pytest.raises(ValueError, match="too short"):
        autocorrelation(np.ones(4))
    with pytest.raises(ValueError, match="mismatched"):
        cross_correlation(np.ones(64), np.ones((64, 2)))


def test_power_spectrum_peak_position():
    nu, spec = power_spectrum(_cos(NU0), DT)
    assert _peak(nu, spec) == pytest.approx(NU0, abs=10.0)


def test_vdos_per_element_decomposition():
    v = np.zeros((N, 2, 3))
    v[:, 0, 0] = _cos(800.0)
    v[:, 1, 0] = _cos(2000.0)
    nu, curves = vdos(v, masses=[1.0, 1.0], dt_fs=DT, symbols=["Cu", "O"])
    assert set(curves) == {"total", "Cu", "O"}
    assert _peak(nu, curves["Cu"]) == pytest.approx(800.0, abs=10.0)
    assert _peak(nu, curves["O"]) == pytest.approx(2000.0, abs=10.0)
    # total contains both modes
    total_peaks = {round(p["freq_cm1"], -1) for p in find_peaks(nu, curves["total"])}
    assert {800.0, 2000.0} <= total_peaks


def test_ir_peak_position():
    mu = np.zeros((N, 3))
    mu[:, 2] = _cos(NU0)
    nu, spec = ir_spectrum(mu, DT, temperature=300.0)
    assert _peak(nu, spec) == pytest.approx(NU0, abs=10.0)


def test_ir_intensity_independent_of_sampling_interval():
    # equal-amplitude modes: the mu_dot spectrum scales as nu^2 -> ratio 49
    for dt in (0.5, 2.0):
        t = np.arange(int(8192 / dt)) * dt
        omega = 2.0 * np.pi * C_CM_PER_FS
        mu = np.zeros((len(t), 3))
        mu[:, 2] = np.cos(omega * 500.0 * t) + np.cos(omega * 3500.0 * t + 1.0)
        nu, spec = ir_spectrum(mu, dt, temperature=300.0)
        high = spec[(nu > 3300) & (nu < 3700)].sum()  # band areas, not peak
        low = spec[(nu > 300) & (nu < 700)].sum()  # heights: grid-independent
        assert high / low == pytest.approx(49.0, rel=0.01)


def test_power_spectrum_has_no_baseline_pedestal():
    nu, spec = power_spectrum(_cos(NU0), DT)
    far = spec[(nu > 2500) & (nu < 3000)]
    assert abs(far.mean()) < 1e-3 * spec.max() / 100


def test_raman_isotropic_mode_is_polarized():
    pol = _cos(NU0)[:, None, None] * np.eye(3)
    out = raman_spectra(pol, DT, temperature=300.0)
    i = np.argmin(np.abs(out["freq"] - NU0))
    assert _peak(out["freq"], out["vv"]) == pytest.approx(NU0, abs=10.0)
    # a purely isotropic mode has no VH intensity and depolarization -> 0
    assert out["vh"][i] < 1e-6 * out["vv"][i]
    assert out["depolarization"][i] == pytest.approx(0.0, abs=1e-6)


def test_raman_anisotropic_mode_depolarization_is_three_quarters():
    pol = _cos(NU0)[:, None, None] * np.diag([1.0, -1.0, 0.0])
    out = raman_spectra(pol, DT, temperature=300.0)
    i = np.argmin(np.abs(out["freq"] - NU0))
    assert out["depolarization"][i] == pytest.approx(0.75, abs=0.01)
    assert np.allclose(out["unpolarized"], out["vv"] + out["vh"])


def test_raman_mixed_mode_matches_orientational_average():
    # alpha = a*1 + beta with a = 1 and beta:beta = 2. Averaging over all
    # orientations gives <a_zz^2> = a^2 + 2/15 beta:beta, <a_zx^2> = beta:beta/10.
    pol = _cos(NU0)[:, None, None] * (np.eye(3) + np.diag([1.0, -1.0, 0.0]))
    out = raman_spectra(pol, DT, temperature=300.0)
    i = np.argmin(np.abs(out["freq"] - NU0))
    assert out["depolarization"][i] == pytest.approx(0.2 / (1.0 + 4.0 / 15.0), rel=1e-3)
    assert out["aniso"][i] / out["iso"][i] == pytest.approx(2.0, rel=1e-3)


def test_raman_zz_follows_the_surface_normal_component_only():
    # an in-plane mode (alpha_xx) and a normal mode (alpha_zz) of equal size
    pol = np.zeros((N, 3, 3))
    pol[:, 0, 0] = _cos(800.0)
    pol[:, 2, 2] = _cos(2000.0)
    out = raman_spectra(pol, DT, temperature=300.0)
    nu, zz = out["freq"], out["zz"]
    normal = zz[(nu > 1900) & (nu < 2100)].max()
    in_plane = np.abs(zz[(nu > 700) & (nu < 900)]).max()
    assert in_plane < 1e-3 * normal  # invisible under the selection rule
    vv = out["vv"]  # the orientational average sees both
    assert vv[(nu > 700) & (nu < 900)].max() > 0.1 * vv[(nu > 1900) & (nu < 2100)].max()


def test_raman_rejects_bad_shape():
    with pytest.raises(ValueError, match=r"\(n, 3, 3\)"):
        raman_spectra(np.zeros((100, 3)), DT, temperature=300.0)


def test_qcf_ratios():
    nu = np.linspace(0.0, 4000.0, 50)
    assert np.allclose(qcf_ratio(nu, 300.0, "harmonic"), 1.0)
    none = qcf_ratio(nu[1:], 300.0, "none")
    assert np.all(none < 1.0)  # classical spectrum sits below the harmonic QCF
    # all corrections agree in the classical (high-T) limit
    for kind in ("none", "standard", "schofield"):
        assert np.allclose(qcf_ratio(nu, 1e9, kind), 1.0, atol=1e-3)
    with pytest.raises(ValueError, match="unknown qcf"):
        qcf_ratio(nu, 300.0, "kubo")


def test_sfg_peak_and_component_validation():
    pol = np.zeros((N, 3, 3))
    dip = np.zeros((N, 3))
    pol[:, 0, 0] = _cos(NU0)
    dip[:, 2] = _cos(NU0)
    out = sfg_spectrum(pol, dip, DT, temperature=300.0, component="xxz")
    assert _peak(out["freq"], out["abs2"]) == pytest.approx(NU0, abs=10.0)
    # an uncorrelated component carries no signal
    quiet = sfg_spectrum(pol, dip, DT, temperature=300.0, component="yyz")
    assert quiet["abs2"].max() < 1e-6 * out["abs2"].max()
    with pytest.raises(ValueError, match="three of x/y/z"):
        sfg_spectrum(pol, dip, DT, temperature=300.0, component="ab")


def test_sfg_matches_damped_oscillator_response():
    # Langevin oscillator with alpha = mu = q: the exact response is
    # chi(w) = 1 / (w0^2 - w^2 - i*g*w): Im is the positive absorptive peak.
    rng = np.random.default_rng(0)
    dt, n = 0.5, 200_000
    w0 = 2.0 * np.pi * C_CM_PER_FS * NU0
    g = 2.0 * np.pi * C_CM_PER_FS * 30.0
    c1 = np.exp(-g * dt)
    kicks = np.sqrt(1.0 - c1 * c1) * rng.normal(size=n)
    q = np.empty(n)
    x = v = 0.0
    for i in range(n):  # BAOAB
        v -= 0.5 * dt * w0 * w0 * x
        x += 0.5 * dt * v
        v = c1 * v + kicks[i]
        x += 0.5 * dt * v
        v -= 0.5 * dt * w0 * w0 * x
        q[i] = x
    pol = np.zeros((n, 3, 3))
    dip = np.zeros((n, 3))
    pol[:, 0, 0] = dip[:, 2] = q

    def cosine(a, b):
        return float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b)))

    out = sfg_spectrum(pol, dip, dt, temperature=300.0, max_lag=8000)
    band = (out["freq"] > 800) & (out["freq"] < 1200)
    w = 2.0 * np.pi * C_CM_PER_FS * out["freq"][band]
    exact = 1.0 / (w0**2 - w**2 - 1j * g * w)
    assert cosine(out["im"][band], exact.imag) > 0.95
    assert cosine(out["re"][band], exact.real) > 0.95
    # flipping the dipole (opposite orientation) flips the sign of Im chi
    flipped = sfg_spectrum(pol, -dip, dt, temperature=300.0, max_lag=8000)
    assert cosine(flipped["im"][band], exact.imag) < -0.95


def test_spectral_similarity_identity_and_disjoint():
    nu, spec = ir_spectrum(_cos(NU0)[:, None] * np.array([0, 0, 1.0]), DT, 300.0)
    assert spectral_similarity(nu, spec, nu, spec) == pytest.approx(1.0)
    grid = np.linspace(0, 4000, 2000)
    a = np.exp(-0.5 * ((grid - 1000) / 8) ** 2)
    b = np.exp(-0.5 * ((grid - 3000) / 8) ** 2)
    assert spectral_similarity(grid, a, grid, b) == pytest.approx(0.0, abs=1e-6)
    # a stick spectrum against its broadened self still matches well
    assert spectral_similarity([1000.0], [1.0], grid, a, sigma=8.0, sticks_a=True) > 0.95


def test_similarity_independent_of_reference_sampling():
    def curve(g):
        return np.exp(-0.5 * ((g - 1500) / 30) ** 2) + np.exp(-0.5 * ((g - 3000) / 30) ** 2)

    even = np.linspace(0, 4000, 2000)
    # eight times denser below 2000 cm^-1 than above
    uneven = np.concatenate(
        [np.linspace(0, 2000, 4000, endpoint=False), np.linspace(2000, 4000, 500)]
    )
    assert spectral_similarity(even, curve(even), uneven, curve(uneven)) > 0.999


def test_broaden_and_find_peaks():
    grid, curve = broaden(
        [500.0, 1500.0], [1.0, 2.0], lo=0, hi=2000, sigma=20.0, sticks=True
    )
    peaks = find_peaks(grid, curve)
    assert len(peaks) == 2
    assert peaks[0]["freq_cm1"] == pytest.approx(1500.0, abs=10.0)  # strongest first
    assert peaks[1]["freq_cm1"] == pytest.approx(500.0, abs=10.0)
    assert find_peaks(grid, np.zeros_like(curve)) == []
