"""Exact Vavilov energy-loss distribution, computed from the published
definition (Vavilov, Sov. Phys. JETP 5, 749 (1957); B. Schorr, Comput. Phys.
Commun. 7, 215 (1974)).

Offline tooling only (reference fixtures + sampler fit); NOT compiled into the
OpenShieldHIT C build.  This module is an independent implementation of the
published distribution and its closed-form moments — the reference the sampler
fit is validated against.

Density via the Fourier (imaginary-axis Bromwich) form:

    p(λ; κ, β²) = (1/π) ∫₀^∞ Re[ φ(iy) e^{iλy} ] dy
    φ(s) = exp( κ(1 + β²γ_E) + s·ln κ + (s + β²κ)(Ein(s/κ) − γ_E) − κ e^{−s/κ} )
    Ein(ia) = γ_E + ln a − Ci(a) + i·Si(a) ,   a = y/κ

The Vavilov λ has closed-form mean = γ_E − 1 − β² − ln κ and var = (1 − β²/2)/κ,
used here to self-validate the integrator.

The reference inverse CDF (`ppf`) uses a second, independent route: Laplace
inversion of φ(s)/s along a vertical line through the real saddle point s₀ of
log φ(s) + λs.  φ is entire, so the line may cross the real axis anywhere; at
the saddle the integrand stops oscillating.  A line with Re s > 0 gives F(λ),
one with Re s < 0 gives 1 − F(λ) (the pole of 1/s at s = 0 contributes the 1),
so both tails keep full relative precision.  This reaches u → 1 (λ beyond the
one-collision edge 1/κ) and κ → 0, where the imaginary-axis quadrature above
fails (it needs y up to ~80/κ with phase growing like y·ln(y/κ)).  The two
routes agree to ≲1e-6 in u over κ ∈ [0.01, 1], u ∈ [0.001, 0.995], and F
tends to the Landau (DENLAN) CDF linearly in κ as κ → 0.
"""

import numpy as np
from scipy.integrate import cumulative_trapezoid, quad
from scipy.optimize import brentq
from scipy.special import exp1, sici

EULER = 0.5772156649015329


def _log_phi_imag(y, kappa, beta2):
    """log φ(iy) = C + ψ(iy) (complex)."""
    a = y / kappa
    si, ci = sici(a)
    ein_minus_g = np.log(a) - ci + 1j * si  # Ein(ia) − γ_E
    s = 1j * y
    psi = s * np.log(kappa) + (s + beta2 * kappa) * ein_minus_g - kappa * np.exp(-1j * a)
    return kappa * (1.0 + beta2 * EULER) + psi


def vavilov_pdf(lam, kappa, beta2, upper=None):
    """Exact Vavilov density p(λ; κ, β²) by adaptive quadrature (accurate;
    validated to machine precision against the closed-form moments)."""
    if upper is None:
        upper = max(300.0, 80.0 / max(kappa, 1e-3))

    def integrand(y):
        # φ(0)=1 ⇒ integrand(0)=1.  Guard y=0 explicitly: there a=y/κ=0, and
        # sici(0)=(0,-inf) makes log(a)-Ci(a) an ∞-∞ → NaN.  QUADPACK's
        # Gauss-Kronrod rule samples only interior points so it never hits y=0
        # today, but the guard keeps the integrand finite regardless.
        if y == 0.0:
            return 1.0
        return np.real(np.exp(_log_phi_imag(y, kappa, beta2) + 1j * lam * y))

    val, _ = quad(integrand, 0.0, upper, limit=500, epsabs=1e-11, epsrel=1e-9)
    return val / np.pi


def _support(kappa, beta2):
    """(lo, core_hi, hi): the low-loss edge, the dense-core upper edge just past
    the peak, and the far high-loss edge.

    The left edge is bounded by a small κ-independent margin, NOT by 6·sd:
    sd = √((1−β²/2)/κ) diverges as κ→0, but the Vavilov/Landau low-loss tail is
    intrinsically short (essentially zero below λ ≈ −4), so an sd-scaled left
    edge (≈ −50 at κ=0.01) is a huge dead zone that a uniform grid wastes its
    points on — the root cause of the old small-κ / extreme-u reference glitch.
    The high-loss tail is genuinely heavy (~1/λ²), so its edge keeps scaling."""
    mean = EULER - 1.0 - beta2 - np.log(kappa)
    sd = np.sqrt((1.0 - 0.5 * beta2) / kappa)
    lo = mean - min(6.0 * sd + 2.0, 8.0)
    core_hi = mean + min(6.0 * sd, 30.0)
    hi = mean + 22.0 * sd + 40.0
    return lo, core_hi, hi


def _lam_grid(kappa, beta2, n):
    """Non-uniform λ grid: a dense linear core over the peak and bulk, plus a
    geometric (sparse) sampling of the heavy high-loss tail.  Concentrating
    points in the core — where the CDF rises fast — resolves the extreme-low-u
    inverse CDF at small κ that a uniform grid over the very wide [lo, hi] span
    badly under-resolves."""
    lo, core_hi, hi = _support(kappa, beta2)
    n_core = max(4, round(0.7 * n))
    n_tail = max(1, n - n_core)
    core = np.linspace(lo, core_hi, n_core)
    if hi <= core_hi:
        return core
    tail = core_hi + np.geomspace(1e-3, hi - core_hi, n_tail + 1)[1:]
    return np.concatenate([core, tail])


def cdf_table(kappa, beta2, n=3000):
    """(lam, cdf) on the non-uniform λ grid, spanning ~all mass up to the far
    high-loss tail.

    A 3-point median filter removes the occasional isolated quadrature glitch
    (spike up OR down) without cascading — a plain monotone clamp would
    propagate a single spuriously-low point downward and collapse the tail.
    A relative noise floor then zeros any residual roundoff-level pdf so it
    contributes no spurious CDF mass at the corners."""
    from scipy.signal import medfilt

    lam = _lam_grid(kappa, beta2, n)
    pdf = np.clip([vavilov_pdf(x, kappa, beta2) for x in lam], 0.0, None)
    pdf = medfilt(pdf, 3)
    pdf[pdf < 1e-12 * pdf.max()] = 0.0
    cdf = np.concatenate([[0.0], cumulative_trapezoid(pdf, lam)])
    cdf /= cdf[-1]
    return lam, cdf


def ppf_table(u, kappa, beta2, n=3000):
    """Inverse CDF λ(u) by monotone interpolation of the tabulated Fourier CDF.

    Kept as the independent cross-check of `ppf`; valid for κ ≳ 0.01 and
    u ≤ 0.995 only."""
    lam, cdf = cdf_table(kappa, beta2, n)
    cdf_u, idx = np.unique(cdf, return_index=True)
    return np.interp(u, cdf_u, lam[idx])


# ---- Saddle-point Laplace inversion (reference CDF / inverse CDF) ----------


def _ein1(z):
    """Ein'(z) = (1 − e^{−z})/z, with the series near 0 (cancellation)."""
    if abs(z) < 1e-3:
        return 1.0 - z / 2.0 + z * z / 6.0 - z * z * z / 24.0
    return -np.expm1(-z) / z


def _ein2(z):
    """Ein''(z) = (e^{−z}(z + 1) − 1)/z², with the series near 0."""
    if abs(z) < 1e-3:
        return -0.5 + z / 3.0 - z * z / 8.0
    return (np.exp(-z) * (z + 1.0) - 1.0) / (z * z)


def log_phi(s, kappa, beta2):
    """log φ(s), φ(s) = E[exp(−s·λ)] the Vavilov Laplace transform, complex s.

    Ein(z) = E₁(z) + ln z + γ_E is entire; evaluated with complex arithmetic the
    ±iπ branch terms of E₁ and ln cancel on the negative real axis."""
    z = complex(s) / kappa
    if z == 0:
        return complex(0.0)
    ein = exp1(z) + np.log(z) + EULER
    return kappa * (1.0 + beta2 * EULER) + s * np.log(kappa) + (s + beta2 * kappa) * (ein - EULER) - kappa * np.exp(-z)


def _dlog_phi(s, kappa, beta2):
    """d/ds log φ for real s (analytic)."""
    z = s / kappa
    ein = (exp1(complex(z)) + np.log(complex(z)) + EULER).real if z != 0 else 0.0
    return np.log(kappa) + ein - EULER + (s + beta2 * kappa) * _ein1(z) / kappa + np.exp(-z)


def _d2log_phi(s, kappa, beta2):
    """d²/ds² log φ for real s (analytic; positive: log φ is convex)."""
    z = s / kappa
    return 2.0 * _ein1(z) / kappa + (s + beta2 * kappa) * _ein2(z) / (kappa * kappa) - np.exp(-z) / kappa


def _saddle(lam, kappa, beta2):
    """Real s₀ minimising log φ(s) + λs; bounded below so e^{−s/κ} stays finite."""
    f = lambda s: _dlog_phi(s, kappa, beta2) + lam  # noqa: E731
    smin = -600.0 * kappa
    lo, hi = -kappa, kappa
    while f(lo) > 0.0 and lo > smin:
        lo = max(2.0 * lo, smin)
    while f(hi) < 0.0:
        hi *= 2.0
    if f(lo) > 0.0:
        return smin
    return brentq(f, lo, hi, xtol=1e-15 * kappa, rtol=1e-14)


def _line_integral(f, width):
    """∫₀^∞ f(y) dy in growing chunks until three successive chunks add less
    than 1e-14 of the total (far from the saddle the integrand decays only
    algebraically, so a fixed cut-off is not safe)."""
    total, a, h, quiet = 0.0, 0.0, 2.0 * width, 0
    while quiet < 3 and a < 1e9 * width:
        part, _ = quad(f, a, a + h, limit=200, epsabs=0.0, epsrel=1e-12)
        total += part
        quiet = quiet + 1 if abs(part) <= 1e-14 * max(abs(total), 1e-300) else 0
        a += h
        h *= 1.6
    return total


def cdf_sf(lam, kappa, beta2):
    """(F(λ), 1 − F(λ)) of the Vavilov distribution, each with full relative
    precision where it is small, by saddle-point Laplace inversion."""
    s0 = _saddle(lam, kappa, beta2)
    g0 = (log_phi(s0, kappa, beta2) + lam * s0).real
    width = 1.0 / np.sqrt(max(_d2log_phi(s0, kappa, beta2), 1e-300))
    # Keep the line about half a saddle width away from the pole at s = 0.  When
    # the saddle sits closer than that (λ near the mean), move it to the right:
    # for Re s < 0 the transform grows like κ·exp(|s|/κ) (hard collisions near
    # E_max), so a shift to the left by a width ≫ κ overflows the integrand.
    c = s0 if abs(s0) > 0.5 * width else 0.5 * width

    def integrand(y):
        s = c + 1j * y
        return (np.exp(log_phi(s, kappa, beta2) + lam * s - g0) / s).real

    val = _line_integral(integrand, width) * np.exp(g0) / np.pi
    if c > 0.0:
        return val, 1.0 - val
    return 1.0 + val, -val


def ppf(u, kappa, beta2, n=None):
    """Reference inverse CDF λ(u; κ, β²) by root-finding on `cdf_sf`.

    Below the median the root is taken on log F, above it on log(1 − F), so u
    close to 0 or 1 (down to ~1e-12 from either end) keeps its relative
    precision.  `n` is accepted for call compatibility with `ppf_table` and
    ignored.  Vectorised over u."""
    u = np.atleast_1d(np.asarray(u, dtype=float))
    mean = EULER - 1.0 - beta2 - np.log(kappa)
    sd = np.sqrt((1.0 - 0.5 * beta2) / kappa)
    out = np.empty_like(u)
    for i, ui in enumerate(u):
        if ui < 0.5:
            g = lambda x, ui=ui: np.log(max(cdf_sf(x, kappa, beta2)[0], 1e-300)) - np.log(ui)  # noqa: E731
        else:
            g = lambda x, ui=ui: np.log(1.0 - ui) - np.log(max(cdf_sf(x, kappa, beta2)[1], 1e-300))  # noqa: E731
        lo, hi = mean - 2.0, mean + 2.0
        step = max(1.0, sd)
        while g(lo) > 0.0:
            lo -= step
            step *= 2.0
        step = max(1.0, sd)
        while g(hi) < 0.0:
            hi += step
            step *= 2.0
        out[i] = brentq(g, lo, hi, xtol=1e-12, rtol=1e-12)
    return out if out.size > 1 else out[0]


def _selftest():
    """Moment self-test + a small-κ / extreme-low-u corner regression check
    (the old glitch: κ=0.01, β²=0.5, u=0.001 read ≈ −3.0 on the coarse uniform
    grid; the exact / libvav value is ≈ −2.64)."""
    print(f"{'kappa':>6} {'beta2':>5} | {'norm':>8} {'d_mean':>9} {'d_var':>9}")
    for kappa in (10.0, 1.0, 0.1, 0.03, 0.01):
        beta2 = 0.5
        mean_ref = EULER - 1.0 - beta2 - np.log(kappa)
        var_ref = (1.0 - 0.5 * beta2) / kappa
        lam = _lam_grid(kappa, beta2, 3000)
        pdf = np.array([vavilov_pdf(x, kappa, beta2) for x in lam])
        norm = np.trapezoid(pdf, lam)
        mean = np.trapezoid(lam * pdf, lam) / norm
        var = np.trapezoid((lam - mean) ** 2 * pdf, lam) / norm
        print(f"{kappa:6.2f} {beta2:5.2f} | {norm:8.5f} {mean - mean_ref:+9.1e} {var - var_ref:+9.1e}")

    corner = ppf(0.001, 0.01, 0.5)
    print(f"\ncorner ppf(u=0.001, kappa=0.01, beta2=0.5) = {corner:.4f}  (expect ~ -2.64)")
    assert abs(corner - (-2.644)) < 0.05, f"corner regression: {corner:.4f}"
    print("corner OK")

    # Cross-check of the two independent routes: saddle-point CDF at the
    # Fourier-table quantiles.
    print(f"\n{'kappa':>6} | max |F_saddle(lam_table(u)) - u| over u in [0.001, 0.995]")
    for kappa in (1.0, 0.1, 0.01):
        uu = np.array([0.001, 0.01, 0.1, 0.5, 0.9, 0.99, 0.995])
        lam_t = ppf_table(uu, kappa, 0.5, 6000)
        du = max(abs(cdf_sf(x, kappa, 0.5)[0] - ui) for x, ui in zip(lam_t, uu))
        print(f"{kappa:6.2f} | {du:.1e}")
        assert du < 5e-6, f"saddle vs Fourier mismatch at kappa={kappa}: {du:.1e}"
    print("routes agree")


if __name__ == "__main__":
    _selftest()
