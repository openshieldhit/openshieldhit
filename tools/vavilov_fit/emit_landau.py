"""Fit the 1-D inverse-CDF coefficients for the universal Landau variable
(κ < 0.01 regime) and emit the C coefficient header + a golden fixture.

The Landau λ is universal (no κ, β dependence — those enter only via ξ and λ̄).
Reference: the standard (DENLAN/CERNLIB) Landau, obtained from scipy.stats.landau
(BSD) via the exact affine map to the physics convention,
    λ_DENLAN = (π/2)·λ_scipy + b ,   b fixed by the DENLAN mode −0.22278,
the κ→0 limit of the exact Vavilov λ.  The fit follows an approach by Bjarne
Thomsen (Aarhus University, Aarhus, Denmark, 2012); the coefficients are
OpenShieldHIT-specific, regenerated from the distribution.

Runtime form (pole-free polynomial): branch by u; per branch λ = Σ_k a_k·xn^k,
xn a normalised transform of u, except the upper-tail branches, where
λ = 1/s + Σ_k a_k·xn^k with s = 1 − u and xn from −ln s, which carries the
Landau tail λ ≈ 1/s exactly.  The bands reach u = UMIN = 1e-9 and s = SMIN =
1e-10.  Each band is fitted by least squares with its two end values pinned to
the exact λ, so λ(u) is exactly continuous across the band edges.

Truncated Landau (thin absorbers).  The Landau distribution has no mean; the
physical (Vavilov) one does: the single-collision transfer is bounded by E_max,
so λ ≤ λ_max ≈ 1/κ − ln κ.  The sampler therefore draws from the Landau cut at
u_max = 1 − s_cut, with the cut placed so that the truncated mean equals the
exact Vavilov mean λ̄ = γ_E − 1 − β² − ln κ:

    M(s_cut) := (1/(1 − s_cut)) ∫_0^{1−s_cut} λ(u) du = λ̄ .

With t = −ln s_cut this gives t = λ̄ + Q(λ̄), Q → 0.42278 for large λ̄
(1 − u_max ≈ C·κ·e^{β²}, C ≈ 0.97–1.0 for κ ≤ 0.01).  M is computed from the
*fitted* evaluator, so the sampler's mean is λ̄ to the table accuracy and the
transport needs no separate centring constant.  Q is tabulated on a uniform λ̄
grid with its derivative (cubic Hermite on the C side).
"""

import os

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
from scipy.stats import landau

HERE = os.path.dirname(__file__)
HDR = os.path.join(HERE, "..", "..", "src", "physics", "atomic", "osh_physics_strag_landau_coeffs.h")
FIX = os.path.join(HERE, "..", "..", "tests", "fixtures", "vavilov", "landau_ppf.csv")

A = np.pi / 2.0
B = -0.22278 - A * float(
    minimize_scalar(lambda x: -landau.pdf(x), bounds=(-1, 0), method="bounded", options={"xatol": 1e-10}).x
)

UMIN = 1e-9
SMIN = 1e-10
KIND = {"lnnlog": 0, "nlog1mu": 1, "tail": 2}
# (s_lo, transform, degree): each band ends where s = 1 − u reaches s_lo, the
# first starts at u = UMIN; the last ends at s = SMIN.
BANDS = [
    (0.70, "lnnlog", 7),
    (0.20, "nlog1mu", 7),
    (5e-3, "tail", 7),
    (1e-4, "tail", 7),
    (SMIN, "tail", 6),
]
MAXP = max(d for _, _, d in BANDS) + 1

# Mean-matched cut table: Q(λ̄) = −ln s_cut − λ̄ on a uniform λ̄ grid.
LB_LO, LB_HI, NQ = 1.0, 20.0, 191


def ppf(u):
    return A * landau.ppf(u) + B


def isf(s):
    return A * landau.isf(s) + B


def xform(kind, u, s):
    """Band variable from u (and s = 1 − u, passed separately for accuracy)."""
    if kind == "lnnlog":
        return np.log(-np.log(u))
    if kind == "nlog1mu":
        return -np.log(s)
    return -np.log(s)  # tail


def fit_band(u_lo, s_lo, kind, deg):
    """Least squares in xn with both end values pinned to the exact λ; the band
    runs from u = u_lo to s = 1 − u = s_lo."""
    if kind == "lnnlog":
        # Uniform in x = ln(−ln u).
        x = np.linspace(np.log(-np.log1p(-s_lo)), np.log(-np.log(u_lo)), 4000)
        u = np.exp(-np.exp(x))
        y = ppf(u)
    else:
        s = np.geomspace(s_lo, 1.0 - u_lo, 4000)
        x = -np.log(s)
        y = isf(s)
        if kind == "tail":
            y = y - 1.0 / s
    xm, xh = 0.5 * (x.min() + x.max()), 0.5 * (x.max() - x.min())
    xn = (x - xm) / xh
    V = np.vander(xn, deg + 1, increasing=True)
    ends = [int(np.argmin(xn)), int(np.argmax(xn))]
    C = V[ends]
    kkt = np.block([[V.T @ V, C.T], [C, np.zeros((2, 2))]])
    rhs = np.concatenate([V.T @ y, y[ends]])
    coef = np.linalg.solve(kkt, rhs)[: deg + 1]
    return coef, xm, xh


class Evaluator:
    """Python mirror of osh_physics_strag_landau_lambda (no clamps needed here)."""

    def __init__(self, coefs, xmid, xhalf):
        self.c, self.xm, self.xh = coefs, xmid, xhalf

    def band(self, s):
        for b, (slo, _, _) in enumerate(BANDS[:-1]):
            if s >= slo:
                return b
        return len(BANDS) - 1

    def lam_s(self, s):
        """λ at u = 1 − s, evaluated from s (accurate deep in the tail)."""
        u = 1.0 - s
        b = self.band(s)
        kind = BANDS[b][1]
        xn = (xform(kind, u, s) - self.xm[b]) / self.xh[b]
        v = np.polyval(self.c[b, : BANDS[b][2] + 1][::-1], xn)
        return v + 1.0 / s if kind == "tail" else v

    def lam_u(self, u):
        return self.lam_s(1.0 - u) if u > 0.5 else self._lam_lo(u)

    def _lam_lo(self, u):
        b = self.band(1.0 - u)
        kind = BANDS[b][1]
        xn = (xform(kind, u, 1.0 - u) - self.xm[b]) / self.xh[b]
        return np.polyval(self.c[b, : BANDS[b][2] + 1][::-1], xn)


def trunc_integral(ev, s_cut):
    """∫_0^{1−s_cut} λ_fit(u) du, by quadrature band by band (tails in −ln s)."""
    tot = ev._lam_lo(UMIN) * UMIN  # the C evaluator clamps u < UMIN to UMIN
    lo = UMIN
    for slo, kind, _ in BANDS:
        hi = min(1.0 - slo, 1.0 - s_cut)
        if hi <= lo:
            break
        if kind == "lnnlog":
            # u = exp(−e^x): du = −u·e^x dx
            f = lambda x: ev._lam_lo(np.exp(-np.exp(x))) * np.exp(-np.exp(x)) * np.exp(x)  # noqa: E731
            tot += quad(f, np.log(-np.log(hi)), np.log(-np.log(lo)), limit=200, epsabs=1e-14, epsrel=1e-13)[0]
        else:
            # u = 1 − e^{−x}: du = s dx
            f = lambda x: ev.lam_s(np.exp(-x)) * np.exp(-x)  # noqa: E731
            tot += quad(f, -np.log1p(-lo), -np.log1p(-hi), limit=200, epsabs=1e-14, epsrel=1e-13)[0]
        lo = hi
    return tot


def trunc_mean(ev, t):
    s = np.exp(-t)
    return trunc_integral(ev, s) / (1.0 - s)


def fmt(x):
    return f"{x:+.12e}"


def main():
    lo = UMIN
    coefs = np.zeros((len(BANDS), MAXP))
    xmid = np.zeros(len(BANDS))
    xhalf = np.zeros(len(BANDS))
    for i, (slo, kind, deg) in enumerate(BANDS):
        c, xm, xh = fit_band(lo, slo, kind, deg)
        coefs[i, : deg + 1] = c
        xmid[i], xhalf[i] = xm, xh
        lo = 1.0 - slo
    ev = Evaluator(coefs, xmid, xhalf)

    # Accuracy against the exact Landau, off the fit nodes: |Δλ| and |ΔF| (= du).
    us = np.concatenate([np.geomspace(UMIN, 0.3, 3001), np.linspace(0.3, 0.99, 3001)])
    ss = np.geomspace(SMIN, 0.2, 3001)
    dlam_lo = np.array([ev._lam_lo(u) - ppf(u) for u in us[us <= 0.3]])
    lam_hi = np.array([ev.lam_s(s) for s in ss])
    dlam_body = np.max(np.abs(np.concatenate([dlam_lo, [ev.lam_u(u) - ppf(u) for u in us[us > 0.3]]])))
    du_lo = np.max(np.abs(landau.cdf((np.array([ev._lam_lo(u) for u in us[us <= 0.3]]) - B) / A) - us[us <= 0.3]))
    du_hi = np.max(np.abs(landau.sf((lam_hi - B) / A) - ss) / 1.0)
    rel_tail = np.max(np.abs(lam_hi - isf(ss)) / isf(ss))
    lam_body = np.array([ev.lam_u(u) for u in np.linspace(UMIN, 0.999, 20001)])
    mono = bool(np.all(np.diff(lam_body) > 0) and np.all(np.diff(lam_hi[::-1]) > 0))
    worst = float(dlam_body)
    print(
        f"Landau fit: max|dlambda| (u<=0.99) {worst:.2e}, max|du| {max(du_lo, du_hi):.2e},"
        f" tail max rel {rel_tail:.2e}, monotone {mono}"
    )
    assert mono

    # Mean-matched cut table from the fitted evaluator.
    t_min, t_max = 1.0, -np.log(SMIN)
    lbs = np.linspace(LB_LO, LB_HI, NQ)
    q, dq = np.zeros(NQ), np.zeros(NQ)
    for i, lb in enumerate(lbs):
        t = brentq(lambda tt: trunc_mean(ev, tt) - lb, t_min, t_max, xtol=1e-13)
        s = np.exp(-t)
        m = lb
        dM_dt = s * (ev.lam_s(s) - m) / (1.0 - s)
        q[i] = t - lb
        dq[i] = 1.0 / dM_dt - 1.0
    # Check the Hermite interpolant of Q off the nodes: error in the sampler mean.
    h = lbs[1] - lbs[0]
    chk = np.linspace(LB_LO + 0.013, LB_HI - 0.017, 37)
    errs = []
    for lb in chk:
        j = min(int((lb - LB_LO) / h), NQ - 2)
        tt = (lb - lbs[j]) / h
        qi = (
            (2 * tt**3 - 3 * tt**2 + 1) * q[j]
            + (tt**3 - 2 * tt**2 + tt) * h * dq[j]
            + (-2 * tt**3 + 3 * tt**2) * q[j + 1]
            + (tt**3 - tt**2) * h * dq[j + 1]
        )
        errs.append(abs(trunc_mean(ev, lb + qi) - lb))
    mean_err = max(errs)
    print(f"cut table: Q in [{q.min():.6f}, {q.max():.6f}], max |<lambda>_trunc - lambda_bar| {mean_err:.2e}")
    lb_max = LB_HI  # above: cut held at t(LB_HI); the sampler mean is then LB_HI

    with open(HDR, "w") as f:
        f.write("/* GENERATED by tools/vavilov_fit/emit_landau.py — DO NOT EDIT.\n")
        f.write(" * Reproducible 1-D fit of the universal (DENLAN) Landau inverse CDF,\n")
        f.write(" * regenerated from the distribution by the tools/vavilov_fit scripts.\n")
        f.write(" * Based on an approach by Bjarne Thomsen, Dept. of Physics and Astronomy,\n")
        f.write(" * Aarhus University, Aarhus, Denmark (2012).  The coefficients are\n")
        f.write(" * OpenShieldHIT-specific, regenerated from the distribution by these scripts.\n")
        f.write(f" * Worst |lambda_fit - lambda_ref| for u <= 0.99: {worst:.2e}; worst |du| {max(du_lo, du_hi):.2e};\n")
        f.write(f" * upper tail (s >= {SMIN:.0e}) worst relative error {rel_tail:.2e}.\n")
        f.write(f" * Truncated-mean cut table: worst |<lambda> - lambda_bar| {mean_err:.2e}. */\n")
        f.write("#ifndef OSH_PHYSICS_STRAG_LANDAU_COEFFS_H\n")
        f.write("#define OSH_PHYSICS_STRAG_LANDAU_COEFFS_H\n\n")
        f.write(f"#define OSH_LAN_NB {len(BANDS)}\n#define OSH_LAN_MAXP {MAXP}\n")
        f.write(f"#define OSH_LAN_UMIN {UMIN:.1e}\n#define OSH_LAN_SMIN {SMIN:.1e}\n\n")
        f.write("/* Band ends in s = 1 - u: band b covers s down to osh_lan_slo[b]. */\n")
        f.write(f"static double const osh_lan_slo[] = {{{', '.join(fmt(b[0]) for b in BANDS)}}};\n")
        f.write("/* 0 = ln(-ln u), 1 = -ln(1-u), 2 = tail: 1/s + poly(-ln s). */\n")
        f.write(f"static int const osh_lan_kind[] = {{{', '.join(str(KIND[b[1]]) for b in BANDS)}}};\n")
        f.write(f"static int const osh_lan_deg[] = {{{', '.join(str(b[2]) for b in BANDS)}}};\n")
        f.write(f"static double const osh_lan_xmid[] = {{{', '.join(fmt(v) for v in xmid)}}};\n")
        f.write(f"static double const osh_lan_xhalf[] = {{{', '.join(fmt(v) for v in xhalf)}}};\n")
        flat = coefs.reshape(-1)
        f.write(f"static double const osh_lan_coef[{flat.size}] = {{\n")
        for i in range(0, flat.size, 4):
            f.write("    " + ", ".join(fmt(v) for v in flat[i : i + 4]) + ",\n")
        f.write("};\n\n")
        f.write("/* Mean-matched truncation: -ln(1 - u_max) = lambda_bar + Q(lambda_bar),\n")
        f.write(" * Q and dQ/dlambda_bar on a uniform lambda_bar grid (cubic Hermite). */\n")
        f.write(f"#define OSH_LAN_QN {NQ}\n#define OSH_LAN_Q_LB_LO {LB_LO!r}\n#define OSH_LAN_Q_LB_HI {lb_max!r}\n")
        f.write(f"static double const osh_lan_q[{NQ}] = {{\n")
        for i in range(0, NQ, 4):
            f.write("    " + ", ".join(fmt(v) for v in q[i : i + 4]) + ",\n")
        f.write("};\n")
        f.write(f"static double const osh_lan_dq[{NQ}] = {{\n")
        for i in range(0, NQ, 4):
            f.write("    " + ", ".join(fmt(v) for v in dq[i : i + 4]) + ",\n")
        f.write("};\n\n#endif /* OSH_PHYSICS_STRAG_LANDAU_COEFFS_H */\n")
    print("wrote", os.path.normpath(HDR))

    with open(FIX, "w") as f:
        f.write("# Universal Landau (DENLAN) inverse CDF lambda(u); OpenShieldHIT reference.\n")
        f.write("# lambda_denlan = (pi/2)*scipy.stats.landau.ppf(u) + b.  columns: u s=1-u lambda\n")
        rows = [(u, 1.0 - u, ppf(u)) for u in np.concatenate([np.geomspace(UMIN, 0.05, 16), np.linspace(0.06, 0.94, 30)])]
        rows += [(1.0 - s, s, isf(s)) for s in np.geomspace(0.05, SMIN, 20)]
        f.writelines(f"{u:.17e} {s:.17e} {lam:.12e}\n" for u, s, lam in rows)
    print("wrote", os.path.normpath(FIX))


if __name__ == "__main__":
    main()
