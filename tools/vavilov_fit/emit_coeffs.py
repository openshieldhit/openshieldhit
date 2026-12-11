"""Fit all Vavilov regions and emit the committed C coefficient header.

Runtime form (pole-free polynomial special case of the vavinv rational, Q=1):
per (κ-band × u-band) region,
    λ(u; κ, β²) = Σ_{k=0..mdeg} a_k(κ,β) · xn^k ,
    a_k(κ,β)   = Σ_{i<NKA, j<NBE} c[k][i,j] · T_i(κ̂) T_j(β̂) ,
where κ̂ = normalised ln κ (band [klo,khi]), β̂ = normalised β² ([blo,bhi]),
xn = (x'(u) − xmid)/xhalf, x'(u) the per-u-band transform.  The fit follows an
approach by Bjarne Thomsen (Aarhus University, Aarhus, Denmark, 2012); the
coefficients are OpenShieldHIT-specific, regenerated from the exact Vavilov
reference.
"""

import os

import numpy as np
from fit_vavilov import (
    NBE,
    NKA,
    NT,
    band_edge_values,
    clamped_u_moments,
    fit_uband_continuous,
    kbands_shared,
    lambda_bar_projection,
    xform,
)

HERE = os.path.dirname(__file__)
HDR = os.path.join(HERE, "..", "..", "src", "physics", "atomic", "osh_physics_strag_vavilov_coeffs.h")

BLO, BHI = 0.05, 0.99
# κ-bands share their boundary nodes and are fitted jointly with λ continuous
# across each shared edge (#343).  Each band spans KB_NODES_STEP grid intervals,
# so on the geometric cache grid (21 nodes per decade) the bands are exactly
# uniform in ln κ, 3 per decade, and the runtime computes the band index instead
# of searching.  Fitting on every other node with 8 bands per 3 decades already
# held du ≤ 1.6e-4 on the held-out nodes; these bands are narrower and denser.
KB_NODES_STEP = 7
# u-band lookup: band of u from a table on (int)(u * NUBIN), then at most a few
# steps up for bins that contain an edge (only the top bin, 0.995 and UMAX).
NUBIN = 100
KIND_ID = {"nlog": 0, "u": 1, "nlog1mu": 2, "lnnlog": 3, "sqrtnlog": 4}
# Runtime u clamps: the fit reaches both tails, so the clamps move at most 1e-6
# of probability (the reference cache spans exactly [UMIN, UMAX]).
UMIN, UMAX = 1e-6, 1.0 - 1e-6
# (u_hi, transform, degree); each band's xn spans its edges exactly, and λ is
# pinned continuous across every u-band edge (fit_uband_continuous, pin=).  Many
# low-degree bands rather than few high-degree ones: bands cost nothing at run
# time, Horner terms do; the body (u in [0.01, 0.95], 94 % of draws) uses degree
# 4, about 5.1 terms per draw on average.  The √(−ln u) low side is exact for a
# Gaussian-like quantile and smooth for a Landau-like one.
UBANDS = [
    (0.01, "sqrtnlog", 6),
    (0.10, "sqrtnlog", 4),
    (0.30, "sqrtnlog", 4),
    (0.50, "u", 4),
    (0.70, "u", 4),
    (0.85, "nlog1mu", 4),
    (0.95, "nlog1mu", 4),
    (0.995, "nlog1mu", 5),
    (UMAX, "nlog1mu", 6),
]
MAXP = max(m for _, _, m in UBANDS) + 1  # padded power count


def fmt(x):
    return f"{x:+.10e}"


def main():
    cache = np.load(os.path.join(HERE, "ref_cache.npz"))
    K, U = cache["kappa"], cache["u"]
    assert (K.size - 1) % KB_NODES_STEP == 0, "cache κ grid must split into whole bands"
    NKB = (K.size - 1) // KB_NODES_STEP
    kbands = kbands_shared(K.size, NKB)
    assert all(ki[-1] - ki[0] == KB_NODES_STEP for ki in kbands)
    klo = [float(K[ki[0]]) for ki in kbands]
    khi = [float(K[ki[-1]]) for ki in kbands]
    # Same ln-edges the C evaluator dispatches on (osh_vav_klog / osh_vav_khlog).
    klog = [float(np.log(v)) for v in klo]
    khlog = [float(np.log(v)) for v in khi]
    kspan_inv = [1.0 / (kh - kl) for kl, kh in zip(klog, khlog)]

    assert np.isclose(U.min(), UMIN) and np.isclose(U.max(), UMAX), "cache u range must be [UMIN, UMAX]"
    ulo = UMIN
    coef = np.zeros((NKB, len(UBANDS), MAXP, NT))
    umid = np.zeros(len(UBANDS))
    uhalf = np.zeros(len(UBANDS))
    worst = 0.0
    # Band abscissa ranges are fixed by the band edges, so the u-moments of the
    # clamped evaluator are known before fitting.  The last band is fitted with
    # the sampler mean pinned to λ̄ for every κ and β²: the mean is then exact
    # without centring offsets, and the probability beyond UMAX is absorbed
    # into the far tail, where the density is ~1e-5.
    edges = [ulo] + [h for h, _, _ in UBANDS]
    for ub, (uhi, kind, _) in enumerate(UBANDS):
        xa, xb = (float(xform(np.array([v]), kind)[0]) for v in (edges[ub], uhi))
        umid[ub], uhalf[ub] = 0.5 * (xa + xb), 0.5 * abs(xb - xa)
    mom = clamped_u_moments([h for h, _, _ in UBANDS], [k for _, k, _ in UBANDS], umid, uhalf, MAXP, ulo, UMAX)
    lbar_tab = lambda_bar_projection(kbands, K, BLO, BHI)
    lo, pin = ulo, None
    for ub, (uhi, kind, mdeg) in enumerate(UBANDS):
        xr = (float(xform(np.array([lo]), kind)[0]), float(xform(np.array([uhi]), kind)[0]))
        mc = None
        if ub == len(UBANDS) - 1:
            done = np.einsum("bukt,uk->bt", coef[:, :ub], mom[:ub])
            mc = (mom[ub], lbar_tab - done)
        ac, xm, xh, md, cres = fit_uband_continuous(
            cache, lo, uhi, kind, kbands, BLO, BHI, mdeg, pin=pin, xrange=xr, mean_con=mc
        )
        assert cres < 1e-8, f"continuity constraint not met in u-band {ub}: {cres:.2e}"
        coef[:, ub, : mdeg + 1, :] = ac
        assert np.isclose(xm, umid[ub]) and np.isclose(xh, uhalf[ub]), "band abscissa range moved"
        worst = max(worst, md)
        pin = band_edge_values(ac, (xr[1] - xm) / xh)
        lo = uhi
    print(f"kappa-band edges: {[round(v, 4) for v in klo] + [round(khi[-1], 4)]}")
    print(f"worst maxdev(lambda) at fit nodes = {worst:.3e}")

    # Sampler mean over u ~ U(0, 1), per κ-band, as a projection onto the same
    # Chebyshev basis: ⟨λ⟩(κ,β²) = Σ_i T_i(κ̂,β̂) · mean[b][i], with
    # mean[b][i] = Σ_ub Σ_k coef[b,ub,k,i] · M[ub,k] and M the u-moments of the
    # clamped piecewise evaluator.  Exact for these coefficients (#344); the
    # last-band constraint above makes it equal the λ̄ projection.
    mean_tab = np.einsum("bukt,uk->bt", coef, mom)
    print(f"sampler mean minus lambda_bar projection: worst coefficient {np.max(np.abs(mean_tab - lbar_tab)):.2e}")

    # Centred coefficients: the Horner constant term is a_0 = Σ_i t_i · c[0][i],
    # so subtracting mean[b] from the constant-term row of every u-band of κ-band
    # b makes the runtime return λ − ⟨λ⟩ at exactly the cost of λ.  Only these
    # are shipped; the uncentred λ is recovered as centred + mean (tests only).
    coef_c = coef.copy()
    coef_c[:, :, 0, :] -= mean_tab[:, None, :]

    ukind = [KIND_ID[k] for _, k, _ in UBANDS]
    udeg = [m for _, _, m in UBANDS]
    uhi = [h for h, _, _ in UBANDS]

    # Independent validation on the fixture grid (κ, β² nodes disjoint from the
    # cache) — this catches between-node oscillation that node-only checks miss.
    # _eval mirrors osh_physics_strag_vavilov.c step by step: the same κ-band
    # dispatch on ln κ < khlog[b], the same clamps of u, κ̂ and β̂, the same
    # u-band dispatch.  (The C transform uses logf; that differs by ~1e-7.)
    def _xf(u, k):
        if k == 0:
            return -np.log(u)
        if k == 1:
            return u
        if k == 2:
            return -np.log1p(-u)
        if k == 3:
            return np.log(-np.log(u))
        return np.sqrt(-np.log(u))

    def _eval(ka, be, uu, cf=coef):
        uu = min(max(uu, ulo), UMAX)
        lk = np.log(ka)
        bb = 0
        while bb < NKB - 1 and not lk < khlog[bb]:
            bb += 1
        kn = min(1.0, max(-1.0, (2 * lk - klog[bb] - khlog[bb]) * kspan_inv[bb]))
        vb = 0
        while vb < len(UBANDS) - 1 and uu > uhi[vb]:
            vb += 1
        xn = (_xf(uu, ukind[vb]) - umid[vb]) / uhalf[vb]
        bn = min(1.0, max(-1.0, (2 * be - BLO - BHI) / (BHI - BLO)))
        tk = [1, kn, 2 * kn * kn - 1, (4 * kn * kn - 3) * kn]
        tb = [1, bn, 2 * bn * bn - 1, (4 * bn * bn - 3) * bn]
        t = [tk[i] * tb[j] for i in range(NKA) for j in range(NBE)]
        lam = 0.0
        for k in range(udeg[vb], -1, -1):
            lam = lam * xn + sum(t[i] * cf[bb, vb, k, i] for i in range(NT))
        return lam

    # Continuity across each shared κ-band edge, evaluated through the dispatch
    # (κ just below vs just above the edge) over u and β².  Exact by construction
    # up to coefficient round-off; the C unit test repeats this on the header.
    jump = 0.0
    for b in range(NKB - 1):
        ke = khi[b]
        for be in np.linspace(BLO, BHI, 7):
            for uu in np.concatenate([
                np.geomspace(ulo, 0.05, 8),
                np.linspace(0.06, 0.94, 23),
                1 - np.geomspace(1e-5, 0.05, 9),
            ]):
                jump = max(jump, abs(_eval(ke * (1 + 1e-9), be, uu) - _eval(ke * (1 - 1e-9), be, uu)))
    print(f"continuity: worst |lambda jump| across kappa-band edges = {jump:.3e}")
    assert jump < 1e-5, f"kappa-band edges not continuous: {jump:.3e}"
    ujump = 0.0
    for ue in uhi[:-1]:
        for ka in np.geomspace(0.0101, 9.9, 13):
            for be in np.linspace(BLO, BHI, 5):
                ujump = max(ujump, abs(_eval(ka, be, ue * (1 + 1e-12)) - _eval(ka, be, ue)))
    print(f"continuity: worst |lambda jump| across u-band edges = {ujump:.3e}")
    assert ujump < 1e-5, f"u-band edges not continuous: {ujump:.3e}"

    fx = os.path.join(HERE, "..", "..", "tests", "fixtures", "vavilov", "vavilov_ppf.csv")
    fdev = 0.0
    if os.path.exists(fx):
        with open(fx) as fh:
            for ln in fh:
                if ln.startswith("#") or not ln.strip():
                    continue
                ka, be, uu, lr = map(float, ln.split())
                fdev = max(fdev, abs(_eval(ka, be, uu) - lr))
    worst = max(worst, fdev)
    print(f"worst maxdev(lambda) on independent fixture grid = {fdev:.3e}")

    # Cross-check the projected mean against a brute-force average of the
    # evaluator over u, at each band's own κ nodes (inside the band, where _eval
    # and C agree) and β² spanning the fitted range.  Trapezoid on a grid that is
    # geometric towards both ends (the tails reach λ ~ 1e4 at small κ), plus the
    # clamped end masses.
    half = np.geomspace(UMIN, 0.5, 6000)
    ugrid = np.unique(np.concatenate([half, 1.0 - half[::-1]]))
    mdev = 0.0
    for b, ki in enumerate(kbands):
        for ka in (K[ki[0]], K[ki[ki.size // 2]], K[ki[-1]]):
            for be in (BLO, 0.5 * (BLO + BHI), BHI):
                kn = (2 * np.log(ka) - np.log(klo[b]) - np.log(khi[b])) / (np.log(khi[b]) - np.log(klo[b]))
                bn = (2 * be - BLO - BHI) / (BHI - BLO)
                tk = [1, kn, 2 * kn * kn - 1, (4 * kn * kn - 3) * kn]
                tb = [1, bn, 2 * bn * bn - 1, (4 * bn * bn - 3) * bn]
                t = np.array([tk[i] * tb[j] for i in range(NKA) for j in range(NBE)])
                lam = np.array([_eval(ka, be, uu) for uu in ugrid])
                brute = np.trapezoid(lam, ugrid) + UMIN * lam[0] + (1.0 - UMAX) * lam[-1]
                mdev = max(mdev, abs(float(t @ mean_tab[b]) - brute))
    print(f"sampler mean: projection vs {ugrid.size}-pt tail-graded trapezoid, worst = {mdev:.3e}")
    assert mdev < 1e-4, f"sampler-mean projection disagrees with brute force: {mdev:.3e}"

    with open(HDR, "w") as f:
        f.write("/* GENERATED by tools/vavilov_fit/emit_coeffs.py — DO NOT EDIT.\n")
        f.write(" * Reproducible polynomial+Chebyshev fit of the exact Vavilov distribution\n")
        f.write(" * (Vavilov 1957), regenerated from the distribution by the tools/vavilov_fit\n")
        f.write(" * scripts.  Based on an approach by Bjarne Thomsen, Dept. of Physics and\n")
        f.write(" * Astronomy, Aarhus University, Aarhus, Denmark (2012).  The coefficients are\n")
        f.write(" * OpenShieldHIT-specific, regenerated from the distribution by these scripts.\n")
        f.write(f" * Worst |lambda_fit - lambda_exact| over all regions: {worst:.2e}. */\n")
        f.write("#ifndef OSH_PHYSICS_STRAG_VAVILOV_COEFFS_H\n")
        f.write("#define OSH_PHYSICS_STRAG_VAVILOV_COEFFS_H\n\n")
        f.write(f"#define OSH_VAV_NKA {NKA}\n#define OSH_VAV_NBE {NBE}\n")
        f.write(f"#define OSH_VAV_NT {NT}\n#define OSH_VAV_NKB {NKB}\n")
        f.write(f"#define OSH_VAV_NUB {len(UBANDS)}\n#define OSH_VAV_MAXP {MAXP}\n\n")
        f.write("/* xform id: 0=-log(u) 1=u 2=-log(1-u) 3=log(-log(u)) 4=sqrt(-log(u)) ; beta2 norm range */\n")
        f.write(f"#define OSH_VAV_BLO {BLO:.6f}\n#define OSH_VAV_BHI {BHI:.6f}\n")
        f.write(f"#define OSH_VAV_UMIN {UMIN:.10e}\n#define OSH_VAV_UMAX {UMAX:.17g}\n\n")

        def arr(name, vals, typ="double", fmtf=fmt):
            f.write(f"static {typ} const {name}[] = {{{', '.join(fmtf(v) for v in vals)}}};\n")

        # Precomputed per-band ln(klo), ln(khi) and 1/(ln(khi)-ln(klo)) so the
        # runtime forms the normalised ln-kappa with ONE log call, not three
        # logs of band constants on every (hot-path) sample.  Adjacent bands
        # share their edge: khlog[b] == klog[b+1] (#343).
        kwidth = khlog[0] - klog[0]
        assert np.allclose(np.diff(klog), kwidth, rtol=1e-12), "κ-bands must be uniform in ln κ"
        f.write("/* κ-band b covers ln κ in [KLOG0 + b/KBAND_INV, KLOG0 + (b+1)/KBAND_INV). */\n")
        f.write(f"#define OSH_VAV_KLOG0 ({klog[0]:+.17e})\n#define OSH_VAV_KBAND_INV ({1.0 / kwidth:+.17e})\n")
        f.write(f"#define OSH_VAV_NUBIN {NUBIN}\n\n")
        arr("osh_vav_klog", klog)
        arr("osh_vav_khlog", khlog)
        arr("osh_vav_kspan_inv", kspan_inv)
        arr("osh_vav_uhi", uhi)
        arr("osh_vav_ukind", ukind, "int", lambda v: str(int(v)))
        arr("osh_vav_udeg", udeg, "int", lambda v: str(int(v)))
        arr("osh_vav_umid", umid)
        arr("osh_vav_uhalf_inv", [1.0 / v for v in uhalf])
        # First band whose upper edge is above the bin's lower edge.
        ubin = [next(ub for ub, h in enumerate(uhi) if h > k / NUBIN or ub == len(uhi) - 1) for k in range(NUBIN)]
        f.write("/* u-band of the bin (int)(u * NUBIN); bins containing an edge step up at run time. */\n")
        arr("osh_vav_ubin", ubin, "unsigned char", lambda v: str(int(v)))
        f.write("\n/* Sampler mean over u in (0,1): <lambda> = sum_i t[i]*mean[kband][i] */\n")
        flatm = mean_tab.reshape(-1)
        f.write(f"static double const osh_vav_mean[{flatm.size}] = {{\n")
        f.writelines("    " + ", ".join(fmt(v) for v in flatm[i : i + 6]) + ",\n" for i in range(0, flatm.size, 6))
        f.write("};\n")
        f.write("\n/* CENTRED coefficients, coef[kband][uband][power][cheb_term], flat row-major:\n")
        f.write(" * the power-0 rows have osh_vav_mean[kband] subtracted, so Horner over these\n")
        f.write(" * yields lambda - <lambda>; add the mean back for the uncentred lambda. */\n")
        flat = coef_c.reshape(-1)
        f.write(f"static double const osh_vav_coef_c[{flat.size}] = {{\n")
        f.writelines("    " + ", ".join(fmt(v) for v in flat[i : i + 6]) + ",\n" for i in range(0, flat.size, 6))
        f.write("};\n\n#endif /* OSH_PHYSICS_STRAG_VAVILOV_COEFFS_H */\n")
    print("wrote", os.path.normpath(HDR))


if __name__ == "__main__":
    main()
