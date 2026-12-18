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
from fit_vavilov import NBE, NKA, NT, clamped_u_moments, fit_uband_continuous, kbands_shared

HERE = os.path.dirname(__file__)
HDR = os.path.join(HERE, "..", "..", "src", "physics", "atomic", "osh_physics_strag_vavilov_coeffs.h")

BLO, BHI = 0.05, 0.99
# κ-bands share their boundary nodes and are fitted jointly with λ continuous
# across each shared edge (#343).  Five bands over the 22 cache nodes (5–6 nodes
# each) keep every band's κ-fit overdetermined for NKA = 4; with continuity
# imposed, three bands cost too much accuracy (worst fixture |Δλ| 0.33 vs 0.13).
NKB = 5
KIND_ID = {"nlog": 0, "u": 1, "nlog1mu": 2}
UBANDS = [(0.05, "nlog", 6), (0.60, "u", 5), (0.95, "nlog1mu", 6), (0.9951, "nlog1mu", 6)]
UMAX = 0.995  # runtime u clamp (upper); the lower clamp is the cache's U.min()
MAXP = max(m for _, _, m in UBANDS) + 1  # padded power count


def fmt(x):
    return f"{x:+.10e}"


def main():
    cache = np.load(os.path.join(HERE, "ref_cache.npz"))
    K, U = cache["kappa"], cache["u"]
    kbands = kbands_shared(K.size, NKB)
    klo = [float(K[ki[0]]) for ki in kbands]
    khi = [float(K[ki[-1]]) for ki in kbands]
    # Same ln-edges the C evaluator dispatches on (osh_vav_klog / osh_vav_khlog).
    klog = [float(np.log(v)) for v in klo]
    khlog = [float(np.log(v)) for v in khi]
    kspan_inv = [1.0 / (kh - kl) for kl, kh in zip(klog, khlog)]

    ulo = U.min()
    coef = np.zeros((NKB, len(UBANDS), MAXP, NT))
    umid = np.zeros(len(UBANDS))
    uhalf = np.zeros(len(UBANDS))
    worst = 0.0
    lo = ulo
    for ub, (uhi, kind, mdeg) in enumerate(UBANDS):
        ac, xm, xh, md, cres = fit_uband_continuous(cache, lo, uhi, kind, kbands, BLO, BHI, mdeg)
        assert cres < 1e-10, f"continuity constraint not met in u-band {ub}: {cres:.2e}"
        coef[:, ub, : mdeg + 1, :] = ac
        umid[ub], uhalf[ub] = xm, xh
        worst = max(worst, md)
        lo = uhi
    print(f"kappa-band edges: {[round(v, 4) for v in klo] + [round(khi[-1], 4)]}")
    print(f"worst maxdev(lambda) at fit nodes = {worst:.3e}")

    # Sampler mean over u ~ U(0, 1), per κ-band, as a projection onto the same
    # Chebyshev basis: ⟨λ⟩(κ,β²) = Σ_i T_i(κ̂,β̂) · mean[b][i], with
    # mean[b][i] = Σ_ub Σ_k coef[b,ub,k,i] · M[ub,k] and M the u-moments of the
    # clamped piecewise evaluator.  Exact for these coefficients; the transport
    # subtracts it instead of the analytic λ̄ to stay mean-preserving (#344).
    mom = clamped_u_moments([h for h, _, _ in UBANDS], [k for _, k, _ in UBANDS], umid, uhalf, MAXP, ulo, UMAX)
    mean_tab = np.einsum("bukt,uk->bt", coef, mom)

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
        return -np.log(u) if k == 0 else (u if k == 1 else -np.log1p(-u))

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
        tb = [1, bn, 2 * bn * bn - 1]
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
                1 - np.geomspace(5e-3, 0.05, 6),
            ]):
                jump = max(jump, abs(_eval(ke * (1 + 1e-9), be, uu) - _eval(ke * (1 - 1e-9), be, uu)))
    print(f"continuity: worst |lambda jump| across kappa-band edges = {jump:.3e}")
    assert jump < 1e-6, f"kappa-band edges not continuous: {jump:.3e}"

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

    # Cross-check the projected mean against a brute-force midpoint average of
    # the evaluator over u, at each band's own κ nodes (inside the band, where
    # _eval and C agree) and β² spanning the fitted range.
    nmid = 20000
    umidpts = (np.arange(nmid) + 0.5) / nmid
    mdev = 0.0
    for b, ki in enumerate(kbands):
        for ka in (K[ki[0]], K[ki[ki.size // 2]], K[ki[-1]]):
            for be in (BLO, 0.5 * (BLO + BHI), BHI):
                kn = (2 * np.log(ka) - np.log(klo[b]) - np.log(khi[b])) / (np.log(khi[b]) - np.log(klo[b]))
                bn = (2 * be - BLO - BHI) / (BHI - BLO)
                tk = [1, kn, 2 * kn * kn - 1, (4 * kn * kn - 3) * kn]
                tb = [1, bn, 2 * bn * bn - 1]
                t = np.array([tk[i] * tb[j] for i in range(NKA) for j in range(NBE)])
                brute = float(np.mean([_eval(ka, be, uu) for uu in umidpts]))
                mdev = max(mdev, abs(float(t @ mean_tab[b]) - brute))
    print(f"sampler mean: projection vs {nmid}-pt midpoint rule, worst = {mdev:.3e}")
    assert mdev < 1e-3, f"sampler-mean projection disagrees with brute force: {mdev:.3e}"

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
        f.write("/* xform id: 0=-log(u) 1=u 2=-log(1-u) ; beta2 norm range */\n")
        f.write(f"#define OSH_VAV_BLO {BLO:.6f}\n#define OSH_VAV_BHI {BHI:.6f}\n")
        f.write(f"#define OSH_VAV_UMIN {ulo:.10e}\n#define OSH_VAV_UMAX {UMAX}\n\n")

        def arr(name, vals, typ="double", fmtf=fmt):
            f.write(f"static {typ} const {name}[] = {{{', '.join(fmtf(v) for v in vals)}}};\n")

        # Precomputed per-band ln(klo), ln(khi) and 1/(ln(khi)-ln(klo)) so the
        # runtime forms the normalised ln-kappa with ONE log call, not three
        # logs of band constants on every (hot-path) sample.  Adjacent bands
        # share their edge: khlog[b] == klog[b+1] (#343).
        arr("osh_vav_klog", klog)
        arr("osh_vav_khlog", khlog)
        arr("osh_vav_kspan_inv", kspan_inv)
        arr("osh_vav_uhi", uhi)
        arr("osh_vav_ukind", ukind, "int", lambda v: str(int(v)))
        arr("osh_vav_udeg", udeg, "int", lambda v: str(int(v)))
        arr("osh_vav_umid", umid)
        arr("osh_vav_uhalf", uhalf)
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
