"""Fit the rational + Chebyshev inverse-CDF coefficients to the exact Vavilov
reference (cached by gen_reference.py).  The coefficients are OpenShieldHIT-
specific, determined solely by the exact distribution; the runtime C evaluator
follows the vavinv *architecture* of Bjarne Thomsen (Aarhus University, Aarhus,
Denmark, 2012) — region branches; per region λ = P(x')/Q(x') with each
coefficient a 2-D Chebyshev sum in (κ, β) — regenerated from the distribution.

Per region: linearised rational least squares with IRLS reweighting (Loeb):
minimise Σ w·(λ·Q − P)², w = 1/Q_prev², Q normalised (constant term 1).  x' is
normalised to ~[-1,1] within each band to condition the least squares.
"""

import os

import numpy as np

HERE = os.path.dirname(__file__)
NKA = 4  # Chebyshev order in kappa (T0..T3), variable = normalised ln κ
NBE = 4  # Chebyshev order in beta  (T0..T3)
NT = NKA * NBE


def cheb(kn, bn):
    tk = [1.0, kn, 2 * kn * kn - 1, (4 * kn * kn - 3) * kn]
    tb = [1.0, bn, 2 * bn * bn - 1, (4 * bn * bn - 3) * bn]
    return np.array([tk[i] * tb[j] for i in range(NKA) for j in range(NBE)])


def xform(u, kind):
    """Per-u-band abscissa x'(u); ids in emit_coeffs.KIND_ID."""
    if kind == "nlog":
        return -np.log(u)
    if kind == "u":
        return u
    if kind == "1mu":
        return 1.0 - u
    if kind == "inv1mu":
        return 1.0 / (1.0 - u)
    if kind == "nlog1mu":
        return -np.log1p(-u)  # Linearises the Vavilov high-loss tail.
    if kind == "lnnlog":
        return np.log(-np.log(u))  # Low-loss tail: λ ≈ −ln(−ln u) + const.
    if kind == "sqrtnlog":
        return np.sqrt(-np.log(u))  # Low-loss side: Gaussian-like quantile ∝ √(−ln u).
    raise ValueError(kind)


def _norm_lnk(k, klo, khi):
    return (2 * np.log(k) - np.log(klo) - np.log(khi)) / (np.log(khi) - np.log(klo))


def fit_region(cache, u_lo, u_hi, kind, ki, blo, bhi, mdeg, ndeg, iters=8):
    if iters < 1:
        raise ValueError("fit_region requires at least one iteration")

    K, B, U, LAM = cache["kappa"], cache["beta2"], cache["u"], cache["lam"]
    klo, khi = K[ki[0]], K[ki[-1]]
    ui = np.where((U >= u_lo - 1e-12) & (U <= u_hi + 1e-12))[0]
    xall = xform(U[ui], kind)
    xmid = 0.5 * (xall.min() + xall.max())
    xhalf = 0.5 * (xall.max() - xall.min()) or 1.0

    def xn(u):
        return (xform(u, kind) - xmid) / xhalf

    kn_l, bn_l, x_l, lam = [], [], [], []
    for i in ki:
        kn = _norm_lnk(K[i], klo, khi) if khi > klo else 0.0
        for j in range(B.size):
            bn = (2 * B[j] - blo - bhi) / (bhi - blo)
            for m in ui:
                kn_l.append(kn)
                bn_l.append(bn)
                x_l.append(xn(U[m]))
                lam.append(LAM[i, j, m])
    lam = np.array(lam)
    x_l = np.array(x_l)
    T = np.array([cheb(a, b) for a, b in zip(kn_l, bn_l)])

    def solve(qprev):
        cols = [(x_l**k)[:, None] * T for k in range(mdeg + 1)]
        cols += [-(lam * x_l**k)[:, None] * T for k in range(1, ndeg + 1)]
        A = np.concatenate(cols, axis=1)
        w = 1.0 / np.maximum(np.abs(qprev), 1e-3)
        c, *_ = np.linalg.lstsq(A * w[:, None], lam * w, rcond=None)
        na = (mdeg + 1) * NT
        ac = c[:na].reshape(mdeg + 1, NT)
        bc = c[na:].reshape(ndeg, NT)
        Q = np.ones_like(lam)
        for k in range(1, ndeg + 1):
            Q = Q + (x_l**k) * (T @ bc[k - 1])
        return ac, bc, Q

    ac, bc, q = solve(np.ones_like(lam))
    for _ in range(1, iters):
        ac, bc, q = solve(q)

    md = 0.0
    for i in ki:
        kn = _norm_lnk(K[i], klo, khi) if khi > klo else 0.0
        for j in range(B.size):
            bn = (2 * B[j] - blo - bhi) / (bhi - blo)
            t = cheb(kn, bn)
            xx = xn(U[ui])
            P = sum((xx**k) * (t @ ac[k]) for k in range(mdeg + 1))
            Q = 1.0 + sum((xx**k) * (t @ bc[k - 1]) for k in range(1, ndeg + 1))
            md = max(md, float(np.max(np.abs(P / Q - LAM[i, j, ui]))))
    return ac, bc, md, xmid, xhalf


def clamped_u_moments(uhi, kinds, xmid, xhalf, maxp, umin, umax):
    """Integrate M[ub, k] = E_u[1{band(u)=ub} · xn_ub(u)^k] for u ~ U(0, 1).

    Clamp u to [umin, umax], then select the first band with u <= uhi[ub]
    or use the last band. The clamp puts masses of umin and 1 − umax at
    the lower and upper endpoints, respectively.

    The sampler is polynomial in xn with coefficients linear in c, so its
    mean is ⟨λ⟩ = Σ_ub Σ_k c[ub][k] · M[ub, k]. The quadrature evaluates xn
    in double precision. The Vavilov C evaluator uses logf and log1pf, leaving
    a residual of about 10⁻⁷ in the centered mean.
    """
    from scipy.integrate import quad

    def band_of(u):
        for ub in range(len(uhi) - 1):
            if u <= uhi[ub]:
                return ub
        return len(uhi) - 1

    def xn(u, ub):
        return (xform(u, kinds[ub]) - xmid[ub]) / xhalf[ub]

    M = np.zeros((len(uhi), maxp))
    lo = umin
    for ub in range(len(uhi)):
        hi = min(uhi[ub], umax) if ub < len(uhi) - 1 else umax
        if hi > lo:
            for k in range(maxp):
                M[ub, k], _ = quad(
                    lambda u, band, power: xn(u, band) ** power, lo, hi, args=(ub, k), epsabs=1e-14, epsrel=1e-12, limit=200
                )
        lo = max(lo, hi)
    b0, b1 = band_of(umin), band_of(umax)
    for k in range(maxp):
        M[b0, k] += umin * xn(umin, b0) ** k
        M[b1, k] += (1.0 - umax) * xn(umax, b1) ** k
    return M


def kbands_shared(nk, nbands):
    """Contiguous κ-index bands where neighbours share exactly one boundary node.

    Band b spans nodes edges[b]..edges[b+1] inclusive, so its upper fit edge is
    the next band's lower fit edge: no κ falls between two bands (#343)."""
    edges = np.round(np.linspace(0, nk - 1, nbands + 1)).astype(int)
    bands = [np.arange(edges[b], edges[b + 1] + 1) for b in range(nbands)]
    if min(b.size for b in bands) < NKA:
        raise ValueError(f"{nbands} κ-bands over {nk} nodes leave fewer than NKA={NKA} nodes in a band")
    return bands


def band_edge_values(coef, x_edge):
    """g[b, :] = Σ_k coef[b, k, :] · x_edge^k: the (κ̂, β̂) basis coefficients of λ
    at a u-band edge, x_edge being that edge's normalised abscissa in the band."""
    pw = x_edge ** np.arange(coef.shape[1])
    return np.einsum("bkt,k->bt", coef, pw)


def lambda_bar_projection(kbands, K, blo, bhi):
    """λ̄ = γ_E − 1 − β² − ln κ on the basis T_i(κ̂)·T_j(β̂) of each κ-band —
    exact, since ln κ and β² are linear in the normalised abscissae."""
    g = 0.5772156649015329
    out = np.zeros((len(kbands), NT))
    for b, ki in enumerate(kbands):
        lo, hi = np.log(K[ki[0]]), np.log(K[ki[-1]])
        out[b, 0] = g - 1.0 - 0.5 * (lo + hi) - 0.5 * (blo + bhi)  # T_0 T_0
        out[b, 1 * NBE + 0] = -0.5 * (hi - lo)  # T_1(κ̂) T_0
        out[b, 0 * NBE + 1] = -0.5 * (bhi - blo)  # T_0 T_1(β̂)
    return out


def fit_uband_continuous(cache, u_lo, u_hi, kind, kbands, blo, bhi, mdeg, pin=None, xrange=None, wpow=0.0, mean_con=None):
    """Least-squares polynomial fit of one u-band over all κ-bands jointly, with
    λ continuous across every shared κ-band edge.

    Each κ-band b has its own coefficients c_b[k][i·NBE + j] on the basis
    T_i(κ̂) T_j(β̂) xn^k, κ̂ normalised to [-1, 1] within the band.  At a shared
    edge κ̂ = +1 in band b and −1 in band b+1, so λ agrees there for every u and
    β² if, for each power k and β-order j,

        Σ_i c_b[k][i, j] · T_i(+1) = Σ_i c_{b+1}[k][i, j] · T_i(−1),
        T_i(+1) = 1,  T_i(−1) = (−1)^i.

    These linear equalities are imposed exactly by solving the least squares in
    the null space of the constraint matrix.  The sampler mean and the centred
    coefficients are linear in c, so they inherit the continuity.

    ``pin = g[nb, NT]`` additionally fixes λ at this band's lower u edge to the
    previous band's λ there (``band_edge_values``), for every κ and β², which
    makes λ continuous across the u-band edge as well.  ``xrange = (x_lo, x_hi)``
    sets the transformed-u range explicitly (the band edges), instead of taking
    it from the cache nodes inside the band.  ``wpow`` weights each residual by
    f^wpow, f = du/dλ the exact density at the node (from the tabulated λ(u)):
    wpow = 1 minimises the CDF error du ≈ f·|Δλ| rather than |Δλ|.
    ``mean_con = (m, target[nb, NT])`` imposes Σ_k c_b[k, :]·m[k] = target[b, :]:
    with m this band's u-moments, it fixes the band's contribution to the
    sampler mean for every κ and β².

    Returns (coef[nb, mdeg+1, NT], xmid, xhalf, maxdev at the fit nodes,
    constraint residual)."""
    from scipy.linalg import null_space

    K, B, U, LAM = cache["kappa"], cache["beta2"], cache["u"], cache["lam"]
    nb = len(kbands)
    npb = (mdeg + 1) * NT  # coefficients per κ-band
    ui = np.where((U >= u_lo - 1e-12) & (U <= u_hi + 1e-12))[0]
    xall = xform(U[ui], kind)
    xa, xb = xrange if xrange is not None else (xall.min(), xall.max())
    xmid = 0.5 * (xa + xb)
    xhalf = 0.5 * abs(xb - xa) or 1.0
    xn = (xall - xmid) / xhalf
    xpow = np.stack([xn**k for k in range(mdeg + 1)], axis=1)  # [n_u, mdeg+1]

    rows, rhs, wts = [], [], []
    for b, ki in enumerate(kbands):
        klo, khi = K[ki[0]], K[ki[-1]]
        for i in ki:
            kn = _norm_lnk(K[i], klo, khi)
            for j in range(B.size):
                t = cheb(kn, (2 * B[j] - blo - bhi) / (bhi - blo))
                blk = np.zeros((ui.size, nb * npb))
                blk[:, b * npb : (b + 1) * npb] = (xpow[:, :, None] * t[None, None, :]).reshape(ui.size, npb)
                rows.append(blk)
                rhs.append(LAM[i, j, ui])
                wts.append((1.0 / np.gradient(LAM[i, j], U)[ui]) ** wpow)
    A = np.concatenate(rows)
    y = np.concatenate(rhs)
    w = np.concatenate(wts)
    w = w / w.mean()

    C = []
    for b in range(nb - 1):
        for k in range(mdeg + 1):
            for j in range(NBE):
                r = np.zeros(nb * npb)
                for i in range(NKA):
                    r[b * npb + k * NT + i * NBE + j] = 1.0
                    r[(b + 1) * npb + k * NT + i * NBE + j] = -((-1.0) ** i)
                C.append(r)
    d = [0.0] * len(C)
    if pin is not None:
        xe = (xform(np.array([u_lo]), kind)[0] - xmid) / xhalf
        pw = xe ** np.arange(mdeg + 1)
        for b in range(nb):
            for t in range(NT):
                r = np.zeros(nb * npb)
                r[b * npb + np.arange(mdeg + 1) * NT + t] = pw
                C.append(r)
                d.append(pin[b, t])
    if mean_con is not None:
        m, target = mean_con
        for b in range(nb):
            for t in range(NT):
                r = np.zeros(nb * npb)
                r[b * npb + np.arange(mdeg + 1) * NT + t] = m[: mdeg + 1]
                C.append(r)
                d.append(target[b, t])
    C = np.array(C)
    d = np.array(d)
    if C.size:
        N = null_space(C)
        cp = np.linalg.lstsq(C, d, rcond=None)[0]
        z, *_ = np.linalg.lstsq((A @ N) * w[:, None], (y - A @ cp) * w, rcond=None)
        c = cp + N @ z
        cres = float(np.max(np.abs(C @ c - d)))
    else:
        c, *_ = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)
        cres = 0.0
    md = float(np.max(np.abs(A @ c - y)))
    return c.reshape(nb, mdeg + 1, NT), xmid, xhalf, md, cres


def kbands_by_index(nk, nbands, overlap=1):
    """Contiguous κ-index bands (>= NKA nodes each) with 1-node overlap."""
    edges = np.linspace(0, nk, nbands + 1).astype(int)
    bands = []
    for b in range(nbands):
        lo = max(0, edges[b] - (overlap if b else 0))
        hi = min(nk, edges[b + 1] + (overlap if b < nbands - 1 else 0))
        bands.append(np.arange(lo, hi))
    return bands


if __name__ == "__main__":
    cache = np.load(os.path.join(HERE, "ref_cache.npz"))
    K, U = cache["kappa"], cache["u"]
    ubands = [(U.min(), 0.05, "nlog"), (0.05, 0.6, "u"), (0.6, 0.95, "1mu"), (0.95, U.max(), "inv1mu")]
    degs = {"nlog": (4, 4), "u": (3, 3), "1mu": (4, 3), "inv1mu": (5, 5)}
    for ki in kbands_by_index(K.size, 3):
        for ulo, uhi, kind in ubands:
            m, n = degs[kind]
            ac, bc, md, _, _ = fit_region(cache, ulo, uhi, kind, ki, 0.05, 0.99, m, n)
            print(
                f"k[{K[ki[0]]:.3g},{K[ki[-1]]:.3g}] nk={ki.size:2d} "
                f"u[{ulo:.3g},{uhi:.3g}]({kind:6s}) deg({m},{n}): maxdev={md:.3e}"
            )
