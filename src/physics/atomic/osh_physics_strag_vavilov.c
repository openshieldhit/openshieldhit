#include "physics/atomic/osh_physics_strag_vavilov.h"

#include <math.h>
#include <stddef.h>

#include "physics/atomic/osh_physics_strag_vavilov_coeffs.h"

static inline int _vav_basis(double log_kappa, double beta2, double t[OSH_VAV_NT]);
static inline double _vav_dlambda(int b, double const t[OSH_VAV_NT], double u);
static inline double _vav_mean(int b, double const t[OSH_VAV_NT]);

double osh_physics_strag_vavilov_lambda(double kappa, double beta2, double u) {
    if (kappa <= 0.0) {
        return osh_physics_strag_vavilov_lambda_log(-INFINITY, beta2, u);
    }
    return osh_physics_strag_vavilov_lambda_log(log(kappa), beta2, u);
}

double osh_physics_strag_vavilov_lambda_log(double log_kappa, double beta2, double u) {
    int b;                /* selected κ-band index (0..NKB-1)                */
    double t[OSH_VAV_NT]; /* Chebyshev product basis T_i(κ̂)·T_j(β̂) for (κ,β²) */

    /* The shipped coefficients are centred; add the mean back for the raw λ.
     * This costs one extra dot product, but only fixture/test callers need it. */
    b = _vav_basis(log_kappa, beta2, t);
    return _vav_dlambda(b, t, u) + _vav_mean(b, t);
}

double osh_physics_strag_vavilov_lambda_mean_log(double log_kappa, double beta2) {
    int b;                /* selected κ-band index (0..NKB-1)                */
    double t[OSH_VAV_NT]; /* Chebyshev product basis T_i(κ̂)·T_j(β̂) for (κ,β²) */

    b = _vav_basis(log_kappa, beta2, t);
    return _vav_mean(b, t);
}

double osh_physics_strag_vavilov_dlambda_log(double log_kappa, double beta2, double u) {
    int b;                /* selected κ-band index (0..NKB-1)                */
    double t[OSH_VAV_NT]; /* Chebyshev product basis T_i(κ̂)·T_j(β̂) for (κ,β²) */

    /* The mean is folded into the centred constant-term rows of osh_vav_coef_c,
     * so this hot-path entry costs exactly one λ evaluation. */
    b = _vav_basis(log_kappa, beta2, t);
    return _vav_dlambda(b, t, u);
}

/* Per-u-band transform x'(u); ids match emit_coeffs.py (0=-log u, 1=u, 2=-log(1-u)).
 *
 * logf/log1pf (single precision) are used deliberately, not log/log1p: the result
 * only feeds the band-normalised abscissa xn (~[-1,1]) of a fit whose own residual
 * is ~1e-3..0.2 lambda, so logf's ~1e-7 relative error is ~5 orders of magnitude
 * below the fit error — invisible in the output, but logf is markedly cheaper than
 * log, and this evaluator sits in the per-step transport hot path.  Everything else
 * stays double; only the transcendental is single precision. */
static double _vav_xform(double u, int kind) {
    switch (kind) {
    case 0:
        return -logf((float) u);
    case 1:
        return u;
    default:
        return -log1pf(-(float) u);
    }
}

/**
 * @brief Select the κ-band and build the Chebyshev product basis for (ln κ, β²).
 *
 * @details Both abscissae are clamped to [-1, 1], so an out-of-domain κ or β²
 * evaluates at the nearest fitted edge instead of extrapolating.  λ(u) and the
 * sampler mean ⟨λ⟩ use the same clamped basis, so the mean stays matched to the
 * function actually sampled, also outside the fitted domain.
 *
 * @param[in]  log_kappa  Natural logarithm of κ.
 * @param[in]  beta2      Projectile β².
 * @param[out] t          Basis, t[i*NBE + j] = T_i(κ̂)·T_j(β̂), same order as the fit.
 * @returns The κ-band index (0..OSH_VAV_NKB-1).
 */
static inline int _vav_basis(double log_kappa, double beta2, double t[OSH_VAV_NT]) {
    int b;                  /* selected κ-band index (0..NKB-1)                    */
    int i;                  /* κ Chebyshev order index (0..NKA-1)                  */
    int j;                  /* β Chebyshev order index (0..NBE-1)                  */
    double kn;              /* κ mapped to [-1,1]: normalised ln κ within the band */
    double bn;              /* β² mapped to [-1,1] over [BLO, BHI]                 */
    double tk[OSH_VAV_NKA]; /* Chebyshev polynomials T_i(kn), i = 0..NKA-1         */
    double tb[OSH_VAV_NBE]; /* Chebyshev polynomials T_j(bn), j = 0..NBE-1         */

    /* κ-band dispatch (last band catches all remaining κ).  Adjacent bands share
     * their edge (khlog[b] == klog[b+1]) and are fitted with λ continuous there,
     * so it does not matter which side an edge κ lands on (#343). */
    for (b = 0; b < OSH_VAV_NKB - 1; ++b) {
        if (log_kappa < osh_vav_khlog[b]) {
            break;
        }
    }
    /* Normalised ln-kappa within the band.  ln(klo), ln(khi) and 1/(ln-span) are
     * precomputed constants in the header, so callers that also need λ̄ can share
     * the single ln κ value instead of paying for a second log. */
    kn = (2.0 * log_kappa - osh_vav_klog[b] - osh_vav_khlog[b]) * osh_vav_kspan_inv[b];
    /* Fold a non-positive κ to the LOW fitted edge (κ→0 is the Landau limit):
     * ln(κ<0) is NaN, and the fmin/fmax clamp below would otherwise drop the
     * NaN and land on the high edge (ln 0 = -inf already clamps low correctly,
     * but κ<0 must be handled explicitly). */
    if (isnan(kn)) {
        kn = -1.0;
    }
    /* Clamp the Chebyshev abscissa to [-1,1]: a no-op for in-band κ, but for any
     * out-of-domain κ (the transport dispatcher only calls this for κ∈[0.01,10),
     * but keep the evaluator self-safe) it evaluates at the nearest fitted band
     * edge instead of extrapolating the polynomial. */
    kn = fmax(-1.0, fmin(1.0, kn));

    /* Same clamp for the β² abscissa: fitted over [OSH_VAV_BLO, OSH_VAV_BHI];
     * outside that, evaluate at the edge rather than extrapolate. */
    bn = (2.0 * beta2 - OSH_VAV_BLO - OSH_VAV_BHI) / (OSH_VAV_BHI - OSH_VAV_BLO);
    bn = fmax(-1.0, fmin(1.0, bn));

    /* Chebyshev product basis, same order as the fit: t[i*NBE + j]. */
    tk[0] = 1.0;
    tk[1] = kn;
    tk[2] = 2.0 * kn * kn - 1.0;
    tk[3] = (4.0 * kn * kn - 3.0) * kn;
    tb[0] = 1.0;
    tb[1] = bn;
    tb[2] = 2.0 * bn * bn - 1.0;
    for (i = 0; i < OSH_VAV_NKA; ++i) {
        for (j = 0; j < OSH_VAV_NBE; ++j) {
            t[(i * OSH_VAV_NBE) + j] = tk[i] * tb[j];
        }
    }
    return b;
}

/**
 * @brief Evaluate the centred λ(u) − ⟨λ⟩ in κ-band @p b from a prepared basis.
 *
 * @details Horner over the centred coefficients osh_vav_coef_c: the generator
 * subtracts the per-band mean projection osh_vav_mean from every u-band's
 * constant-term row (a_0 = Σ_i t[i]·c[0][i] is linear in the same basis), so
 * the centring is free at runtime.
 *
 * @param[in] b  κ-band index from @ref _vav_basis.
 * @param[in] t  Chebyshev product basis from @ref _vav_basis.
 * @param[in] u  Uniform deviate; clamped to [OSH_VAV_UMIN, OSH_VAV_UMAX].
 * @returns λ − ⟨λ⟩ (dimensionless).
 */
static inline double _vav_dlambda(int b, double const t[OSH_VAV_NT], double u) {
    int ub;             /* selected u-band index (0..NUB-1)                    */
    int k;              /* polynomial power in the Horner loop                 */
    int i;              /* Chebyshev-product / coefficient index (0..NT-1)     */
    double xn;          /* transformed u mapped to ~[-1,1] within the u-band   */
    double lam;         /* result: centred reduced Vavilov variable λ − ⟨λ⟩     */
    double const *creg; /* base of this (κ-band, u-band) region's coefficients */
    double const *ck;   /* coefficient row for the current polynomial power k  */
    double ak;          /* a_k(κ,β²) = Σ_i t[i]·c[k][i] — the k-th u-coefficient */

    if (u < OSH_VAV_UMIN) {
        u = OSH_VAV_UMIN;
    }
    if (u > OSH_VAV_UMAX) {
        u = OSH_VAV_UMAX;
    }

    /* u-band dispatch. */
    for (ub = 0; ub < OSH_VAV_NUB - 1; ++ub) {
        if (u <= osh_vav_uhi[ub]) {
            break;
        }
    }
    xn = (_vav_xform(u, osh_vav_ukind[ub]) - osh_vav_umid[ub]) / osh_vav_uhalf[ub];

    /* λ − ⟨λ⟩ = Horner in xn over powers 0..udeg; a_k = Σ_i t[i]·c[k][i]. */
    creg = &osh_vav_coef_c[(((size_t) b * OSH_VAV_NUB) + ub) * OSH_VAV_MAXP * OSH_VAV_NT];
    lam = 0.0;
    for (k = osh_vav_udeg[ub]; k >= 0; --k) {
        ak = 0.0;
        ck = creg + (size_t) k * OSH_VAV_NT;
        for (i = 0; i < OSH_VAV_NT; ++i) {
            ak += t[i] * ck[i];
        }
        lam = lam * xn + ak;
    }
    return lam;
}

/**
 * @brief Mean ⟨λ⟩ of this evaluator over u ∈ (0, 1) in κ-band @p b.
 *
 * @details The evaluator is a polynomial in xn whose coefficients are linear in
 * the basis, so its mean over u (including the clamped end masses) is the same
 * basis dotted with a per-band projection table, osh_vav_mean, that
 * tools/vavilov_fit/emit_coeffs.py integrates (to quadrature precision) from
 * the fitted coefficients.  Centring on it, rather than on the analytic λ̄ of
 * the untruncated distribution, removes the bias of the u-clamp and of the fit
 * (#344).  The hot path never calls this: the mean is already folded into
 * osh_vav_coef_c; it serves the uncentred λ and the mean accessor.
 *
 * @param[in] b  κ-band index from @ref _vav_basis.
 * @param[in] t  Chebyshev product basis from @ref _vav_basis.
 * @returns ⟨λ⟩ (dimensionless).
 */
static inline double _vav_mean(int b, double const t[OSH_VAV_NT]) {
    int i;           /* Chebyshev-product index (0..NT-1)           */
    double mean;     /* accumulated ⟨λ⟩                             */
    double const *m; /* this κ-band's row of the mean-projection table */

    m = &osh_vav_mean[(size_t) b * OSH_VAV_NT];
    mean = 0.0;
    for (i = 0; i < OSH_VAV_NT; ++i) {
        mean += t[i] * m[i];
    }
    return mean;
}
