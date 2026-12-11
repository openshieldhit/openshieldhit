#ifndef OSH_PHYSICS_STRAG_VAVILOV_H
#define OSH_PHYSICS_STRAG_VAVILOV_H

/**
 * @file osh_physics_strag_vavilov.h
 *
 * @brief Vavilov energy-straggling sampler (intermediate regime 1e-3 ≤ κ < 10).
 *
 * @details
 * Returns the reduced Vavilov variable λ for a uniform deviate u, from a
 * reproducible fit of the exact Vavilov distribution (Vavilov, Sov. Phys. JETP
 * 5, 749 (1957)).  The fit follows an approach by Bjarne Thomsen (Dept. of
 * Physics and Astronomy, Aarhus University, Aarhus, Denmark, 2012): region
 * branches in (u, κ); per region a polynomial in a transformed u (the pole-free
 * Q=1 special case of the rational form) whose coefficients are 2-D Chebyshev
 * sums in (ln κ, β²).  The coefficients (generated into
 * osh_physics_strag_vavilov_coeffs.h by tools/vavilov_fit) are
 * OpenShieldHIT-specific, regenerated from the distribution.
 *
 * The caller forms the energy-loss fluctuation ΔE = ξ·(λ − ⟨λ⟩) and adds it to
 * the CSDA mean loss, with ⟨λ⟩ the mean of this sampler (see
 * osh_physics_strag_vavilov_lambda_mean_log and osh_physics_strag.h for ξ).
 *
 * Pure function of (κ, β², u): no RNG, no state — the RNG draw stays in the
 * caller so a batched SoA form can be added without changing call sites.
 */

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Reduced Vavilov variable λ(u; κ, β²).
 *
 * @param[in] kappa  Vavilov parameter κ ∈ [1e-3, 10]; outside this range the
 *                   normalised Chebyshev abscissa is clamped, so evaluation
 *                   falls back to the nearest fitted band edge rather than
 *                   extrapolating (κ ≤ 0 also folds to the low edge).
 * @param[in] beta2  Projectile β², fitted over [OSH_VAV_BLO, OSH_VAV_BHI];
 *                   values outside are likewise clamped to the fitted edge.
 * @param[in] u      Uniform deviate in (0, 1); clamped to the fitted range
 *                   [OSH_VAV_UMIN, OSH_VAV_UMAX] = [1e-6, 1 − 1e-6].
 * @returns λ (dimensionless).
 */
double osh_physics_strag_vavilov_lambda(double kappa, double beta2, double u);

/**
 * @brief Reduced Vavilov variable λ(u; ln κ, β²).
 *
 * @details Equivalent to @ref osh_physics_strag_vavilov_lambda, but accepts
 * precomputed ln κ so callers can share it with λ̄.
 *
 * @param[in] log_kappa  Natural logarithm of κ.
 * @param[in] beta2      Projectile β², fitted over [OSH_VAV_BLO, OSH_VAV_BHI].
 * @param[in] u          Uniform deviate in (0, 1); clamped to the fitted range.
 * @returns λ (dimensionless).
 */
double osh_physics_strag_vavilov_lambda_log(double log_kappa, double beta2, double u);

/**
 * @brief Mean ⟨λ⟩ of this sampler over u ∈ (0, 1) at (ln κ, β²).
 *
 * @details The mean of the function actually sampled — the fitted polynomial
 * with u clamped to [OSH_VAV_UMIN, OSH_VAV_UMAX] and κ, β² clamped to the fitted
 * domain.  The generator fits the far-tail u-band under the constraint that
 * this mean equals the analytic Vavilov mean λ̄ = γ_E − 1 − β² − ln κ for every
 * (κ, β²) in the fitted domain, so the two agree to ~1e-10; outside the domain
 * the clamped basis returns the mean at the nearest edge.
 * Integrated from the shipped coefficients by tools/vavilov_fit; matches the
 * runtime (single-precision log transform) to ~1e-7.
 *
 * @param[in] log_kappa  Natural logarithm of κ.
 * @param[in] beta2      Projectile β².
 * @returns ⟨λ⟩ (dimensionless).
 */
double osh_physics_strag_vavilov_lambda_mean_log(double log_kappa, double beta2);

/**
 * @brief Centred sample λ(u) − ⟨λ⟩ at (ln κ, β²).
 *
 * @details Same as @ref osh_physics_strag_vavilov_lambda_log minus
 * @ref osh_physics_strag_vavilov_lambda_mean_log, at the cost of a single λ
 * evaluation: the generator folds the mean into the shipped (centred)
 * coefficients.  Averages to zero over u, so ΔE = ξ·(λ − ⟨λ⟩) preserves the
 * CSDA mean loss.  This is the transport hot-path entry.
 *
 * @param[in] log_kappa  Natural logarithm of κ.
 * @param[in] beta2      Projectile β².
 * @param[in] u          Uniform deviate in (0, 1).
 * @returns λ − ⟨λ⟩ (dimensionless).
 */
double osh_physics_strag_vavilov_dlambda_log(double log_kappa, double beta2, double u);

#ifdef __cplusplus
}
#endif

#endif /* OSH_PHYSICS_STRAG_VAVILOV_H */
