#ifndef OSH_PHYSICS_STRAG_GAUSS_H
#define OSH_PHYSICS_STRAG_GAUSS_H

/**
 * @file osh_physics_strag_gauss.h
 *
 * @brief Gaussian (Bohr) energy-straggling width — the thick-absorber limit.
 *
 * @details
 * Energy straggling is the statistical spread in energy loss around the mean
 * predicted by the Bethe stopping-power formula.  The exact distribution is the
 * Vavilov distribution, which interpolates between the thick-absorber (Gaussian,
 * this file) and thin-absorber (Landau) limits.  This module implements the
 * Gaussian limit using Bohr's formula for the variance [Boh15, PDG34.2.2]:
 *
 *   σ²_Bohr = C_bohr × z_eff² × (Z/A) × d   [MeV²]
 *
 * where:
 *   C_bohr = K_bethe × m_e c²  (≈ 0.307075 × 0.511 = 0.1569 MeV² cm²/g)
 *   z_eff  = effective projectile charge (from osh_physics_bethe_z_eff())
 *   Z/A    = effective Z/A of the target [mol/g]
 *   d      = areal density of the step ρ·ds [g/cm²]
 *
 * The Gaussian approximation is accurate for thick absorbers (κ ≫ 1 in Vavilov's
 * notation).  The dispatcher (osh_physics_strag.h) selects it for κ ≳ 10 and
 * routes the intermediate/thin regimes to the Vavilov/Landau samplers.
 *
 * @par References
 * [Boh15] N. Bohr, Phil. Mag. 30, 581 (1915).  Straggling formula.
 * [PDG34.2.2] Zyla et al. (PDG), Prog. Theor. Exp. Phys. 2020, 083C01.
 */

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Compute the Gaussian (Bohr) standard deviation of energy loss.
 *
 * @details
 * Returns σ = sqrt(C_bohr × z_eff² × z_over_a × thickness_gcm2) · γ ·
 * sqrt(1 − β²/2) [MeV].  The caller draws the step's energy loss around the
 * CSDA mean loss ΔE with this width: from N(ΔE, σ²) when ΔE/σ is large, and from
 * the mean-preserving zero-truncated form otherwise (see
 * osh_physics_strag_gauss_trunc_shift()).
 *
 * @param[in] z_eff           Effective projectile charge (dimensionless).
 * @param[in] z_over_a        Effective Z/A of the target [mol/g].
 * @param[in] thickness_gcm2  Areal density of the step ρ·ds [g/cm²].
 * @param[in] beta2           Projectile β² (v²/c²), in (0, 1).
 *
 * @returns σ [MeV], always ≥ 0.
 */
double osh_physics_strag_sigma(double z_eff, double z_over_a, double thickness_gcm2, double beta2);

/**
 * Above this a = ΔE/σ the plain Gaussian N(ΔE, σ²) is used: its mass below zero
 * loss, Φ(−a) ≈ 3e-7, is negligible.
 */
#define OSH_STRAG_GAUSS_TRUNC_A_HI 5.0

/**
 * Below this a = ΔE/σ the zero-truncated Gaussian is replaced by its a → 0 limit,
 * the exponential distribution with mean ΔE (relative shape error ~a²/2).
 */
#define OSH_STRAG_GAUSS_TRUNC_A_LO 0.05

/**
 * @brief Untruncated mean, in units of σ, of the mean-preserving zero-truncated
 *        Gaussian energy-loss draw.
 *
 * @details
 * A Gaussian loss draw N(ΔE, σ²) that falls below zero would be an energy gain.
 * Clamping such draws to zero loss biases the mean loss upward by
 * σ·φ(a) − ΔE·Φ(−a), a = ΔE/σ (+8 % at a = 1; #345).  Instead the loss is drawn
 * from N(μ, σ²) truncated to [0, ∞), with μ = m·σ chosen so that the truncated
 * mean is exactly ΔE:
 *
 *   m + φ(m)/Φ(m) = a.
 *
 * The mean is preserved; the shape changes: the mode moves to max(μ, 0) and the
 * variance is smaller than σ² (it tends to ΔE², the exponential limit, as
 * a → 0).  m(a) is read from a generated table (cubic Hermite in a,
 * tools/vavilov_fit/emit_gauss_shift.py), relative error of the resulting mean
 * ≲ 1e-7.
 *
 * @param[in] a ΔE/σ, in [OSH_STRAG_GAUSS_TRUNC_A_LO, OSH_STRAG_GAUSS_TRUNC_A_HI].
 *              Larger values return @p a (no shift needed); smaller positive values
 *              return the asymptote −1/a + 2a.
 *
 * @returns m = μ/σ, negative for a ≲ 0.8.
 */
double osh_physics_strag_gauss_trunc_shift(double a);

#ifdef __cplusplus
}
#endif

#endif /* OSH_PHYSICS_STRAG_GAUSS_H */
