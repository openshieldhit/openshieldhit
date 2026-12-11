#ifndef OSH_PHYSICS_STRAG_LANDAU_H
#define OSH_PHYSICS_STRAG_LANDAU_H

/**
 * @file osh_physics_strag_landau.h
 *
 * @brief Landau energy-straggling sampler (thin-absorber regime κ < 1e-3).
 *
 * @details
 * Returns the universal reduced Landau variable λ for a uniform deviate u, from
 * a reproducible fit of the standard (DENLAN/CERNLIB) Landau inverse CDF — the
 * κ→0 limit of the Vavilov distribution.  The Landau λ is universal (no κ or β²
 * dependence; those enter the energy-loss fluctuation only through ξ and λ̄), so
 * this is a 1-D piecewise polynomial in a transformed u, following an approach
 * by Bjarne Thomsen (Dept. of Physics and Astronomy, Aarhus University, Aarhus,
 * Denmark, 2012).  The coefficients (generated into
 * osh_physics_strag_landau_coeffs.h by tools/vavilov_fit) are
 * OpenShieldHIT-specific, regenerated from the distribution.
 *
 * Thin absorbers: the Landau distribution has no mean, the physical (Vavilov)
 * one does, because a single collision transfers at most E_max.  The sampler
 * therefore draws from the Landau truncated at u_max = 1 − s_cut, with the cut
 * placed so that the truncated mean equals the exact Vavilov mean λ̄(κ, β²)
 * (osh_physics_strag_landau_dlambda_trunc).  This reproduces both the mean loss
 * and the position of the loss peak; 1 − u_max ≈ C·κ·e^{β²}, C ≈ 0.97–1.0.
 *
 * Pure function of u: no RNG, no state (RNG draw stays in the caller).
 *
 * @par References
 * Landau, J. Phys. USSR 8, 201 (1944).  Kölbig & Schorr, Comput. Phys. Commun.
 * 31, 97 (1984) (the DENLAN convention this matches).
 */

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Universal Landau variable λ(u), untruncated.
 *
 * @param[in] u  Uniform deviate in (0, 1); clamped to the fitted range
 *               [OSH_LAN_UMIN, 1 − OSH_LAN_SMIN] = [1e-9, 1 − 1e-10].  The
 *               upper tail is fitted in the form λ = 1/s + P(−ln s), s = 1 − u.
 * @returns λ (dimensionless).
 */
double osh_physics_strag_landau_lambda(double u);

/**
 * @brief ln(1 − u_max) of the mean-matched Landau truncation.
 *
 * @details The cut u_max solves (1/u_max)·∫_0^{u_max} λ(u) du = λ̄ for this
 * evaluator; −ln(1 − u_max) = λ̄ + Q(λ̄) with Q tabulated by
 * tools/vavilov_fit/emit_landau.py (Q → 0.42278 for large λ̄).  λ̄ is held to the
 * tabulated range [OSH_LAN_Q_LB_LO, OSH_LAN_Q_LB_HI] = [1, 20].
 *
 * @param[in] lambda_bar Target mean λ̄.
 * @returns ln(1 − u_max) (negative).
 */
double osh_physics_strag_landau_cut_log_s(double lambda_bar);

/**
 * @brief Mean-preserving truncated-Landau fluctuation λ − λ̄.
 *
 * @details Draws λ = λ_Landau(u·u_max(λ̄)) and returns λ − λ̄.  Its mean over
 * u ∈ (0, 1) is zero to ~1e-8 for λ̄ in [1, 20] (κ ≳ 2e-9); outside that range
 * λ̄ is held to the nearest end, which keeps the mean zero.  The caller forms
 * ΔE = ξ·(λ − λ̄) and adds it to the CSDA mean loss.
 *
 * @param[in] lambda_bar Vavilov mean λ̄(κ, β²) = γ_E − 1 − β² − ln κ.
 * @param[in] u          Uniform deviate in [0, 1).
 * @returns λ − λ̄ (dimensionless).
 */
double osh_physics_strag_landau_dlambda_trunc(double lambda_bar, double u);

#ifdef __cplusplus
}
#endif

#endif /* OSH_PHYSICS_STRAG_LANDAU_H */
