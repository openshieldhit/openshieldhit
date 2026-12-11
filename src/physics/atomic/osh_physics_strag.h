#ifndef OSH_PHYSICS_STRAG_H
#define OSH_PHYSICS_STRAG_H

/**
 * @file osh_physics_strag.h
 *
 * @brief Energy-straggling dispatcher and shared straggling kinematics.
 *
 * @details
 * Top-level module for the statistical spread in energy loss around the CSDA
 * mean.  It owns the shared kinematics (ξ, the maximum energy transfer E_max,
 * the Vavilov parameter κ = ξ/E_max, and the reduced-mean λ̄) and dispatches to
 * the per-model samplers, mirroring the multiple-scattering module split
 * (osh_physics_scat.h → highland/moliere):
 *
 *   - Gaussian (Bohr), κ ≥ 10           → osh_physics_strag_gauss.h
 *   - Vavilov, 2e-3 ≤ κ < 10            → osh_physics_strag_vavilov.h
 *   - Vavilov/Landau blend, 1e-3 ≤ κ < 2e-3
 *   - truncated Landau, κ < 1e-3        → osh_physics_strag_landau.h
 *
 * The per-model λ-samplers are pure functions of (κ, β², u) with no RNG or
 * mutable state, so the RNG draw lives in the caller/dispatcher and a batched
 * SoA form can be added later without touching call sites.
 *
 * @par References
 * PDG "Passage of Particles through Matter", Prog. Theor. Exp. Phys. 2020.
 * Vavilov, Sov. Phys. JETP 5, 749 (1957).  Landau, J. Phys. USSR 8, 201 (1944).
 */

#include "physics/atomic/osh_physics_strag_gauss.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Regime boundaries in the Vavilov parameter κ = ξ/E_max (STRAGG 2 auto-dispatch):
 * κ ≥ GAUSS → thick absorber, Bohr Gaussian (the GEANT3 GFLUCT threshold);
 * κ < LANDAU → thin absorber, mean-matched truncated Landau; in between, the
 * fitted exact Vavilov.  LANDAU sits a decade below the conventional 0.01:
 * there the Vavilov distribution still differs from any Landau form by
 * O(κ·e^{β²}) in u (~1e-2 at κ = 0.01), while the truncated-Landau error falls
 * to ≲ 3e-3 at 1e-3 and keeps falling ∝ κ (docs/physics/energy-straggling.md).
 * Over [LANDAU, BLEND] the two quantile functions are blended linearly in ln κ,
 * so the sampled distribution is continuous in κ. */
#define OSH_STRAG_KAPPA_GAUSS 10.0
#define OSH_STRAG_KAPPA_LANDAU 1.0e-3
#define OSH_STRAG_KAPPA_BLEND 2.0e-3
/* ln of the two lower boundaries, so the dispatcher compares against ln κ without a log call. */
#define OSH_STRAG_LOG_KAPPA_LANDAU (-6.9077552789821368)
#define OSH_STRAG_LOG_KAPPA_BLEND (-6.2146080984221914)

/** Energy-loss straggling model; integer values mirror enum
 *  osh_transport_straggling_mode. */
enum osh_strag_model {
    OSH_STRAG_OFF = 0,
    OSH_STRAG_GAUSSIAN = 1, /**< Bohr Gaussian (thick absorber). */
    OSH_STRAG_VAVILOV = 2,  /**< Vavilov; auto Gaussian/Landau by κ. */
    OSH_STRAG_URBAN = 3     /**< Reserved (G4 Urbán); not implemented. */
};

/**
 * @brief Landau/Vavilov width parameter ξ for the step [MeV].
 *
 * @details ξ = (K_bethe/2) · (Z/A) · (z_eff²/β²) · d, with d = ρ·ds the areal
 * density [g/cm²] and Z/A in [mol/g].
 *
 * @param[in] z_eff           Effective projectile charge (dimensionless).
 * @param[in] z_over_a        Effective Z/A of the target [mol/g].
 * @param[in] thickness_gcm2  Areal density of the step ρ·ds [g/cm²].
 * @param[in] beta2           Projectile β² (v²/c²), in (0, 1).
 * @returns ξ [MeV], or 0 for non-physical inputs.
 */
double osh_physics_strag_xi(double z_eff, double z_over_a, double thickness_gcm2, double beta2);

/**
 * @brief Maximum energy transfer to a target electron E_max (W_max) [MeV].
 *
 * @details E_max = 2·mₑc²·β²γ² / (1 + 2γ·mₑ/M + (mₑ/M)²), with γ = 1 + T/M and
 * β² = 1 − 1/γ².
 *
 * @param[in] t_kin_mev  Projectile kinetic energy T [MeV].
 * @param[in] mass_mev   Projectile rest mass M [MeV/c²].
 * @returns E_max [MeV], or 0 for non-physical inputs.
 */
double osh_physics_strag_emax(double t_kin_mev, double mass_mev);

/**
 * @brief Maximum energy transfer when projectile β² is already known.
 *
 * @details Same formula and units as @ref osh_physics_strag_emax, but avoids
 * recomputing β² in callers that already need it for ξ and the samplers.
 *
 * @param[in] t_kin_mev  Projectile kinetic energy T [MeV].
 * @param[in] mass_mev   Projectile rest mass M [MeV/c²].
 * @param[in] beta2      Projectile β² (v²/c²), in (0, 1).
 * @returns E_max [MeV], or 0 for non-physical inputs.
 */
double osh_physics_strag_emax_beta2(double t_kin_mev, double mass_mev, double beta2);

/**
 * @brief Vavilov straggling parameter κ = ξ / E_max.
 *
 * @param[in] xi     Width parameter ξ [MeV].
 * @param[in] e_max  Maximum energy transfer E_max [MeV].
 * @returns κ (dimensionless), or 0 when @p e_max ≤ 0.
 */
double osh_physics_strag_kappa(double xi, double e_max);

/**
 * @brief Reduced-mean λ̄ of the Vavilov/Landau variable for this step.
 *
 * @details λ̄ = −β² − ln κ + (γ_Euler − 1), the mean of the exact (untruncated)
 * Vavilov distribution.  The transport does not subtract λ̄ from sampled λ: the
 * samplers' own means differ from it (see @ref osh_physics_strag_dlambda_log).
 *
 * @param[in] kappa  Vavilov parameter κ (> 0).
 * @param[in] beta2  Projectile β².
 * @returns λ̄ (dimensionless).
 */
double osh_physics_strag_lambda_bar(double kappa, double beta2);

/**
 * @brief Reduced-mean λ̄ when ln κ is already known.
 *
 * @details Same formula as @ref osh_physics_strag_lambda_bar, but lets hot-path
 * callers share ln κ with the Vavilov sampler.
 *
 * @param[in] log_kappa  Natural logarithm of κ.
 * @param[in] beta2      Projectile β².
 * @returns λ̄ (dimensionless), or NAN for a non-finite @p log_kappa.
 */
double osh_physics_strag_lambda_bar_log(double log_kappa, double beta2);

/**
 * @brief Centred reduced fluctuation λ − ⟨λ⟩ for one STRAGG 2 step.
 *
 * @details Selects the λ-sampler by κ and centres it on its own mean, so the
 * caller forms ΔE = ξ·(λ − ⟨λ⟩) and the CSDA mean loss is preserved (#344):
 * - κ ≥ OSH_STRAG_KAPPA_BLEND: Vavilov; ⟨λ⟩ is that sampler's mean over
 *   u ∈ (0, 1), which the generator constrains to equal λ̄ (~1e-7·ξ residual
 *   from the runtime single-precision logf);
 * - κ < OSH_STRAG_KAPPA_LANDAU: Landau truncated where its mean equals the
 *   Vavilov λ̄ (osh_physics_strag_landau_dlambda_trunc), so ⟨λ⟩ = λ̄ and the
 *   loss peak sits where the Vavilov distribution puts it;
 * - in between: w·(Vavilov) + (1 − w)·(Landau) at the same u, w linear in ln κ;
 *   both terms have zero mean and are increasing in u, so the blend is too.
 * The transport's clamp of the exit energy to [cutoff, E₀] can still shift the
 * mean for steps whose draws it clips.
 * The Gaussian regime
 * (κ ≥ OSH_STRAG_KAPPA_GAUSS) is not handled here; it needs an RNG Gaussian draw
 * and stays with the caller.
 *
 * @param[in] log_kappa  Natural logarithm of κ (finite).
 * @param[in] beta2      Projectile β².
 * @param[in] u          Uniform deviate in (0, 1).
 * @returns λ − ⟨λ⟩ (dimensionless).
 */
double osh_physics_strag_dlambda_log(double log_kappa, double beta2, double u);

#ifdef __cplusplus
}
#endif

#endif /* OSH_PHYSICS_STRAG_H */
