#include "physics/atomic/osh_physics_strag_gauss.h"

#include <math.h>

#include "physics/atomic/osh_physics_strag_gauss_trunc_coeffs.h"

/*
 * C_bohr = K_bethe × m_e c²
 *        = 0.307075 [MeV cm²/mol] × 0.511 [MeV]
 *        = 0.156917 [MeV² cm²/mol]
 *
 * Bohr variance:  σ² = C_bohr × z_eff² × (Z/A) × d × γ² × (1 − β²/2)   [MeV²]
 *                 σ  = sqrt(C_bohr) × z_eff × sqrt((Z/A) × d) × γ × sqrt(1 − β²/2)
 *
 * where d = ρ·ds is the areal density of the step [g/cm²] and Z/A is in
 * [mol/g], making σ² dimensionally consistent.
 *
 * The literal below equals sqrt(OSH_K_BETHE × OSH_ELECTRON_MASS_MEV) to five
 * digits; it is kept as a literal so the Gaussian result is unchanged by the
 * more precise electron mass now in const.h (used by the Vavilov/Landau path).
 *
 * Reference: PDG "Passage of Particles through Matter" eq. 34.14.
 */
#define BOHR_SQRT_C 0.396128 /* sqrt(K_bethe × m_e c²) = sqrt(0.156917)  [MeV·cm/√(mol/g)·√(g/cm²)] */

double osh_physics_strag_sigma(double z_eff, double z_over_a, double thickness_gcm2, double beta2) {
    if (z_eff <= 0.0 || z_over_a <= 0.0 || thickness_gcm2 <= 0.0 || beta2 <= 0.0 || beta2 >= 1.0) {
        return 0.0;
    }

    /*
     * σ = sqrt(C_bohr) × z_eff × sqrt((Z/A) × d × (1 − β²/2) / (1 − β²))
     *
     * This is algebraically the same as multiplying the classical σ by
     * γ × sqrt(1 − β²/2), but folds the relativistic variance factor into the
     * existing square root.
     */
    return BOHR_SQRT_C * z_eff * sqrt(z_over_a * thickness_gcm2 * (1.0 - 0.5 * beta2) / (1.0 - beta2));
}

double osh_physics_strag_gauss_trunc_shift(double a) {
    double step; /* uniform grid spacing in a */
    double t;    /* position within the interval, in [0, 1] */
    double t2;
    double t3;
    double g; /* interpolated g(a) = m(a) + 1/a */
    int i;    /* interval index */

    if (a >= OSH_STRAG_GT_A_HI) {
        return a;
    }
    if (a < OSH_STRAG_GT_A_LO) {
        return -1.0 / a + 2.0 * a;
    }

    step = (OSH_STRAG_GT_A_HI - OSH_STRAG_GT_A_LO) / (double) (OSH_STRAG_GT_N - 1);
    t = (a - OSH_STRAG_GT_A_LO) / step;
    i = (int) t;
    if (i > OSH_STRAG_GT_N - 2) {
        i = OSH_STRAG_GT_N - 2;
    }
    t -= (double) i;
    t2 = t * t;
    t3 = t2 * t;

    /* Cubic Hermite basis h00, h10, h01, h11 on [i, i+1]. */
    g = (2.0 * t3 - 3.0 * t2 + 1.0) * osh_strag_gt_g[i] + (t3 - 2.0 * t2 + t) * step * osh_strag_gt_dg[i]
        + (-2.0 * t3 + 3.0 * t2) * osh_strag_gt_g[i + 1] + (t3 - t2) * step * osh_strag_gt_dg[i + 1];
    return g - 1.0 / a;
}
