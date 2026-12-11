/* Unit tests for the energy-straggling kinematics helpers (ξ, E_max, κ, λ̄), the
 * STRAGG 2 mean-preservation property, and the Bohr Gaussian width.  Reference
 * values are hand-computed from the analytic definitions (proton, T = 200 MeV,
 * water-like Z/A), not copied from any tabulated third-party numbers. */

#include <math.h>
#include <stdio.h>
#include <string.h>

#include "physics/atomic/osh_physics_strag.h"
#include "test_assert.h"

/* Relative closeness with an absolute floor of 1, for near-zero comparands. */
static int approx(double a, double b, double rtol) {
    double s = fabs(b);
    return fabs(a - b) <= rtol * (s > 1.0 ? s : 1.0);
}

/* E_max = 2 mₑ β²γ² / (1 + 2γ mₑ/M + (mₑ/M)²); proton 200 MeV → 0.4815 MeV. */
static void test_emax_proton_200mev(void) {
    double beta2;
    double emax;
    double gamma;

    gamma = 1.0 + 200.0 / 938.272;
    beta2 = 1.0 - 1.0 / (gamma * gamma);
    emax = osh_physics_strag_emax(200.0, 938.272);
    ASSERT_TRUE(approx(emax, 0.4815, 3.0e-3));
    ASSERT_TRUE(approx(osh_physics_strag_emax_beta2(200.0, 938.272, beta2), emax, 1.0e-12));
    ASSERT_TRUE(osh_physics_strag_emax(-1.0, 938.272) == 0.0);
    ASSERT_TRUE(osh_physics_strag_emax(200.0, 0.0) == 0.0);
    ASSERT_TRUE(osh_physics_strag_emax_beta2(200.0, 938.272, 0.0) == 0.0);
}

/* ξ = (K/2)(Z/A)(z²/β²)·d; z=1, Z/A=0.5551, d=0.1 g/cm², β²=0.320525. */
static void test_xi_water_step(void) {
    double xi = osh_physics_strag_xi(1.0, 0.5551, 0.1, 0.320525);
    double xi2 = osh_physics_strag_xi(1.0, 0.5551, 0.2, 0.320525);
    ASSERT_TRUE(approx(xi, 0.026590, 3.0e-3));
    ASSERT_TRUE(approx(xi2, 2.0 * xi, 1.0e-9)); /* linear in thickness */
    ASSERT_TRUE(osh_physics_strag_xi(1.0, 0.5551, 0.1, 0.0) == 0.0);
    ASSERT_TRUE(osh_physics_strag_xi(0.0, 0.5551, 0.1, 0.320525) == 0.0);
}

/* κ = ξ / E_max → 0.0266 / 0.4815 ≈ 0.05522 (Vavilov regime). */
static void test_kappa(void) {
    double k = osh_physics_strag_kappa(0.026590, 0.481494);
    ASSERT_TRUE(approx(k, 0.055225, 3.0e-3));
    ASSERT_TRUE(osh_physics_strag_kappa(0.02, 0.0) == 0.0);
    ASSERT_TRUE(osh_physics_strag_kappa(0.0, 0.4) == 0.0);
}

/* λ̄ = −β² − ln κ + (γ_Euler − 1); β²=0.320525, κ=0.055225 → 2.1529. */
static void test_lambda_bar(void) {
    double lb = osh_physics_strag_lambda_bar(0.055225, 0.320525);
    ASSERT_TRUE(approx(lb, 2.1529, 1.0e-3));
    ASSERT_TRUE(approx(osh_physics_strag_lambda_bar_log(log(0.055225), 0.320525), lb, 1.0e-12));
    /* invalid κ returns NAN (not 0.0, which is a legitimate λ̄). */
    ASSERT_TRUE(isnan(osh_physics_strag_lambda_bar(0.0, 0.32)));
    ASSERT_TRUE(isnan(osh_physics_strag_lambda_bar_log(-INFINITY, 0.32)));
}

/* STRAGG 2 is mean-preserving on every branch: over u ∈ (0, 1) the sampled
 * fluctuation λ − ⟨λ⟩ averages to zero, so ⟨ΔE⟩ = ξ·⟨λ − ⟨λ⟩⟩ leaves the CSDA mean
 * loss unchanged.  κ covers the truncated Landau, both ends and the inside of
 * the Landau/Vavilov blend [1e-3, 2e-3), and the Vavilov range; β² includes values outside the fitted [0.05, 0.99]
 * (clamped). The average is a midpoint rule on a fine uniform u grid (issue #344). */
static void test_dlambda_mean_preserving(void) {
    static double const kappas[] = {0.0002, 0.000999, 0.001, 0.0015, 0.002, 0.005, 0.0101, 0.05, 1.0, 9.9};
    static double const beta2s[] = {0.01, 0.06, 0.3, 0.6, 0.99};
    size_t const n_kappa = sizeof(kappas) / sizeof(kappas[0]);
    size_t const n_beta2 = sizeof(beta2s) / sizeof(beta2s[0]);
    long const n_u = 100000L; /* midpoint-rule nodes over u ∈ (0, 1) */
    double const tol = 0.01;  /* |⟨ΔE⟩| / ξ */
    size_t ik;
    size_t ib;
    long iu;
    double log_kappa;
    double sum;  /* Σ (λ − ⟨λ⟩) over the u grid */
    double bias; /* ⟨ΔE⟩ / ξ for this (κ, β²) */
    double worst;

    worst = 0.0;
    for (ik = 0u; ik < n_kappa; ++ik) {
        log_kappa = log(kappas[ik]);
        for (ib = 0u; ib < n_beta2; ++ib) {
            sum = 0.0;
            for (iu = 0L; iu < n_u; ++iu) {
                sum += osh_physics_strag_dlambda_log(log_kappa, beta2s[ib], ((double) iu + 0.5) / (double) n_u);
            }
            bias = sum / (double) n_u;
            /* fabs(NaN) > x is false: catch a non-finite mean explicitly. */
            ASSERT_TRUE(isfinite(bias));
            if (fabs(bias) > tol) {
                fprintf(stderr,
                        "dlambda mean bias %+.4f xi at kappa=%g beta2=%g (tol %g)\n",
                        bias,
                        kappas[ik],
                        beta2s[ib],
                        tol);
            }
            if (fabs(bias) > worst) {
                worst = fabs(bias);
            }
        }
    }
    printf("dlambda_mean_preserving: worst |<dE>|/xi = %.3e\n", worst);
    ASSERT_TRUE(worst <= tol);
}

/* Bohr σ ∝ sqrt(d); guards on non-physical inputs. */
static void test_sigma_guards_and_scaling(void) {
    double s1;
    double s4;

    s1 = osh_physics_strag_sigma(1.0, 0.5551, 0.1, 0.320525);
    s4 = osh_physics_strag_sigma(1.0, 0.5551, 0.4, 0.320525);
    ASSERT_TRUE(s1 > 0.0);
    ASSERT_TRUE(approx(s4, 2.0 * s1, 1.0e-9));
    ASSERT_TRUE(osh_physics_strag_sigma(0.0, 0.5551, 0.1, 0.320525) == 0.0);
    ASSERT_TRUE(osh_physics_strag_sigma(1.0, 0.5551, 0.0, 0.320525) == 0.0);
    ASSERT_TRUE(osh_physics_strag_sigma(1.0, 0.5551, 0.1, 0.0) == 0.0);
}

/* The relativistic factor applies to variance: σ²/σ²_classical = γ²(1 − β²/2). */
static void test_sigma_relativistic_factor(void) {
    double beta2;
    double classical;
    double expected;
    double sigma;
    double variance_ratio;

    beta2 = 0.320525;
    sigma = osh_physics_strag_sigma(1.0, 0.5551, 0.1, beta2);
    classical = 0.396128 * sqrt(0.5551 * 0.1);
    variance_ratio = (sigma * sigma) / (classical * classical);
    expected = (1.0 - 0.5 * beta2) / (1.0 - beta2);
    ASSERT_TRUE(approx(sigma, 0.1037, 3.0e-3));
    ASSERT_TRUE(approx(variance_ratio, expected, 1.0e-12));
}

/* Mean of N(m, 1) truncated to [0, ∞): m + φ(m)/Φ(m), with Φ from erfc so it
 * keeps relative accuracy for m ≪ 0. */
static double trunc_mean(double m) {
    double phi;   /* standard normal density at m */
    double cdf_m; /* Φ(m) */

    phi = 0.3989422804014327 * exp(-0.5 * m * m); /* 1/√(2π) */
    cdf_m = 0.5 * erfc(-m / sqrt(2.0));
    return m + phi / cdf_m;
}

/* The zero-truncated Gaussian loss draw keeps the CSDA mean (#345): over the
 * whole tabulated range the truncated mean of N(m(a), 1) equals a, and the
 * shift joins the plain Gaussian (m = a) at the upper edge. */
static void test_gauss_trunc_shift_preserves_mean(void) {
    double a;     /* ΔE/σ */
    double m;     /* shifted untruncated mean, units of σ */
    double worst; /* worst relative error of the truncated mean */
    int i;

    worst = 0.0;
    for (i = 0; i <= 2000; ++i) {
        a = OSH_STRAG_GAUSS_TRUNC_A_LO
            + (OSH_STRAG_GAUSS_TRUNC_A_HI - OSH_STRAG_GAUSS_TRUNC_A_LO) * (double) i / 2000.0;
        m = osh_physics_strag_gauss_trunc_shift(a);
        ASSERT_TRUE(isfinite(m));
        worst = fmax(worst, fabs(trunc_mean(m) - a) / a);
    }
    ASSERT_TRUE(worst < 1.0e-6);

    /* Monotone: more mean loss needs a larger untruncated mean. */
    ASSERT_TRUE(osh_physics_strag_gauss_trunc_shift(0.5) < osh_physics_strag_gauss_trunc_shift(0.51));
    /* Negative μ for small a; ≈ a at the plain-Gaussian edge. */
    ASSERT_TRUE(osh_physics_strag_gauss_trunc_shift(0.1) < -5.0);
    ASSERT_TRUE(fabs(osh_physics_strag_gauss_trunc_shift(OSH_STRAG_GAUSS_TRUNC_A_HI * (1.0 - 1.0e-12))
                     - OSH_STRAG_GAUSS_TRUNC_A_HI)
                < 1.0e-5);
}

static int run_named_test(char const *name) {
    if (strcmp(name, "emax_proton_200mev") == 0) {
        test_emax_proton_200mev();
        return 0;
    }
    if (strcmp(name, "xi_water_step") == 0) {
        test_xi_water_step();
        return 0;
    }
    if (strcmp(name, "kappa") == 0) {
        test_kappa();
        return 0;
    }
    if (strcmp(name, "lambda_bar") == 0) {
        test_lambda_bar();
        return 0;
    }
    if (strcmp(name, "dlambda_mean_preserving") == 0) {
        test_dlambda_mean_preserving();
        return 0;
    }
    if (strcmp(name, "sigma_guards_and_scaling") == 0) {
        test_sigma_guards_and_scaling();
        return 0;
    }
    if (strcmp(name, "sigma_relativistic_factor") == 0) {
        test_sigma_relativistic_factor();
        return 0;
    }
    if (strcmp(name, "gauss_trunc_shift_preserves_mean") == 0) {
        test_gauss_trunc_shift_preserves_mean();
        return 0;
    }
    return 1;
}

int main(int argc, char *argv[]) {
    if (argc == 2) {
        return run_named_test(argv[1]);
    }
    test_emax_proton_200mev();
    test_xi_water_step();
    test_kappa();
    test_lambda_bar();
    test_dlambda_mean_preserving();
    test_sigma_guards_and_scaling();
    test_sigma_relativistic_factor();
    test_gauss_trunc_shift_preserves_mean();
    printf("All osh_physics_strag tests passed.\n");
    return 0;
}
