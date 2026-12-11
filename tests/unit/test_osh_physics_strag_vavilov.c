/* Validate the runtime Vavilov λ(u; κ, β²) evaluator against the committed
 * golden inverse-CDF fixture (tests/fixtures/vavilov/vavilov_ppf.csv), which was
 * generated from the exact Vavilov distribution at (κ, β²) nodes that are
 * independent of the fit's cache — so this also exercises interpolation. */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "physics/atomic/osh_physics_strag.h"
#include "physics/atomic/osh_physics_strag_vavilov.h"
#include "physics/atomic/osh_physics_strag_vavilov_coeffs.h"
#include "test_assert.h"

#ifndef OSH_TEST_FIXTURES_DIR
#define OSH_TEST_FIXTURES_DIR "tests/fixtures"
#endif

/* Max |λ_fit − λ_ref| tolerance on the main fixture (κ ∈ [0.01, 10],
 * u ∈ [1e-3, 0.995], Fourier route, nodes independent of the fit cache; it
 * includes κ inside the pre-#343 band gaps 0.08, 0.085, 0.8, 0.9).  The worst
 * residual, 0.028, sits in the high-loss tail at small κ, where λ is large;
 * the CDF-error test on the extension fixture below is the sharper check. */
#define VAV_TOL 0.05

/* CDF-error tolerance |Δu| ≈ |λ_fit − λ_ref| / (dλ/du) on the extension
 * fixture (κ ∈ [1.2e-3, 7], u from 2e-6 to 1 − 2e-6, saddle-point route):
 * the acceptance bound of the fit; measured worst 5.9e-5. */
#define VAV_DU_TOL 2.0e-4

static void test_vavilov_matches_fixture(void) {
    char path[1024];
    FILE *fp;
    char line[512];
    double kappa;
    double beta2;
    double u;
    double lam_ref;
    double worst = 0.0;
    long checked = 0;

    snprintf(path, sizeof(path), "%s/vavilov/vavilov_ppf.csv", OSH_TEST_FIXTURES_DIR);
    fp = fopen(path, "r");
    ASSERT_TRUE(fp != NULL);

    while (fgets(line, sizeof(line), fp)) {
        if (line[0] == '#' || line[0] == '\n') {
            continue;
        }
        if (sscanf(line, "%lf %lf %lf %lf", &kappa, &beta2, &u, &lam_ref) != 4) {
            continue;
        }
        double lam = osh_physics_strag_vavilov_lambda(kappa, beta2, u);
        double dev = fabs(lam - lam_ref);
        if (dev > worst) {
            worst = dev;
        }
        ASSERT_TRUE(dev < VAV_TOL);
        ++checked;
    }
    fclose(fp);
    ASSERT_TRUE(checked > 100);
    printf("vavilov: %ld fixture rows, worst |dlambda| = %.4f\n", checked, worst);
}

/* The CDF error over the whole fitted domain, both tails included. */
static void test_vavilov_matches_ext_fixture(void) {
    char path[1024];
    FILE *fp;
    char line[512];
    double kappa;
    double beta2;
    double u;
    double lam_ref;
    double slope; /* exact dλ/du at u */
    double du;
    double worst = 0.0;
    long checked = 0;

    snprintf(path, sizeof(path), "%s/vavilov/vavilov_ppf_ext.csv", OSH_TEST_FIXTURES_DIR);
    fp = fopen(path, "r");
    ASSERT_TRUE(fp != NULL);
    while (fgets(line, sizeof(line), fp)) {
        if (line[0] == '#' || line[0] == '\n') {
            continue;
        }
        if (sscanf(line, "%lf %lf %lf %lf %lf", &kappa, &beta2, &u, &lam_ref, &slope) != 5) {
            continue;
        }
        ASSERT_TRUE(slope > 0.0);
        du = fabs(osh_physics_strag_vavilov_lambda(kappa, beta2, u) - lam_ref) / slope;
        if (du > worst) {
            worst = du;
        }
        if (du >= VAV_DU_TOL) {
            fprintf(stderr, "vavilov ext: |du| = %.2e at kappa=%g beta2=%g u=%.9g\n", du, kappa, beta2, u);
        }
        ASSERT_TRUE(du < VAV_DU_TOL);
        ++checked;
    }
    fclose(fp);
    ASSERT_TRUE(checked > 200);
    printf("vavilov ext: %ld fixture rows, worst |du| = %.2e\n", checked, worst);
}

/* Sampler must be monotone increasing in u (a valid inverse CDF), tails
 * included: u from 1e-6 to 1 − 1e-6, stepped evenly in −ln u near 0, in u in
 * the body and in −ln(1 − u) near 1. */
static void test_vavilov_monotone_in_u(void) {
    double kappas[] = {1.1e-3, 0.004, 0.02, 0.1, 0.5, 2.0, 8.0};
    double betas[] = {0.06, 0.5, 0.97};
    size_t ki;
    size_t bi;

    for (ki = 0; ki < sizeof(kappas) / sizeof(kappas[0]); ++ki) {
        for (bi = 0; bi < sizeof(betas) / sizeof(betas[0]); ++bi) {
            double prev = -1e30;
            double u;
            double x;
            for (x = -log(1.0e-6); x > -log(0.005); x -= 0.01) {
                double lam = osh_physics_strag_vavilov_lambda(kappas[ki], betas[bi], exp(-x));
                ASSERT_TRUE(lam > prev);
                prev = lam;
            }
            for (u = 0.005; u <= 0.995; u += 0.001) {
                double lam = osh_physics_strag_vavilov_lambda(kappas[ki], betas[bi], u);
                ASSERT_TRUE(lam > prev);
                prev = lam;
            }
            for (x = -log(0.005); x < -log(1.0e-6); x += 0.01) {
                double lam = osh_physics_strag_vavilov_lambda(kappas[ki], betas[bi], -expm1(-x));
                ASSERT_TRUE(lam > prev);
                prev = lam;
            }
        }
    }
}

static void test_vavilov_log_kappa_matches_kappa(void) {
    double kappas[] = {0.02, 0.1, 0.5, 2.0, 8.0};
    double betas[] = {0.1, 0.5, 0.9};
    size_t ki;
    size_t bi;
    double by_kappa;
    double by_log;

    for (ki = 0; ki < sizeof(kappas) / sizeof(kappas[0]); ++ki) {
        for (bi = 0; bi < sizeof(betas) / sizeof(betas[0]); ++bi) {
            by_kappa = osh_physics_strag_vavilov_lambda(kappas[ki], betas[bi], 0.42);
            by_log = osh_physics_strag_vavilov_lambda_log(log(kappas[ki]), betas[bi], 0.42);
            ASSERT_TRUE(fabs(by_kappa - by_log) < 1.0e-12);
        }
    }
}

/* Physics guard for the mean correction (#344 review).  Transport centres on
 * the sampler's own mean ⟨λ⟩, which keeps ⟨ΔE⟩ exact but would also hide a bad
 * re-fit or a broken tail.  The generator fits the far-tail u-band under the
 * constraint ⟨λ⟩ = λ̄ = γ_E − 1 − β² − ln κ, so the centring constant is the
 * analytic Vavilov mean and the body of the distribution is not shifted by
 * the probability beyond the u clamp (which, unconstrained, gave a gap of
 * 0.0106 at κ = 1e-3 and a CDF error of up to 4e-4 from the shift).  Measured
 * worst gap ~1e-10; the tolerance leaves room for the projection quadrature. */
#define MEAN_TOL 1.0e-6

static void test_vavilov_mean_near_lambda_bar(void) {
    static double const betas[] = {0.05, 0.2, 0.4, 0.6, 0.8, 0.99}; /* fitted β² range */
    int const n_kappa = 800;                                        /* log-spaced κ ∈ [1e-3, 10) */
    int ik;
    size_t bi;
    int n_checked;
    double log_kappa;
    double dev; /* ⟨λ⟩_sampler − λ̄ */
    double worst;

    worst = 0.0;
    n_checked = 0;
    for (ik = 0; ik < n_kappa; ++ik) {
        log_kappa = log(1.0e-3) + (log(10.0) - log(1.0e-3)) * (double) ik / (double) n_kappa;
        for (bi = 0u; bi < sizeof(betas) / sizeof(betas[0]); ++bi) {
            dev = osh_physics_strag_vavilov_lambda_mean_log(log_kappa, betas[bi])
                  - osh_physics_strag_lambda_bar_log(log_kappa, betas[bi]);
            ASSERT_TRUE(isfinite(dev));
            if (fabs(dev) > MEAN_TOL) {
                fprintf(stderr,
                        "vavilov mean - lambda_bar = %+.2e at kappa=%g beta2=%g (tol %g)\n",
                        dev,
                        exp(log_kappa),
                        betas[bi],
                        MEAN_TOL);
            }
            if (fabs(dev) > worst) {
                worst = fabs(dev);
            }
            ++n_checked;
        }
    }
    printf("vavilov_mean_near_lambda_bar: %d points, worst |<lambda> - lambda_bar| = %.2e\n", n_checked, worst);
    ASSERT_TRUE(n_checked > 0);
    ASSERT_TRUE(worst <= MEAN_TOL);
}

/* λ is continuous in κ across every κ-band edge (#343).  Before the fix the
 * bands did not share nodes: κ between two bands was clamped to the next band's
 * edge, so λ was flat in κ there and jumped at the lower end.  Compare κ just
 * below and just above each internal edge over u and β² (including β² outside
 * the fitted range, where the β̂ clamp applies on both sides alike). */
#define EDGE_REL 1.0e-9
#define EDGE_TOL 1.0e-3

static void test_vavilov_continuous_across_kappa_bands(void) {
    static double const betas[] = {0.01, 0.05, 0.3, 0.6, 0.99, 0.999};
    int const n_u = 400; /* u grid over (0, 1), both clamped ends included */
    int b;
    int iu;
    size_t bi;
    double log_edge;
    double u;
    double below;
    double above;
    double jump;
    double worst;

    worst = 0.0;
    for (b = 0; b < OSH_VAV_NKB - 1; ++b) {
        /* Adjacent bands share their edge node. */
        ASSERT_TRUE(osh_vav_khlog[b] == osh_vav_klog[b + 1]);
        log_edge = osh_vav_khlog[b];
        for (bi = 0u; bi < sizeof(betas) / sizeof(betas[0]); ++bi) {
            for (iu = 0; iu < n_u; ++iu) {
                u = ((double) iu + 0.5) / (double) n_u;
                below = osh_physics_strag_vavilov_lambda_log(log_edge + log1p(-EDGE_REL), betas[bi], u);
                above = osh_physics_strag_vavilov_lambda_log(log_edge + log1p(EDGE_REL), betas[bi], u);
                jump = fabs(above - below);
                ASSERT_TRUE(isfinite(jump));
                if (jump > worst) {
                    worst = jump;
                }
                /* The centred hot-path value must be continuous too. */
                jump = fabs(osh_physics_strag_vavilov_dlambda_log(log_edge + log1p(EDGE_REL), betas[bi], u)
                            - osh_physics_strag_vavilov_dlambda_log(log_edge + log1p(-EDGE_REL), betas[bi], u));
                if (jump > worst) {
                    worst = jump;
                }
            }
        }
    }
    printf("vavilov_continuous_across_kappa_bands: worst jump = %.3e\n", worst);
    ASSERT_TRUE(worst < EDGE_TOL);
}

/* λ is continuous in u across every u-band edge: each band is fitted with its
 * lower edge value pinned to the band below. */
static void test_vavilov_continuous_across_u_bands(void) {
    static double const kappas[] = {1.1e-3, 0.004, 0.03, 0.3, 3.0, 9.9};
    static double const betas[] = {0.05, 0.5, 0.99};
    int ub;
    size_t ki;
    size_t bi;
    double e;
    double jump;
    double worst;

    worst = 0.0;
    for (ub = 0; ub < OSH_VAV_NUB - 1; ++ub) {
        e = osh_vav_uhi[ub];
        for (ki = 0u; ki < sizeof(kappas) / sizeof(kappas[0]); ++ki) {
            for (bi = 0u; bi < sizeof(betas) / sizeof(betas[0]); ++bi) {
                jump = fabs(osh_physics_strag_vavilov_lambda(kappas[ki], betas[bi], nextafter(e, 1.0))
                            - osh_physics_strag_vavilov_lambda(kappas[ki], betas[bi], e));
                if (jump > worst) {
                    worst = jump;
                }
            }
        }
    }
    printf("vavilov_continuous_across_u_bands: worst jump = %.3e\n", worst);
    ASSERT_TRUE(worst < EDGE_TOL);
}

static int run_named_test(char const *name) {
    if (strcmp(name, "vavilov_matches_fixture") == 0) {
        test_vavilov_matches_fixture();
        return 0;
    }
    if (strcmp(name, "vavilov_matches_ext_fixture") == 0) {
        test_vavilov_matches_ext_fixture();
        return 0;
    }
    if (strcmp(name, "vavilov_continuous_across_u_bands") == 0) {
        test_vavilov_continuous_across_u_bands();
        return 0;
    }
    if (strcmp(name, "vavilov_monotone_in_u") == 0) {
        test_vavilov_monotone_in_u();
        return 0;
    }
    if (strcmp(name, "vavilov_log_kappa_matches_kappa") == 0) {
        test_vavilov_log_kappa_matches_kappa();
        return 0;
    }
    if (strcmp(name, "vavilov_continuous_across_kappa_bands") == 0) {
        test_vavilov_continuous_across_kappa_bands();
        return 0;
    }
    if (strcmp(name, "vavilov_mean_near_lambda_bar") == 0) {
        test_vavilov_mean_near_lambda_bar();
        return 0;
    }
    return 1;
}

int main(int argc, char *argv[]) {
    if (argc == 2) {
        return run_named_test(argv[1]);
    }
    test_vavilov_matches_fixture();
    test_vavilov_matches_ext_fixture();
    test_vavilov_monotone_in_u();
    test_vavilov_log_kappa_matches_kappa();
    test_vavilov_continuous_across_kappa_bands();
    test_vavilov_continuous_across_u_bands();
    test_vavilov_mean_near_lambda_bar();
    printf("All osh_physics_strag_vavilov tests passed.\n");
    return 0;
}
