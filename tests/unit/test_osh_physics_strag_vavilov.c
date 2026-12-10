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

/* Max |λ_fit − λ_ref| tolerance.  After the reference-generation fix the fit is
 * accurate to <1e-3 λ where transport operates (κ≳0.1) and to ~0.07 for u≤0.99
 * across the whole grid; the worst ~0.20 is confined to the extreme high-loss
 * tail (u∈(0.99,0.995]) at small κ — a rare×rare, sub-keV region at the edge of
 * the sampler's range that the polynomial+Chebyshev form cannot fit tighter.
 * There OSH is still an order of magnitude closer to the exact Vavilov than the
 * reference libvav (verified: OSH ≤0.2 λ vs libvav 5–19 λ, the latter being
 * outside its own stated validity u≤0.990 for κ<0.04).  0.25 covers the worst
 * with headroom while still guarding against gross coefficient regressions. */
#define VAV_TOL 0.25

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

/* Sampler must be monotone increasing in u (a valid inverse CDF). */
static void test_vavilov_monotone_in_u(void) {
    double kappas[] = {0.02, 0.1, 0.5, 2.0, 8.0};
    double betas[] = {0.1, 0.5, 0.9};
    size_t ki;
    size_t bi;

    for (ki = 0; ki < sizeof(kappas) / sizeof(kappas[0]); ++ki) {
        for (bi = 0; bi < sizeof(betas) / sizeof(betas[0]); ++bi) {
            double prev = -1e30;
            double u;
            for (u = 0.005; u <= 0.99; u += 0.005) {
                double lam = osh_physics_strag_vavilov_lambda(kappas[ki], betas[bi], u);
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
 * re-fit or a broken tail.  The sampler mean must stay close to the analytic
 * Vavilov mean λ̄ = γ_E − 1 − β² − ln κ; the remaining gap is the clamped
 * high-loss tail (u ≤ OSH_VAV_UMAX), measured at −0.087 near κ = 0.01 and
 * ~1e-3 at large κ.  Tighten MEAN_TOL once the tail reaches u → 1 (step 4).
 *
 * κ between two fitted bands is skipped: there the evaluator clamps to the
 * neighbouring band edge, so ⟨λ⟩ belongs to a different κ (up to 0.33 off; issue
 * #343).  The gaps are read from the generated band edges, so this exclusion
 * disappears by itself once neighbouring bands share their boundary node. */
#define MEAN_TOL 0.1

static int kappa_in_band_gap(double log_kappa) {
    int b;

    for (b = 0; b < OSH_VAV_NKB - 1; ++b) {
        if (log_kappa > osh_vav_khlog[b] && log_kappa < osh_vav_klog[b + 1]) {
            return 1;
        }
    }
    return 0;
}

static void test_vavilov_mean_near_lambda_bar(void) {
    static double const betas[] = {0.05, 0.2, 0.4, 0.6, 0.8, 0.99}; /* fitted β² range */
    int const n_kappa = 600;                                        /* log-spaced κ ∈ [0.01, 10) */
    int ik;
    size_t bi;
    int n_checked;
    double log_kappa;
    double dev; /* ⟨λ⟩_sampler − λ̄ */
    double worst;

    worst = 0.0;
    n_checked = 0;
    for (ik = 0; ik < n_kappa; ++ik) {
        log_kappa = log(0.01) + (log(10.0) - log(0.01)) * (double) ik / (double) n_kappa;
        if (kappa_in_band_gap(log_kappa)) {
            continue;
        }
        for (bi = 0u; bi < sizeof(betas) / sizeof(betas[0]); ++bi) {
            dev = osh_physics_strag_vavilov_lambda_mean_log(log_kappa, betas[bi])
                  - osh_physics_strag_lambda_bar_log(log_kappa, betas[bi]);
            ASSERT_TRUE(isfinite(dev));
            if (fabs(dev) > MEAN_TOL) {
                fprintf(stderr,
                        "vavilov mean - lambda_bar = %+.4f at kappa=%g beta2=%g (tol %g)\n",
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
    printf("vavilov_mean_near_lambda_bar: %d points, worst |<lambda> - lambda_bar| = %.4f\n", n_checked, worst);
    ASSERT_TRUE(n_checked > 0);
    ASSERT_TRUE(worst <= MEAN_TOL);
}

static int run_named_test(char const *name) {
    if (strcmp(name, "vavilov_matches_fixture") == 0) {
        test_vavilov_matches_fixture();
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
    test_vavilov_monotone_in_u();
    test_vavilov_log_kappa_matches_kappa();
    test_vavilov_mean_near_lambda_bar();
    printf("All osh_physics_strag_vavilov tests passed.\n");
    return 0;
}
