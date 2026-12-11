/* Validate the runtime universal-Landau λ(u) evaluator against the committed
 * golden fixture (tests/fixtures/vavilov/landau_ppf.csv), our clean-room
 * DENLAN reference. */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "physics/atomic/osh_physics_strag_landau.h"
#include "test_assert.h"

#ifndef OSH_TEST_FIXTURES_DIR
#define OSH_TEST_FIXTURES_DIR "tests/fixtures"
#endif

/* Fit worst is ~6e-5 in λ below the tail, ~3e-6 relative in the 1/s tail. */
#define LAN_TOL 1.0e-3
#define LAN_TAIL_RTOL 1.0e-4

static void test_landau_matches_fixture(void) {
    char path[1024];
    FILE *fp;
    char line[256];
    double u;
    double s_ref; /* 1 − u as written (exact; the C side recomputes it from u) */
    double lam_ref;
    double worst = 0.0;
    long checked = 0;

    snprintf(path, sizeof(path), "%s/vavilov/landau_ppf.csv", OSH_TEST_FIXTURES_DIR);
    fp = fopen(path, "r");
    ASSERT_TRUE(fp != NULL);

    while (fgets(line, sizeof(line), fp)) {
        double lam;
        double dev;
        if (line[0] == '#' || line[0] == '\n') {
            continue;
        }
        if (sscanf(line, "%lf %lf %lf", &u, &s_ref, &lam_ref) != 3) {
            continue;
        }
        lam = osh_physics_strag_landau_lambda(u);
        dev = fabs(lam - lam_ref);
        if (lam_ref > 100.0) {
            /* Deep tail: 1 − u in double carries ~1e-16/s relative error. */
            dev = dev / lam_ref * (LAN_TOL / LAN_TAIL_RTOL);
        }
        if (dev > worst) {
            worst = dev;
        }
        ASSERT_TRUE(dev < LAN_TOL);
        ++checked;
    }
    fclose(fp);
    ASSERT_TRUE(checked > 60);
    printf("landau: %ld fixture rows, worst |dlambda| = %.4f\n", checked, worst);
}

static void test_landau_monotone_in_u(void) {
    double prev = -1e30;
    double u;
    double x; /* −ln(1 − u), to step through the upper tail */
    for (u = 1.0e-9; u < 1.0e-3; u *= 1.05) {
        double lam = osh_physics_strag_landau_lambda(u);
        ASSERT_TRUE(lam > prev);
        prev = lam;
    }
    for (u = 1.0e-3; u <= 0.99; u += 0.002) {
        double lam = osh_physics_strag_landau_lambda(u);
        ASSERT_TRUE(lam > prev);
        prev = lam;
    }
    for (x = -log(1.0 - 0.99) + 0.01; x < 23.0; x += 0.01) {
        double lam = osh_physics_strag_landau_lambda(-expm1(-x));
        ASSERT_TRUE(lam > prev);
        prev = lam;
    }
}

/* ∫_0^1 (λ − λ̄) du of the truncated sampler, by composite Simpson in
 * y = ln x, x = −ln(1 − u) (du = e^{−x}·x dy): smooth and bounded in y, both at
 * u → 0, where λ(u) varies like −ln(−ln u), and through the 1/s upper tail.
 * The range y < ln(1e-12) holds u < 1e-12 and is negligible. */
static double trunc_mean_offset(double lambda_bar) {
    int const n = 200000;                   /* even number of Simpson intervals */
    double const ylo = -27.631021115928547; /* ln(1e-12) */
    double const yhi = 4.0943445622221004;  /* ln(60)    */
    double h;
    double sum;
    double x;
    double w;
    int i;

    h = (yhi - ylo) / (double) n;
    sum = 0.0;
    for (i = 0; i <= n; ++i) {
        x = exp(ylo + h * (double) i);
        w = (i == 0 || i == n) ? 1.0 : ((i % 2) ? 4.0 : 2.0);
        sum += w * osh_physics_strag_landau_dlambda_trunc(lambda_bar, -expm1(-x)) * exp(-x) * x;
    }
    return sum * h / 3.0;
}

/* The truncation is placed so that the sampler's mean is the Vavilov λ̄. */
static void test_landau_trunc_mean_preserving(void) {
    double const lbs[] = {2.0, 3.19, 4.13, 6.4, 11.5, 19.0};
    double m;
    size_t i;

    for (i = 0; i < sizeof(lbs) / sizeof(lbs[0]); ++i) {
        m = trunc_mean_offset(lbs[i]);
        printf("landau trunc: lambda_bar %.2f  <lambda> - lambda_bar = %+.2e\n", lbs[i], m);
        ASSERT_TRUE(fabs(m) < 1.0e-6);
    }
}

/* Cut position: 1 − u_max ≈ C·κ·e^{β²} with C ≈ 0.99 (κ = 0.01, β² = 0.05) and
 * C ≈ 0.974 (κ = 0.01, β² = 0.99); λ̄ = γ_E − 1 − β² − ln κ. */
static void test_landau_cut_position(void) {
    double const g = 0.57721566490153286;
    double s_cut;

    s_cut = exp(osh_physics_strag_landau_cut_log_s(g - 1.0 - 0.05 - log(0.01)));
    ASSERT_TRUE(fabs(s_cut / (0.01 * exp(0.05)) - 0.9897) < 2.0e-3);
    s_cut = exp(osh_physics_strag_landau_cut_log_s(g - 1.0 - 0.99 - log(0.01)));
    ASSERT_TRUE(fabs(s_cut / (0.01 * exp(0.99)) - 0.9743) < 2.0e-3);
}

static int run_named_test(char const *name) {
    if (strcmp(name, "landau_matches_fixture") == 0) {
        test_landau_matches_fixture();
        return 0;
    }
    if (strcmp(name, "landau_monotone_in_u") == 0) {
        test_landau_monotone_in_u();
        return 0;
    }
    if (strcmp(name, "landau_trunc_mean_preserving") == 0) {
        test_landau_trunc_mean_preserving();
        return 0;
    }
    if (strcmp(name, "landau_cut_position") == 0) {
        test_landau_cut_position();
        return 0;
    }
    return 1;
}

int main(int argc, char *argv[]) {
    if (argc == 2) {
        return run_named_test(argv[1]);
    }
    test_landau_matches_fixture();
    test_landau_monotone_in_u();
    test_landau_trunc_mean_preserving();
    test_landau_cut_position();
    printf("All osh_physics_strag_landau tests passed.\n");
    return 0;
}
