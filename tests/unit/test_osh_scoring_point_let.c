/*
 * Unit tests for point-deposit LET (issue #227).
 *
 * A recoil, fragment or stopping ion born below the ion transport cutoff
 * deposits its energy at a point.  Its DLET/TLET contribution is that of its
 * full stop.  Below the stopping-power table floor emin the stopping power is
 * S(e) = S_min * sqrt(e / emin) (osh_material_runtime_stop_tail()), which gives
 * the closed forms DLET = 2/3 * S0 * rho and TLET = 1/2 * S0 * rho, with
 * S0 = S_min * sqrt(e0 / emin), independent of the ion's mass number at fixed
 * energy per nucleon.  See docs/physics/let-averaging.md.
 *
 * Coverage:
 *   test_stop_tail_closed_forms   — S0, R, int S dE; sp_lookup still clamps at emin
 *   test_point_let_single_recoil  — DLET/S0 = 2/3, TLET/S0 = 1/2 after postprocess
 *   test_point_let_isotopes       — 3He and 4He at the same e0 give the same LETs
 *   test_point_let_no_column      — a species without an SP column is skipped
 */

#include <math.h>
#include <stdio.h>
#include <string.h>

#include "apps/osh/osh_app_osh.h"
#include "common/osh_step.h"
#include "material/runtime/osh_material_runtime.h"
#include "openshieldhit/scoring.h"
#include "openshieldhit/status.h"
#include "particle/osh_particle.h"
#include "particle/osh_particle_const.h"
#include "scoring/runtime/osh_scoring_compile.h"
#include "scoring/runtime/osh_scoring_point.h"
#include "scoring/runtime/osh_scoring_postprocess.h"
#include "scoring/runtime/osh_scoring_runtime.h"
#include "test_assert.h"

#define EMIN 0.025   /* table floor [MeV/u], as OSH_MATERIAL_RUNTIME_EMIN */
#define S_MIN 800.0f /* helium mass stopping power at EMIN [MeV cm^2/g] */
#define RHO 1.2      /* density of the scoring medium [g/cm^3] */

static void assert_near(double a, double b) {
    ASSERT_TRUE(fabs(a - b) <= 1.0e-6 * (1.0 + fabs(b)));
}

/* One material, one projectile column (Z = 2, representative A = 4), two energy
 * points.  Only the first entry, S(emin), matters below the floor. */
struct he_table {
    struct osh_material_runtime mat;
    unsigned int proj_z[1];
    unsigned int proj_a[1];
    double proj_mass[1];
    float rho[1];
    float sp[2];
};

static void he_table_init(struct he_table *t) {
    memset(t, 0, sizeof(*t));
    t->proj_z[0] = 2u;
    t->proj_a[0] = 4u;
    t->proj_mass[0] = 4.0 * OSH_PART_MASS_PROTON;
    t->rho[0] = (float) RHO;
    t->sp[0] = S_MIN;
    t->sp[1] = 10.0f;
    t->mat.nmaterials = 1u;
    t->mat.nprojectiles = 1u;
    t->mat.nenergy = 2u;
    t->mat.emin = EMIN;
    t->mat.emax = 1000.0;
    t->mat.log_emin = log(EMIN);
    t->mat.inv_dlog = 1.0 / (log(1000.0) - log(EMIN));
    t->mat.projectile_z = t->proj_z;
    t->mat.projectile_a = t->proj_a;
    t->mat.projectile_mass_mev = t->proj_mass;
    t->mat.rho = t->rho;
    t->mat.mass_stopping_power = t->sp;
}

static void test_stop_tail_closed_forms(void) {
    struct he_table t;
    double const e0 = 0.005; /* 5 keV/u, below the floor */
    double sp0;
    double range;
    double sp_integral;
    double s0_expected;

    he_table_init(&t);
    s0_expected = (double) S_MIN * sqrt(e0 / EMIN);

    osh_material_runtime_stop_tail(&t.mat, 0u, 0u, e0, 4u, &sp0, &range, &sp_integral);
    assert_near(sp0, s0_expected);
    assert_near(range, 2.0 * 4.0 * e0 / s0_expected);
    assert_near(sp_integral, (2.0 / 3.0) * 4.0 * e0 * s0_expected);

    /* The averages over the stop are 2/3 S0 (dose) and 1/2 S0 (track). */
    assert_near(sp_integral / (4.0 * e0), (2.0 / 3.0) * s0_expected);
    assert_near((4.0 * e0) / range, 0.5 * s0_expected);

    /* The range scales with A at fixed e0; the averages do not. */
    osh_material_runtime_stop_tail(&t.mat, 0u, 0u, e0, 3u, &sp0, &range, &sp_integral);
    assert_near(range, 2.0 * 3.0 * e0 / s0_expected);
    assert_near(sp_integral / (3.0 * e0), (2.0 / 3.0) * s0_expected);

    /* osh_material_runtime_sp_lookup() still clamps below the floor. */
    assert_near(osh_material_runtime_sp_lookup(&t.mat, 0u, 0u, e0), (double) S_MIN);

    /* Degenerate input gives zeros. */
    osh_material_runtime_stop_tail(&t.mat, 0u, 0u, 0.0, 4u, &sp0, &range, &sp_integral);
    ASSERT_TRUE(sp0 == 0.0 && range == 0.0 && sp_integral == 0.0);
}

/* Score one point deposit of (z, a) at e0 [MeV/u] into a fresh runtime and
 * return the postprocessed DLET and TLET of its bin.  *booked is set to 0 when
 * nothing was booked (data2 of both pages zero). */
static void score_point_let(unsigned int z, unsigned int a, double e0, double *dlet, double *tlet, int *booked) {
    static char const detect_text[] = "Geometry Mesh\n"
                                      "    Name G\n"
                                      "    X -0.5 0.5 1\n"
                                      "    Y -0.5 0.5 1\n"
                                      "    Z  0.0 3.0 3\n"
                                      "\n"
                                      "Output\n"
                                      "    Filename point_let.bdo\n"
                                      "    Geo G\n"
                                      "    Quantity DLET\n"
                                      "    Quantity TLET\n";
    char const *path = "osh_scoring_point_let_test.tmp";
    struct he_table t;
    struct osh_scoring_workspace *ws = NULL;
    struct osh_scoring_runtime rt;
    struct particle part;
    struct step st;
    FILE *fp;
    size_t i;

    fp = fopen(path, "w");
    ASSERT_TRUE(fp != NULL);
    ASSERT_TRUE(fputs(detect_text, fp) >= 0);
    ASSERT_TRUE(fclose(fp) == 0);
    ASSERT_TRUE(osh_scoring_setup_from_path(path, NULL, &ws) == OSH_OK);
    memset(&rt, 0, sizeof(rt));
    ASSERT_TRUE(osh_scoring_compile(ws, NULL, &rt) == OSH_OK);

    he_table_init(&t);
    rt.mat_tables = &t.mat;

    memset(&part, 0, sizeof(part));
    part.charge = (int) z;
    part.z = z;
    part.a = a;
    part.mass = (double) a * OSH_PART_MASS_PROTON;

    /* Point deposit in Z bin 1: p == q, ds == 0, de == birth kinetic energy. */
    memset(&st, 0, sizeof(st));
    st.p[2] = 1.5;
    st.q[2] = 1.5;
    st.p[3] = (double) a * e0;
    st.q[3] = st.p[3];
    st.de = st.p[3];
    st.rho = RHO;
    st.wt = 1.0;
    st.medium = 0;
    ASSERT_TRUE(osh_scoring_score_point(&rt,
                                        osh_scoring_runtime_master_accumulators(&rt),
                                        osh_scoring_runtime_master_scratch(&rt),
                                        &part,
                                        &st)
                == OSH_OK);

    *booked = 0;
    for (i = 0; i < rt.npages; ++i) {
        if (rt.pages[i].acc.data2[1] > 0.0) {
            *booked = 1;
        }
    }
    ASSERT_TRUE(osh_scoring_postprocess(&rt) == OSH_OK);
    *dlet = 0.0;
    *tlet = 0.0;
    for (i = 0; i < rt.npages; ++i) {
        if (rt.pages[i].score_kind == OSH_SCORING_SCORE_DLET) {
            *dlet = rt.pages[i].acc.data[1];
        } else if (rt.pages[i].score_kind == OSH_SCORING_SCORE_TLET) {
            *tlet = rt.pages[i].acc.data[1];
        }
    }

    osh_scoring_runtime_free(&rt);
    osh_scoring_workspace_free(ws);
    remove(path);
}

static void test_point_let_single_recoil(void) {
    double const e0 = 0.005;
    double s0;
    double dlet;
    double tlet;
    int booked;

    s0 = (double) S_MIN * sqrt(e0 / EMIN);
    score_point_let(2u, 4u, e0, &dlet, &tlet, &booked);
    ASSERT_TRUE(booked);
    assert_near(dlet, (2.0 / 3.0) * s0 * RHO);
    assert_near(tlet, 0.5 * s0 * RHO);
}

static void test_point_let_isotopes(void) {
    double const e0 = 0.01;
    double dlet3;
    double tlet3;
    double dlet4;
    double tlet4;
    int booked;

    score_point_let(2u, 3u, e0, &dlet3, &tlet3, &booked);
    ASSERT_TRUE(booked);
    score_point_let(2u, 4u, e0, &dlet4, &tlet4, &booked);
    ASSERT_TRUE(booked);
    assert_near(dlet3, dlet4);
    assert_near(tlet3, tlet4);
}

static void test_point_let_no_column(void) {
    double dlet;
    double tlet;
    int booked;

    /* Oxygen has no column in the helium-only table. */
    score_point_let(8u, 16u, 0.005, &dlet, &tlet, &booked);
    ASSERT_TRUE(!booked);
}

int main(void) {
    test_stop_tail_closed_forms();
    test_point_let_single_recoil();
    test_point_let_isotopes();
    test_point_let_no_column();
    printf("test_osh_scoring_point_let: all tests passed\n");
    return 0;
}
