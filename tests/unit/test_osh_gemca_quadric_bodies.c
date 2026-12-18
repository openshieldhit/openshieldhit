/*
 * REC, TRC and ELL placement, checked point by point against hand-computed
 * answers (#334, #335, #339 and the TRC apex).
 *
 * The fixture holds one body of each kind away from the origin, rotated or
 * widening, so a body built in the wrong frame or with the wrong caps puts a
 * probe point in the wrong zone. Every point is checked on the scalar
 * navigator and on the compiled runtime batch path.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "apps/osh/osh_app_osh.h"
#include "common/osh_coord.h"
#include "common/osh_ray.h"
#include "gemca/osh_gemca2.h"
#include "gemca/runtime/osh_gemca_runtime.h"
#include "openshieldhit/geometry.h"
#include "openshieldhit/voxel.h"

#define ASSERT_TRUE(cond)                                                                                              \
    do {                                                                                                               \
        if (!(cond)) {                                                                                                 \
            fprintf(stderr, "ASSERT FAILED: %s (%s:%d)\n", #cond, __FILE__, __LINE__);                                 \
            exit(1);                                                                                                   \
        }                                                                                                              \
    } while (0)

/* Zone indices, in the order of the fixture's zone list. */
#define Z_VAC 0u
#define Z_REC1 1u
#define Z_REC2 2u
#define Z_TRC1 3u
#define Z_TRC2 4u
#define Z_TRC3 5u
#define Z_TRC4 6u
#define Z_ELL1 7u

struct probe {
    double x;
    double y;
    double z;
    size_t zone;
    char const *what;
};

static struct probe const probes[] = {
    /* REC1: +z axis, base at z = 10, length 10; semi-axes 2 (x), 3 (y) */
    {0.0, 0.0, 15.0, Z_REC1, "REC1 centre"},
    {0.0, 0.0, 5.0, Z_VAC, "REC1 below the base cap (#335)"},
    {0.0, 0.0, 25.0, Z_VAC, "REC1 above the top cap (#335)"},
    {0.0, 0.0, 19.9, Z_REC1, "REC1 just below the top"},
    {1.9, 0.0, 15.0, Z_REC1, "REC1 inside along x"},
    {2.1, 0.0, 15.0, Z_VAC, "REC1 outside along x"},
    {0.0, 2.9, 15.0, Z_REC1, "REC1 inside along y"},
    {0.0, 3.1, 15.0, Z_VAC, "REC1 outside along y"},

    /* REC2: +x axis, base at x = 50, length 10; semi-axes 4 (y), 1 (z) */
    {55.0, 0.0, 0.0, Z_REC2, "REC2 centre"},
    {55.0, 3.5, 0.0, Z_REC2, "REC2 inside along its 4 cm axis (#339)"},
    {55.0, 0.0, 3.5, Z_VAC, "REC2 outside along its 1 cm axis (#339)"},
    {55.0, 0.0, 0.9, Z_REC2, "REC2 inside along its 1 cm axis"},
    {49.0, 0.0, 0.0, Z_VAC, "REC2 before the base cap"},
    {59.9, 0.0, 0.0, Z_REC2, "REC2 just before the top cap"},
    {61.0, 0.0, 0.0, Z_VAC, "REC2 after the top cap"},

    /* TRC1: centre (0,50), z = 10..20, radius 4 - 0.2 (z - 10) */
    {0.0, 50.0, 15.0, Z_TRC1, "TRC1 axis"},
    {2.9, 50.0, 15.0, Z_TRC1, "TRC1 inside at z = 15 (r = 3)"},
    {3.1, 50.0, 15.0, Z_VAC, "TRC1 outside at z = 15 (r = 3)"},
    {3.9, 50.0, 10.1, Z_TRC1, "TRC1 inside near the wide base (r = 3.98)"},
    {2.1, 50.0, 19.0, Z_TRC1, "TRC1 inside near the narrow top (r = 2.2)"},
    {2.5, 50.0, 19.0, Z_VAC, "TRC1 outside near the narrow top (r = 2.2)"},
    {0.0, 50.0, 9.9, Z_VAC, "TRC1 below the base cap (#335)"},
    {0.0, 50.0, 20.1, Z_VAC, "TRC1 above the top cap (#335)"},

    /* TRC2: -z axis from z = 20 to 10, centre (0,-50), radius 1 + 0.2 (20 - z) */
    {0.0, -48.1, 15.0, Z_TRC2, "TRC2 inside at z = 15 (r = 2)"},
    {0.0, -47.9, 15.0, Z_VAC, "TRC2 outside at z = 15 (r = 2)"},
    {2.9, -50.0, 10.1, Z_TRC2, "TRC2 inside near the wide top (r = 2.98)"},
    {0.9, -50.0, 19.9, Z_TRC2, "TRC2 inside near the narrow base (r = 1.02)"},
    {1.1, -50.0, 19.9, Z_VAC, "TRC2 outside near the narrow base (r = 1.02)"},
    {0.0, -50.0, 20.5, Z_VAC, "TRC2 beyond the base cap"},
    {0.0, -50.0, 9.5, Z_VAC, "TRC2 beyond the top cap"},

    /* TRC3: equal radii, a cylinder of radius 2 at (-50,0), z = 0..5 */
    {-50.0, 0.0, 2.5, Z_TRC3, "TRC3 axis"},
    {-48.1, 0.0, 2.5, Z_TRC3, "TRC3 inside the wall"},
    {-47.9, 0.0, 2.5, Z_VAC, "TRC3 outside the wall"},
    {-50.0, 0.0, -0.1, Z_VAC, "TRC3 below the base"},
    {-50.0, 0.0, 5.1, Z_VAC, "TRC3 above the top"},

    /* TRC4: radii 1 and 1 + 2^-52, i.e. a cylinder; the apex would sit ~4.5e15 cm away */
    {-50.0, 50.0, 0.75, Z_TRC4, "TRC4 near-cylinder interior point"},
    {-49.1, 50.0, 0.5, Z_TRC4, "TRC4 inside the wall"},
    {-48.9, 50.0, 0.5, Z_VAC, "TRC4 outside the wall"},
    {-50.0, 50.0, 1.1, Z_VAC, "TRC4 above the top"},

    /* ELL1: centre (0,0,-50); semi-axes 5 (z), 3 along (1,1,0), 1 along (-1,1,0) */
    {0.0, 0.0, -50.0, Z_ELL1, "ELL1 centre"},
    {0.0, 0.0, -45.2, Z_ELL1, "ELL1 inside along z"},
    {0.0, 0.0, -44.8, Z_VAC, "ELL1 outside along z"},
    {0.0, 0.0, -40.0, Z_VAC, "ELL1 is closed in z (#334)"},
    {2.0, 2.0, -50.0, Z_ELL1, "ELL1 inside along its 3 cm axis (#339)"},
    {2.2, 2.2, -50.0, Z_VAC, "ELL1 outside along its 3 cm axis"},
    {-0.6, 0.6, -50.0, Z_ELL1, "ELL1 inside along its 1 cm axis"},
    {-0.8, 0.8, -50.0, Z_VAC, "ELL1 outside along its 1 cm axis (#339)"},
};

#define N_PROBES (sizeof(probes) / sizeof(probes[0]))

static void fixture_path(char *buf, size_t len, char const *name) {
    snprintf(buf, len, "%s/gemca_quadrics/%s", OSH_TEST_FIXTURES_DIR, name);
}

static void test_quadric_bodies_placed(void) {
    struct osh_geometry_workspace *geom;
    struct osh_gemca_prepared *g;
    struct osh_gemca_runtime rt;
    struct ray r;
    char path[512];
    double x[N_PROBES];
    double y[N_PROBES];
    double z[N_PROBES];
    double ux[N_PROBES];
    double uy[N_PROBES];
    double uz[N_PROBES];
    size_t zones_batch[N_PROBES];
    size_t zone;
    size_t i;
    int failed = 0;

    geom = NULL;
    memset(&rt, 0, sizeof(rt));
    fixture_path(path, sizeof(path), "geo.dat");

    ASSERT_TRUE(osh_geometry_setup_from_path(path, NULL, &geom) == OSH_OK);
    g = geom->prepared;
    ASSERT_TRUE(osh_gemca_compile(g, OSH_HU_TABLE_NONE, 0u, NULL, &rt) == OSH_OK);

    r.system = OSH_COORD_UNIVERSE;
    for (i = 0; i < N_PROBES; ++i) {
        x[i] = probes[i].x;
        y[i] = probes[i].y;
        z[i] = probes[i].z;
        /* An oblique direction, so no probe sits on a surface along it. */
        ux[i] = 0.48;
        uy[i] = 0.6;
        uz[i] = 0.64;

        r.p[0] = x[i];
        r.p[1] = y[i];
        r.p[2] = z[i];
        r.cp[0] = ux[i];
        r.cp[1] = uy[i];
        r.cp[2] = uz[i];
        zone = osh_gemca_get_zone_index(g, &r);
        if (zone != probes[i].zone) {
            fprintf(stderr,
                    "scalar: %s at (%g, %g, %g): zone %zu, expected %zu\n",
                    probes[i].what,
                    x[i],
                    y[i],
                    z[i],
                    zone,
                    probes[i].zone);
            failed = 1;
        }
    }

    osh_gemca_runtime_get_zone_batch(&rt, x, y, z, ux, uy, uz, N_PROBES, zones_batch);
    for (i = 0; i < N_PROBES; ++i) {
        if (zones_batch[i] != probes[i].zone) {
            fprintf(stderr,
                    "batch: %s at (%g, %g, %g): zone %zu, expected %zu\n",
                    probes[i].what,
                    x[i],
                    y[i],
                    z[i],
                    zones_batch[i],
                    probes[i].zone);
            failed = 1;
        }
    }
    ASSERT_TRUE(!failed);

    osh_gemca_runtime_free(&rt);
    osh_geometry_workspace_free(geom);
    printf("test_quadric_bodies_placed passed (%zu probes).\n", (size_t) N_PROBES);
}

/* Cards the setup cannot build a body from are refused instead of read past their end. */
static void test_quadric_bodies_rejected(void) {
    struct osh_geometry_workspace *geom;
    char path[512];

    geom = NULL;
    fixture_path(path, sizeof(path), "geo_ell_degenerate.dat");
    ASSERT_TRUE(osh_geometry_setup_from_path(path, NULL, &geom) != OSH_OK);
    ASSERT_TRUE(geom == NULL);

    fixture_path(path, sizeof(path), "geo_trc_short.dat");
    ASSERT_TRUE(osh_geometry_setup_from_path(path, NULL, &geom) != OSH_OK);
    ASSERT_TRUE(geom == NULL);

    printf("test_quadric_bodies_rejected passed.\n");
}

int main(void) {
    test_quadric_bodies_placed();
    test_quadric_bodies_rejected();
    return 0;
}
