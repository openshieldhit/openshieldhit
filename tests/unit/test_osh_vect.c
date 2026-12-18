#include <math.h>
#include <stdio.h>

#include "common/osh_ray.h"
#include "common/osh_vect.h"
#include "test_assert.h"

void test_dot_product(void) {
    double a[OSH_VECT_DIM] = {1.0, 2.0, 3.0};
    double b[OSH_VECT_DIM] = {4.0, -5.0, 6.0};
    ASSERT_TRUE(fabs(osh_vect_dot(a, b) - (1 * 4 + 2 * (-5) + 3 * 6)) < OSH_VECT_EPS);
}

void test_cross_product(void) {
    double i[OSH_VECT_DIM] = {1.0, 0.0, 0.0};
    double j[OSH_VECT_DIM] = {0.0, 1.0, 0.0};
    double k[OSH_VECT_DIM];
    osh_vect_cross(i, j, k);
    ASSERT_TRUE(fabs(k[0] - 0.0) < OSH_VECT_EPS);
    ASSERT_TRUE(fabs(k[1] - 0.0) < OSH_VECT_EPS);
    ASSERT_TRUE(fabs(k[2] - 1.0) < OSH_VECT_EPS);
}

void test_norm(void) {
    double u[OSH_VECT_DIM] = {3.0, 4.0, 0.0};
    double v[OSH_VECT_DIM];
    ASSERT_TRUE(fabs(osh_vect_len2(u) - 25.0) < OSH_VECT_EPS); /* 3**2 + 4**2 = 25 */

    osh_vect_norm2(u, v); /* normalize u into v */

    ASSERT_TRUE(fabs(osh_vect_len2(v) - 1.0) < OSH_VECT_EPS); /* should be unit vector */
}

/* Both orthogonal-basis generators must return a right-handed (S,T,R) triad
 * for every axis, so that a body's local frame never mirrors its transverse
 * coordinates.  The +-z cases are the ones that matter: they hit the
 * degenerate branch of osh_vect_orthogonal_basis(), where the cross product
 * vanishes and the orientation has to be decided from the axis itself. */
static void check_right_handed(double const *axis) {
    double w[3];
    double u[3];
    double v[3];
    double c[3];

    osh_vect_norm2(axis, w);

    osh_vect_orthogonal_basis(w, u, v);
    osh_vect_norm(u);
    osh_vect_norm(v);
    osh_vect_cross(u, v, c);
    ASSERT_TRUE(osh_vect_dot(c, w) > 1.0 - OSH_VECT_EPS);

    osh_vect_orthonormal_basis(w, u, v);
    osh_vect_cross(u, v, c);
    ASSERT_TRUE(osh_vect_dot(c, w) > 1.0 - OSH_VECT_EPS);
}

void test_orthogonal_basis_right_handed(void) {
    double const axes[8][3] = {
        {1.0, 0.0, 0.0},
        {-1.0, 0.0, 0.0},
        {0.0, 1.0, 0.0},
        {0.0, -1.0, 0.0},
        {0.0, 0.0, 1.0},
        {0.0, 0.0, -1.0}, /* degenerate branch, the orientation-critical one */
        {1.0, 1.0, 1.0},
        {0.3, -0.7, -0.2},
    };
    int i;

    for (i = 0; i < 8; i++) {
        check_right_handed(axes[i]);
    }
}

void test_frame_to_universe_transform(void) {
    double p_local[3] = {1.0, 2.0, 3.0};
    double v_local[3] = {0.0, 0.0, 1.0};
    double origin_local[3] = {4.0, 5.0, 6.0};
    double zdir_world[3] = {0.0, 0.0, 1.0};
    double tm[16];
    double p_world[3];
    double v_world[3];

    osh_vect_tmatrix_frame_to_universe(origin_local, zdir_world, tm);
    osh_vect_trans_point(p_local, p_world, tm);
    osh_vect_trans_vector(v_local, v_world, tm);

    ASSERT_TRUE(fabs(p_world[0] - 5.0) < OSH_VECT_EPS);
    ASSERT_TRUE(fabs(p_world[1] - 7.0) < OSH_VECT_EPS);
    ASSERT_TRUE(fabs(p_world[2] - 9.0) < OSH_VECT_EPS);

    ASSERT_TRUE(fabs(v_world[0] - 0.0) < OSH_VECT_EPS);
    ASSERT_TRUE(fabs(v_world[1] - 0.0) < OSH_VECT_EPS);
    ASSERT_TRUE(fabs(v_world[2] - 1.0) < OSH_VECT_EPS);
}

/* osh_vect_tmatrix_universe_to_frame() is consumed by osh_ray_transform(),
 * which applies each matrix row as a dot product with the UNIVERSE point, so
 * the rows must be the UNIVERSE basis vectors S, T, R themselves.  A
 * transposed matrix is indistinguishable while the basis is the identity, so
 * the axis here is off-axis on purpose -- a +z body would pass either way.
 * The opposite direction is covered by test_frame_to_universe_transform(). */
void test_universe_to_frame_transform_offaxis(void) {
    double p[3] = {-5.0, 0.0, -52.49}; /* x-wire base, axis along +x */
    double axis[3] = {10.0, 0.0, 0.0};
    double tm[16];
    struct ray in;
    struct ray out;

    osh_vect_tmatrix_universe_to_frame(p, axis, tm);

    /* The base point must land on the local origin. */
    in.p[0] = p[0];
    in.p[1] = p[1];
    in.p[2] = p[2];
    in.cp[0] = 1.0;
    in.cp[1] = 0.0;
    in.cp[2] = 0.0;
    in.system = OSH_COORD_UNIVERSE;
    osh_ray_transform(&in, &out, tm);
    ASSERT_TRUE(fabs(out.p[0]) < OSH_VECT_EPS);
    ASSERT_TRUE(fabs(out.p[1]) < OSH_VECT_EPS);
    ASSERT_TRUE(fabs(out.p[2]) < OSH_VECT_EPS);

    /* The body axis must map onto the local +z axis. */
    in.p[0] = 0.0;
    in.p[1] = 0.0;
    in.p[2] = 0.0;
    in.cp[0] = 1.0;
    in.cp[1] = 0.0;
    in.cp[2] = 0.0;
    osh_ray_transform(&in, &out, tm);
    ASSERT_TRUE(fabs(out.cp[0]) < OSH_VECT_EPS);
    ASSERT_TRUE(fabs(out.cp[1]) < OSH_VECT_EPS);
    ASSERT_TRUE(fabs(out.cp[2] - 1.0) < OSH_VECT_EPS);
}

/* osh_vect_tmatrix_universe_to_frame_rs() takes its transverse axis from the
 * caller: S must follow the part of axis_s perpendicular to R, T = R x S, and
 * the origin must land on the local origin. axis_s is tilted towards R on
 * purpose, so the Gram-Schmidt step is exercised. */
void test_universe_to_frame_rs(void) {
    double p[3] = {50.0, 1.0, -2.0};
    double axis_r[3] = {10.0, 0.0, 0.0};
    double axis_s[3] = {0.5, 4.0, 0.0}; /* perpendicular part is along +y */
    double parallel[3] = {-3.0, 0.0, 0.0};
    double tm[16];
    double p_local[3];
    double cross[3];

    ASSERT_TRUE(osh_vect_tmatrix_universe_to_frame_rs(p, axis_r, axis_s, tm) == OSH_OK);

    /* rows: S = +y, T = R x S = +z, R = +x */
    ASSERT_TRUE(fabs(tm[1] - 1.0) < OSH_VECT_EPS);
    ASSERT_TRUE(fabs(tm[6] - 1.0) < OSH_VECT_EPS);
    ASSERT_TRUE(fabs(tm[8] - 1.0) < OSH_VECT_EPS);
    osh_vect_cross(&tm[0], &tm[4], cross);
    ASSERT_TRUE(fabs(osh_vect_dot(cross, &tm[8]) - 1.0) < OSH_VECT_EPS); /* right-handed */

    osh_vect_trans_point(p, p_local, tm);
    ASSERT_TRUE(fabs(p_local[0]) < OSH_VECT_EPS);
    ASSERT_TRUE(fabs(p_local[1]) < OSH_VECT_EPS);
    ASSERT_TRUE(fabs(p_local[2]) < OSH_VECT_EPS);

    ASSERT_TRUE(osh_vect_tmatrix_universe_to_frame_rs(p, axis_r, parallel, tm) == OSH_EINVAL);
}

int main(void) {
    printf("Running osh_vect tests...\n");

    test_dot_product();
    test_cross_product();
    test_norm();
    test_orthogonal_basis_right_handed();
    test_frame_to_universe_transform();
    test_universe_to_frame_transform_offaxis();
    test_universe_to_frame_rs();

    printf("All tests passed.\n");
    return 0;
}
