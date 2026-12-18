#include "osh_vect.h"

#include <math.h>
#include <stdio.h>

void osh_vect_add(double const *p, double const *q, double *u) {
    int i;
    for (i = 0; i < OSH_VECT_DIM; i++) {
        u[i] = p[i] + q[i];
    }
}

void osh_vect_addmul(double const *p, double const *q, double d, double *u) {
    int i;
    for (i = 0; i < OSH_VECT_DIM; i++) {
        u[i] = p[i] + q[i] * d;
    }
}

void osh_vect_sub(double const *p, double const *q, double *u) {
    int i;
    for (i = 0; i < OSH_VECT_DIM; i++) {
        u[i] = p[i] - q[i];
    }
}

void osh_vect_copy(double const *u, double *v) {
    int i;
    for (i = 0; i < OSH_VECT_DIM; i++) {
        v[i] = u[i];
    }
}

void osh_vect_reverse(double const *u, double *v) {
    int i;
    for (i = 0; i < OSH_VECT_DIM; i++) {
        v[i] = -u[i];
    }
}

double osh_vect_len2(double const *u) {

    int i;
    double l = 0;

    for (i = 0; i < OSH_VECT_DIM; i++) {
        l += u[i] * u[i];
    }
    return l;
}

double osh_vect_dot(double const *u, double const *v) {
    int i;
    double dot = 0;
    for (i = 0; i < OSH_VECT_DIM; i++) {
        dot += u[i] * v[i];
    }
    return dot;
}

void osh_vect_cross(double const *u, double const *v, double *w) {
    w[0] = u[1] * v[2] - u[2] * v[1];
    w[1] = u[2] * v[0] - u[0] * v[2];
    w[2] = u[0] * v[1] - u[1] * v[0];
}

double osh_vect_sproj(double const *u, double const *v) {

    double w[OSH_VECT_DIM];
    osh_vect_norm2(v, w); /* w is the unit vector of v */
    return osh_vect_dot(u, w);
}

void osh_vect_norm(double *u) {
    double d = 0;
    int i;

    for (i = 0; i < OSH_VECT_DIM; i++) {
        d += u[i] * u[i];
    }
    if (d > 0.0) {
        d = 1.0 / sqrt(d);
    }

    for (i = 0; i < OSH_VECT_DIM; i++) {
        u[i] *= d;
    }
    return;
}

void osh_vect_norm2(double const *u, double *v) {
    double d = 0;
    int i;

    for (i = 0; i < OSH_VECT_DIM; i++) {
        d += u[i] * u[i];
    }

    if (d > 0.0) {
        d = 1.0 / sqrt(d);
    }

    for (i = 0; i < OSH_VECT_DIM; i++) {
        v[i] = u[i] * d;
    }

    return;
}

/* TODO: new code should use osh_vect_orthonormal_basis instead. */
void osh_vect_orthogonal_basis(double const *w, double *u, double *v) {

    int i;
    /* define unit vectors e1, e2 and e3 forming standard basis */
    double const im[3][3] = {
        {1, 0, 0},
        {0, 1, 0},
        {0, 0, 1},
    };
    double sign = 1.;
    /*
       We need to maintain certain orientation of the basis, namely
       u x v = w
       v x w = u
       w x u = v
     */

    /*
       First lets check if w is colinear with w_1 (if it lies along X axis)
       u = w x e3
     */
    osh_vect_cross(w, im[2], u);

    /*
       If |u| == 0 then u = 0 which means that w is colinear with e3.
       If |u| > 0 then u and e3 span a plane in 3D space and v is well defined
       normal vector. It is safe here to compare with zero, as this is in fact
       check for non-zero vector afterwards only multiplications are used, so
       even if `u` has a small norm, the numerical error won't propagate.
     */
    if (osh_vect_len2(u) > 0) {
        /* v = w x u */
        osh_vect_cross(w, u, v);
    } else {
        /*
           w is collinear with e3, so the cross product above degenerated and u
           is the zero vector -- it carries no orientation information and must
           not be tested here.  The sign is decided by w itself:

             w = +e3: the standard basis (u,v) = (e1,e2) is already correct,
                      since e1 x e2 = +e3 = w.
             w = -e3: (e1,e2) would be left-handed, because e1 x e2 = +e3 = -w.
                      Flipping exactly one transverse vector restores
                      u x v = w; we flip u, giving (-e1) x e2 = -e3 = w.
         */
        if (w[2] < 0) {
            sign = -1.;
        }
        for (i = 0; i < OSH_VECT_DIM; i++) {
            u[i] = sign * im[0][i];
            v[i] = im[1][i];
        }
    }
}

void osh_vect_orthonormal_basis(double const *w, double *u, double *v) {
    double ax = fabs(w[0]);
    double ay = fabs(w[1]);
    double az = fabs(w[2]);
    double norm_inv;

    if (ax <= ay && ax <= az) {
        u[0] = 1.0 - w[0] * w[0];
        u[1] = 0.0 - w[1] * w[0];
        u[2] = 0.0 - w[2] * w[0];
    } else if (ay <= az) {
        u[0] = 0.0 - w[0] * w[1];
        u[1] = 1.0 - w[1] * w[1];
        u[2] = 0.0 - w[2] * w[1];
    } else {
        u[0] = 0.0 - w[0] * w[2];
        u[1] = 0.0 - w[1] * w[2];
        u[2] = 1.0 - w[2] * w[2];
    }
    norm_inv = 1.0 / sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
    u[0] *= norm_inv;
    u[1] *= norm_inv;
    u[2] *= norm_inv;

    v[0] = w[1] * u[2] - w[2] * u[1];
    v[1] = w[2] * u[0] - w[0] * u[2];
    v[2] = w[0] * u[1] - w[1] * u[0];
}

void osh_vect_eqpln(double const *p, double const *u, double *pp) {
    int i;

    for (i = 0; i < OSH_VECT_DIM; i++) {
        pp[i] = u[i];
    }

    pp[3] = -osh_vect_dot(u, p);

    return;
}

void osh_vect_rot_y(double alpha, double *u) {
    double tx;
    double tz;

    tx = u[0];
    tz = u[2];

    u[0] = cos(alpha) * tx - sin(alpha) * tz;
    u[2] = sin(alpha) * tx + cos(alpha) * tz;

    return;
}

void osh_vect_rot_z(double alpha, double *u) {
    double tx;
    double ty;

    tx = u[0];
    ty = u[1];

    u[0] = cos(alpha) * tx + sin(alpha) * ty;
    u[1] = -sin(alpha) * tx + cos(alpha) * ty;

    return;
}

void osh_vect_print(double const *v) {
    int i;
    for (i = 0; i < OSH_VECT_DIM; i++) {
        printf("%.3f\n", v[i]);
    }
}

void osh_vect_matrix4_print(double const *tm) {
    int i;

    printf("Transformation matrix:\n");
    printf("    ");
    for (i = 0; i < 16; i++) {
        printf("% .3f ", tm[i]); /* fixed width printout */
        if (!((i + 1) % 4)) {
            printf("\n    ");
        }
    }
    printf("\n");
}

/* Store rows (S,T,R) and translations -<basis_i,P> of a UNIVERSE --> frame
 * matrix; s, t and r must be an orthonormal right-handed triad. */
static void tmatrix_rows(double const *origin, double const *s, double const *t, double const *r, double *tm) {
    tm[0] = s[0];
    tm[1] = s[1];
    tm[2] = s[2];
    tm[3] = -osh_vect_dot(origin, s); /* -<S,P> */

    tm[4] = t[0];
    tm[5] = t[1];
    tm[6] = t[2];
    tm[7] = -osh_vect_dot(origin, t); /* -<T,P> */

    tm[8] = r[0];
    tm[9] = r[1];
    tm[10] = r[2];
    tm[11] = -osh_vect_dot(origin, r); /* -<R/|R|,P> */

    tm[12] = 0;
    tm[13] = 0;
    tm[14] = 0;
    tm[15] = 1;
}

void osh_vect_tmatrix_universe_to_frame(double const *origin_universe, double const *axis, double *tm) {

    double s[OSH_VECT_DIM];
    double t[OSH_VECT_DIM];
    double r_norm[OSH_VECT_DIM];

    /* find two vectors S and T such that S,T,R forms orthogonal set
       after normalisation S/|S| T/|T| R/|R| form right-handed basis */

    /* calculate unit vector r_norm = R/|R| */
    osh_vect_norm2(axis, r_norm);

    osh_vect_orthogonal_basis(r_norm, s, t);

    /* lets ensure S and T are normalised */
    osh_vect_norm(s);
    osh_vect_norm(t);

    /* osh_vect_print(r); printf("\n"); */
    /* osh_vect_print(s); printf("\n"); */
    /* osh_vect_print(t); printf("\n"); */

    /* RST will be positive oriented basis */
    /* here we need to use R as last basis vector, therefore to maintain correct
     * orientation */
    /* we choose STR order */

    /**
     * Lets then build a 3x3 rotation matrix M which maps
     *    e1  --->  S
     *    e2  --->  T
     *    e3  --->  R
     * such matrix will have columns with S,T,R vectors respectively
     *       Sx  Tx  Rx
     *   M = Sy  Ty  Ry
     *       Sz  Tz  Rz
     * quick crosscheck how M works
     *
     *  M e1 = M * [1,0,0]^T = [Sx*1 + Tx*0 + Rx*0,Sy*1 + Ty*0 + Ry*0,Sz*1 +
     Tz*0 + Rz*0]=[Sx,Sy,Sz] = S
     *  M e2 = M * [0,1,0]^T = [Sx*0 + Tx*1 + Rx*0,Sy*0 + Ty*1 + Ry*0,Sz*0 +
     Tz*1 + Rz*0]=[Tx,Ty,Tz] = T
     *  M e3 = M * [0,0,1]^T = [Sx*0 + Tx*0 + Rx*1,Sy*0 + Ty*0 + Ry*1,Sz*0 +
     Tz*0 + Rz*1]=[Rx,Ry,Rz] = R
     */

    /**
     * Affine transformation matrix has following indices
     *     C-specific: in a double loop, col must increase faster than row, to
     use caching.
     *   t[row][col] ...
     *   int a[3][4] = {
     *       {0, 1, 2, 3} ,          initializers for row indexed by 0
     *       {4, 5, 6, 7},           initializers for row indexed by 1
     *       {8, 9, 10, 11}          initializers for row indexed by 2
     */

    /* Rows hold the (S,T,R) basis vectors themselves, so that the standard
     * affine rule
     *   p_frame[i] = p_universe . row_i + tm[i*4+3]
     * with tm[i*4+3] == -<basis_i,P> evaluates p_frame = M^T (p_universe - P).
     * Rows, not columns: the two coincide only for a diagonal M, i.e. for a
     * body whose axis is +z. */
    tmatrix_rows(origin_universe, s, t, r_norm, tm);
}

enum osh_status osh_vect_tmatrix_universe_to_frame_rs(double const *origin_universe,
                                                      double const *axis_r,
                                                      double const *axis_s,
                                                      double *tm) {
    double r_norm[OSH_VECT_DIM];
    double s[OSH_VECT_DIM];
    double t[OSH_VECT_DIM];
    double r_len2;
    double s_len2;
    double along;
    int i;

    r_len2 = osh_vect_len2(axis_r);
    s_len2 = osh_vect_len2(axis_s);
    if (!(r_len2 > 0.0) || !(s_len2 > 0.0)) {
        return OSH_EINVAL;
    }
    osh_vect_norm2(axis_r, r_norm);

    /* Gram-Schmidt: drop the component of axis_s along R. */
    along = osh_vect_dot(axis_s, r_norm);
    for (i = 0; i < OSH_VECT_DIM; i++) {
        s[i] = axis_s[i] - (along * r_norm[i]);
    }
    /* Reject an axis_s (anti)parallel to R: what is left is rounding noise. */
    if (osh_vect_len2(s) <= 1e-12 * s_len2) {
        return OSH_EINVAL;
    }
    osh_vect_norm(s);
    osh_vect_cross(r_norm, s, t); /* T = R x S, unit length since R and S are */

    tmatrix_rows(origin_universe, s, t, r_norm, tm);
    return OSH_OK;
}

void osh_vect_tmatrix_frame_to_universe(double const *origin_frame, double const *axis_universe, double *tm) {
    double s[OSH_VECT_DIM];
    double t[OSH_VECT_DIM];
    double r_norm[OSH_VECT_DIM];
    double p_world[OSH_VECT_DIM];
    int i;

    osh_vect_norm2(axis_universe, r_norm);
    osh_vect_orthogonal_basis(r_norm, s, t);
    osh_vect_norm(s);
    osh_vect_norm(t);

    tm[0] = s[0];
    tm[1] = t[0];
    tm[2] = r_norm[0];

    tm[4] = s[1];
    tm[5] = t[1];
    tm[6] = r_norm[1];

    tm[8] = s[2];
    tm[9] = t[2];
    tm[10] = r_norm[2];

    for (i = 0; i < OSH_VECT_DIM; i++) {
        int j = i * 4;
        p_world[i] = tm[j] * origin_frame[0] + tm[j + 1] * origin_frame[1] + tm[j + 2] * origin_frame[2];
        tm[j + 3] = p_world[i];
    }

    tm[12] = 0.0;
    tm[13] = 0.0;
    tm[14] = 0.0;
    tm[15] = 1.0;
}

void osh_vect_trans_point(double const *p, double *pt, double const *tm) {
    pt[0] = p[0] * tm[0] + p[1] * tm[1] + p[2] * tm[2] + tm[3];
    pt[1] = p[0] * tm[4] + p[1] * tm[5] + p[2] * tm[6] + tm[7];
    pt[2] = p[0] * tm[8] + p[1] * tm[9] + p[2] * tm[10] + tm[11];
}

void osh_vect_trans_vector(double const *v, double *vt, double const *tm) {
    vt[0] = v[0] * tm[0] + v[1] * tm[1] + v[2] * tm[2];
    vt[1] = v[0] * tm[4] + v[1] * tm[5] + v[2] * tm[6];
    vt[2] = v[0] * tm[8] + v[1] * tm[9] + v[2] * tm[10];
}
