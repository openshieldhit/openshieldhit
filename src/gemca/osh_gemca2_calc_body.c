#include "gemca/osh_gemca2_calc_body.h"

#include <math.h>

#define VOX_N_MAX 1.0e9 /* sanity cap on voxel count per axis; rejects Inf and overflow-risk values */
#include <stdio.h>
#include <stdlib.h>

#include "common/osh_const.h"
#include "common/osh_coord.h"
#include "common/osh_diag.h"
#include "common/osh_patient_position.h"
#include "common/osh_vect.h"
#include "common/osh_voxel_order.h"
#include "gemca/osh_gemca2.h"
#include "gemca/osh_gemca2_calc_surface.h"
#include "gemca/osh_gemca2_defines.h"

static enum osh_status setup_body(struct body *b);

static int _setup_sph(struct body *b);
static int _setup_wed(struct body *b);
static int _setup_arb(struct body *b);

static int _setup_box(struct body *b);
static enum osh_status _setup_vox(struct body *b);
static int _setup_rpp(struct body *b);

static enum osh_status _setup_rcc(struct body *b);
static enum osh_status _setup_rec(struct body *b);
static enum osh_status _setup_trc(struct body *b);
static enum osh_status _setup_ell(struct body *b);

static int _setup_yzp(struct body *b);
static int _setup_xzp(struct body *b);
static int _setup_xyp(struct body *b);
static int _setup_pla(struct body *b);

static int _setup_rot(struct body *b);
static int _setup_cpy(struct body *b);
static int _setup_mov(struct body *b);

static void _vertex_index_arb_fluka(double d, int *i);

/**
 * @brief Setup all bodies in a gemca object.
 *
 * @details This is the only function exposed outside of this file.
 *
 * @param[in] - a gemca object
 * @param[out] - a gemca object
 *
 * @returns OSH_OK on success, OSH_E* on failure.
 *
 * @author Niels Bassler
 */
enum osh_status osh_gemca_body_setup(struct osh_gemca_prepared *g) {

    enum osh_status rc;
    size_t i;

    for (i = 0; i < g->nbodies; i++) {
        rc = setup_body(g->bodies[i]);
        if (rc != OSH_OK) {
            return rc;
        }
    }
    return OSH_OK;
}

/**
 * @brief Setup the parametric description of a body.
 *
 * @details This function will setup the body according to its type.
 *
 * @param[in] b - the body which will be setup
 * @param[out] b - the body which will be setup
 *
 * @returns OSH_OK on success, OSH_ENOTSUP for unknown body types.
 *
 * @author Niels Bassler
 */
static enum osh_status setup_body(struct body *b) {

    switch (b->type) {
    case OSH_GEMCA_BODY_SPH:
        _setup_sph(b);
        break;
    case OSH_GEMCA_BODY_WED:
        _setup_wed(b);
        break;
    case OSH_GEMCA_BODY_ARB:
        _setup_arb(b);
        break;

    case OSH_GEMCA_BODY_BOX:
        _setup_box(b);
        break;
    case OSH_GEMCA_BODY_VOX: {
        enum osh_status vox_rc = _setup_vox(b);
        if (vox_rc != OSH_OK) {
            return vox_rc;
        }
        break;
    }
    case OSH_GEMCA_BODY_RPP:
        _setup_rpp(b);
        break;

    case OSH_GEMCA_BODY_RCC:
        return _setup_rcc(b);
    case OSH_GEMCA_BODY_REC:
        return _setup_rec(b);
    case OSH_GEMCA_BODY_TRC:
        return _setup_trc(b);
    case OSH_GEMCA_BODY_ELL:
        return _setup_ell(b);

    case OSH_GEMCA_BODY_YZP:
        _setup_yzp(b);
        break;
    case OSH_GEMCA_BODY_XYP:
        _setup_xyp(b);
        break;
    case OSH_GEMCA_BODY_XZP:
        _setup_xzp(b);
        break;
    case OSH_GEMCA_BODY_PLA:
        _setup_pla(b);
        break;

    case OSH_GEMCA_BODY_ROT:
        _setup_rot(b);
        break;
    case OSH_GEMCA_BODY_CPY:
        _setup_cpy(b);
        break;
    case OSH_GEMCA_BODY_MOV:
        _setup_mov(b);
        break;

    default:
        return OSH_ENOTSUP;
    }
    return OSH_OK;
}

/**
 * @brief Setup a sphere.
 *
 * @details
 *          SPH given user args b->a[*]: (all in OSH_COORD_UNIVERSE)
 *          0,1,2: center coordinates of the sphere in OSH_COORD_UNIVERSE.
 *          3: radius
 *
 * @param[in,out] b - the body which will be setup
 *
 * @returns 1
 *
 * @author Niels Bassler
 */
static int _setup_sph(struct body *b) {
    int const nsurfs = 1;
    struct surface *sf;

    /* ----------- Setup translation matrix */
    b->coord = OSH_COORD_BCALIGN;
    b->t[3] = -b->a[0];
    b->t[7] = -b->a[1];
    b->t[11] = -b->a[2];

    /* ----------- Setup surfaces */
    osh_gemca2_add_surfaces(b, nsurfs);

    sf = b->surfs[0];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_SPHERE);
    sf->p[0] = b->a[3] * b->a[3]; /* radius squared for computation speed */

    return 1;
}

/**
 * @brief Setup a wedge.
 *
 * @details
 *          WED given user args b->a[*]: (all in OSH_COORD_UNIVERSE)
 *          0,1,2: r0 - origin point
 *          3,4,5: r1 - spanning vector1 (height)
 *          6,7,8: r2 - spanning vector2
 *          9,10,11: r3 - spanning vector3
 *          Note: r2 and r3 must be orthogonal to r1
 *
 * @param[in,out] b - the body which will be setup
 *
 * @returns 1
 *
 * @author Niels Bassler
 */
static int _setup_wed(struct body *b) {

    int const nsurfs = 5;
    struct surface *sf; /* temporary surface */

    double v[3]; /* temporary vector */
    double u[3]; /* temporary vector */
    double p[3]; /* temporary point */
    double c[3]; /* some point guaranteed to be inside the wedge */

    double *r0;
    double *r1;
    double *r2;
    double *r3; /* alias pointers to make code more readable */
    int i;

    r0 = &(b->a[0]); /* origin point */
    r1 = &(b->a[3]); /* spanning vector1 (height) */
    r3 = &(b->a[9]); /* spanning vector2 */
    r2 = &(b->a[6]); /* spanning vector3 */

    /* ----------- Setup translation matrix */
    b->coord = OSH_COORD_UNIVERSE; /* no translation matrix needed */

    /* ----------- Setup surfaces */
    /* choose a point inside the wedge */
    /*
       (X,Y,Z) is coordinate of a reference point of WED which lies:
       at a 1/4 wedge height counting from the plane give by R2 and R3
       and a 1/4 length of R2+R3 from vector R1
     */
    for (i = 0; i < 3; i++) {
        c[i] = b->a[0] + 0.25 * (b->a[3 + i] + b->a[6 + i] + b->a[9 + i]);
    }

    /* XYZ planes are always setup so the normal vector points out of the volume of interest */

    /* bottom of the wedge: point R0 with -R1 as normal vector */
    osh_gemca2_add_surfaces(b, nsurfs);
    osh_vect_reverse(r1, v); /* v points out of the volume */
    sf = b->surfs[0];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANE);
    osh_vect_eqpln(r0, v, sf->p); /* surface parameters, i.e. Ax + By + Cz + D = 0; */

    /* find a point in the opposite plane which is parallel to the base of the wedge */
    sf = b->surfs[1];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANE);
    osh_vect_add(r0, r1, v);
    osh_vect_eqpln(r0, v, sf->p);

    /* r1 x r2 gives a normal vector to the plane spanned by those two vectors */
    sf = b->surfs[2];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANE);
    osh_vect_cross(r1, r2, v); /* v is now a normal vector to the plane of r1 and r2 */
    osh_vect_sub(r0, c, u);    /* u is now a vector from a point in the plane to a point in the center */
    if (osh_vect_dot(v, u) > 0) {
        /* normal vector is pointing into the volume */
        osh_vect_reverse(v, u); /* let normal vector point out of the volume */
        osh_vect_eqpln(r0, v, sf->p);
    } else {
        osh_vect_eqpln(r0, u, sf->p);
    }

    /* r1 x r3 gives a normal vector to the plane spanned by those two vectors */
    sf = b->surfs[3];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANE);
    osh_vect_cross(r3, r1, v);
    osh_vect_sub(r0, c, u); /* u is now a vector from a point in the plane to a point in the center */
    if (osh_vect_dot(v, u) > 0) {
        osh_vect_reverse(v, u); /* let normal vector point out of the volume */
        osh_vect_eqpln(r0, v, sf->p);
    } else {
        osh_vect_eqpln(r0, u, sf->p);
    }

    sf = b->surfs[4];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANE);
    osh_vect_add(r0, r2, p);  /* find a point in the last plane */
    osh_vect_sub(r1, r2, v);  /* find a vector inside the last plane */
    osh_vect_cross(r0, v, u); /* u is now a normal vector to the last plane */
    osh_vect_eqpln(p, u, sf->p);
    osh_vect_sub(p, c, v); /* v is now a vector from a point in the plane to a point in the center */
    if (osh_vect_dot(v, u) > 0) {
        osh_vect_reverse(u, v); /* let normal vector point out of the volume */
        osh_vect_eqpln(p, u, sf->p);
    } else {
        osh_vect_eqpln(p, v, sf->p);
    }
    return 1;
}

/**
 * @brief Setup a arbitrary convex polyhedron.
 *
 * @details ARB is poorly defined, old SHIELD-HIT seems to be different from FLUKA:
 *          This solution tries to encompass both formats.
 *          Notice also that the SHIELD-HIT solution does not allow for vertices < 8.
 *          SHIELD-HIT: Points are specified in a certain order as given in the figure in the maunal.
 *          FLUKA: An extra card specifying the surfaces (called "faces" in the FLUKA manual)
 *                 Notice also that FLUKA allows 4 vertices to specify a "face", even if 3 vertices are enough.
 *
 *          ARB given user args b->a[*]: (all in OSH_COORD_UNIVERSE)
 *          0,1,2: p[0] - starting point of box
 *          3,4,5: p[1] - next point
 *          ...
 *          21,22,23: p[7] - last point
 *          24,25,26:      - optional vertice index (FLUKA FORMAT only)
 *
 * @param[in,out] b - the body which will be setup
 *
 * @returns 1
 *
 * @author Niels Bassler
 */

static int _setup_arb(struct body *b) {

    int const nsurfs = 6;
    struct surface *sf; /* temporary surface */
    double *p[8];       /* 8 points describing the arb */
    double u[3];
    double v[3];
    double w[3]; /* temporary vectors */
    int i;
    int j;
    int k[3];

    /* setup alias for the vertices of ARB for easier to read code */
    for (i = 0; i < 8; i++) {
        p[i] = &(b->a[(ptrdiff_t) i * 3]); /* list of vertices */
    }

    /* ----------- Setup translation matrix */
    b->coord = OSH_COORD_UNIVERSE; /* no translation matrix needed */

    /* ----------- Setup surfaces */
    for (i = 0; i < nsurfs; i++) {
        sf = b->surfs[i];
        osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANE);
    }

    /* A normal arb is specified by 8 points, 8 * 3 = 24 arguments.
       FLUKA format has a 25th argument for the faces of the surfaces */
    if (b->na == 25) {
        /* this is FLUKA format ARB. */
        /* face descrpitor is stored in argument 25, i.e. b->a[24] */
        _vertex_index_arb_fluka(b->a[24], k); /* get the first two indices from face-descriptor */
        for (j = 24; j < 30; j++) {           /* loop over each face-descriptor */
            sf = b->surfs[0];
            osh_vect_sub(p[k[0]], p[k[1]], u); /* build vector 1 */
            osh_vect_sub(p[k[0]], p[k[2]], v); /* build vector 2 */
            osh_vect_cross(v, u, w);           /* cross product to get the normal vector */
            // TODO: check if w points outside or into the body, both is allowed in FLUKA
            osh_vect_eqpln(p[k[0]], w, sf->p); /* build the equation which describes this surface */
        }
    } else {
        /* this is SH12A/MORSE format ARB. */
        sf = b->surfs[0];
        osh_vect_sub(p[0], p[1], u);
        osh_vect_sub(p[1], p[2], v);
        osh_vect_cross(v, u, w);
        osh_vect_eqpln(p[0], w, sf->p);

        sf = b->surfs[1];
        osh_vect_sub(p[1], p[2], u);
        osh_vect_sub(p[1], p[5], v);
        osh_vect_cross(v, u, w);
        osh_vect_eqpln(p[1], w, sf->p);

        sf = b->surfs[2];
        osh_vect_sub(p[2], p[3], u);
        osh_vect_sub(p[6], p[2], v);
        osh_vect_cross(v, u, w);
        osh_vect_eqpln(p[2], w, sf->p);

        sf = b->surfs[3];
        osh_vect_sub(p[0], p[3], u);
        osh_vect_sub(p[0], p[4], v);
        osh_vect_cross(v, u, w);
        osh_vect_eqpln(p[0], w, sf->p);

        sf = b->surfs[4];
        osh_vect_sub(p[0], p[4], u);
        osh_vect_sub(p[0], p[1], v);
        osh_vect_cross(v, u, w);
        osh_vect_eqpln(p[0], w, sf->p);

        sf = b->surfs[5];
        osh_vect_sub(p[4], p[7], u);
        osh_vect_sub(p[4], p[5], v);
        osh_vect_cross(v, u, w);
        osh_vect_eqpln(p[4], w, sf->p);
    }
    return 1;
}

/**
 * @brief Setup a box geometry with any orientation.
 *
 * @details
 *          BOX given user args a[*]: (all in OSH_COORD_UNIVERSE)
 *          0,1,2: p - starting point of box
 *          3,4,5: r - spanning vector 1
 *          6,7,8: s - spanning vector 2
 *          9,10,11: t - spanning vector 3
 *          Note: r,s,t must be orthorgonal.
 *
 * @param[in,out] b - the body which will be setup
 *
 * @returns 1
 *
 * @author Niels Bassler
 */
static int _setup_box(struct body *b) {

    int const nsurfs = 6;
    struct surface *sf; /* temporary surface */

    double *p;
    double *r;
    double *s;
    double *t;
    double u[3];
    double v[3];
    double w[3];
    int i;

    p = &(b->a[0]); /* starting point of box */
    r = &(b->a[3]); /* spanning vector 1 */
    s = &(b->a[6]); /* spanning vector 2 */
    t = &(b->a[9]); /* spanning vector 3 */

    /* ----------- Setup translation matrix */
    b->coord = OSH_COORD_UNIVERSE; /* no translation matrix needed */

    /* ----------- Setup surfaces */
    for (i = 0; i < nsurfs; i++) {
        sf = b->surfs[i];
        osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANE);
    }

    /* Setting up a BOX is simple, since the vectors are normal vectors pointing out of the box seen
       from the given vertex. The other three planes are spanned from the opposite side. */
    sf = b->surfs[0];
    osh_vect_reverse(r, u); /* reverse the vectors, so they point into the box */
    osh_vect_eqpln(p, u, sf->p);

    sf = b->surfs[1];
    osh_vect_reverse(s, u); /* reverse the vectors, so they point into the box */
    osh_vect_eqpln(p, u, sf->p);

    sf = b->surfs[2];
    osh_vect_reverse(t, u); /* reverse the vectors, so they point into the box */
    osh_vect_eqpln(p, u, sf->p);

    /* Find opposite vertex to cube new point */
    osh_vect_add(p, r, u);
    osh_vect_add(u, s, v);
    osh_vect_add(v, t, w); /* w is now the oppoiste to point p of the box */

    sf = b->surfs[3];
    osh_vect_eqpln(w, u, sf->p);

    sf = b->surfs[4];
    osh_vect_eqpln(w, u, sf->p);

    sf = b->surfs[5];
    osh_vect_eqpln(w, u, sf->p);

    return 1;
}

/**
 * @brief Setup a CT voxel geometry.
 *
 * @details
 *          VOX/DCM body raw args b->a[*]:
 *          0,1,2: x0,y0,z0 [cm] voxel-grid corner in local voxel frame
 *          3,4,5: dx,dy,dz [cm] voxel spacing
 *          6,7,8: nx,ny,nz voxel counts
 *          9: gantry angle [degrees]
 *          10: couch angle [degrees]
 *          11,12,13: translation tx,ty,tz [cm] in OSH_COORD_UNIVERSE,
 *                    interpreted as the universe position of the local
 *                    voxel-corner point (x0,y0,z0)
 *
 *          IMPORTANT:
 *          x0,y0,z0 follows voxel-corner convention.
 *          DICOM Image Position Patient follows voxel-center convention.
 *          See docs/voxel_coordinates.md for full mapping details.
 *
 * @param[in,out] b - the body which will be setup
 *
 * @returns 1
 *
 * @author Niels Bassler
 */
static enum osh_status _setup_vox(struct body *b) {

    int const nsurfs = 6;
    struct surface *sf; /* temporary surface */
    /* tb[3][3]: base rotation matrix encoding the patient position.
     * Row i = DICOM axis i expressed in universe coordinates.
     * Filled by osh_patient_position_base_rotation() below; declared here
     * per C90-style declaration-at-top-of-block rule. */
    double tb[3][3];
    /* Patient position code: read from a[17] if present; default to HFS.
     * The DCM parser always writes 18 args (na >= 18), but old geo.dat files
     * produced 17 args and implicitly assumed HFS — defaulting to HFS keeps
     * those files working unchanged. */
    enum osh_patient_position pp;

    double couch_angle;
    double gantry_angle;
    double x0;
    double y0;
    double z0;
    double dx;
    double dy;
    double dz;
    /* Integer voxel counts used by ct_grid.n[] and extent construction.
     * VOX args are parsed as double, so convert once here to the index type. */
    size_t nx;
    size_t ny;
    size_t nz;
    double x_min;
    double x_max;
    double y_min;
    double y_max;
    double z_min;
    double z_max;
    double tx_cm;
    double ty_cm;
    double tz_cm;

    int i;
    int j;

    /* First 14 VOX arguments are mandatory; extra args beyond 14 are ignored. */
    if (b->na < OSH_GEMCA_NARGS_VOX) {
        return OSH_EINVAL;
    }
    dx = b->a[3];
    dy = b->a[4];
    dz = b->a[5];
    if (dx <= 0.0 || dy <= 0.0 || dz <= 0.0) {
        return OSH_EINVAL;
    }
    /* Voxel counts must be exact positive integers in a sane range (rejects NaN, Inf, overflow). */
    if (b->a[6] < 1.0 || b->a[6] > VOX_N_MAX || b->a[6] != floor(b->a[6]) || b->a[7] < 1.0 || b->a[7] > VOX_N_MAX
        || b->a[7] != floor(b->a[7]) || b->a[8] < 1.0 || b->a[8] > VOX_N_MAX || b->a[8] != floor(b->a[8])) {
        return OSH_EINVAL;
    }
    x0 = b->a[0];
    y0 = b->a[1];
    z0 = b->a[2];
    nx = (size_t) b->a[6];
    ny = (size_t) b->a[7];
    nz = (size_t) b->a[8];
    gantry_angle = (b->a[9] / 180.0) * OSH_M_PI;
    couch_angle = (b->a[10] / 180.0) * OSH_M_PI;
    tx_cm = b->a[11];
    ty_cm = b->a[12];
    tz_cm = b->a[13];

    x_min = x0;
    y_min = y0;
    z_min = z0;
    x_max = x0 + dx * (double) nx;
    y_max = y0 + dy * (double) ny;
    z_max = z0 + dz * (double) nz;

    b->ct_grid.origin[0] = x0;
    b->ct_grid.origin[1] = y0;
    b->ct_grid.origin[2] = z0;
    b->ct_grid.spacing[0] = dx;
    b->ct_grid.spacing[1] = dy;
    b->ct_grid.spacing[2] = dz;
    b->ct_grid.n[0] = nx;
    b->ct_grid.n[1] = ny;
    b->ct_grid.n[2] = nz;
    b->ct_grid.tile_order = OSH_VOXEL_LAYOUT_DEFAULT;

    /* ----------- Setup translation matrix */
    /* b->t maps universe -> voxel-local (BZALIGN). Translation terms are set
     * so the local voxel-corner (x0,y0,z0) is placed at tx/ty/tz in universe. */
    b->coord = OSH_COORD_BZALIGN;

    /* FULL TRANSFORM CHAIN (IEC 61217):
     *
     * Step 1: Base rotation (patient position on the table).
     *   tb encodes how DICOM LPS axes relate to the IEC universe axes.
     *   tb[i] = DICOM axis i in universe coords; DICOM[i] = tb[i] . p_universe.
     *   This is set by osh_patient_position_base_rotation() and captures the
     *   patient orientation (e.g. HFS: DICOM X = universe X, DICOM Z = universe Y).
     *
     * Step 2: Couch rotation around universe Z (vertical axis).
     *   IEC 61217 positive couch angle = CCW from above (+Z). osh_vect_rot_z
     *   is CW (Rz(-alpha)), so the couch angle is negated at the call site.
     *
     * Step 3: Gantry rotation around universe Y (cranial-caudal axis).
     *   The IEC gantry swings in the sagittal plane (anterior-posterior vs
     *   superior-inferior), which is a rotation around the cranial axis = universe Y.
     *   osh_vect_rot_y applies this rotation.
     *
     * Order matters: base first, then couch, then gantry (each row of tb is
     * rotated sequentially), as does the axis each maps to -- swapping rot_y
     * and rot_z here is wrong for any non-zero angle. */
    pp = (b->na >= 18) ? (enum osh_patient_position)(int) b->a[17] : OSH_PP_HFS;
    osh_patient_position_base_rotation(pp, tb);

    for (i = 0; i < 3; i++) {
        osh_vect_rot_z(-couch_angle, tb[i]); /* IEC couch: CCW from above; rot_z is CW, so negate */
        osh_vect_rot_y(gantry_angle, tb[i]); /* IEC gantry: swings in sagittal plane (universe Y) */
    }

    /* copy transposed matrix into translation matrix */
    for (i = 0; i < 3; i++) {
        for (j = 0; j < 3; j++) {
            b->t[(j * 4) + i] = tb[j][i]; /* remember; t is a 4x4 matrix */
        }
    }

    /* osh_ray_transform computes p_local[i] = sum_k p_universe[k]*tb[i][k] + t[i*4+3].
     * For this to equal (p_universe - t_vec)·tb[i], we need t[i*4+3] = -t_vec·tb[i]. */
    b->t[3] = -(tx_cm * tb[0][0] + ty_cm * tb[0][1] + tz_cm * tb[0][2]);
    b->t[7] = -(tx_cm * tb[1][0] + ty_cm * tb[1][1] + tz_cm * tb[1][2]);
    b->t[11] = -(tx_cm * tb[2][0] + ty_cm * tb[2][1] + tz_cm * tb[2][2]);

    /* ----------- Setup surfaces */
    osh_gemca2_add_surfaces(b, nsurfs);

    sf = b->surfs[0];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANEX);
    sf->p[0] = -1;    /* A = -1: f = -x + x_min, normal points out of the body (-x) */
    sf->p[1] = x_min; /* D */

    sf = b->surfs[1];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANEX);
    sf->p[0] = 1;      /* A = +1: f = x - x_max, normal points out of the body (+x) */
    sf->p[1] = -x_max; /* D */

    sf = b->surfs[2];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANEY);
    sf->p[0] = -1;
    sf->p[1] = y_min;

    sf = b->surfs[3];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANEY);
    sf->p[0] = 1;
    sf->p[1] = -y_max;

    sf = b->surfs[4];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANEZ);
    sf->p[0] = -1;
    sf->p[1] = z_min;

    sf = b->surfs[5];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANEZ);
    sf->p[0] = 1;
    sf->p[1] = -z_max;

    return OSH_OK;
}

/**
 * @brief Setup a box which is parallel to X,Y,Z axes.
 *
 * @details
 *          RPP given user args b->a[*]: (all in OSH_COORD_UNIVERSE)
 *          0,1: x-min x-max
 *          2,3: y-min y-max
 *          4,5: z-min z-max
 *
 * @param[in,out] b - the body which will be setup
 *
 * @returns 1
 *
 * @author Niels Bassler
 */
static int _setup_rpp(struct body *b) {

    int const nsurfs = 6;
    struct surface *sf; /* temporary surface */

    /* ----------- Setup translation matrix */
    b->coord = OSH_COORD_UNIVERSE; /* no translation matrix neededs */

    /* ----------- Setup surfaces */
    osh_gemca2_add_surfaces(b, nsurfs);

    sf = b->surfs[0];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANEX);
    sf->p[0] = -1;      /* A = -1: f = -x + x_min, normal points out of the body (-x) */
    sf->p[1] = b->a[0]; /* D */

    sf = b->surfs[1];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANEX);
    sf->p[0] = 1;        /* A = +1: f = x - x_max, normal points out of the body (+x) */
    sf->p[1] = -b->a[1]; /* D */

    sf = b->surfs[2];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANEY);
    sf->p[0] = -1;
    sf->p[1] = b->a[2];

    sf = b->surfs[3];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANEY);
    sf->p[0] = 1;
    sf->p[1] = -b->a[3];

    sf = b->surfs[4];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANEZ);
    sf->p[0] = -1;
    sf->p[1] = b->a[4];

    sf = b->surfs[5];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANEZ);
    sf->p[0] = 1;
    sf->p[1] = -b->a[5];

    return 1;
}

/**
 * @brief Setup a cylinder.
 *
 * @details
 *          RCC given user args b->a[*]: (all in OSH_COORD_UNIVERSE)
 *          0,1,2: p - center of cylinder base
 *          3,4,5: r - vector spanning the cylinder from the cylinder base
 *          6: cylinder radius
 *
 * @param[in,out] b - the body which will be setup
 *
 * @returns OSH_OK, or OSH_EINVAL for too few arguments.
 *
 * @author Niels Bassler
 */
static enum osh_status _setup_rcc(struct body *b) {

    int const nsurfs = 3;
    struct surface *sf;

    double *p;
    double *r;

    if (b->na < OSH_GEMCA_NARGS_RCC) {
        return OSH_EINVAL;
    }
    /* Cylinder has a base point p, and is spanned by a user given vector t. */
    p = &(b->a[0]); /* center of cylinder base in OSH_COORD_UNIVERSE */
    r = &(b->a[3]); /* vector spanning the cylinder from the cylinder base in OSH_COORD_UNIVERSE. */

    /* ----------- Setup translation matrix */
    b->coord = OSH_COORD_BZALIGN;
    osh_vect_tmatrix_universe_to_frame(p, r, b->t);

    /* ----------- Setup surfaces */
    osh_gemca2_add_surfaces(b, nsurfs);

    /* base plane in BZALIGN is always at point 0,0,0  */
    sf = b->surfs[0];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANEZ);
    sf->p[0] = -1; /* C : normal vectors of surfaces usually point outwards of volumes */
    sf->p[1] = 0;  /* D = -C * z0 */

    /* top plane */
    sf = b->surfs[1];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANEZ);
    sf->p[0] = 1;                       /* C */
    sf->p[1] = -sqrt(osh_vect_len2(r)); /* D = -C * z0 . In BZALIGN system, this is simply the height of the cylinder */

    sf = b->surfs[2];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_CYLZ);
    sf->p[0] = b->a[6] * b->a[6]; /* radius squared */

    return OSH_OK;
}

/**
 * @brief Setup a elliptical cylinder, freely located and oriented in space.
 *
 * @details
 *          REC given user args b->a[*]: (all in OSH_COORD_UNIVERSE)
 *          0,1,2: p - center of cylinder base
 *          3,4,5: r - height vector, from the base to the top
 *          6,7,8: s - first transverse semi-axis vector
 *          9,10,11: t - second transverse semi-axis vector
 *
 *          The local frame is fixed by the card: +z along r, +x along s
 *          (its part perpendicular to r), +y = z x x. s and t should be
 *          perpendicular to r and to each other; only |t| is used.
 *
 * @param[in,out] b - the body which will be setup
 *
 * @returns OSH_OK, or OSH_EINVAL for too few arguments or degenerate vectors.
 *
 * @author Niels Bassler
 */
static enum osh_status _setup_rec(struct body *b) {
    int const nsurfs = 3;
    struct surface *sf; /* temporary surface */
    enum osh_status rc;

    double *p;
    double *r;
    double *s;
    double *t;

    if (b->na < OSH_GEMCA_NARGS_REC) {
        return OSH_EINVAL;
    }
    p = &(b->a[0]); /* center of cylinder base */
    r = &(b->a[3]); /* height */
    s = &(b->a[6]); /* first transverse semi-axis */
    t = &(b->a[9]); /* second transverse semi-axis */

    /* ----------- Setup translation matrix: base at the local origin, r along +z, s along +x */
    b->coord = OSH_COORD_BZALIGN;
    rc = osh_vect_tmatrix_universe_to_frame_rs(p, r, s, b->t);
    if (rc != OSH_OK) {
        return rc;
    }

    /* ----------- Setup surfaces */
    osh_gemca2_add_surfaces(b, nsurfs);

    /* base plane, at local z = 0 */
    sf = b->surfs[0];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANEZ);
    sf->p[0] = -1; /* C */
    sf->p[1] = 0;  /* D = -C * z0 */

    /* top plane, at local z = |r| */
    sf = b->surfs[1];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANEZ);
    sf->p[0] = 1;                       /* C */
    sf->p[1] = -sqrt(osh_vect_len2(r)); /* D = -C * z0 */

    sf = b->surfs[2];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_ELLZ);
    sf->p[0] = osh_vect_len2(s); /* semi-axis^2 along local x */
    sf->p[1] = osh_vect_len2(t); /* semi-axis^2 along local y */

    return OSH_OK;
}

/**
 * @brief Setup a truncated cone.
 *
 * @details
 *          TRC given user args b->a[*]: (all in OSH_COORD_UNIVERSE)
 *          0,1,2: p - center point of cone base
 *          3,4,5: r - vector along cone center axis, from the base to the top
 *          6: r1 - radius at cone base
 *          7: r2 - radius at cone top
 *          r1 and r2 are >= 0, not both 0; either may be the larger one.
 *
 *          The cone surface x^2 + y^2 - k z^2 = 0 has its apex at the local
 *          origin, so the frame is placed at the apex, on the axis at signed
 *          distance a = h r1 / (r1 - r2) from the base. In that frame the base
 *          lies at z = -a and the top at z = h - a, and the radius at z is
 *          sqrt(k) |z| with k = ((r1 - r2) / h)^2. Radii equal to a relative
 *          1e-6 give a cylinder, since the apex would be too far away to keep
 *          body-local coordinates precise.
 *
 * @param[in,out] b - the body which will be setup
 *
 * @returns OSH_OK, or OSH_EINVAL for too few arguments or invalid radii/height.
 *
 * @author Niels Bassler
 */
static enum osh_status _setup_trc(struct body *b) {

    int const nsurfs = 3;
    double const trc_cyl_rtol = 1e-6; /* relative radius difference treated as a cylinder */
    struct surface *sf;               /* temporary surface */

    double *p;
    double *r;

    double apex[3];
    double h;
    double r1;
    double r2;
    double a;      /* signed distance from the base to the apex along r */
    double z_base; /* local z of the base plane */
    double z_top;  /* local z of the top plane */
    int i;

    if (b->na < OSH_GEMCA_NARGS_TRC) {
        return OSH_EINVAL;
    }
    p = &(b->a[0]); /* center point of cone base */
    r = &(b->a[3]); /* vector along cone center axis */
    r1 = (b->a[6]); /* radius at cone base */
    r2 = (b->a[7]); /* radius at cone top */
    h = sqrt(osh_vect_len2(r));
    if (!(h > 0.0) || !(r1 >= 0.0) || !(r2 >= 0.0) || (r1 == 0.0 && r2 == 0.0)) {
        return OSH_EINVAL;
    }

    b->coord = OSH_COORD_BZALIGN;
    osh_gemca2_add_surfaces(b, nsurfs);

    /* Nearly equal radii put the apex at a = h r1 / (r1 - r2), arbitrarily far
     * away, and body-local coordinates of size |a| lose their precision. Below
     * a relative difference of 1e-6 build a cylinder of the mean radius
     * instead: it deviates from the cone by at most 5e-7 r, and the apex
     * otherwise stays within 1e6 h of the body. */
    if (fabs(r1 - r2) <= trc_cyl_rtol * fmax(r1, r2)) {
        /* No usable apex: a cylinder, framed at the base like RCC. */
        osh_vect_tmatrix_universe_to_frame(p, r, b->t);
        z_base = 0.0;
        z_top = h;

        sf = b->surfs[2];
        osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_CYLZ);
        sf->p[0] = 0.25 * (r1 + r2) * (r1 + r2); /* mean radius squared */
    } else {
        a = h * r1 / (r1 - r2);
        for (i = 0; i < 3; i++) {
            apex[i] = p[i] + (a / h) * r[i];
        }
        osh_vect_tmatrix_universe_to_frame(apex, r, b->t);
        z_base = -a;
        z_top = h - a;

        sf = b->surfs[2];
        osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_CONE);
        sf->p[0] = 0.0;                               /* apex at the local origin (unused by the evaluators) */
        sf->p[1] = ((r1 - r2) / h) * ((r1 - r2) / h); /* k: radius^2 = k z^2 */
    }

    /* base plane: inside where z > z_base */
    sf = b->surfs[0];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANEZ);
    sf->p[0] = -1;     /* C */
    sf->p[1] = z_base; /* D = -C * z0 */

    /* top plane: inside where z < z_top */
    sf = b->surfs[1];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANEZ);
    sf->p[0] = 1;      /* C */
    sf->p[1] = -z_top; /* D = -C * z0 */

    return OSH_OK;
}

/**
 * @brief Setup an ellipsoid.
 *
 * @details
 *          ELL given user args b->a[*]: (all in OSH_COORD_UNIVERSE)
 *          0,1,2: p - center point of ellipsoid
 *          3,4,5: r - semi-axis vector 1 from p
 *          6,7,8: s - semi-axis vector 2 from p
 *          9,10,11: t - semi-axis vector 3 from p
 *          r, s and t must be orthogonal.
 *
 *          The local frame is fixed by the card: +z along r, +x along s
 *          (its part perpendicular to r), +y = z x x; only |t| is used.
 *
 * @param[in,out] b - the body which will be setup
 *
 * @returns OSH_OK, or OSH_EINVAL for too few arguments or degenerate vectors.
 *
 * @author Niels Bassler
 */
static enum osh_status _setup_ell(struct body *b) {

    int const nsurfs = 1;
    struct surface *sf; /* temporary surface */
    enum osh_status rc;

    double *p;
    double *r;
    double *s;
    double *t;

    if (b->na < OSH_GEMCA_NARGS_ELL) {
        return OSH_EINVAL;
    }
    p = &(b->a[0]); /* center point of ellipsoid */
    r = &(b->a[3]); /* semi-axis vector 1 */
    s = &(b->a[6]); /* semi-axis vector 2 */
    t = &(b->a[9]); /* semi-axis vector 3 */

    /* ----------- Setup translation matrix: center at the local origin, r along +z, s along +x */
    b->coord = OSH_COORD_BZALIGN;
    rc = osh_vect_tmatrix_universe_to_frame_rs(p, r, s, b->t);
    if (rc != OSH_OK) {
        return rc;
    }

    /* ----------- Setup surfaces: a closed ellipsoid, x^2/A^2 + y^2/B^2 + z^2/C^2 = 1 */
    osh_gemca2_add_surfaces(b, nsurfs);
    sf = b->surfs[0];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_ELLIPSOID);
    sf->p[0] = osh_vect_len2(s); /* A^2, along local x */
    sf->p[1] = osh_vect_len2(t); /* B^2, along local y */
    sf->p[2] = osh_vect_len2(r); /* C^2, along local z */

    return OSH_OK;
}

/**
 * @brief Setup a YZ plane for a given X.
 *
 * @details
 *          YZP given user args b->a[*]: (in OSH_COORD_UNIVERSE)
 *          0: position of X-plane
 *          Normal vector will point in positive X-direction.
 *
 * @param[in,out] b - the body which will be setup
 *
 * @returns 1
 *
 * @author Niels Bassler
 */
static int _setup_yzp(struct body *b) {
    /* YZP given user args a[*]:
       0: position of X-plane
     */

    int const nsurfs = 1;
    struct surface *sf; /* temporary surface */

    /* ----------- Setup translation matrix */
    b->coord = OSH_COORD_UNIVERSE; /* no translation matrix needed */

    /* ----------- Setup surfaces */
    osh_gemca2_add_surfaces(b, nsurfs);

    sf = b->surfs[0];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANEX);
    sf->p[0] = 1;        /* A */
    sf->p[1] = -b->a[0]; /* D = -A * x0 */

    return 1;
}

/**
 * @brief Setup a XZ plane for a given Y.
 *
 * @details
 *          XZP given user args b->a[*]: (in OSH_COORD_UNIVERSE)
 *          0: position of Y-plane
 *          Normal vector will point in positive Y-direction.
 *
 * @param[in,out] b - the body which will be setup
 *
 * @returns 1
 *
 * @author Niels Bassler
 */
static int _setup_xzp(struct body *b) {
    /* XZP given user args a[*]:
       0: position of Y-plane
     */

    int const nsurfs = 1;
    struct surface *sf; /* temporary surface */

    /* ----------- Setup translation matrix */
    b->coord = OSH_COORD_UNIVERSE; /* no translation matrix needed */

    /* ----------- Setup surfaces */
    osh_gemca2_add_surfaces(b, nsurfs);

    sf = b->surfs[0];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANEY);
    sf->p[0] = 1;        /* B */
    sf->p[1] = -b->a[0]; /* D = -B * y0 */

    return 1;
}

/**
 * @brief Setup a XY plane for a given Z.
 *
 * @details
 *          XYP given user args b->a[*]: (in OSH_COORD_UNIVERSE)
 *          0: position of Z-plane
 *          Normal vector will point in positive Z-direction.
 *
 * @param[in,out] b - the body which will be setup
 *
 * @returns 1
 *
 * @author Niels Bassler
 */
static int _setup_xyp(struct body *b) {
    /* XYP given user args a[*]:
       0: position of Z-plane
     */

    int const nsurfs = 1;
    struct surface *sf; /* temporary surface */

    /* ----------- Setup translation matrix */
    b->coord = OSH_COORD_UNIVERSE; /* no translation matrix needed */

    /* ----------- Setup surfaces */
    osh_gemca2_add_surfaces(b, nsurfs);

    sf = b->surfs[0];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANEZ);
    sf->p[0] = 1;        /* C */
    sf->p[1] = -b->a[0]; /* D = -C * z0 */

    return 1;
}

/**
 * @brief Setup a plane at an arbitrary position and oritentation.
 *
 * @details Normal vector will point into the volume defining the body.
 *
 * @param[in,out] b - the body which will be setup
 *
 * @returns 1
 *
 * @author Niels Bassler
 */
static int _setup_pla(struct body *b) {
    /* PLA given user args a[*]:
       0,1,2: normal vector of plane, pointing *away* from the body volume (this is FLUKA notation)
       3,4,5: a point in the plane
     */

    int const nsurfs = 1;
    struct surface *sf; /* temporary surface */

    double *p;
    double *r;

    p = &(b->a[0]);
    r = &(b->a[3]);

    /* ----------- Setup translation matrix */
    b->coord = OSH_COORD_UNIVERSE; /* no translation matrix needed */

    /* ----------- Setup surfaces */
    osh_gemca2_add_surfaces(b, nsurfs);

    sf = b->surfs[0];
    osh_gemca2_add_surf_pars(sf, OSH_GEMCA_SURF_PLANE);
    osh_vect_eqpln(p, r, sf->p);

    return 1;
}

/**
 * @brief Rotate a body.
 *
 * @details
 *
 * @param[in,out] b - the body which will be rotated
 *
 * @returns 1
 *
 * @author Niels Bassler
 */
static int _setup_rot(struct body *b) {
    /* ROT given user args a[*]:
       0: body number affected
       1,2,3: rotation over some axes
     */
    (void) b;

    // TODO
    return 1;
}

/**
 * @brief Copy a body.
 *
 * @details Copy a body to a new position.
 *
 * @param[in,out] b - the body which will be copied
 *
 * @returns 1
 *
 * @author Niels Bassler
 */
static int _setup_cpy(struct body *b) {
    /* REC given user args a[*]:
       0: body number to be copied
       1:---23: any parameter affectes ?
     */

    (void) b;
    // TODO
    return 1;
}

/**
 * @brief Move a body.
 *
 * @details
 *
 * @param[in,out] b - the body which will be moved
 *
 * @returns 1
 *
 * @author Niels Bassler
 */
static int _setup_mov(struct body *b) {
    /* REC given user args a[*]:
       0: body number affected
       1:---23: any parameter affectes
     */
    (void) b;
    // TODO
    return 1;
}

/**
 * @brief returns the first three vertices for ARB body in FLUKA format.
 *
 * @details The 4th vertex is redundant and not needed.
 *
 * @param[in] d - a faces vertex-index descriptor as double, see ARB manual in FLUKA. e.g. 1243.0 for vertex 1,2,4
 * and 3.
 * @param[out] i - indices -1 if error
 *
 * @returns
 *
 * @author Niels Bassler
 */
static void _vertex_index_arb_fluka(double d, int *i) {
    char s[12];
    int j;
    int k;

    snprintf(s, 11, "%.0f", d);

    for (j = 0; j < 3; j++) {
        k = s[j] - '0';
        if ((k > 0) && (k < 9)) { /* than may max be 8 indices */
            i[j] = k - 1;         /* convert FORTRAN indices to C indices by subtracting one */
        } else {
            i[j] = -1;
        }
    }
}
