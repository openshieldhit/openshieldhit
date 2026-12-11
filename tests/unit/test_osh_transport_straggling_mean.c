#include <math.h>
#include <stdio.h>
#include <string.h>

#include "common/osh_particle_pool.h"
#include "common/osh_step_segment.h"
#include "material/runtime/osh_material_runtime.h"
#include "particle/osh_particle_pdg.h"
#include "random/osh_rng.h"
#include "scoring/runtime/osh_scoring_runtime.h"
#include "test_assert.h"
#include "transport/osh_transport.h"
#include "transport/osh_transport_ion.h"
#include "transport/osh_transport_ion_step.h"

/*
 * Energy straggling must not move the mean energy loss: over many single
 * boundary-limited steps through one layer, the mean exit energy with STRAGG 1
 * (Gaussian) and STRAGG 2 (Vavilov/Landau dispatch) equals the deterministic
 * STRAGG 0 (CSDA) exit energy within Monte Carlo error.
 *
 * The layers cover the Vavilov fit and the Gaussian branch of STRAGG 2, and
 * thin layers where the Bohr width σ exceeds the mean loss ΔE (κ ≈ 0.004):
 * there a Gaussian draw clamped at zero loss overstates the mean loss by ~10 %
 * (#345).  The blend and truncated-Landau branches (κ < 2e-3) need layers of
 * ≲ 3 µm here, where the range-table round trip understates the CSDA loss
 * (2 µm: 0.45 keV against 2.53 keV analytic; TODO.md) so far that the
 * exit-energy clamp at E₀ clips STRAGG 2 draws.  Their zero mean is tested at
 * the sampler level in test_osh_physics_strag.c.
 *
 * Synthetic water-like medium: Z/A = 0.555, ρ = 1, proton CSDA range
 * R(E) = 0.0022·E^1.77 g/cm² (E in MeV), tabulated on a log grid.  MCS and
 * nuclear interactions are off, so straggling is the only random process.
 */

#define NE 400u      /* range-table energy nodes */
#define NHIST 200000 /* steps per configuration */

static float range_csda[3u * 1u * NE]; /* [3 materials][1 projectile][NE] */

/* Mean and standard error of the energy loss over NHIST steps of length ds_cm
 * for a proton of energy e0 [MeV], straggling mode @p mode. */
static void mean_loss(double e0, double ds_cm, int mode, double *mean_out, double *se_out) {
    struct osh_particle_pool pool;
    struct particle part;
    struct osh_zone_ref zone_ref;
    struct osh_step_segment segment;
    struct osh_transport_context ctx;
    struct osh_material_runtime mat_rt;
    struct osh_scoring_runtime score_rt;
    struct osh_rng rng;
    float rho_f[3];
    float z_mean[3];
    float z_over_a[3];
    float zero_material[3];
    unsigned int projectile_z[1];
    unsigned int projectile_a[1];
    double projectile_mass_mev[1];
    double sum;  /* Σ loss [MeV] */
    double sum2; /* Σ loss² [MeV²] */
    double loss; /* energy loss of one step [MeV] */
    double var;  /* sample variance of the loss */
    long i;
    size_t k;

    ASSERT_TRUE(osh_particle_from_pdg(&part, OSH_PART_PDG_PROTON) == 1);

    projectile_z[0] = 1u;
    projectile_a[0] = 1u;
    projectile_mass_mev[0] = 938.272046;

    memset(&mat_rt, 0, sizeof(mat_rt));
    mat_rt.emin = 0.1;
    mat_rt.emax = 300.0;
    mat_rt.log_emin = log(mat_rt.emin);
    mat_rt.inv_dlog = (double) (NE - 1u) / log(mat_rt.emax / mat_rt.emin);
    memset(range_csda, 0, sizeof(range_csda));
    for (k = 0u; k < NE; ++k) {
        range_csda[2u * NE + k] = (float) (0.0022 * pow(exp(mat_rt.log_emin + (double) k / mat_rt.inv_dlog), 1.77));
    }

    rho_f[0] = 0.0f;
    rho_f[1] = 0.0f;
    rho_f[2] = 1.0f;
    z_mean[0] = 0.0f;
    z_mean[1] = 0.0f;
    z_mean[2] = 7.22f;
    z_over_a[0] = 0.0f;
    z_over_a[1] = 0.0f;
    z_over_a[2] = 0.555f;
    zero_material[0] = 0.0f;
    zero_material[1] = 0.0f;
    zero_material[2] = 0.0f;

    mat_rt.nmaterials = 3u;
    mat_rt.nprojectiles = 1u;
    mat_rt.nenergy = NE;
    mat_rt.range_csda = range_csda;
    mat_rt.rho = rho_f;
    mat_rt.z_mean = z_mean;
    mat_rt.z_over_a = z_over_a;
    mat_rt.rad_length = zero_material;
    mat_rt.moliere_chic2 = zero_material;
    mat_rt.moliere_screen_z = zero_material;
    mat_rt.projectile_z = projectile_z;
    mat_rt.projectile_a = projectile_a;
    mat_rt.projectile_mass_mev = projectile_mass_mev;

    memset(&ctx, 0, sizeof(ctx));
    ctx.params.deltae = 0.99f;
    ctx.params.mcs_mode = OSH_TRANSPORT_MCS_OFF;
    ctx.params.straggling_mode = (char) mode;
    ctx.params.nuclear_inelastic = 0;
    ctx.params.nuclear_elastic = 0;

    memset(&zone_ref, 0, sizeof(zone_ref));
    zone_ref.zone_idx = 0u;
    zone_ref.material_idx = 2u;

    memset(&score_rt, 0, sizeof(score_rt));
    osh_rng_init(&rng, OSH_RNG_TYPE_PCG32, 20261211u, 0u);
    ASSERT_TRUE(osh_particle_pool_init(&pool, 1u) == OSH_OK);

    sum = 0.0;
    sum2 = 0.0;
    for (i = 0; i < NHIST; ++i) {
        segment.ds = ds_cm;
        pool.n = 1u;
        pool.x[0] = 0.0;
        pool.y[0] = 0.0;
        pool.z[0] = 0.0;
        pool.ux[0] = 0.0;
        pool.uy[0] = 0.0;
        pool.uz[0] = 1.0;
        pool.e[0] = e0;
        pool.wt[0] = 1.0;
        pool.prim_idx[0] = 0u;
        pool.gen[0] = 0u;
        pool.species[0] = &part;
        ASSERT_TRUE(
            osh_transport_ion_step(&pool, 0u, &zone_ref, &segment, 1u, NULL, &ctx, NULL, &mat_rt, &score_rt, NULL, &rng)
            == OSH_OK);
        loss = e0 - pool.e[0];
        sum += loss;
        sum2 += loss * loss;
    }
    osh_particle_pool_free(&pool);

    *mean_out = sum / (double) NHIST;
    var = (sum2 - sum * sum / (double) NHIST) / (double) (NHIST - 1);
    *se_out = sqrt(fmax(var, 0.0) / (double) NHIST);
}

/* One layer: STRAGG 1 and 2 against STRAGG 0, within 5 standard errors. */
static void check_layer(char const *label, double e0, double ds_cm) {
    double m0;
    double se0;
    double m;
    double se;
    int mode;

    mean_loss(e0, ds_cm, OSH_TRANSPORT_STRAGGLING_OFF, &m0, &se0);
    ASSERT_TRUE(m0 > 0.0);
    /* STRAGG 0 is deterministic; se0 is round-off from the one-pass variance. */
    ASSERT_TRUE(se0 < 1.0e-6 * m0);

    for (mode = OSH_TRANSPORT_STRAGGLING_GAUSSIAN; mode <= OSH_TRANSPORT_STRAGGLING_VAVILOV; ++mode) {
        mean_loss(e0, ds_cm, mode, &m, &se);
        printf("%-26s STRAGG %d: <loss> = %.6e MeV, CSDA %.6e, diff %+.2f SE (%.2e rel)\n",
               label,
               mode,
               m,
               m0,
               (m - m0) / se,
               (m - m0) / m0);
        ASSERT_TRUE(se > 0.0);
        ASSERT_TRUE(fabs(m - m0) < 5.0 * se);
    }
}

int main(void) {
    /* κ ≈ 0.004, σ_Bohr ≈ 1.1·ΔE: Vavilov fit for STRAGG 2; #345 regime for STRAGG 1. */
    check_layer("5 um water, 50 MeV", 50.0, 5.0e-4);
    /* κ ≈ 0.015, σ ≈ 0.6·ΔE: Vavilov branch, truncated-Gaussian STRAGG 1. */
    check_layer("20 um water, 20 MeV", 20.0, 2.0e-3);
    /* κ ≈ 0.16: Vavilov branch, σ ≪ ΔE. */
    check_layer("200 um water, 50 MeV", 50.0, 2.0e-2);
    /* κ > 10: Gaussian branch of STRAGG 2. */
    check_layer("200 um water, 5 MeV", 5.0, 2.0e-2);
    return 0;
}
