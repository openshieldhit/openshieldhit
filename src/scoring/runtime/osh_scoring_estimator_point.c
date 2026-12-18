#include "scoring/runtime/osh_scoring_estimator_common.h"
#include "scoring/runtime/osh_scoring_estimator_internal.h"

/**
 * @brief Point-deposit counterpart of osh_scoring_estimator_step_energy.
 *
 * Books the whole released energy (st->de) at the single located bin.  A point
 * has no track, so there is no path fraction.
 */
enum osh_status osh_scoring_estimator_point_energy(struct osh_scoring_runtime const *rt,
                                                   struct osh_scoring_accumulator *acc_set,
                                                   struct osh_scoring_geometry_score_group const *group,
                                                   size_t spatial_idx,
                                                   struct particle const *part,
                                                   struct step const *st) {
    size_t i;
    size_t db;           /* Index into the differential bins for the current spatial bin */
    size_t db2;          /* Index into the differential bins for the current spatial bin */
    size_t score_idx;    /* Index into the scoring array for the current spatial bin */
    double energy_score; /* Score for the current spatial bin */
    struct osh_scoring_page_runtime const *page;
    struct osh_scoring_accumulator *acc;

    for (i = 0; i < group->npages; ++i) {
        page = &rt->pages[group->first_page + i];
        acc = &acc_set[group->first_page + i];
        if (!osh_scoring_page_passes_filters(page, part, st)) {
            continue;
        }
        if (!osh_scoring_estimator_resolve_diff_bins(page, rt, part, st, &db, &db2)) {
            continue;
        }
        if (spatial_idx >= page->diff_stride) {
            return OSH_ESTATE;
        }
        /* Point ENERGY books the whole local energy release at one spatial bin.
         * There is no path fraction on the point-deposit path. */
        score_idx = osh_scoring_estimator_flat_bin(page, spatial_idx, db, db2);
        energy_score = st->de;
        osh_score_deposit(acc->data, score_idx, energy_score);
    }
    return OSH_OK;
}

/**
 * @brief Point-deposit counterpart of osh_scoring_estimator_step_dose.
 *
 * Books de/rho (times a dose-to-medium SP ratio) at the single located bin.
 * Neutral particles release energy here but do not deposit charged-particle dose
 * locally, so they book energy but not dose.
 */
enum osh_status osh_scoring_estimator_point_dose(struct osh_scoring_runtime const *rt,
                                                 struct osh_scoring_accumulator *acc_set,
                                                 struct osh_scoring_geometry_score_group const *group,
                                                 size_t spatial_idx,
                                                 struct particle const *part,
                                                 struct step const *st) {
    size_t i;
    size_t db;
    size_t db2;
    size_t score_idx;  /* Index into the scoring array for the current spatial bin */
    double sp_ratio;   /* Stopping-power ratio for converting dose-to-transport into dose-to-medium */
    double dose_score; /* Score for the current spatial bin */
    struct osh_scoring_dose_sp_ctx sp;
    struct osh_scoring_page_runtime const *page;
    struct osh_scoring_accumulator *acc;

    if (part->charge == 0) {
        return OSH_OK;
    }
    if (!(st->rho > 0.0)) {
        return OSH_OK;
    }
    sp = osh_scoring_estimator_dose_sp_gather(rt, part, st);

    /* group is a run of DOSE or DOSEGY pages for the same geometry, not a run of
     * bins.  Each page may have different filters, Settings overrides, and
     * differential axes, so the page loop remains even though point scoring
     * usually has only one located crossing. */
    for (i = 0; i < group->npages; ++i) {
        page = &rt->pages[group->first_page + i];
        acc = &acc_set[group->first_page + i];
        if (!osh_scoring_page_passes_filters(page, part, st)) {
            continue;
        }

        /* The stopping-power ratio is computed once per page, not per bin, because the
         * page's Settings override (if any) determines the medium for the SP
         * calculation.  The located bin may be in a different medium than the
         * transport medium, so the SP ratio is needed to convert dose-to-transport
         * into dose-to-medium. */
        sp_ratio = osh_scoring_estimator_dose_sp_ratio(&sp, rt, page);
        if (!osh_scoring_estimator_resolve_diff_bins(page, rt, part, st, &db, &db2)) {
            continue;
        }
        if (spatial_idx >= page->diff_stride) {
            return OSH_ESTATE;
        }
        /* Point DOSE books de/rho [MeV*cm3/g] at one spatial bin.  The optional
         * stopping-power ratio converts dose-to-transport into dose-to-medium;
         * postprocess divides by bin volume. */
        score_idx = osh_scoring_estimator_flat_bin(page, spatial_idx, db, db2);
        dose_score = (st->de / st->rho) * sp_ratio;
        osh_score_deposit(acc->data, score_idx, dose_score);
    }
    return OSH_OK;
}

/**
 * @brief Point-deposit counterpart of osh_scoring_estimator_step_dirtydose.
 *
 * Identical to osh_scoring_estimator_point_dose(), except a page books dose only
 * when the projectile's mass stopping power in that page's scoring medium exceeds
 * OSH_DIRTYDOSE_MASS_SP_THRESHOLD [MeV*cm^2/g].  Neutrals are excluded up front
 * (charge == 0); the mass-SP gate additionally drops charged particles below the
 * threshold and any species without an SP-table entry.
 */
enum osh_status osh_scoring_estimator_point_dirtydose(struct osh_scoring_runtime const *rt,
                                                      struct osh_scoring_accumulator *acc_set,
                                                      struct osh_scoring_geometry_score_group const *group,
                                                      size_t spatial_idx,
                                                      struct particle const *part,
                                                      struct step const *st) {
    size_t i;
    size_t db;
    size_t db2;
    size_t score_idx;
    double sp_ratio;
    double mass_sp;
    double dose_score;
    struct osh_scoring_dose_sp_ctx sp;
    struct osh_scoring_page_runtime const *page;
    struct osh_scoring_accumulator *acc;

    if (part->charge == 0) {
        return OSH_OK;
    }
    if (!(st->rho > 0.0)) {
        return OSH_OK;
    }
    sp = osh_scoring_estimator_dose_sp_gather(rt, part, st);

    for (i = 0; i < group->npages; ++i) {
        page = &rt->pages[group->first_page + i];
        acc = &acc_set[group->first_page + i];
        if (!osh_scoring_page_passes_filters(page, part, st)) {
            continue;
        }
        /* Mass-LET in this page's scoring medium [MeV*cm^2/g]; the override (if any)
         * is folded in exactly as it is for the dose scale. */
        sp_ratio = osh_scoring_estimator_dose_sp_ratio(&sp, rt, page);
        mass_sp = sp.sp_tr * sp_ratio;
        if (!(mass_sp > OSH_DIRTYDOSE_MASS_SP_THRESHOLD)) {
            continue; /* below the dirty-dose LET threshold (or mass SP unavailable) */
        }
        if (!osh_scoring_estimator_resolve_diff_bins(page, rt, part, st, &db, &db2)) {
            continue;
        }
        if (spatial_idx >= page->diff_stride) {
            return OSH_ESTATE;
        }
        score_idx = osh_scoring_estimator_flat_bin(page, spatial_idx, db, db2);
        dose_score = (st->de / st->rho) * sp_ratio;
        osh_score_deposit(acc->data, score_idx, dose_score);
    }
    return OSH_OK;
}

/* Dose- and track-averaged LET [MeV/cm] of an ion that stops from its birth
 * energy, in the medium and at the density this page scores LET in: the
 * transport medium, unless the page's Settings override names another medium
 * and/or density (same rules as osh_scoring_estimator_step_let_apply()).
 *
 * The slowing-down integrals come from osh_material_runtime_stop_tail(), which
 * owns the stopping-power model below the table floor.  Here we only form the
 * two averages over the full stop from E0 = a * e0:
 *
 *     LET_D = rho * int S dE / E0     (dose-weighted)
 *     LET_T = rho * E0 / R            (track-weighted)
 *
 * Returns 1 and fills both values, or 0 when no stopping power is available. */
static int point_stopping_lets(struct osh_scoring_runtime const *rt,
                               struct osh_scoring_page_runtime const *page,
                               struct particle const *part,
                               struct step const *st,
                               size_t proj_idx,
                               double *let_dose_out,
                               double *let_track_out) {
    int medium;         /* material the LET is evaluated in */
    double rho;         /* density the LET is evaluated at [g/cm^3] */
    double e_per_nuc;   /* birth energy per nucleon e0 [MeV/u] */
    double e_total;     /* birth energy E0 = a * e0 [MeV] */
    double sp0;         /* stopping power at e0 [MeV cm^2/g] */
    double range;       /* residual range R [g/cm^2] */
    double sp_integral; /* int_0^E0 S dE [MeV^2 cm^2/g] */

    medium = st->medium;
    rho = st->rho;
    if (page->has_sset) {
        if (page->sset.has_medium && page->sset.medium >= 0) {
            medium = page->sset.medium;
            rho = (double) rt->mat_tables->rho[medium];
        }
        if (page->sset.has_density_g_cm3) {
            rho = page->sset.density_g_cm3;
        }
    }
    /* On the point path p[3] == q[3] is the birth kinetic energy. */
    e_per_nuc = st->p[3] / (double) part->a;
    osh_material_runtime_stop_tail(
        rt->mat_tables, (size_t) medium, proj_idx, e_per_nuc, part->a, &sp0, &range, &sp_integral);
    if (!(range > 0.0) || !(rho > 0.0)) {
        return 0;
    }
    e_total = (double) part->a * e_per_nuc;
    *let_dose_out = rho * sp_integral / e_total;
    *let_track_out = rho * e_total / range;
    return 1;
}

/* Shared body of the DLET and TLET point handlers.
 *
 * A sub-threshold recoil, fragment or stopping ion deposits its energy de at a
 * point, with no track length (issue #227).  Its LET contribution is that of
 * its full stop, so the two averages book what a step-down to rest would book:
 *
 *     DLET:  (LET_D * de, de)       dose weight de
 *     TLET:  (de, de / LET_T)       track weight = residual range in cm
 *
 * An isolated deposit therefore gives DLET = LET_D and TLET = LET_T.  A species
 * with no stopping-power column has no representable LET and is skipped; its
 * energy and dose still score on their own point paths. */
static enum osh_status point_let(struct osh_scoring_runtime const *rt,
                                 struct osh_scoring_accumulator *acc_set,
                                 struct osh_scoring_geometry_score_group const *group,
                                 size_t spatial_idx,
                                 struct particle const *part,
                                 struct step const *st,
                                 int track_averaged) {
    size_t i;
    size_t proj_idx;
    double let_dose;  /* dose-averaged LET of the stop [MeV/cm] */
    double let_track; /* track-averaged LET of the stop [MeV/cm] */
    struct osh_scoring_page_runtime const *page;
    struct osh_scoring_accumulator *acc;

    if (part->z == 0 || part->a == 0 || !(st->rho > 0.0) || !(st->de > 0.0) || st->medium < 0 || !rt->mat_tables) {
        return OSH_OK;
    }
    if (!osh_scoring_estimator_find_proj_idx(rt->mat_tables, (unsigned int) part->z, &proj_idx)) {
        return OSH_OK;
    }

    for (i = 0; i < group->npages; ++i) {
        page = &rt->pages[group->first_page + i];
        acc = &acc_set[group->first_page + i];
        if (!osh_scoring_page_passes_filters(page, part, st)) {
            continue;
        }
        if (!point_stopping_lets(rt, page, part, st, proj_idx, &let_dose, &let_track)) {
            continue;
        }
        if (spatial_idx >= page->diff_stride) {
            return OSH_ESTATE;
        }
        /* Differential axes are not valid for DLET/TLET pages, so spatial_idx is
         * the complete bin index. */
        if (track_averaged) {
            osh_score_deposit(acc->data, spatial_idx, st->de);
            osh_score_deposit(acc->data2, spatial_idx, st->de / let_track);
        } else {
            osh_score_deposit(acc->data, spatial_idx, let_dose * st->de);
            osh_score_deposit(acc->data2, spatial_idx, st->de);
        }
    }
    return OSH_OK;
}

/**
 * @brief Point-deposit counterpart of osh_scoring_estimator_step_dlet.
 *
 * Books the dose-averaged LET of the deposit's full stop; see point_let().
 */
enum osh_status osh_scoring_estimator_point_dlet(struct osh_scoring_runtime const *rt,
                                                 struct osh_scoring_accumulator *acc_set,
                                                 struct osh_scoring_geometry_score_group const *group,
                                                 size_t spatial_idx,
                                                 struct particle const *part,
                                                 struct step const *st) {
    return point_let(rt, acc_set, group, spatial_idx, part, st, 0);
}

/**
 * @brief Point-deposit counterpart of osh_scoring_estimator_step_tlet.
 *
 * Books the track-averaged LET of the deposit's full stop; see point_let().
 */
enum osh_status osh_scoring_estimator_point_tlet(struct osh_scoring_runtime const *rt,
                                                 struct osh_scoring_accumulator *acc_set,
                                                 struct osh_scoring_geometry_score_group const *group,
                                                 size_t spatial_idx,
                                                 struct particle const *part,
                                                 struct step const *st) {
    return point_let(rt, acc_set, group, spatial_idx, part, st, 1);
}
