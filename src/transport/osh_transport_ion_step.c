#include "transport/osh_transport_ion_step.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "common/osh_coord.h"
#include "common/osh_diag.h"
#include "common/osh_particle_pool.h"
#include "common/osh_ray.h"
#include "common/osh_step.h"
#include "common/osh_step_segment.h"
#include "gemca/runtime/osh_gemca_runtime.h"
#include "material/osh_material.h"
#include "material/runtime/osh_material_runtime.h"
#include "particle/osh_particle_pdg.h"
#include "physics/atomic/osh_physics_bethe.h"
#include "physics/atomic/osh_physics_scat.h"
#include "physics/atomic/osh_physics_scat_highland.h"
#include "physics/atomic/osh_physics_strag.h"
#include "physics/atomic/osh_physics_strag_landau.h"
#include "physics/atomic/osh_physics_strag_vavilov.h"
#include "physics/nuclear/osh_nuclear_handler.h"
#include "physics/nuclear/osh_nuclear_tripathi.h"
#include "random/osh_rng.h"
#include "scoring/runtime/osh_scoring_point.h"
#include "scoring/runtime/osh_scoring_step.h"
#include "transport/osh_fragment_pool.h"
#include "transport/osh_neutron_pool.h"
#include "transport/osh_transport.h"
#include "transport/osh_transport_boundary.h"

/*
 * Relative tolerance for step-length equality comparisons [dimensionless].
 * Used to detect that the actual step equals the requested CSDA step after a
 * hinge clip.  Not a spatial quantity — do not confuse with BOUNDARY_EPS.
 */
#define OSH_TRANSPORT_STEP_LEN_REL_TOL 1.0e-12

/*
 * Maximum projected RMS scattering angle per substep [rad].
 * Steps are split so that θ₀ ≤ this threshold before MCS is sampled,
 * keeping the Highland Gaussian approximation valid.
 */
#define OSH_TRANSPORT_THETA_MAX_RAD 0.1

/*
 * Maximum lateral displacement built up within one substep [cm].
 *
 * A substep is modelled as a straight leg plus a single deflection, at a
 * random hinge or (boundary-limited steps) at the step end.  Its lateral
 * deviation from the true random walk inside the step is of order θ₀(s)·s
 * (a 1σ scale, not a hard bound).  Capping the step so that θ₀(s)·s ≤ this
 * value makes long, low-density zones (metre-scale air paths) be crossed in
 * many substeps instead of one, so MCS is resolved along the path (issue #325).
 *
 * The cap is a transport accuracy setting: it controls the *shape* of the
 * lateral distribution, which a few hinges per track reproduce poorly.
 * Bielajew & Salvat (2001, Figs. 8-13) show that a single-step distribution
 * differs manifestly from the analog one, that the artefacts disappear at four
 * or more steps, and that with ~10 steps per trajectory any difference is
 * hardly visible; PENELOPE's guidance is likewise smax ≲ 1/10 of the body
 * thickness.  At 0.2 mm, a 70 MeV proton in air takes ~15 cm per substep, so
 * 2 m of air gets ~13 hinges.
 *
 * The cap only binds where a step would otherwise be long *and* scattering is
 * non-negligible: in condensed media DELTAE/DEMIN and the zone/voxel
 * boundaries already force much shorter steps (the tests/reference water IDD
 * decks are bit-identical with and without it).
 *
 * References:
 * Bielajew AF, Salvat F. Improved electron transport mechanics in the
 * PENELOPE Monte-Carlo model. Nucl Instrum Methods B. 2001;173(3):332-343.
 * doi:10.1016/S0168-583X(00)00363-3.
 */
#define OSH_TRANSPORT_MCS_LATERAL_MAX_CM 0.02

/*
 * Hard minimum ion kinetic energy [MeV/nucleon].
 * Particles below this threshold are killed regardless of tcut.
 * Set to the runtime SP/range table lower bound OSH_MATERIAL_RUNTIME_EMIN:
 * the lowest energy the tables are valid for, so the cutoff floor is aligned
 * to table validity and no energy below it is extrapolated.  Referenced from
 * the macro (not a duplicated literal) so the two cannot drift apart; the
 * _MEV_PER_U suffix signals the units the transport code applies it in.
 * params->tcut can only raise the effective cutoff above this floor, never
 * lower it.
 */
#define OSH_TRANSPORT_ION_EMIN_MEV_PER_U OSH_MATERIAL_RUNTIME_EMIN

/* ---- Per-step computation context --------------------------------------- */

/*
 * Holds all intermediate state for one transport substep, populated
 * progressively by the five step-phase functions below.  The pool SoA arrays
 * (pool->x, pool->e, ...) are NOT cached here; each phase accesses them
 * directly via (pool, slot).
 *
 * Phase ownership:
 *   ion_step_setup()                — particle/material fields + done flag
 *   ion_step_vacuum()               — step geometry (straight flight)
 *   ion_step_length()               — step-length limits (CSDA/theta/boundary)
 *   ion_step_hinge_and_scatter()    — hinge geometry + MCS direction
 *   ion_step_energy_and_straggling() — exit energy + straggling + boundary MCS
 *   ion_step_nuclear()              — stochastic nuclear reaction kill
 *   ion_step_commit()               — scoring + pool update + nudge
 */
struct ion_step_ctx {
    /* --- Set by ion_step_setup() ----------------------------------------- */
    struct particle const *part; /* shortcut: pool->species[slot]        */
    size_t projectile_idx;       /* index into material_rt->projectile_* */
    size_t zone_idx;             /* caller-provided zone index           */
    size_t zone_material_idx;    /* zone->material_idx                   */
    size_t voxel_idx;            /* flat CT voxel index (from zone_ref)  */
    char has_voxel;              /* non-zero when voxel_idx is valid     */
    double e0;                   /* entry total kinetic energy [MeV]     */
    double a_proj;               /* mass number (float cast, ≥ 1)        */
    double range_scale;          /* actual-A / table-A scale for CSDA range */
    double cutoff;               /* energy cutoff for this particle [MeV]*/
    double demin_total;          /* minimum energy loss per step [MeV]   */
    double boundary_ds;          /* distance to zone boundary [cm]       */
    double rho;                  /* segment density [g/cm³]              */
    double mat_z_mean;
    double mat_z_over_a;
    double mat_x0_gcm2;
    double mat_moliere_chic2;    /* χ_c² coefficient for Bethe-Molière (mode 2) */
    double mat_moliere_screen_z; /* effective screening Z for Bethe-Molière */
    double proj_mass_mev;
    char enable_mcs;
    char mcs_model; /* enum osh_mcs_model selected for this run */
    char enable_straggling;
    char straggling_mode;    /* enum osh_transport_straggling_mode selected for this run */
    char is_vacuum;          /* 1 if vacuum zone or ρ ≤ 0            */
    char done;               /* 1 if step already handled (kill/nudge/error) */
    char stopped_at_cutoff;  /* 1 if killed at the energy cutoff (deposit e0 locally, #279) */
    enum osh_status done_rc; /* return value when done == 1           */

    /* --- Set by ion_step_length() ---------------------------------------- */
    double r0;                    /* CSDA range at e0 [g/cm²]             */
    double e1_target;             /* CSDA energy target (DELTAE/DEMIN)    */
    double preclip_step_len;      /* step length before hinge clip [cm]   */
    char preclip_hits_boundary;   /* 1 if preclip step is boundary-limited */
    char preclip_is_csda_limited; /* 1 if preclip step is set by CSDA     */
    char demin_limited;

    /* --- Set by ion_step_hinge_and_scatter() / ion_step_vacuum() --------- */
    double step_len; /* actual track length [cm]              */
    double h;        /* hinge position along entry dir [cm]   */
    double tail_len; /* post-hinge leg [cm]                   */
    char hit_boundary;
    double nudge_dir[3]; /* direction for post-boundary nudge     */
    double w_scat[3];    /* exit direction after MCS              */

    /* --- Set by ion_step_energy_and_straggling() ------------------------- */
    double exit_energy; /* exit total kinetic energy [MeV]       */
    double ds_gcm2;     /* areal density of actual step [g/cm²] */

    /* --- Set by ion_step_nuclear() --------------------------------------- */
    double incident_dir[3];                 /* entry direction before MCS         */
    struct osh_nuclear_event nuclear_event; /* kind=NONE until handler fires   */
};

/* ---- Forward declarations ------------------------------------------------ */

static void ion_step_setup(struct ion_step_ctx *ctx,
                           struct osh_particle_pool *pool,
                           size_t slot,
                           struct osh_zone_ref const *zone_ref,
                           struct osh_step_segment const *step_segments,
                           size_t n_step_segments,
                           struct osh_gemca_runtime const *geom_rt,
                           struct osh_transport_context const *transport_ctx,
                           struct osh_material_runtime const *material_rt);

static void ion_step_vacuum(struct ion_step_ctx *ctx);

static void ion_step_length(struct ion_step_ctx *ctx,
                            struct osh_particle_pool *pool,
                            size_t slot,
                            struct osh_transport_context *transport_ctx,
                            struct osh_material_runtime const *material_rt);

static enum osh_status ion_step_hinge_and_scatter(struct ion_step_ctx *ctx,
                                                  struct osh_particle_pool *pool,
                                                  size_t slot,
                                                  struct osh_gemca_runtime const *geom_rt,
                                                  struct osh_transport_context const *transport_ctx,
                                                  struct osh_material_runtime const *material_rt,
                                                  struct osh_rng *rng);

static void ion_step_energy_and_straggling(struct ion_step_ctx *ctx,
                                           struct osh_particle_pool *pool,
                                           size_t slot,
                                           struct osh_material_runtime const *material_rt,
                                           struct osh_rng *rng);

static void ion_step_nuclear(struct ion_step_ctx *ctx,
                             struct osh_transport_context const *transport_ctx,
                             struct osh_material_runtime const *material_rt,
                             struct osh_rng *rng);

static enum osh_status ion_step_commit(struct ion_step_ctx const *ctx,
                                       struct osh_particle_pool *pool,
                                       size_t slot,
                                       struct osh_transport_context const *transport_ctx,
                                       struct osh_scoring_runtime *score_rt,
                                       struct osh_score_target const *target);

/* Table helpers */
static double cutoff_total_energy(struct osh_transport_params const *params,
                                  struct osh_material_runtime const *material_rt,
                                  struct particle const *part);
static double isotope_range_scale(struct osh_material_runtime const *material_rt, size_t projectile_idx, double a_proj);
static double isotope_range_lookup(struct osh_material_runtime const *material_rt,
                                   size_t material_idx,
                                   size_t projectile_idx,
                                   double e_per_nuc,
                                   double range_scale);
static double energy_from_residual_range(struct osh_material_runtime const *material_rt,
                                         size_t material_idx,
                                         size_t projectile_idx,
                                         double residual_range);
static double energy_grid_value(struct osh_material_runtime const *material_rt, size_t energy_idx);
static enum osh_status find_projectile_index(struct osh_material_runtime const *material_rt,
                                             struct particle const *part,
                                             size_t *projectile_idx_out);
static int is_blackhole_material(size_t material_idx);
static int is_vacuum_material(size_t material_idx);
static void step_from_pool(struct step *st,
                           struct osh_particle_pool const *pool,
                           size_t slot,
                           double step_len,
                           double exit_energy,
                           double rho,
                           int medium,
                           int zone);

/** 1 if the nuclear event kind destroys the primary (inelastic channels). */
static inline int _nuclear_event_kills_primary(enum osh_nuclear_event_kind kind) {
    return kind == OSH_NUCLEAR_EVENT_ABSORB || kind == OSH_NUCLEAR_EVENT_ABRASION
           || kind == OSH_NUCLEAR_EVENT_FRAGMENTATION;
}

/** 1 if the nuclear event kind deflects the surviving primary (elastic channels).
 * Every consumer of the event's primary_dir/primary_energy must use this predicate
 * so the scored step and the pool write-back can never disagree (issue #275). */
static inline int _nuclear_event_elastic_scatters_primary(enum osh_nuclear_event_kind kind) {
    return kind == OSH_NUCLEAR_EVENT_ELASTIC_PP || kind == OSH_NUCLEAR_EVENT_ELASTIC_PA;
}

/* Deposit @p energy [MeV] at the slot's current position as a zero-length point
 * (issue #179), attributed to @p species at generation @p gen.  Callers pass
 * gen = pool->gen[slot] for the slot particle's own residual (e.g. the
 * cutoff-stop deposit, #279) or osh_generation_child(pool->gen[slot]) for a
 * newly-created secondary (e.g. a sub-threshold recoil fragment).  @p target is
 * the worker-supplied deposit target; NULL (or NULL fields) fall back to the
 * shared master views (issue #230). */
static void ion_point_deposit(struct osh_scoring_runtime *score_rt,
                              struct osh_score_target const *target,
                              struct osh_particle_pool const *pool,
                              size_t slot,
                              struct ion_step_ctx const *ctx,
                              struct particle const *species,
                              double energy,
                              uint8_t gen,
                              double const dir[3]) {
    struct step pt;

    if (score_rt == NULL || !(energy > 0.0)) {
        return;
    }
    memset(&pt, 0, sizeof(pt));
    pt.p[0] = pool->x[slot];
    pt.p[1] = pool->y[slot];
    pt.p[2] = pool->z[slot];
    pt.p[3] = energy;
    pt.q[0] = pt.p[0];
    pt.q[1] = pt.p[1];
    pt.q[2] = pt.p[2];
    pt.q[3] = energy;
    pt.v[0] = dir[0];
    pt.v[1] = dir[1];
    pt.v[2] = dir[2];
    pt.w[0] = dir[0];
    pt.w[1] = dir[1];
    pt.w[2] = dir[2];
    pt.ds = 0.0;
    pt.de = energy;
    pt.rho = ctx->rho;
    pt.wt = pool->wt[slot];
    pt.voxel_idx = ctx->voxel_idx;
    pt.medium = (int) ctx->zone_material_idx;
    pt.zone = (int) ctx->zone_idx;
    pt.system = OSH_COORD_UNIVERSE;
    pt.prim_idx = pool->prim_idx[slot];
    pt.gen = gen;
    pt.has_voxel = ctx->has_voxel;
    osh_scoring_score_point(score_rt,
                            osh_score_target_accumulators(target, score_rt),
                            osh_score_target_scratch(target, score_rt),
                            species,
                            &pt);
}

/* ---- Public API ---------------------------------------------------------- */

/**
 * Top-level ion step function: sequences the five physics phases.
 *
 * Transport is entirely encapsulated here; the wavefront loop only calls this
 * function and does not touch the physics.
 */
enum osh_status osh_transport_ion_step(struct osh_particle_pool *pool,
                                       size_t slot,
                                       struct osh_zone_ref const *zone_ref,
                                       struct osh_step_segment const *step_segments,
                                       size_t n_step_segments,
                                       struct osh_gemca_runtime const *geom_rt,
                                       struct osh_transport_context *transport_ctx,
                                       struct osh_transport_profile *prof,
                                       struct osh_material_runtime const *material_rt,
                                       struct osh_scoring_runtime *score_rt,
                                       struct osh_score_target const *target,
                                       struct osh_rng *rng) {
    struct ion_step_ctx ctx;
    enum osh_status rc;

    /* Phase 1 — identify particle, load material, handle early exits */
    ion_step_setup(&ctx, pool, slot, zone_ref, step_segments, n_step_segments, geom_rt, transport_ctx, material_rt);
    if (ctx.done) {
        if (ctx.stopped_at_cutoff && ctx.rho > 0.0) {
            /* Deposit the stopping ion's residual kinetic energy at its current
             * position instead of deleting it (issue #279), attributed to the
             * ion itself (its own generation).  Zero-density material has no
             * finite CSDA residual range; a future range-to-rest terminal step
             * for fluence would use the same positive-density precondition.
             * Zero-length for now: no track-length contribution. */
            double stop_dir[3];
            stop_dir[0] = pool->ux[slot];
            stop_dir[1] = pool->uy[slot];
            stop_dir[2] = pool->uz[slot];
            ion_point_deposit(score_rt, target, pool, slot, &ctx, ctx.part, ctx.e0, pool->gen[slot], stop_dir);
        }
        return ctx.done_rc;
    }

    if (ctx.is_vacuum) {
        /* Phase 2a — vacuum: straight shot, no energy loss or scatter */
        ion_step_vacuum(&ctx);
    } else {
        /* Phase 2b — determine step length (boundary / CSDA / θ limits) */
        ion_step_length(&ctx, pool, slot, transport_ctx, material_rt);
        if (ctx.done)
            return ctx.done_rc;

        /* Phase 3 — sample random hinge; MCS scatter for physics-limited steps;
         *           clip post-hinge leg against zone boundary */
        rc = ion_step_hinge_and_scatter(&ctx, pool, slot, geom_rt, transport_ctx, material_rt, rng);
        if (rc != OSH_OK)
            return rc;
        if (ctx.done)
            return ctx.done_rc;

        /* Phase 4 — exit energy from CSDA residual range; Bohr straggling;
         *           end-of-step MCS for boundary-limited steps */
        ion_step_energy_and_straggling(&ctx, pool, slot, material_rt, rng);
        if (ctx.done)
            return ctx.done_rc;

        /* Phase 5 — nuclear interaction sampling (no-op when disabled) */
        ion_step_nuclear(&ctx, transport_ctx, material_rt, rng);
    }

    /* Phase 6 — score step, update pool position/energy/direction, nudge */
    rc = ion_step_commit(&ctx, pool, slot, transport_ctx, score_rt, target);
    if (rc != OSH_OK) {
        return rc;
    }

    /* Profiling counters only; never touches RNG or physics state.  The profile
     * is the caller's (per-worker), so concurrent workers do not race here. */
    if (prof && ctx.nuclear_event.kind != OSH_NUCLEAR_EVENT_NONE) {
        prof->nuclear_events++;
        prof->secondaries += (unsigned long long) ctx.nuclear_event.n_secondaries;
    }

    /* Inject secondaries produced by a nuclear event (pp elastic recoil,
     * abrasion nucleons, Fermi break-up products).  Secondaries are appended
     * past the current wavefront and are processed on the next pass.
     *
     * The pool is sized with headroom beyond the primary wavefront so a full
     * wavefront's secondaries fit without overflow (issue #213); the default
     * configuration therefore drops nothing.  Should the pool still fill (an
     * aggressively small capacity), the ion drop is *counted* (pool->n_dropped),
     * not silent, and — because each child stream is seeded by lineage+ordinal,
     * not by drawing from the parent (osh_rng_split) — a dropped secondary
     * cannot perturb its parent's or siblings' streams: the only cost is that
     * secondary's own deposited energy, never an RNG desync of a surviving
     * history.  (Scored output is batch- and capacity-invariant in the default,
     * drop-free configuration; a pool small enough to overflow instead trades
     * that invariance for the counted, WARNed energy loss.)  The secondary
     * ordinal `si` is passed straight to the split so the seeding does not depend
     * on which siblings were injected. */
    if (ctx.nuclear_event.n_secondaries > 0u) {
        size_t si;
        struct osh_nuclear_event const *ev = &ctx.nuclear_event;
        for (si = 0u; si < ev->n_secondaries; ++si) {
            size_t s;
            size_t k;
            struct osh_neutron_pool *np;
            /* -- neutron push ------------------------------------------------ */
            /* Neutrons bypass the CSDA loop; push into the neutron pool. */
            if (transport_ctx->neutron_pool != NULL && ev->secondaries[si].species != NULL
                && ev->secondaries[si].species->pdg == OSH_PART_PDG_NEUTRON) {
                np = transport_ctx->neutron_pool;
                np->n_created++;
                if (np->n < np->capacity) {
                    k = np->n++;
                    np->x[k] = pool->x[slot];
                    np->y[k] = pool->y[slot];
                    np->z[k] = pool->z[slot];
                    np->ux[k] = ev->secondaries[si].dir[0];
                    np->uy[k] = ev->secondaries[si].dir[1];
                    np->uz[k] = ev->secondaries[si].dir[2];
                    np->e[k] = ev->secondaries[si].energy;
                    np->wt[k] = pool->wt[slot];
                    np->prim_idx[k] = pool->prim_idx[slot];
                    np->gen[k] = osh_generation_child(pool->gen[slot]);
                    osh_rng_split(&np->rng[k], rng, (uint64_t) si); /* lineage+ordinal-keyed child stream */
                } else {
                    np->n_dropped++;
                }
                continue;
            }
            /* -- ion push ---------------------------------------------------- */
            if (pool->n >= pool->capacity) {
                pool->n_dropped++; /* count the loss — never a silent discard (issue #213) */
                continue;
            }
            s = pool->n;
            pool->x[s] = pool->x[slot];
            pool->y[s] = pool->y[slot];
            pool->z[s] = pool->z[slot];
            pool->ux[s] = ev->secondaries[si].dir[0];
            pool->uy[s] = ev->secondaries[si].dir[1];
            pool->uz[s] = ev->secondaries[si].dir[2];
            pool->e[s] = ev->secondaries[si].energy;
            pool->wt[s] = pool->wt[slot];
            pool->prim_idx[s] = pool->prim_idx[slot];
            pool->gen[s] = osh_generation_child(pool->gen[slot]);
            pool->species[s] = ev->secondaries[si].species;
            /* Give the secondary its own stream, keyed by the parent's lineage
             * and this secondary's ordinal `si`.  Splitting reads but does not
             * advance the parent, so the child stream is reproducible and
             * independent of wavefront order, pool capacity, and whether any
             * sibling was dropped (issue #213). */
            osh_rng_split(&pool->rng[s], rng, (uint64_t) si);
            pool->n++;
        }
    }

    if (transport_ctx->fragment_pool != NULL) {
        struct osh_fragment_pool *fp = transport_ctx->fragment_pool;
        /* Every surviving abrasion prefragment is handed to the break-up
         * stage: FRAGMENTATION means it fired; ABRASION with a remaining
         * fragment means it declined (out of domain or no open channel). */
        if (ctx.nuclear_event.kind == OSH_NUCLEAR_EVENT_FRAGMENTATION) {
            fp->n_sent_breakup++;
            fp->n_breakup++;
        } else if (ctx.nuclear_event.kind == OSH_NUCLEAR_EVENT_ABRASION && ctx.nuclear_event.n_fragments > 0u) {
            fp->n_sent_breakup++;
        }
        fp->n_created += ctx.nuclear_event.n_fragments;
    }

    /* Transport or locally deposit the residual nuclear fragments (heavy recoils,
     * break-up residues).  A fragment above the ion transport threshold is
     * injected into the ion pool for a proper track next pass; one below it has
     * no valid transportable range, so its kinetic energy is dumped at the
     * reaction site via a point deposit (issue #179), attributed to the recoil
     * (Z,A) so it lands in the right species scorers.  Any residual excitation
     * energy (a particle-stable but excited residue such as N-15* or O-15*) is
     * emitted as a de-excitation gamma: energy only, no dose, as it escapes. */
    if (ctx.nuclear_event.n_fragments > 0u && transport_ctx->nuclear_handler != NULL) {
        struct osh_nuclear_event const *ev = &ctx.nuclear_event;
        size_t fi;
        for (fi = 0u; fi < ev->n_fragments; ++fi) {
            struct osh_nuclear_fragment const *frag = &ev->fragments[fi];
            struct particle const *species;
            double m;
            double psq;
            double pmag;
            double ke;
            double dir[3];
            uint8_t child_gen; /* fragment is a new secondary: parent gen + 1, clamped */

            psq = (frag->p[0] * frag->p[0]) + (frag->p[1] * frag->p[1]) + (frag->p[2] * frag->p[2]);
            pmag = sqrt(psq);
            if (pmag > 0.0) {
                dir[0] = frag->p[0] / pmag;
                dir[1] = frag->p[1] / pmag;
                dir[2] = frag->p[2] / pmag;
            } else {
                dir[0] = pool->ux[slot];
                dir[1] = pool->uy[slot];
                dir[2] = pool->uz[slot];
            }

            /* The residue's terminal excitation energy is intentionally discarded
             * for now.  Its correct home is a de-excitation photon produced into a
             * photon pool (future photon transport) and observed via a
             * particle-creation scorer; booking it here as a local energy deposit
             * would mis-inflate Quantity Energy, since the photon leaves the vertex. */

            species = osh_nuclear_handler_recoil_species(transport_ctx->nuclear_handler, frag->z, frag->a);
            if (species == NULL) {
                continue; /* (Z,A) outside the recoil species table (heavy target) */
            }
            m = species->mass;
            ke = sqrt(psq + (m * m)) - m;
            if (!(ke > 0.0)) {
                continue;
            }
            child_gen = osh_generation_child(pool->gen[slot]);

            if (ke / (double) frag->a < OSH_TRANSPORT_ION_EMIN_MEV_PER_U) {
                /* Sub-threshold: no transportable range — point deposit here. */
                ion_point_deposit(score_rt, target, pool, slot, &ctx, species, ke, child_gen, dir);
            } else {
                /* Above threshold: inject as an ion for transport next pass. */
                size_t s;
                if (pool->n >= pool->capacity) {
                    pool->n_dropped++; /* counted, never silent (issue #213) */
                    continue;
                }
                s = pool->n;
                pool->x[s] = pool->x[slot];
                pool->y[s] = pool->y[slot];
                pool->z[s] = pool->z[slot];
                pool->ux[s] = dir[0];
                pool->uy[s] = dir[1];
                pool->uz[s] = dir[2];
                pool->e[s] = ke;
                pool->wt[s] = pool->wt[slot];
                pool->prim_idx[s] = pool->prim_idx[slot];
                pool->gen[s] = child_gen;
                pool->species[s] = species;
                /* Distinct child stream from the secondaries (which used ordinals
                 * [0, n_secondaries)); offset the fragment ordinals past them. */
                osh_rng_split(&pool->rng[s], rng, (uint64_t) (ev->n_secondaries + fi));
                pool->n++;
            }
        }
    }

    return OSH_OK;
}

/* ---- Phase 1: setup ------------------------------------------------------ */

/**
 * Identify the particle species, load material properties, and handle all
 * early-exit conditions (unknown species, energy cutoff, invalid zone,
 * blackhole, boundary nudge).
 *
 * Sets ctx->done = 1 if the particle is handled here; the caller should
 * return ctx->done_rc without proceeding to later phases.
 */
static void ion_step_setup(struct ion_step_ctx *ctx,
                           struct osh_particle_pool *pool,
                           size_t slot,
                           struct osh_zone_ref const *zone_ref,
                           struct osh_step_segment const *step_segments,
                           size_t n_step_segments,
                           struct osh_gemca_runtime const *geom_rt,
                           struct osh_transport_context const *transport_ctx,
                           struct osh_material_runtime const *material_rt) {
    struct osh_transport_params const *params;
    enum osh_status rc;

    (void) geom_rt;
    params = transport_ctx ? &transport_ctx->params : NULL;
    ctx->done = 0;
    ctx->done_rc = OSH_OK;
    ctx->stopped_at_cutoff = 0;
    ctx->nuclear_event.kind = OSH_NUCLEAR_EVENT_NONE;
    ctx->nuclear_event.n_secondaries = 0u;
    ctx->nuclear_event.n_fragments = 0u;
    ctx->part = pool->species[slot];
    ctx->a_proj = (ctx->part->a > 0u) ? (double) ctx->part->a : 1.0;
    ctx->e0 = pool->e[slot];
    ctx->zone_idx = zone_ref ? zone_ref->zone_idx : OSH_GEMCA_ZONE_INDEX_INVALID;
    ctx->has_voxel = zone_ref ? zone_ref->has_hu : 0;
    ctx->voxel_idx = (zone_ref && zone_ref->has_hu) ? zone_ref->voxel_idx : 0u;
    ctx->demin_total = 0.0;

    ctx->boundary_ds = (n_step_segments > 0u) ? step_segments[0].ds : 0.0;
    if (params && params->demin > 0.0f) {
        ctx->demin_total = (double) params->demin * ctx->a_proj;
    }

    rc = find_projectile_index(material_rt, ctx->part, &ctx->projectile_idx);
    if (rc != OSH_OK) {
        pool->e[slot] = 0.0;
        if (rc == OSH_ENOTSUP) {
            pool->n_unknown_dropped++; /* unknown species: no transport table, energy lost */
        } else {
            ctx->done_rc = rc;
        }
        ctx->done = 1;
        return;
    }

    ctx->cutoff = cutoff_total_energy(params, material_rt, ctx->part);

    if (!zone_ref || zone_ref->zone_idx == OSH_GEMCA_ZONE_INDEX_INVALID) {
        pool->e[slot] = 0.0; /* escaped geometry */
        ctx->done = 1;
        return;
    }

    ctx->zone_material_idx = zone_ref->material_idx;
    ctx->rho = osh_material_runtime_get_rho(material_rt, zone_ref);

    if (is_blackhole_material(zone_ref->material_idx)) {
        pool->e[slot] = 0.0;
        ctx->done = 1;
        return;
    }

    if (zone_ref->material_idx >= material_rt->nmaterials) {
        ctx->done = 1;
        ctx->done_rc = OSH_ESTATE;
        return;
    }

    /* Ion at or below the transport cutoff stops here.  Flag its residual
     * kinetic energy (ctx->e0) for a local point deposit by the caller
     * (issue #279) instead of deleting it.  Ordered after the escaped-geometry
     * and blackhole kills so a particle stopping in the void or a graveyard
     * zone stays un-scored, and after the material-index validity check so the
     * deposit always targets a real material (ion_point_deposit reads
     * ctx->zone_material_idx and ctx->rho, both set just above). */
    if (ctx->e0 <= ctx->cutoff) {
        pool->e[slot] = 0.0;
        ctx->stopped_at_cutoff = 1;
        ctx->done = 1;
        return;
    }

    if (ctx->boundary_ds < 0.0) {
        ctx->done = 1;
        ctx->done_rc = OSH_ESTATE;
        return;
    }
    if (ctx->boundary_ds <= OSH_TRANSPORT_BOUNDARY_EPS) {
        /* Particle is sitting on a boundary: nudge it forward and re-step
         * in the next wavefront round without scoring a zero-length step. */
        osh_transport_nudge_boundary(
            &pool->x[slot], &pool->y[slot], &pool->z[slot], pool->ux[slot], pool->uy[slot], pool->uz[slot]);
        ctx->done = 1;
        return;
    }

    /* Load material scalars used by later phases. */
    ctx->mat_z_mean = (double) material_rt->z_mean[zone_ref->material_idx];
    ctx->mat_z_over_a = (double) material_rt->z_over_a[zone_ref->material_idx];
    ctx->mat_x0_gcm2 = (double) material_rt->rad_length[zone_ref->material_idx];
    ctx->mat_moliere_chic2 = (double) material_rt->moliere_chic2[zone_ref->material_idx];
    ctx->mat_moliere_screen_z = (double) material_rt->moliere_screen_z[zone_ref->material_idx];
    ctx->range_scale = isotope_range_scale(material_rt, ctx->projectile_idx, ctx->a_proj);
    ctx->proj_mass_mev = ctx->part->mass;
    if (!(ctx->proj_mass_mev > 0.0)) {
        ctx->proj_mass_mev = material_rt->projectile_mass_mev[ctx->projectile_idx];
    }
    ctx->enable_mcs = (params && params->mcs_mode != OSH_TRANSPORT_MCS_OFF);
    ctx->mcs_model = params ? (char) params->mcs_mode : (char) OSH_MCS_OFF;
    ctx->enable_straggling = (params && params->straggling_mode != OSH_TRANSPORT_STRAGGLING_OFF);
    ctx->straggling_mode = params ? (char) params->straggling_mode : (char) OSH_TRANSPORT_STRAGGLING_OFF;
    ctx->is_vacuum = (is_vacuum_material(zone_ref->material_idx) || ctx->rho <= 0.0);

    /* Default exit direction: incident direction (overwritten by MCS phases) */
    ctx->incident_dir[0] = pool->ux[slot];
    ctx->incident_dir[1] = pool->uy[slot];
    ctx->incident_dir[2] = pool->uz[slot];
    ctx->w_scat[0] = pool->ux[slot];
    ctx->w_scat[1] = pool->uy[slot];
    ctx->w_scat[2] = pool->uz[slot];
    ctx->nudge_dir[0] = pool->ux[slot];
    ctx->nudge_dir[1] = pool->uy[slot];
    ctx->nudge_dir[2] = pool->uz[slot];
    ctx->h = 0.0;
    ctx->tail_len = 0.0;
    ctx->step_len = 0.0;
    ctx->hit_boundary = 0;
    ctx->exit_energy = ctx->e0;
    ctx->ds_gcm2 = 0.0;
    ctx->demin_limited = 0;
}

/* ---- Phase 2a: vacuum step ----------------------------------------------- */

/**
 * Vacuum: fly straight to the next boundary at constant energy.
 * No energy loss, no scatter, no straggling.
 */
static void ion_step_vacuum(struct ion_step_ctx *ctx) {
    ctx->step_len = ctx->boundary_ds;
    ctx->h = ctx->boundary_ds;
    ctx->tail_len = 0.0;
    ctx->hit_boundary = 1;
    ctx->preclip_hits_boundary = 1;
    ctx->preclip_is_csda_limited = 0;
    ctx->preclip_step_len = ctx->boundary_ds;
    ctx->exit_energy = ctx->e0;
}

/* ---- Phase 2b: step-length determination --------------------------------- */

/**
 * Determine the substep length as the minimum of four criteria:
 *   1. boundary_ds     — next geometry boundary in the incident direction
 *   2. ds_csda         — DELTAE fraction of the CSDA range, but never less
 *                        than DEMIN energy loss unless the boundary clips it
 *   3. ds_theta        — maximum step keeping θ₀ ≤ OSH_TRANSPORT_THETA_MAX_RAD
 *   4. ds_lateral      — maximum step keeping the per-step lateral displacement
 *                        θ₀·ds ≤ OSH_TRANSPORT_MCS_LATERAL_MAX_CM, so that MCS
 *                        is resolved along the step rather than lumped into a
 *                        single deflection a scorer inside the step never sees
 *                        (issue #325)
 *
 * Sets ctx->preclip_step_len, ctx->preclip_hits_boundary,
 * ctx->preclip_is_csda_limited, ctx->r0, and ctx->e1_target.
 * Kills the particle (ctx->done = 1) if the CSDA step limit is degenerate.
 */
static void ion_step_length(struct ion_step_ctx *ctx,
                            struct osh_particle_pool *pool,
                            size_t slot,
                            struct osh_transport_context *transport_ctx,
                            struct osh_material_runtime const *material_rt) {
    struct osh_transport_params const *params;
    double target_energy_loss;
    double r1_csda;
    double ds_csda;
    double ds_theta;
    double ds_lateral;
    double z_eff_0;

    if (!transport_ctx) {
        pool->e[slot] = 0.0;
        ctx->done = 1;
        ctx->done_rc = OSH_EINVAL;
        return;
    }
    params = &transport_ctx->params;
    target_energy_loss = ctx->e0 * (double) params->deltae;
    ctx->demin_limited = 0;
    if (ctx->demin_total > target_energy_loss) {
        target_energy_loss = ctx->demin_total;
        ctx->demin_limited = 1;
    }

    ctx->e1_target = ctx->e0 - target_energy_loss;
    if (ctx->e1_target < ctx->cutoff) {
        ctx->e1_target = ctx->cutoff;
    }
    if (ctx->e1_target >= ctx->e0) {
        pool->e[slot] = 0.0;
        ctx->done = 1;
        return;
    }

    ctx->r0 = isotope_range_lookup(
        material_rt, ctx->zone_material_idx, ctx->projectile_idx, ctx->e0 / ctx->a_proj, ctx->range_scale);
    r1_csda = isotope_range_lookup(
        material_rt, ctx->zone_material_idx, ctx->projectile_idx, ctx->e1_target / ctx->a_proj, ctx->range_scale);

    ds_csda = (ctx->r0 - r1_csda) / ctx->rho;
    if (ds_csda <= 0.0) {
        pool->e[slot] = 0.0;
        ctx->done = 1;
        return;
    }

    if (ctx->enable_mcs) {
        z_eff_0 = osh_physics_bethe_z_eff(ctx->e0 / ctx->a_proj, (double) ctx->part->z, ctx->a_proj, ctx->mat_z_mean);
        ds_theta = osh_physics_highland_s_theta(
            ctx->e0, ctx->proj_mass_mev, z_eff_0, ctx->rho, ctx->mat_x0_gcm2, OSH_TRANSPORT_THETA_MAX_RAD);
        /* The log correction is taken at the same macroscopic path scale (r0)
         * that ion_step_hinge_and_scatter() passes to the sampler, so the cap
         * and the sampled θ₀ agree on the same Highland evaluation. */
        ds_lateral = osh_physics_highland_s_lateral(ctx->e0,
                                                    ctx->proj_mass_mev,
                                                    z_eff_0,
                                                    ctx->rho,
                                                    ctx->r0,
                                                    ctx->mat_x0_gcm2,
                                                    OSH_TRANSPORT_MCS_LATERAL_MAX_CM);
    } else {
        ds_theta = 0.0;
        ds_lateral = 0.0;
    }

    ctx->preclip_step_len = ctx->boundary_ds;
    if (ds_csda < ctx->preclip_step_len) {
        ctx->preclip_step_len = ds_csda;
    }
    if (ds_theta > 0.0 && ds_theta < ctx->preclip_step_len) {
        ctx->preclip_step_len = ds_theta;
    }
    if (ds_lateral > 0.0 && ds_lateral < ctx->preclip_step_len) {
        ctx->preclip_step_len = ds_lateral;
    }

    ctx->preclip_hits_boundary = (ctx->boundary_ds - ctx->preclip_step_len <= OSH_TRANSPORT_BOUNDARY_EPS);
    ctx->preclip_is_csda_limited =
        (fabs(ctx->preclip_step_len - ds_csda) <= OSH_TRANSPORT_STEP_LEN_REL_TOL * fmax(1.0, ctx->preclip_step_len));
    if (ctx->demin_limited && ctx->boundary_ds + OSH_TRANSPORT_BOUNDARY_EPS < ds_csda && transport_ctx
        && !transport_ctx->warned_boundary_demin_override) {
        OSH_DIAG_WARNF(transport_ctx->diag,
                       "transport: boundary-limited step shorter than DEMIN; allowing sub-DEMIN step near boundary "
                       "(boundary_ds=%.4g cm, demin_loss=%.4g MeV, e0=%.4g MeV, zone=%zu)",
                       ctx->boundary_ds,
                       ctx->demin_total,
                       ctx->e0,
                       ctx->zone_idx);
        transport_ctx->warned_boundary_demin_override = 1;
    }
}

/* ---- Phase 3: random hinge + MCS ---------------------------------------- */

/**
 * For boundary-limited steps: record the straight path to the boundary;
 * MCS is deferred to ion_step_energy_and_straggling() once the exit energy is
 * known.
 *
 * For physics-limited steps: sample a random hinge point uniformly along the
 * preclip step, compute the Highland θ₀ at mid-step kinematics, rotate the
 * direction there, then clip the post-hinge leg against the zone boundary in
 * the scattered direction.  The actual track length is h + tail_len.
 *
 * The random-hinge method (Fernández-Varea et al. 1993) avoids the
 * parallel-boundary pathology of applying MCS only at the step endpoint and
 * distributes the deflection along the step.
 *
 * @par References
 * Fernández-Varea JM, Mayol R, Baró J, Salvat F. On the theory and simulation
 * of multiple elastic scattering of electrons. Nucl Instrum Methods B.
 * 1993;73(4):447-473. doi:10.1016/0168-583X(93)95827-R.
 */
static enum osh_status ion_step_hinge_and_scatter(struct ion_step_ctx *ctx,
                                                  struct osh_particle_pool *pool,
                                                  size_t slot,
                                                  struct osh_gemca_runtime const *geom_rt,
                                                  struct osh_transport_context const *transport_ctx,
                                                  struct osh_material_runtime const *material_rt,
                                                  struct osh_rng *rng) {
    double residual_range;
    double proposed_exit_energy;
    double proposed_ds_gcm2;
    double e_mid;
    double z_eff;
    double boundary_tail_ds;
    double v_in[3];
    struct ray hinge_ray;

    if (ctx->preclip_hits_boundary) {
        /* Boundary-limited: fly straight to the boundary. */
        ctx->h = ctx->preclip_step_len;
        ctx->tail_len = 0.0;
        ctx->step_len = ctx->preclip_step_len;
        ctx->hit_boundary = 1;
        return OSH_OK;
    }

    /* Physics-limited: sample hinge, compute scatter, clip tail. */
    ctx->h = ctx->preclip_step_len * osh_rng_double(rng);
    ctx->tail_len = ctx->preclip_step_len - ctx->h;

    proposed_ds_gcm2 = ctx->rho * ctx->preclip_step_len;
    residual_range = ctx->r0 - proposed_ds_gcm2;
    if (residual_range <= 0.0) {
        pool->e[slot] = 0.0;
        ctx->done = 1;
        return OSH_OK;
    }

    /* Proposed exit energy before hinge clipping, used for mid-step kinematics. */
    if (ctx->preclip_is_csda_limited) {
        proposed_exit_energy = ctx->e1_target;
    } else {
        proposed_exit_energy =
            energy_from_residual_range(
                material_rt, ctx->zone_material_idx, ctx->projectile_idx, residual_range / ctx->range_scale)
            * ctx->a_proj;
        if (proposed_exit_energy > ctx->e0)
            proposed_exit_energy = ctx->e0;
        if (proposed_exit_energy < ctx->cutoff)
            proposed_exit_energy = ctx->cutoff;
    }

    e_mid = 0.5 * (ctx->e0 + proposed_exit_energy);
    z_eff = osh_physics_bethe_z_eff(e_mid / ctx->a_proj, (double) ctx->part->z, ctx->a_proj, ctx->mat_z_mean);

    if (ctx->enable_mcs && ctx->mat_x0_gcm2 > 0.0) {
        /* Leading scale = this substep (proposed_ds_gcm2); macroscopic scale for
         * the Highland log / Molière B = residual range ctx->r0 (additive CH). */
        v_in[0] = pool->ux[slot];
        v_in[1] = pool->uy[slot];
        v_in[2] = pool->uz[slot];
        osh_physics_mcs_scatter((enum osh_mcs_model) ctx->mcs_model,
                                v_in,
                                ctx->w_scat,
                                e_mid,
                                ctx->proj_mass_mev,
                                z_eff,
                                proposed_ds_gcm2,
                                ctx->r0,
                                ctx->mat_x0_gcm2,
                                ctx->mat_moliere_chic2,
                                ctx->mat_moliere_screen_z,
                                rng);
    }

    /* Build hinge ray and query boundary distance in the scattered direction */
    hinge_ray.p[0] = pool->x[slot] + pool->ux[slot] * ctx->h;
    hinge_ray.p[1] = pool->y[slot] + pool->uy[slot] * ctx->h;
    hinge_ray.p[2] = pool->z[slot] + pool->uz[slot] * ctx->h;
    hinge_ray.cp[0] = ctx->w_scat[0];
    hinge_ray.cp[1] = ctx->w_scat[1];
    hinge_ray.cp[2] = ctx->w_scat[2];
    hinge_ray.system = OSH_COORD_UNIVERSE;

    boundary_tail_ds = osh_gemca_runtime_get_distance(geom_rt, ctx->zone_idx, &hinge_ray);
    if (boundary_tail_ds < 0.0) {
        OSH_DIAG_ERRORF(transport_ctx->diag,
                        "transport: negative hinge boundary distance zone=%zu h=%.17g tail_req=%.17g hinge=(%.17g, "
                        "%.17g, %.17g) w=(%.17g, %.17g, %.17g)",
                        ctx->zone_idx,
                        ctx->h,
                        ctx->tail_len,
                        hinge_ray.p[0],
                        hinge_ray.p[1],
                        hinge_ray.p[2],
                        hinge_ray.cp[0],
                        hinge_ray.cp[1],
                        hinge_ray.cp[2]);
        return OSH_ESTATE;
    }
    if (boundary_tail_ds < ctx->tail_len) {
        ctx->tail_len = boundary_tail_ds;
        ctx->hit_boundary = 1;
        ctx->nudge_dir[0] = ctx->w_scat[0];
        ctx->nudge_dir[1] = ctx->w_scat[1];
        ctx->nudge_dir[2] = ctx->w_scat[2];
    }
    ctx->step_len = ctx->h + ctx->tail_len;
    return OSH_OK;
}

/* ---- Phase 4: exit energy + straggling ----------------------------------- */

/**
 * Compute the exit energy from the CSDA residual range for the actual
 * (possibly hinge-clipped) step length.  Apply Bohr Gaussian straggling.
 * For boundary-limited steps, also apply end-of-step Highland/Molière MCS
 * using the post-straggling mid-step kinematics.
 */
static void ion_step_energy_and_straggling(struct ion_step_ctx *ctx,
                                           struct osh_particle_pool *pool,
                                           size_t slot,
                                           struct osh_material_runtime const *material_rt,
                                           struct osh_rng *rng) {
    double residual_range; /* CSDA range left after this step's areal density [g/cm²] */
    double e_mid;          /* total kinetic energy at the step mid-point [MeV]        */
    double z_eff;          /* effective projectile charge at e_mid                    */
    double sigma_strag;    /* Bohr Gaussian straggling width σ [MeV]                  */
    double v_in[3];        /* incident direction (for the boundary end-of-step MCS)   */
    double delta;          /* energy fluctuation added to the exit energy [MeV]       */
    double beta2;          /* projectile β² at the step mid-point                     */
    double gamma;          /* Lorentz factor γ at the step mid-point                  */
    double xi;             /* Vavilov/Landau width parameter ξ [MeV]                  */
    double e_max;          /* maximum energy transfer to a target electron E_max [MeV] */
    double kappa;          /* Vavilov parameter κ = ξ / E_max (regime selector)       */
    double log_kappa;      /* Natural logarithm of κ, shared by Vavilov λ and λ̄      */
    double lam;            /* sampled reduced Vavilov/Landau variable λ               */
    double u;              /* uniform deviate feeding the inverse-CDF sampler         */

    ctx->ds_gcm2 = ctx->rho * ctx->step_len;

    residual_range = ctx->r0 - ctx->ds_gcm2;
    if (residual_range <= 0.0) {
        pool->e[slot] = 0.0;
        ctx->done = 1;
        return;
    }

    /* Exit energy: shortcut to e1_target when the actual step equals the preclip CSDA step. */
    if (ctx->preclip_is_csda_limited
        && fabs(ctx->step_len - ctx->preclip_step_len)
               <= OSH_TRANSPORT_STEP_LEN_REL_TOL * fmax(1.0, ctx->preclip_step_len)) {
        ctx->exit_energy = ctx->e1_target;
    } else {
        ctx->exit_energy =
            energy_from_residual_range(
                material_rt, ctx->zone_material_idx, ctx->projectile_idx, residual_range / ctx->range_scale)
            * ctx->a_proj;
        if (ctx->exit_energy > ctx->e0)
            ctx->exit_energy = ctx->e0;
        if (ctx->exit_energy < ctx->cutoff)
            ctx->exit_energy = ctx->cutoff;
    }

    /* Energy straggling.
     * STRAGG 1 (Gaussian): always Bohr Gaussian.
     * STRAGG 2 (Vavilov):  auto-dispatch by κ = ξ/E_max — Gaussian (κ ≥ 10),
     *                      Vavilov (0.01 ≤ κ < 10), or Landau (κ < 0.01), with
     *                      ΔE_loss = ξ·(λ − λ̄) from the sampled reduced variable. */
    if (ctx->enable_straggling) {
        e_mid = 0.5 * (ctx->e0 + ctx->exit_energy);
        z_eff = osh_physics_bethe_z_eff(e_mid / ctx->a_proj, (double) ctx->part->z, ctx->a_proj, ctx->mat_z_mean);
        gamma = 1.0 + e_mid / ctx->proj_mass_mev;
        beta2 = 1.0 - 1.0 / (gamma * gamma);

        if (ctx->straggling_mode == OSH_TRANSPORT_STRAGGLING_VAVILOV) {
            xi = osh_physics_strag_xi(z_eff, ctx->mat_z_over_a, ctx->ds_gcm2, beta2);
            e_max = osh_physics_strag_emax_beta2(e_mid, ctx->proj_mass_mev, beta2);
            kappa = osh_physics_strag_kappa(xi, e_max);
            if (kappa >= OSH_STRAG_KAPPA_GAUSS || kappa <= 0.0) {
                sigma_strag = osh_physics_strag_sigma(z_eff, ctx->mat_z_over_a, ctx->ds_gcm2, beta2);
                delta = (sigma_strag > 0.0) ? osh_rng_gauss(rng, 0.0, sigma_strag) : 0.0;
            } else {
                log_kappa = log(kappa);
                u = osh_rng_double(rng);
                lam = (kappa >= OSH_STRAG_KAPPA_LANDAU) ? osh_physics_strag_vavilov_lambda_log(log_kappa, beta2, u)
                                                        : osh_physics_strag_landau_lambda(u);
                /* Mean-preserving loss fluctuation; more loss lowers the exit energy. */
                delta = -xi * (lam - osh_physics_strag_lambda_bar_log(log_kappa, beta2));
            }
        } else {
            sigma_strag = osh_physics_strag_sigma(z_eff, ctx->mat_z_over_a, ctx->ds_gcm2, beta2);
            delta = (sigma_strag > 0.0) ? osh_rng_gauss(rng, 0.0, sigma_strag) : 0.0;
        }

        ctx->exit_energy += delta;
        if (ctx->exit_energy > ctx->e0)
            ctx->exit_energy = ctx->e0;
        if (ctx->exit_energy < ctx->cutoff)
            ctx->exit_energy = ctx->cutoff;
    }

    /* End-of-step MCS for boundary-limited steps.
     * Physics-limited steps already received their scatter at the hinge.
     * Recompute e_mid from the post-straggling exit energy for consistency. */
    if (ctx->preclip_hits_boundary && ctx->enable_mcs && ctx->mat_x0_gcm2 > 0.0) {
        /* e_mid and z_eff are recomputed here (not reused from phase 3) so that
         * MCS uses the post-straggling exit energy for consistency. */
        e_mid = 0.5 * (ctx->e0 + ctx->exit_energy);
        z_eff = osh_physics_bethe_z_eff(e_mid / ctx->a_proj, (double) ctx->part->z, ctx->a_proj, ctx->mat_z_mean);
        v_in[0] = pool->ux[slot];
        v_in[1] = pool->uy[slot];
        v_in[2] = pool->uz[slot];
        osh_physics_mcs_scatter((enum osh_mcs_model) ctx->mcs_model,
                                v_in,
                                ctx->w_scat,
                                e_mid,
                                ctx->proj_mass_mev,
                                z_eff,
                                ctx->ds_gcm2,
                                ctx->r0,
                                ctx->mat_x0_gcm2,
                                ctx->mat_moliere_chic2,
                                ctx->mat_moliere_screen_z,
                                rng);
    }
}

/* ---- Phase 5: nuclear interaction sampling ------------------------------- */

/*
 * Sample nuclear interactions over the current step.  Dispatches to
 * osh_nuclear_handler_step() when a compiled handler is present; otherwise
 * falls back to the legacy scalar Tripathi path.
 *
 * When pp elastic fires, w_scat is overwritten with incident_dir so that the
 * bent-path commit formula  q = p + h·u0 + tail·w_scat  reduces to a straight
 * endpoint  q = p + step_len·u0.  This is correct because elastic scattering
 * replaces MCS for this step.
 */
static void ion_step_nuclear(struct ion_step_ctx *ctx,
                             struct osh_transport_context const *transport_ctx,
                             struct osh_material_runtime const *material_rt,
                             struct osh_rng *rng) {
    (void) material_rt;

    if (!transport_ctx->params.nuclear_inelastic && !transport_ctx->params.nuclear_elastic)
        return;
    if (ctx->ds_gcm2 <= 0.0)
        return;

    if (transport_ctx->nuclear_handler) {
        osh_nuclear_handler_step(transport_ctx->nuclear_handler,
                                 ctx->e0,
                                 ctx->exit_energy,
                                 ctx->incident_dir,
                                 ctx->zone_material_idx,
                                 ctx->ds_gcm2,
                                 ctx->part,
                                 &transport_ctx->params,
                                 rng,
                                 &ctx->nuclear_event);

        /* Elastic overrides MCS: straight-line endpoint. */
        if (_nuclear_event_elastic_scatters_primary(ctx->nuclear_event.kind)) {
            ctx->w_scat[0] = ctx->incident_dir[0];
            ctx->w_scat[1] = ctx->incident_dir[1];
            ctx->w_scat[2] = ctx->incident_dir[2];
        }
    } else if (transport_ctx->params.nuclear_inelastic) {
        /* Legacy scalar Tripathi path (no handler compiled). */
        double at;
        double e_per_nucleon;
        double sigma;
        double lambda;
        double p_survive;

        if (ctx->mat_z_over_a <= 0.0)
            return;
        at = ctx->mat_z_mean / ctx->mat_z_over_a;
        e_per_nucleon = ctx->e0 / ctx->a_proj;
        sigma = osh_nuclear_tripathi_sigma(ctx->part->z, ctx->part->a, ctx->mat_z_mean, at, e_per_nucleon);
        if (sigma <= 0.0)
            return;
        lambda = osh_nuclear_lambda_gcm2(at, sigma);
        p_survive = osh_nuclear_survival_prob(ctx->ds_gcm2, lambda);
        if (osh_rng_double(rng) > p_survive) {
            ctx->nuclear_event.kind = OSH_NUCLEAR_EVENT_ABSORB;
            ctx->nuclear_event.primary_energy = 0.0;
        }
    }
}

/* ---- Phase 6: commit ----------------------------------------------------- */

/**
 * Finalise the step: compute the bent-path exit position, score the step,
 * write the updated state back to the pool, and nudge past any boundary.
 *
 * Exit position (two-segment bent path):
 *   q = p + h·u0 + tail·w_scat
 *
 * For vacuum (h == boundary_ds, w_scat == u0) this reduces to q = p + ds·u0.
 * For material steps the hinge bends the path; the scoring chord p→q has an
 * O(θ₀² × step_len) ≈ 10⁻⁵ cm error in voxel DDA scoring, negligible
 * compared to voxel resolution.
 */
static enum osh_status ion_step_commit(struct ion_step_ctx const *ctx,
                                       struct osh_particle_pool *pool,
                                       size_t slot,
                                       struct osh_transport_context const *transport_ctx,
                                       struct osh_scoring_runtime *score_rt,
                                       struct osh_score_target const *target) {
    double qx;
    double qy;
    double qz;
    struct step st;
    enum osh_status rc;

    if (ctx->step_len <= 0.0) {
        /* Zero-length step: update direction only, then nudge if at a boundary */
        pool->ux[slot] = ctx->w_scat[0];
        pool->uy[slot] = ctx->w_scat[1];
        pool->uz[slot] = ctx->w_scat[2];
        if (ctx->hit_boundary) {
            osh_transport_nudge_boundary(&pool->x[slot],
                                         &pool->y[slot],
                                         &pool->z[slot],
                                         ctx->nudge_dir[0],
                                         ctx->nudge_dir[1],
                                         ctx->nudge_dir[2]);
        }
        return OSH_OK;
    }

    /* Bent-path exit position: p + h·u0 + tail·w_scat */
    qx = pool->x[slot] + pool->ux[slot] * ctx->h + ctx->w_scat[0] * ctx->tail_len;
    qy = pool->y[slot] + pool->uy[slot] * ctx->h + ctx->w_scat[1] * ctx->tail_len;
    qz = pool->z[slot] + pool->uz[slot] * ctx->h + ctx->w_scat[2] * ctx->tail_len;

    step_from_pool(
        &st, pool, slot, ctx->step_len, ctx->exit_energy, ctx->rho, (int) ctx->zone_material_idx, (int) ctx->zone_idx);
    st.q[0] = qx;
    st.q[1] = qy;
    st.q[2] = qz;
    st.q[3] = ctx->exit_energy;
    st.w[0] = ctx->w_scat[0];
    st.w[1] = ctx->w_scat[1];
    st.w[2] = ctx->w_scat[2];
    st.voxel_idx = ctx->voxel_idx;
    st.has_voxel = ctx->has_voxel;

    if (_nuclear_event_kills_primary(ctx->nuclear_event.kind)) {
        /* Primary destroyed by inelastic nuclear reaction.  st.de already
         * holds the ionisation energy deposited — do not modify it.
         * st.q[3] = 0 signals that the primary exits dead. */
        st.q[3] = 0.0;
    } else if (_nuclear_event_elastic_scatters_primary(ctx->nuclear_event.kind)) {
        /* Primary survives with a new direction and energy from elastic scatter. */
        st.q[3] = ctx->nuclear_event.primary_energy;
        st.w[0] = ctx->nuclear_event.primary_dir[0];
        st.w[1] = ctx->nuclear_event.primary_dir[1];
        st.w[2] = ctx->nuclear_event.primary_dir[2];
    }

    rc = osh_scoring_score_step(score_rt,
                                osh_score_target_accumulators(target, score_rt),
                                osh_score_target_scratch(target, score_rt),
                                ctx->part,
                                &st);
    if (rc != OSH_OK) {
        OSH_DIAG_ERRORF(transport_ctx->diag,
                        "transport: scoring rejected step rc=%d ds=%.17g p=(%.17g, %.17g, %.17g) "
                        "q=(%.17g, %.17g, %.17g)",
                        (int) rc,
                        st.ds,
                        st.p[0],
                        st.p[1],
                        st.p[2],
                        st.q[0],
                        st.q[1],
                        st.q[2]);
        return rc;
    }

    /* Write the updated particle state — always use the bent-path exit position */
    pool->x[slot] = qx;
    pool->y[slot] = qy;
    pool->z[slot] = qz;
    if (_nuclear_event_kills_primary(ctx->nuclear_event.kind)) {
        pool->e[slot] = 0.0;
        pool->ux[slot] = ctx->w_scat[0];
        pool->uy[slot] = ctx->w_scat[1];
        pool->uz[slot] = ctx->w_scat[2];
    } else if (_nuclear_event_elastic_scatters_primary(ctx->nuclear_event.kind)) {
        pool->e[slot] = ctx->nuclear_event.primary_energy;
        pool->ux[slot] = ctx->nuclear_event.primary_dir[0];
        pool->uy[slot] = ctx->nuclear_event.primary_dir[1];
        pool->uz[slot] = ctx->nuclear_event.primary_dir[2];
    } else {
        pool->e[slot] = ctx->exit_energy;
        pool->ux[slot] = ctx->w_scat[0];
        pool->uy[slot] = ctx->w_scat[1];
        pool->uz[slot] = ctx->w_scat[2];
    }

    if (ctx->hit_boundary) {
        /* Nudge past the boundary in the leg direction that reached it:
         *   straight/boundary steps:   u0 (nudge_dir == initial direction)
         *   hinge-clipped scatter:     w_scat (nudge_dir set in phase 3) */
        osh_transport_nudge_boundary(
            &pool->x[slot], &pool->y[slot], &pool->z[slot], ctx->nudge_dir[0], ctx->nudge_dir[1], ctx->nudge_dir[2]);
    }

    return OSH_OK;
}

/* ---- Table helpers ------------------------------------------------------- */

static double cutoff_total_energy(struct osh_transport_params const *params,
                                  struct osh_material_runtime const *material_rt,
                                  struct particle const *part) {
    double a_proj;
    double cutoff_total;
    double cutoff_from_params;
    double cutoff_from_transport;

    a_proj = (part->a > 0u) ? (double) part->a : 1.0;
    cutoff_total = OSH_TRANSPORT_ION_EMIN_MEV_PER_U * a_proj;
    if (params) {
        cutoff_from_params = (double) params->tcut * a_proj;
        if (cutoff_from_params > cutoff_total) {
            cutoff_total = cutoff_from_params;
        }
    }
    cutoff_from_transport = material_rt->emin * a_proj;
    if (cutoff_from_transport > cutoff_total) {
        cutoff_total = cutoff_from_transport;
    }
    return cutoff_total;
}

static double
isotope_range_scale(struct osh_material_runtime const *material_rt, size_t projectile_idx, double a_proj) {
    double table_a; /* representative isotope A used to integrate this Z column */

    table_a = (double) material_rt->projectile_a[projectile_idx];
    if (!(table_a > 0.0)) {
        return 1.0;
    }
    return a_proj / table_a;
}

static double isotope_range_lookup(struct osh_material_runtime const *material_rt,
                                   size_t material_idx,
                                   size_t projectile_idx,
                                   double e_per_nuc,
                                   double range_scale) {
    double table_range; /* representative-isotope CSDA range [g/cm2] */

    table_range = osh_material_runtime_range_lookup(material_rt, material_idx, projectile_idx, e_per_nuc);
    return table_range * range_scale;
}

static double energy_from_residual_range(struct osh_material_runtime const *material_rt,
                                         size_t material_idx,
                                         size_t projectile_idx,
                                         double residual_range) {
    /* TODO(simd): add a batch form alongside osh_material_runtime_range_lookup()
     * so the transport stepper can process residual-range -> energy inversion
     * for multiple lanes without scalar binary-searching each slot separately. */
    float const *range_col;
    size_t lo;
    size_t hi;
    size_t mid;
    double r_lo;
    double r_hi;
    double e_lo;
    double e_hi;
    double frac;

    range_col =
        material_rt->range_csda + (material_idx * material_rt->nprojectiles + projectile_idx) * material_rt->nenergy;

    if (residual_range <= (double) range_col[0]) {
        return material_rt->emin;
    }
    if (residual_range >= (double) range_col[material_rt->nenergy - 1u]) {
        return material_rt->emax;
    }

    lo = 0u;
    hi = material_rt->nenergy - 1u;
    while (hi - lo > 1u) {
        mid = lo + (hi - lo) / 2u;
        if ((double) range_col[mid] <= residual_range) {
            lo = mid;
        } else {
            hi = mid;
        }
    }

    r_lo = (double) range_col[lo];
    r_hi = (double) range_col[hi];
    e_lo = energy_grid_value(material_rt, lo);
    e_hi = energy_grid_value(material_rt, hi);
    if (r_hi <= r_lo) {
        return e_lo;
    }
    frac = (residual_range - r_lo) / (r_hi - r_lo);
    return e_lo * (1.0 - frac) + e_hi * frac;
}

static double energy_grid_value(struct osh_material_runtime const *material_rt, size_t energy_idx) {
    return exp(material_rt->log_emin + (double) energy_idx / material_rt->inv_dlog);
}

static enum osh_status find_projectile_index(struct osh_material_runtime const *material_rt,
                                             struct particle const *part,
                                             size_t *projectile_idx_out) {
    unsigned int z_match;
    unsigned int a_match;
    size_t projectile_idx;

    if (!material_rt || !part || !projectile_idx_out) {
        return OSH_EINVAL;
    }
    z_match = part->z;
    a_match = part->a;
    if (part->pdg == 2212 && z_match == 0u && a_match == 0u) {
        z_match = 1u;
        a_match = 1u;
    }
    if (z_match == 0u) {
        return OSH_ENOTSUP;
    }
    projectile_idx = (size_t) (z_match - 1u);
    if (projectile_idx >= material_rt->nprojectiles) {
        return OSH_ENOTSUP;
    }
    if (material_rt->projectile_z[projectile_idx] != z_match) {
        return OSH_ESTATE;
    }
    if (a_match != 0u && material_rt->projectile_a[projectile_idx] != a_match) {
        /* Runtime SP columns are keyed by Z.  Later phases rescale the stored
         * representative-isotope range by A_actual/A_table and use part->mass
         * for isotope-specific transport kinematics. */
    }
    *projectile_idx_out = projectile_idx;
    return OSH_OK;
}

static int is_blackhole_material(size_t material_idx) {
    return material_idx == OSH_MATERIAL_INDEX_BLACKHOLE;
}

static int is_vacuum_material(size_t material_idx) {
    return material_idx == OSH_MATERIAL_INDEX_VACUUM;
}

/**
 * @brief Build a scoring step from pool slot @p slot and step kinematics.
 *
 * @details
 * Populates all fields of @p st that can be derived from the pool SoA state
 * and the computed step kinematics.  The caller must still override st.q and
 * st.w with the actual bent-path endpoint and exit direction.
 */
static void step_from_pool(struct step *st,
                           struct osh_particle_pool const *pool,
                           size_t slot,
                           double step_len,
                           double exit_energy,
                           double rho,
                           int medium,
                           int zone) {
    st->p[0] = pool->x[slot];
    st->p[1] = pool->y[slot];
    st->p[2] = pool->z[slot];
    st->p[3] = pool->e[slot];
    /* st->q and st->w are overridden by the caller with bent-path values */
    st->q[0] = pool->x[slot] + pool->ux[slot] * step_len;
    st->q[1] = pool->y[slot] + pool->uy[slot] * step_len;
    st->q[2] = pool->z[slot] + pool->uz[slot] * step_len;
    st->q[3] = exit_energy;
    st->v[0] = pool->ux[slot];
    st->v[1] = pool->uy[slot];
    st->v[2] = pool->uz[slot];
    st->w[0] = pool->ux[slot];
    st->w[1] = pool->uy[slot];
    st->w[2] = pool->uz[slot];
    st->ds = step_len;
    st->de = pool->e[slot] - exit_energy;
    if (st->de < 0.0) {
        st->de = 0.0;
    }
    st->rho = rho;
    st->wt = pool->wt[slot];
    st->medium = medium;
    st->zone = zone;
    st->system = OSH_COORD_UNIVERSE;
    st->prim_idx = pool->prim_idx[slot];
    st->gen = pool->gen[slot];
}
