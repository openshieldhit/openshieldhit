#include "transport/osh_transport.h"

#include <stdlib.h>
#include <string.h>

#include "common/osh_diag.h"
#include "common/osh_particle_pool.h"
#include "common/osh_time.h"
#include "scoring/runtime/osh_scoring_accumulator.h"
#include "scoring/runtime/osh_scoring_compile.h"
#include "scoring/runtime/osh_scoring_runtime.h"
#include "scoring/runtime/osh_scoring_snapshot.h"
#include "transport/osh_checkpoint_policy.h"
#include "transport/osh_neutron_pool.h"
#include "transport/osh_run_control.h"
#include "transport/osh_transport_ion.h"
#include "transport/osh_transport_neutron.h"
#include "transport/osh_transport_photon.h"
#include "transport/osh_transport_scheduler.h"

/* ---- Forward declarations ------------------------------------------------ */

static enum osh_status run_master_batched(struct osh_transport_context *transport_ctx,
                                          struct osh_beam_runtime *beam_rt,
                                          struct osh_gemca_runtime const *geom_rt,
                                          struct osh_material_runtime const *material_rt,
                                          struct osh_scoring_runtime *score_rt,
                                          int neutron_enabled,
                                          size_t *completed_out);

static enum osh_status run_score_replicas(struct osh_transport_context *transport_ctx,
                                          struct osh_beam_runtime *beam_rt,
                                          struct osh_gemca_runtime const *geom_rt,
                                          struct osh_material_runtime const *material_rt,
                                          struct osh_scoring_runtime *score_rt,
                                          size_t nreplicas,
                                          int neutron_enabled,
                                          size_t *completed_out);

static enum osh_status run_families_over_range(struct osh_transport_context *transport_ctx,
                                               struct osh_beam_runtime *beam_rt,
                                               struct osh_gemca_runtime const *geom_rt,
                                               struct osh_material_runtime const *material_rt,
                                               struct osh_scoring_runtime *score_rt,
                                               struct osh_score_target const *target,
                                               size_t hist_lo,
                                               size_t hist_hi,
                                               int neutron_enabled,
                                               size_t *batch_completed_out);

static enum osh_status dispatch_transport_family(enum osh_transport_family family,
                                                 struct osh_transport_context *transport_ctx,
                                                 struct osh_beam_runtime *beam_rt,
                                                 struct osh_gemca_runtime const *geom_rt,
                                                 struct osh_material_runtime const *material_rt,
                                                 struct osh_scoring_runtime *score_rt,
                                                 struct osh_score_target const *target,
                                                 size_t hist_lo,
                                                 size_t hist_hi,
                                                 struct osh_transport_ion_progress *ion_progress,
                                                 size_t *ion_completed_out);

/**
 * @brief Orchestrate one complete transport run.
 *
 * @details
 * After the once-per-run family setup (neutron pool, drop counter), the run takes
 * one of two shapes:
 *   • the DEFAULT path (run_master_batched) — the outer checkpoint batch loop that
 *     slices [0, nstat) into family-complete batches depositing into the shared
 *     master accumulators, with the periodic-dump hook (#193).  A NULL / final-only
 *     checkpoint policy makes this one batch of K = nstat: byte-for-byte identical
 *     to the un-batched transport;
 *   • the REPLICA path (run_score_replicas, params.score_replicas >= 1) — the
 *     sequential private-accumulator harness of issue #230: N contiguous
 *     sub-ranges each transported in turn into their own private set, then merged
 *     into the master.  This is the diagnostic that first exercises the
 *     per-worker accumulator/profile merge every parallel backend will rely on,
 *     with zero concurrency because the replicas run one after another.
 *
 * Both share the INNER family scheduler (run_families_over_range): for one range it
 * drains ions then the neutrons/fragments they banked, so the range is
 * *family-exact* before returning.
 *
 * @returns OSH_OK on success, OSH_EINVAL for invalid run parameters, or an OSH_E*
 *          propagated from setup, family transport, scoring, or merging.
 */
enum osh_status osh_transport_run(struct osh_transport_context *transport_ctx,
                                  struct osh_beam_runtime *beam_rt,
                                  struct osh_gemca_runtime const *geom_rt,
                                  struct osh_material_runtime const *material_rt,
                                  struct osh_scoring_runtime *score_rt) {
    size_t neutron_capacity; /* Pool capacity used when the neutron pool must be initialised. */
    size_t nstat;            /* Requested primary history count for this transport run. */
    size_t replicas;         /* Score-replica partition count; 0 selects the shared-master path. */
    size_t done;             /* Primaries fully completed by the chosen run path. */
    int neutron_enabled;     /* Cached predicate: the neutron family runs (pool and nuclear handler present). */
    enum osh_status rc;      /* First failing status from setup or the selected run path. */

    if (!transport_ctx) {
        return OSH_EINVAL;
    }
    nstat = transport_ctx->params.nstat;
    if (nstat == 0u) {
        return OSH_EINVAL;
    }
    replicas = transport_ctx->params.score_replicas;
    /* A partition of [0, nstat) into contiguous integer sub-ranges only tiles the
     * range with no empty part when N <= nstat; reject the misuse up front with a
     * clear diagnostic rather than launching an empty range (issue #230). */
    if (replicas > nstat) {
        OSH_DIAG_ERRORF(transport_ctx->diag,
                        "transport: --score-replicas %zu exceeds nstat %zu (each replica needs at least one history)",
                        replicas,
                        nstat);
        return OSH_EINVAL;
    }

    /* Neutron family: on when there is a pool to bank neutrons into and a
     * nuclear handler to produce and transport them.  The simulation attaches
     * the pool even with nuclear reactions off; such a run must keep its single
     * ion dispatch per range, unsplit by a neutron budget it does not need.
     * Initialise the pool once per run (not per batch/replica, so its run-total
     * diagnostics and its allocation survive across ranges; the scheduler drains
     * it back to empty within every range anyway).  A pool the simulation did not
     * allocate is sized from the wavefront width, by the same rule the
     * simulation uses (issue #315). */
    neutron_enabled = (transport_ctx->neutron_pool != NULL && transport_ctx->nuclear_handler != NULL);
    if (neutron_enabled) {
        if (transport_ctx->neutron_pool->capacity == 0u) {
            neutron_capacity = osh_neutron_pool_capacity_for_width(osh_transport_ion_fill_width(transport_ctx));
            rc = osh_neutron_pool_init(transport_ctx->neutron_pool, neutron_capacity);
            if (rc != OSH_OK) {
                return rc;
            }
        } else {
            osh_neutron_pool_reset(transport_ctx->neutron_pool);
        }
        /* Once per run, not per drain: the scheduler drains the pool many
         * times, and the model's warn-once set should cover the whole run. */
        rc = osh_neutron_xsec_compile(transport_ctx->diag, &transport_ctx->neutron_xsec);
        if (rc != OSH_OK) {
            return rc;
        }
    }

    /* Reset the ion drop counters for this run (mirrors the neutron
     * pool reset above), so a re-run reports drops for the current run only.
     * It then accumulates across all ranges, since the per-range
     * osh_transport_ion_run_range resets only the pool's live count, never
     * these diagnostic counters. */
    if (transport_ctx->ion_pool != NULL) {
        transport_ctx->ion_pool->n_dropped = 0u;
        transport_ctx->ion_pool->n_unknown_dropped = 0u;
    }

    done = 0u;
    if (replicas == 0u) {
        /* Default: deposit into the shared master with the checkpoint/dump loop. */
        rc = run_master_batched(transport_ctx, beam_rt, geom_rt, material_rt, score_rt, neutron_enabled, &done);
    } else {
        /* Diagnostic: N sequential private-accumulator replicas, merged into the
         * master before the caller's postprocess + save (issue #230). */
        rc = run_score_replicas(
            transport_ctx, beam_rt, geom_rt, material_rt, score_rt, replicas, neutron_enabled, &done);
    }
    if (neutron_enabled) {
        osh_neutron_xsec_free(&transport_ctx->neutron_xsec);
    }
    if (rc != OSH_OK) {
        return rc;
    }

    transport_ctx->completed_primaries = done;
    return OSH_OK;
}

/**
 * @brief Run checkpoint batches into the shared master accumulators.
 *
 * @details
 * Default path: the outer checkpoint batch loop over [0, nstat), depositing into
 * the shared master accumulators (target == NULL) and firing the periodic-dump
 * hook at each family-complete boundary.  Factored out of osh_transport_run()
 * so the replica path is a sibling rather than a special case buried in the
 * loop.
 *
 * The batch size K comes from the checkpoint policy.  FINAL-ONLY (a NULL policy or
 * OSH_PARTIAL_NONE) yields a single batch of K = nstat, so the loop runs exactly
 * once and this is byte-for-byte identical to the un-batched transport.  A LIVE
 * policy yields several family-complete batches at the configured cadence; scored
 * output then matches the final-only result up to floating-point reduction order.
 *
 * @param[out] completed_out  Exact number of primary histories completed.
 * @param[in]  neutron_enabled  Non-zero when the neutron family should be enabled.
 *
 * @returns OSH_OK on success, or an OSH_E* from family transport.
 */
static enum osh_status run_master_batched(struct osh_transport_context *transport_ctx,
                                          struct osh_beam_runtime *beam_rt,
                                          struct osh_gemca_runtime const *geom_rt,
                                          struct osh_material_runtime const *material_rt,
                                          struct osh_scoring_runtime *score_rt,
                                          int neutron_enabled,
                                          size_t *completed_out) {
    struct osh_checkpoint_policy const *policy = transport_ctx->checkpoint_policy; /* Borrowed batch cadence. */
    struct osh_run_control *ctl = transport_ctx->run_control; /* Borrowed clean-stop / dump policy, or NULL. */
    size_t const nstat = transport_ctx->params.nstat;         /* Requested primary history count. */
    size_t const npages = score_rt->npages;                   /* Accumulator pages scored by this run. */
    /* Variance (issue #209): when any page enabled variance tracking (a "Variance
     * On" Settings block allocated per-page M2 arrays), each checkpoint batch is
     * scored into its own private set and folded into the master as one batch-means
     * observation, so the master's M2 captures the between-batch spread.  Off ⇒ the
     * classic cumulative-into-master path, byte-for-byte unchanged. */
    int const variance = osh_scoring_runtime_tracks_variance(score_rt);
    struct osh_scoring_accumulator *batch_acc = NULL; /* Reusable private set (variance only). */
    struct osh_scoring_scratch batch_scratch;         /* Reusable per-batch traversal scratch. */
    size_t done;          /* Primaries whose histories have finished; the true completed count. */
    double measured_rate; /* Primaries/s from the last batch; seeds the adaptive time cadence. */
    enum osh_status rc;   /* Status from one family-complete batch. */

    memset(&batch_scratch, 0, sizeof(batch_scratch));
    done = 0u;
    measured_rate = 0.0;

    /* Setup once, off the hot path (DEVELOPER.md §10): one reusable private
     * accumulator set + traversal scratch, zeroed and re-used per batch, merged at
     * each quiescent batch boundary.  One extra set, not N — the replicas run
     * sequentially. */
    if (variance) {
        if (npages > 0u) {
            batch_acc = (struct osh_scoring_accumulator *) calloc(npages, sizeof(*batch_acc));
            if (!batch_acc) {
                return OSH_ENOMEM;
            }
            rc = osh_scoring_runtime_alloc_accumulator_set(score_rt, batch_acc);
            if (rc != OSH_OK) {
                free(batch_acc);
                return rc;
            }
        }
        rc = osh_scoring_runtime_clone_scratch(score_rt, &batch_scratch);
        if (rc != OSH_OK) {
            osh_scoring_runtime_free_accumulator_set(batch_acc, npages);
            free(batch_acc);
            return rc;
        }
    }

    while (done < nstat) {
        size_t batch_completed = 0u;           /* Primaries finished by this batch. */
        size_t const remaining = nstat - done; /* Histories still available to schedule. */
        /* Size the batch from the policy.  The measured rate feeds only the
         * adaptive time cadence; count cadence, explicit batch, and final-only
         * ignore it (final-only returns the whole remainder → one pass, unchanged). */
        size_t const k = osh_checkpoint_next_batch_size(policy, measured_rate, remaining);
        double t_batch_start = osh_monotonic_seconds();   /* Batch start time for adaptive cadence. */
        double batch_s;                                   /* Wall time spent in this family-complete batch. */
        int dump_destination_ready;                       /* Set below: the driver wired a sink + shadow for dumps. */
        struct osh_score_target target;                   /* Private deposit target (variance only). */
        struct osh_score_target const *target_ptr = NULL; /* NULL ⇒ deposit into the shared master. */
        size_t p;                                         /* Scoring page loop index. */

        if (variance) {
            /* Fresh batch: zero the private set so this batch is one independent
             * observation, then route deposits to it instead of the master. */
            for (p = 0u; p < npages; ++p) {
                osh_scoring_accumulator_zero(&batch_acc[p]);
            }
            target.acc_set = batch_acc;
            target.scratch = &batch_scratch;
            target_ptr = &target;
        }

        /* target_ptr == NULL: deposit straight into the shared master views. */
        rc = run_families_over_range(transport_ctx,
                                     beam_rt,
                                     geom_rt,
                                     material_rt,
                                     score_rt,
                                     target_ptr,
                                     done,
                                     done + k,
                                     neutron_enabled,
                                     &batch_completed);
        if (rc != OSH_OK) {
            goto cleanup;
        }

        /* Fold this batch into the master as one weighted observation (weight =
         * primaries that finished, nbatch = 1) before advancing `done`: merge()
         * applies the Schubert–Gertz cross-term so the master's M2 accumulates the
         * between-batch spread.  Skipped for an empty batch (a clean stop drained
         * nothing): a weight-0/nbatch-1 pair would be rejected as inconsistent. */
        if (variance && batch_completed > 0u) {
            for (p = 0u; p < npages; ++p) {
                batch_acc[p].weight = (double) batch_completed;
                batch_acc[p].nbatch = 1u;
                /* Merge into the page's own storage (the canonical read-back the
                 * finalize + save layers use); its data arrays alias the master
                 * view, so this is the exact seam issue #161 reserves. */
                rc = osh_scoring_accumulator_merge(&score_rt->pages[p].acc, &batch_acc[p]);
                if (rc != OSH_OK) {
                    OSH_DIAG_ERRORF(
                        transport_ctx->diag, "transport: variance batch merge failed (rc=%d) on page %zu", (int) rc, p);
                    goto cleanup;
                }
            }
        }

        /* Advance by the primaries that actually finished, never the requested
         * batch size: on a clean stop the batch drains fewer than k, and `done`
         * must stay the exact completed count so the checkpoint boundary (and any
         * dump/merge/variance hook) never over-reports. */
        done += batch_completed;

        /* Refresh the throughput estimate for the next batch's time-cadence
         * sizing.  Guard against a zero-length interval (coarse clock / tiny
         * batch): keep the previous estimate rather than dividing by ~0. */
        batch_s = osh_monotonic_seconds() - t_batch_start;
        if (batch_s > 0.0 && batch_completed > 0u) {
            measured_rate = (double) batch_completed / batch_s;
        }

        /* CHECKPOINT: the simulation is family-quiescent here, so a dump taken now
         * is physically EXACT (every secondary family the completed primaries
         * banked has been drained into scoring — issue #195).  Fire a periodic /
         * on-demand snapshot when one is due, but never at the final boundary
         * (done == nstat): the run's own end-of-run save already writes the
         * complete result, so a dump there would be redundant work. */
        /* A dump needs a wired destination (sink + reusable shadow scratch); when
         * the driver configured no dumps these stay NULL and the block is skipped.
         * Named separately from the "not the final boundary" guard so the intent of
         * each half is clear. */
        dump_destination_ready = (ctl != NULL) && (ctl->dump_sink != NULL) && (ctl->dump_shadow != NULL);
        if (done < nstat && dump_destination_ready) {
            /* Measure elapsed from the run-control baseline (ctl->t_start, set by
             * osh_run_control_start before transport), the same clock the wall-budget
             * stop path uses — so the dump time cadence and the stop cadence never
             * drift relative to each other or to a caller reading now - ctl->t_start. */
            double const elapsed = osh_monotonic_seconds() - ctl->t_start;
            if (run_ctl_should_dump(ctl, elapsed, done)) {
                enum osh_status const drc = osh_scoring_snapshot_save(
                    ctl->dump_sink, ctl->dump_shadow, (unsigned long long) done, ctl->dump_outputs, ctl->dump_noutputs);
                if (drc != OSH_OK) {
                    /* Fail-soft: a dump is a preview, never the run's product, so a
                     * write/alloc failure warns and the run keeps going to its
                     * exact final save rather than aborting. */
                    OSH_DIAG_WARNF(transport_ctx->diag,
                                   "transport: partial-result dump failed (rc=%d) after %zu primaries; run continues",
                                   (int) drc,
                                   done);
                }
            }
        }

        /* A short batch means the inner loop hit a clean stop and drained early;
         * do not begin another batch.  A stop seen after the batch's last
         * injection leaves the batch complete, so check the latch as well
         * (issue #315). */
        if (batch_completed < k || run_ctl_stop_requested(ctl)) {
            break;
        }
    }

    *completed_out = done;
    rc = OSH_OK;

cleanup:
    /* Release the reusable variance batch set + scratch (no-ops when variance is
     * off: batch_acc is NULL and batch_scratch was memset to zero). */
    if (batch_acc) {
        osh_scoring_runtime_free_accumulator_set(batch_acc, npages);
        free(batch_acc);
    }
    osh_scoring_runtime_free_scratch(&batch_scratch);
    return rc;
}

/**
 * @brief Run score replicas and merge their private accumulators.
 *
 * @details
 * Split [0, nstat) into @p nreplicas contiguous integer sub-ranges, transport each
 * one sequentially into its OWN private accumulator set, then merge every set into
 * the shared master before the caller's postprocess + save (issue #230).  This is
 * the first code in the tree that exercises the private-accumulator +
 * osh_scoring_accumulator_merge() reduce that threads/MPI/WASM will all depend on —
 * with zero concurrency risk, because the replicas run one after another.
 *
 * Reproducibility contract (the deterministic core of issue #168):
 *   - N == 1        → one range into a private set merged into an empty master is
 *                     the same summation order as serial, so bit-identical to it.
 *   - N  > 1        → same per-history physics (RNG seeds are a pure function of the
 *                     global index); only cross-partition FP summation order differs,
 *                     so it matches serial within compare_dat.py tolerance.
 *   - fixed N twice → identical partition ⇒ deterministic merge order ⇒ bit-identical
 *                     run to run (the guard against leftover shared-mutable state).
 *   - N vs M (N!=M) → different partition ⇒ different merge grouping; NOT guaranteed
 *                     identical (documented, not asserted).
 *
 * DEVELOPER.md §10: every allocation (private sets + scratch) happens here at setup
 * and every merge at the quiescent boundary after each range fully drains — never on
 * the per-step hot path.
 *
 * @param[in]  nreplicas      Number of contiguous history partitions to run.
 * @param[in]  neutron_enabled  Non-zero when the neutron family should be enabled.
 * @param[out] completed_out  Exact number of primary histories completed.
 *
 * @returns OSH_OK on success, OSH_ENOMEM for allocation/size failures, or an
 *          OSH_E* from family transport or score merging.
 */
static enum osh_status run_score_replicas(struct osh_transport_context *transport_ctx,
                                          struct osh_beam_runtime *beam_rt,
                                          struct osh_gemca_runtime const *geom_rt,
                                          struct osh_material_runtime const *material_rt,
                                          struct osh_scoring_runtime *score_rt,
                                          size_t nreplicas,
                                          int neutron_enabled,
                                          size_t *completed_out) {
    /* Accumulators for all replicas live in one flat block indexed [r*npages + p]:
     * replica r's deposit target is the slice &private_acc[r*npages].  A flat block
     * (vs. an array of per-replica pointers) is one allocation and one free. */
    struct osh_scoring_accumulator *private_acc;      /* Flat nreplicas*npages block, or NULL when npages==0. */
    struct osh_scoring_scratch *private_scratch;      /* One traversal scratch per replica. */
    struct osh_transport_profile *master_profile;     /* Run master profile, or NULL when profiling off. */
    size_t const nstat = transport_ctx->params.nstat; /* Requested primary history count. */
    size_t const npages = score_rt->npages;           /* Accumulator pages per replica. */
    size_t completed_total;                           /* Primaries finished across all launched replicas. */
    size_t r;                                         /* Replica loop index. */
    size_t p;                                         /* Scoring page loop index. */
    enum osh_status rc;                               /* First failing allocation, transport, or merge status. */

    *completed_out = 0u;

    /* ---- Setup: one private accumulator set + scratch per replica ---------- */
    /* Guard the flat-block element count against size_t overflow (npages is small,
     * nreplicas <= nstat, so this never trips in practice — it is a correctness
     * backstop, not an expected path). */
    if (npages > 0u && nreplicas > (size_t) -1 / npages) {
        return OSH_ENOMEM;
    }
    private_acc =
        (npages > 0u) ? (struct osh_scoring_accumulator *) calloc(nreplicas * npages, sizeof(*private_acc)) : NULL;
    private_scratch = (struct osh_scoring_scratch *) calloc(nreplicas, sizeof(*private_scratch));
    if ((npages > 0u && !private_acc) || !private_scratch) {
        free(private_acc);
        free(private_scratch);
        return OSH_ENOMEM;
    }
    rc = OSH_OK;
    for (r = 0u; r < nreplicas; ++r) {
        rc = osh_scoring_runtime_alloc_accumulator_set(score_rt, &private_acc[r * npages]);
        if (rc != OSH_OK) {
            break;
        }
        rc = osh_scoring_runtime_clone_scratch(score_rt, &private_scratch[r]);
        if (rc != OSH_OK) {
            break;
        }
    }
    if (rc != OSH_OK) {
        OSH_DIAG_ERRORF(transport_ctx->diag, "%s", "transport: failed to allocate score-replica private sets");
        goto cleanup;
    }

    /* ---- Run each contiguous sub-range into its own private set, in turn ---- */
    master_profile = transport_ctx->profile;
    completed_total = 0u;
    for (r = 0u; r < nreplicas; ++r) {
        /* Contiguous integer partition: hi(N-1) == nstat exactly, and consecutive
         * ranges share no history, so the union is [0, nstat) with no gap/overlap
         * for any N <= nstat.  64-bit intermediate avoids nstat*r overflow. */
        size_t const lo = (size_t) ((unsigned long long) nstat * r / nreplicas);        /* Inclusive history bound. */
        size_t const hi = (size_t) ((unsigned long long) nstat * (r + 1u) / nreplicas); /* Exclusive history bound. */
        size_t completed = 0u;                        /* Primaries finished by this replica range. */
        struct osh_score_target target;               /* Private accumulator/scratch view for this replica. */
        struct osh_transport_profile replica_profile; /* Temporary profile reduced into the master profile. */

        target.acc_set = &private_acc[r * npages];
        target.scratch = &private_scratch[r];

        /* Give the replica its own zeroed profile so the per-worker profile reduce
         * (osh_transport_profile_merge) is exercised too — the ion range reads
         * transport_ctx->profile, so repoint it for the duration of this replica.
         * Skipped entirely when profiling is off (master_profile == NULL). */
        if (master_profile) {
            memset(&replica_profile, 0, sizeof(replica_profile));
            transport_ctx->profile = &replica_profile;
        }

        rc = run_families_over_range(
            transport_ctx, beam_rt, geom_rt, material_rt, score_rt, &target, lo, hi, neutron_enabled, &completed);

        if (master_profile) {
            osh_transport_profile_merge(master_profile, &replica_profile);
            transport_ctx->profile = master_profile; /* restore before the next replica / return */
        }
        if (rc != OSH_OK) {
            goto cleanup;
        }

        /* Tag this replica as one batch-means observation so a VARIANCE run folds
         * its Welford M2 too (weight = primaries it actually ran, nbatch = 1) —
         * i.e. --score-replicas N doubles as an N-batch variance source with no
         * dumps.  Harmless when variance is off (the scalars are never read).  An
         * empty (drained) replica keeps weight 0 / nbatch 0 so the merge treats it
         * as the identity and the variance bookkeeping stays consistent. */
        if (completed > 0u) {
            for (p = 0u; p < npages; ++p) {
                private_acc[r * npages + p].weight = (double) completed;
                private_acc[r * npages + p].nbatch = 1u;
            }
        }

        completed_total += completed;
        /* A short range means a clean stop drained it early; do not launch more
         * replicas (their un-run private sets stay zeroed and merge as identity).
         * A stop seen after the range's last injection leaves it complete, so
         * check the latch as well (issue #315). */
        if (completed < hi - lo || run_ctl_stop_requested(transport_ctx->run_control)) {
            break;
        }
    }

    /* ---- Merge boundary: fold every private set into the master ------------- */
    /* Quiescent point — every range has fully drained its families — so this is
     * the exact seam issue #161 reserves.  Merge into each page's own accumulator
     * storage (the canonical read-back the finalize + save layers use); its data
     * arrays alias the master view, and the merge also folds the batch weight /
     * nbatch / M2 the variance finalize needs.  Merging a private set into the
     * empty page is additive (data += data), so N == 1 reproduces serial
     * bit-for-bit; a zeroed (un-run) set folds in as the identity. */
    for (r = 0u; r < nreplicas; ++r) {
        for (p = 0u; p < npages; ++p) {
            rc = osh_scoring_accumulator_merge(&score_rt->pages[p].acc, &private_acc[r * npages + p]);
            if (rc != OSH_OK) {
                OSH_DIAG_ERRORF(
                    transport_ctx->diag, "transport: score-replica merge failed (rc=%d) on page %zu", (int) rc, p);
                goto cleanup;
            }
        }
    }

    *completed_out = completed_total;
    rc = OSH_OK;

cleanup:
    for (r = 0u; r < nreplicas; ++r) {
        if (private_acc) {
            osh_scoring_runtime_free_accumulator_set(&private_acc[r * npages], npages);
        }
        osh_scoring_runtime_free_scratch(&private_scratch[r]);
    }
    free(private_acc);
    free(private_scratch);
    return rc;
}

/**
 * @brief Run the family scheduler for one checkpoint batch [hist_lo, hist_hi).
 *
 * @details
 * The inner scheduler, factored out so the outer batch loop can drive it once per
 * checkpoint.  It transports the ion primaries of this range and drains every
 * secondary family (neutrons, …) they banked, so the batch reaches family
 * quiescence before returning.
 *
 * has_work discipline:
 *   • Clear the family's own has_work BEFORE the dispatch call (avoids an
 *     accidental self-reschedule if the kernel ever pushes to its own pool).
 *   • After the call, set has_work for peer families based on what changed.
 *   • scheduler_next() does NOT clear has_work on return.
 *
 * Scheduling policy for one batch (issue #315).  scheduler_next() prefers ions,
 * so the ions run until the neutron pool must be drained:
 *   1. Ion dispatch  — at most one wavefront so osh_transport_ion_dispatch_size()
 *                      sees the actual neutron count before each fill. When the
 *                      next fill would exceed the budget, drain waiting neutrons
 *                      first. Without the neutron family the whole range is one
 *                      dispatch.
 *   2. Neutron pass  — drains the neutron pool to empty when the ions wait for
 *                      room, and once more after the last ion dispatch.
 *   3. Ion feedback  — not reachable yet: neutron transport does not push (n,x)
 *                      ion secondaries to the ion pool.
 *
 * The kernels only transport what they are given; this loop decides what runs
 * next.  Every primary is seeded from its global history index and every
 * neutron carries its own stream, so how the range is split changes only the
 * floating-point summation order of the scores, not the physics.  A neutron
 * drain is not a checkpoint: variance batches and dumps stay with the outer
 * batch loop.  The neutron yield behind the budget is measured per range, so
 * every range (a checkpoint batch, or a replica) schedules on its own.
 *
 * A clean stop is latched in the run control (run_ctl_poll_stop): the ion kernel
 * latches it at its safe point, this loop then dispatches no more ions, and the
 * neutrons those primaries banked still drain, so the partial result stays
 * family-exact.  This loop also polls once after every neutron drain, so a stop
 * that arrives while neutrons drain is seen before another wavefront starts.
 *
 * @param[in]  target               Deposit target threaded to every family's
 *                                  scoring; NULL routes to the shared master views
 *                                  (the default path), a private set routes to a
 *                                  replica's own accumulators (issue #230).
 * @param[out] batch_completed_out  Primaries in the range whose histories finished
 *                                  (== hist_hi - hist_lo unless a clean stop
 *                                  drained the batch early).
 */
static enum osh_status run_families_over_range(struct osh_transport_context *transport_ctx,
                                               struct osh_beam_runtime *beam_rt,
                                               struct osh_gemca_runtime const *geom_rt,
                                               struct osh_material_runtime const *material_rt,
                                               struct osh_scoring_runtime *score_rt,
                                               struct osh_score_target const *target,
                                               size_t hist_lo,
                                               size_t hist_hi,
                                               int neutron_enabled,
                                               size_t *batch_completed_out) {
    struct osh_transport_scheduler scheduler;   /* Per-range queue of enabled families with pending work. */
    struct osh_transport_ion_progress progress; /* One progress report for the range, over all ion dispatches. */
    struct osh_neutron_pool const *npool;       /* Pool the ion budget is computed for; NULL without neutrons. */
    struct osh_run_control *ctl;                /* Borrowed clean-stop policy and latch, or NULL. */
    enum osh_transport_family family;           /* Family selected by scheduler_next(). */
    size_t ion_next;                            /* First history of the range not yet dispatched. */
    size_t completed;                           /* Primaries of the range whose histories finished. */
    size_t width;                               /* Ion wavefront width: primaries per ion-pool fill. */
    double yield;                               /* Neutrons per primary: highest measured, else the prior. */
    int yield_measured;                         /* Set once an ion dispatch has measured the yield. */
    int stopped;                                /* A clean stop is latched: no more ion dispatches. */
    enum osh_status rc;                         /* Status from scheduler setup or the dispatched family kernel. */

    if (batch_completed_out) {
        *batch_completed_out = 0u;
    }

    npool = NULL;
    if (neutron_enabled) {
        npool = transport_ctx->neutron_pool;
    }
    ctl = transport_ctx->run_control;
    width = osh_transport_ion_fill_width(transport_ctx);
    ion_next = hist_lo;
    completed = 0u;
    yield = OSH_TRANSPORT_NEUTRON_YIELD_PRIOR;
    yield_measured = 0;
    stopped = run_ctl_stop_requested(ctl);

    osh_transport_scheduler_reset(&scheduler);

    rc = osh_transport_scheduler_enable(&scheduler, OSH_TRANSPORT_FAMILY_ION);
    if (rc != OSH_OK) {
        return rc;
    }
    osh_transport_scheduler_set_has_work(&scheduler, OSH_TRANSPORT_FAMILY_ION, !stopped);

    if (neutron_enabled) {
        rc = osh_transport_scheduler_enable(&scheduler, OSH_TRANSPORT_FAMILY_NEUTRON);
        if (rc != OSH_OK) {
            return rc;
        }
        /* has_work stays 0 until an ion dispatch produces neutrons. */
    }

    osh_transport_ion_progress_begin(&progress, transport_ctx, hist_lo, hist_hi);

    while (osh_transport_scheduler_next(&scheduler, &family)) {
        size_t dispatched = 0u;     /* Primaries handed to this ion dispatch. */
        size_t finished = 0u;       /* Primaries of this ion dispatch that finished. */
        size_t created_before = 0u; /* Neutrons produced in the run before this ion dispatch. */

        /* Clear before dispatch so the family does not immediately re-schedule
         * itself; it will only run again if a later step sets has_work=1. */
        osh_transport_scheduler_set_has_work(&scheduler, family, 0);

        if (family == OSH_TRANSPORT_FAMILY_ION) {
            dispatched = hist_hi - ion_next;
            if (npool) {
                dispatched = osh_transport_ion_dispatch_size(width, dispatched, npool->capacity, npool->n, yield);
                created_before = npool->n_created;
            }
            if (dispatched == 0u) {
                /* Not even one wavefront's projected neutrons fit beside those
                 * waiting: drain them first; the drain re-enables the ions. */
                osh_transport_scheduler_set_has_work(&scheduler, OSH_TRANSPORT_FAMILY_NEUTRON, 1);
                continue;
            }
        }

        rc = dispatch_transport_family(family,
                                       transport_ctx,
                                       beam_rt,
                                       geom_rt,
                                       material_rt,
                                       score_rt,
                                       target,
                                       ion_next,
                                       ion_next + dispatched,
                                       &progress,
                                       &finished);
        if (rc != OSH_OK) {
            return rc;
        }

        if (family == OSH_TRANSPORT_FAMILY_ION) {
            ion_next += finished;
            completed += finished;
            /* This dispatch's yield counts every neutron its histories produced,
             * kept or dropped.  Keep the highest: the projection stays cautious. */
            if (npool && finished > 0u) {
                double const measured = (double) (npool->n_created - created_before) / (double) finished;
                if (!yield_measured || measured > yield) {
                    yield = measured;
                    yield_measured = 1;
                }
            }
            /* A short dispatch drained early on a clean stop; a full one may still
             * have seen the stop after its last injection, hence the latch. */
            if (finished < dispatched || run_ctl_stop_requested(ctl)) {
                stopped = 1;
            }
            if (npool) {
                osh_transport_scheduler_set_has_work(&scheduler, OSH_TRANSPORT_FAMILY_NEUTRON, npool->n > 0u);
            }
            osh_transport_scheduler_set_has_work(&scheduler, OSH_TRANSPORT_FAMILY_ION, !stopped && ion_next < hist_hi);
        }

        if (family == OSH_TRANSPORT_FAMILY_NEUTRON) {
            /* A stop requested while the neutrons drained (Ctrl-C, or the wall
             * budget running out) must end the range here.  The ion kernel polls
             * only after a pass, so it would first inject and finish another
             * wavefront.  Elapsed time is measured from the run baseline, as in
             * the kernel; ion_next counts the run's finished histories, because
             * ranges run in order from 0. */
            if (!stopped && ctl && run_ctl_poll_stop(ctl, osh_monotonic_seconds() - ctl->t_start, ion_next)) {
                stopped = 1;
            }
            /* The pool is empty again: resume the ion range.  TODO: once
             * osh_transport_neutron.c pushes (n,p)/(n,α)/compound ion secondaries
             * to the ion pool, params.nuclear_neutron_ion_feedback should also give
             * the ions work while ion_pool->n > 0. */
            osh_transport_scheduler_set_has_work(&scheduler, OSH_TRANSPORT_FAMILY_ION, !stopped && ion_next < hist_hi);
        }
    }

    osh_transport_ion_progress_end(&progress, transport_ctx, stopped);
    if (batch_completed_out) {
        *batch_completed_out = completed;
    }
    return OSH_OK;
}

/**
 * @brief Dispatch one transport family to its implementation module.
 *
 * @details
 * This switch is the future join point between the scheduler and the concrete
 * transport kernels.  Keeping the mapping here avoids spreading knowledge of
 * per-family source files through the rest of transport/.
 *
 * The history range [@p hist_lo, @p hist_hi) selects the primaries for the ion
 * family; the secondary families ignore it and simply drain their pools (whatever
 * the ion pass banked for this batch).  @p ion_completed_out receives the ion
 * family's finished-primary count and is left untouched by the other families.
 *
 * @param[in]     family        Scheduled family to transport.
 * @param[in]     beam_rt       Hot beam runtime for primary generation.
 * @param[in]     geom_rt       Compiled geometry runtime.
 * @param[in]     material_rt   Hot material runtime tables.
 * @param[in,out] score_rt      Scoring runtime.
 * @param[in]     target        Deposit target for this family's scoring (NULL ⇒
 *                              shared master views).
 * @param[in]     hist_lo       Inclusive lower bound of the ion range.
 * @param[in]     hist_hi       Exclusive upper bound of the ion range.
 * @param[in,out] ion_progress  Progress record of the enclosing range (ion family only).
 * @param[out]    ion_completed_out  Ion primaries finished (ion family only).
 *
 * @returns OSH_OK on success, OSH_ENOTSUP for a family without an
 *          implementation, or another OSH_E* from the family kernel.
 */
static enum osh_status dispatch_transport_family(enum osh_transport_family family,
                                                 struct osh_transport_context *transport_ctx,
                                                 struct osh_beam_runtime *beam_rt,
                                                 struct osh_gemca_runtime const *geom_rt,
                                                 struct osh_material_runtime const *material_rt,
                                                 struct osh_scoring_runtime *score_rt,
                                                 struct osh_score_target const *target,
                                                 size_t hist_lo,
                                                 size_t hist_hi,
                                                 struct osh_transport_ion_progress *ion_progress,
                                                 size_t *ion_completed_out) {
    struct osh_diag_sink const *diag; /* Borrowed diagnostics sink; NULL keeps unsupported-family errors silent. */

    switch (family) {
    case OSH_TRANSPORT_FAMILY_ION:
        return osh_transport_ion_run_range(transport_ctx,
                                           beam_rt,
                                           geom_rt,
                                           material_rt,
                                           score_rt,
                                           target,
                                           hist_lo,
                                           hist_hi,
                                           ion_progress,
                                           ion_completed_out);
    case OSH_TRANSPORT_FAMILY_NEUTRON:
        return osh_transport_neutron_run(transport_ctx, beam_rt, geom_rt, material_rt, score_rt, target);
    case OSH_TRANSPORT_FAMILY_PHOTON:
        return osh_transport_photon_run(transport_ctx, beam_rt, geom_rt, material_rt, score_rt);
    case OSH_TRANSPORT_FAMILY_ELECTRON:
    case OSH_TRANSPORT_FAMILY_COUNT:
        break;
    }

    diag = transport_ctx ? transport_ctx->diag : NULL;
    OSH_DIAG_ERRORF(diag, "transport: %s transport is not implemented", osh_transport_family_name(family));
    return OSH_ENOTSUP;
}
