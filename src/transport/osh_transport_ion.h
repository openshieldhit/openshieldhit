#ifndef OSH_TRANSPORT_ION_H
#define OSH_TRANSPORT_ION_H

#include <stddef.h> /* size_t */

#include "openshieldhit/status.h"

#ifdef __cplusplus
extern "C" {
#endif

struct osh_transport_context;
struct osh_beam_runtime;
struct osh_gemca_runtime;
struct osh_material_runtime;
struct osh_scoring_runtime;
struct osh_score_target;

/**
 * @brief Progress reporting for one history range, carried across ion dispatches.
 *
 * @details
 * The family scheduler may split a range into several ion dispatches, so that
 * the neutron pool can drain in between (issue #315).  The range should still
 * print one progress sequence and one closing "Transport complete" line, so the
 * reporting state lives here rather than in each call: the scheduler opens it
 * with osh_transport_ion_progress_begin(), passes it to every
 * osh_transport_ion_run_range() call of the range, and closes it with
 * osh_transport_ion_progress_end().  Rates and ETAs are measured from the start
 * of the range, so they include the neutron passes run in between.
 */
struct osh_transport_ion_progress {
    size_t base;          /**< Global history index at the start of the range. */
    size_t total;         /**< Run total shown in progress lines. */
    size_t requested;     /**< Histories in the range. */
    size_t completed;     /**< Histories of the range finished so far, over all dispatches. */
    size_t chunk;         /**< Progress-line spacing [histories]. */
    size_t last_report;   /**< Global completed count at the last progress line. */
    size_t next_report;   /**< Global completed count that is due the next line. */
    double t_start;       /**< Monotonic start of the range [s]. */
    double t_last_report; /**< Monotonic time of the last progress line [s]. */
};

/**
 * @brief Primaries injected per ion-pool fill: the wavefront width.
 *
 * @details
 * @c transport_ctx->ion_wavefront_width, or the ion pool's full capacity when
 * that width is 0 (a context built without a simulation) or wider than the
 * pool. The ion kernel fills by this rule. With neutron transport enabled,
 * the family scheduler dispatches at most one such fill at a time (issue #315).
 *
 * @param[in] transport_ctx  Transport context, or NULL.
 * @returns The fill width; 0 without a context or an ion pool.
 */
size_t osh_transport_ion_fill_width(struct osh_transport_context const *transport_ctx);

/**
 * @brief Open the progress record for the range [@p hist_lo, @p hist_hi).
 *
 * @details Starts the range clock and, for the first range of a run
 * (@p hist_lo == 0), prints the 0 % line.
 *
 * @param[out] progress       Record to initialise; no-op when NULL.
 * @param[in]  transport_ctx  Run context (diagnostics sink and nstat).
 * @param[in]  hist_lo        Inclusive lower bound of the range.
 * @param[in]  hist_hi        Exclusive upper bound of the range.
 */
void osh_transport_ion_progress_begin(struct osh_transport_ion_progress *progress,
                                      struct osh_transport_context const *transport_ctx,
                                      size_t hist_lo,
                                      size_t hist_hi);

/**
 * @brief Close the progress record: final progress line and the range summary.
 *
 * @details Prints "Transport complete" for a whole run, "Transport batch
 * complete" for one range of it, or "Transport stopped" when @p stopped and the
 * range finished fewer histories than requested, with the wall time and mean
 * rate since osh_transport_ion_progress_begin().
 *
 * @param[in] progress       Record opened by osh_transport_ion_progress_begin(); no-op when NULL.
 * @param[in] transport_ctx  Run context (diagnostics sink).
 * @param[in] stopped        Non-zero when a clean stop ended the range early.
 */
void osh_transport_ion_progress_end(struct osh_transport_ion_progress const *progress,
                                    struct osh_transport_context const *transport_ctx,
                                    int stopped);

/**
 * @brief Transport the ion primaries of one history range [@p hist_lo, @p hist_hi).
 *
 * @details
 * The range-aware core of the ion pass: it validates the run parameters, borrows
 * the simulation's pre-allocated ion pool and geometry scratch, and transports
 * exactly the primaries in [@p hist_lo, @p hist_hi) to termination.  Physics: CSDA
 * energy loss, Highland/Molière MCS (random-hinge method), Bohr Gaussian energy
 * straggling, plus the nuclear secondaries banked for the family scheduler.  Each
 * primary is seeded from its *global* history index, so splitting [0, nstat) into
 * disjoint sub-ranges and transporting them in any order reproduces the canonical
 * per-history streams (scored output invariant up to floating-point reduction
 * order).  This is the seam the batch-aware scheduler drives once per checkpoint
 * batch (issue #195); a whole-run pass is simply the range [0, nstat).
 *
 * The random-hinge treatment follows the fast proton-transport approach described
 * by Fippel and Soukup (Med Phys. 2004;31(8):2263-2273. doi:10.1118/1.1769631).
 * The caller must invoke osh_gemca_compile() before and osh_gemca_runtime_free()
 * after this function.
 *
 * The borrowed ion pool is reset to empty on entry, so a range call assumes no
 * live carry-over from a previous batch (the wavefront loop always drains the
 * pool to empty before returning).
 *
 * @param[in,out] transport_ctx  Per-run transport context (pools, params, diag).
 * @param[in]     beam_rt        Hot beam runtime for primary generation.
 * @param[in]     geom_rt        Compiled geometry runtime.
 * @param[in]     material_rt    Hot material runtime tables.
 * @param[in,out] score_rt       Scoring runtime.
 * @param[in]     target         Caller-owned deposit target (accumulator set +
 *                               traversal scratch) the range scores into; NULL (or
 *                               NULL fields) falls back to @p score_rt's shared
 *                               master views, reproducing the single-worker path
 *                               bit-for-bit (issue #230).
 * @param[in]     hist_lo        Inclusive lower bound of the range.
 * @param[in]     hist_hi        Exclusive upper bound; must be > @p hist_lo.
 * @param[in,out] progress       Progress record of the enclosing range, opened by
 *                               osh_transport_ion_progress_begin() and updated
 *                               here; NULL makes this call report as a range of its
 *                               own (begin and end around it).
 * @param[out]    completed_out  Receives the number of primaries whose histories
 *                               finished in this range (== hist_hi - hist_lo
 *                               unless a clean stop drained it early).  May be NULL.
 *
 * @returns OSH_OK on success, OSH_EINVAL on a bad argument/range, or an OSH_E*
 *          from validation or the wavefront loop.
 */
enum osh_status osh_transport_ion_run_range(struct osh_transport_context *transport_ctx,
                                            struct osh_beam_runtime *beam_rt,
                                            struct osh_gemca_runtime const *geom_rt,
                                            struct osh_material_runtime const *material_rt,
                                            struct osh_scoring_runtime *score_rt,
                                            struct osh_score_target const *target,
                                            size_t hist_lo,
                                            size_t hist_hi,
                                            struct osh_transport_ion_progress *progress,
                                            size_t *completed_out);

#ifdef __cplusplus
}
#endif

#endif /* OSH_TRANSPORT_ION_H */
