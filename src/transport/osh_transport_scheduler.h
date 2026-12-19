#ifndef OSH_TRANSPORT_SCHEDULER_H
#define OSH_TRANSPORT_SCHEDULER_H

#include <stddef.h>

#include "openshieldhit/status.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Internal header: scheduler seam for multi-pool transport orchestration.
 * Not part of the public API yet.
 */

enum osh_transport_family {
    OSH_TRANSPORT_FAMILY_ION = 0,
    OSH_TRANSPORT_FAMILY_NEUTRON = 1,
    OSH_TRANSPORT_FAMILY_PHOTON = 2,
    OSH_TRANSPORT_FAMILY_ELECTRON = 3,
    OSH_TRANSPORT_FAMILY_COUNT = 4
};

/*
 * Scheduler state for the outer transport loop.
 *
 * The multi-pool driver owns one queue or pool per transport family and updates
 * has_work[] as families generate secondaries for each other.  This struct
 * tracks which families are enabled for a run and which enabled families
 * currently have work pending.
 */
struct osh_transport_scheduler {
    char enabled[OSH_TRANSPORT_FAMILY_COUNT];
    char has_work[OSH_TRANSPORT_FAMILY_COUNT];
};

/**
 * @brief Reset the transport scheduler to an empty state.
 *
 * @details
 * Clears all enabled and has_work flags.  The caller must then enable the
 * families that participate in the current run and mark the ones that hold
 * pending work.
 *
 * @param[out] scheduler  Scheduler state to reset.
 */
void osh_transport_scheduler_reset(struct osh_transport_scheduler *scheduler);

/**
 * @brief Enable one transport family in the scheduler.
 *
 * @param[in,out] scheduler  Scheduler to modify.
 * @param[in]     family     Transport family to enable.
 *
 * @returns OSH_OK on success, OSH_EINVAL if any argument is invalid.
 */
enum osh_status osh_transport_scheduler_enable(struct osh_transport_scheduler *scheduler,
                                               enum osh_transport_family family);

/**
 * @brief Mark whether one transport family currently has queued work.
 *
 * @details
 * This is a scheduler-only bookkeeping update.  The owning transport loop is
 * still responsible for allocating, filling, and draining the actual pools.
 *
 * @param[in,out] scheduler  Scheduler to modify.
 * @param[in]     family     Transport family to update.
 * @param[in]     has_work   1 if the family queue is non-empty, 0 if empty.
 */
void osh_transport_scheduler_set_has_work(struct osh_transport_scheduler *scheduler,
                                          enum osh_transport_family family,
                                          int has_work);

/**
 * @brief Select the next enabled family that has pending work.
 *
 * @details
 * The current stub uses a fixed priority order:
 *   ions -> neutrons -> photons -> electrons
 *
 * This is deterministic and sufficient for the current ion-only driver.
 * When multiple active pools exist, this function is the intended owner of
 * any later round-robin or cost-based scheduling policy.
 *
 * @param[in]  scheduler   Scheduler state.
 * @param[out] family_out  Receives the selected family on success.
 *
 * @returns 1 if a runnable family was found, 0 otherwise.
 */
int osh_transport_scheduler_next(struct osh_transport_scheduler const *scheduler,
                                 enum osh_transport_family *family_out);

/**
 * @brief Fraction of the neutron pool one ion dispatch may fill, by projection.
 *
 * @details The other half is headroom: for the neutrons that neutron
 * interactions add during the drain before the neutron pass compacts, and for
 * a dispatch whose neutron yield fluctuates above the projection (issue #315).
 */
#define OSH_TRANSPORT_NEUTRON_FILL_TARGET 0.5

/**
 * @brief Neutron yield assumed for a range's first ion dispatch [neutrons/primary].
 *
 * @details Used until a dispatch has measured the yield.  Deliberately high —
 * the 800 MeV proton cases of issue #315 give 1.6 (lead) to 2.5 (boron) — so
 * the first dispatch is small: it only calibrates the yield for the next ones.
 */
#define OSH_TRANSPORT_NEUTRON_YIELD_PRIOR 32.0

/**
 * @brief Smallest neutron yield used in the projection [neutrons/primary].
 *
 * @details Keeps the projection well-defined when a fill banks no neutrons.
 */
#define OSH_TRANSPORT_NEUTRON_YIELD_FLOOR 0.01

/**
 * @brief Number of primaries the next ion dispatch may inject (issue #315).
 *
 * @details
 * The scheduler checks actual neutron occupancy after every ion wavefront.
 * Several wavefronts can bank neutrons before a drain. Even a yield of zero
 * only authorizes one fill before the next check. The projected number of
 * primaries that fit in the remaining budget is
 *
 *     fit = (OSH_TRANSPORT_NEUTRON_FILL_TARGET · @p neutron_capacity − @p neutron_count)
 *           / max(@p yield, OSH_TRANSPORT_NEUTRON_YIELD_FLOOR)
 *
 * Dispatch one wavefront (or the shorter tail of the range) if it fits.
 * Otherwise drain any waiting neutrons first. With an empty pool, dispatch
 * as many primaries as fit and at least one so the run always progresses.
 *
 * The answer depends only on counts, so a seeded run always gets the same
 * schedule.  It is a projection, not a guarantee: a dispatch can produce more
 * neutrons than projected, and any that find the pool full are counted as
 * dropped and warned about.
 *
 * @p yield must be finite.  The scheduler derives it from integer counts (a
 * dispatch's neutrons over its completed primaries, never 0 of them), so it
 * always is; NaN and infinity are not checked for, because code built with
 * -ffast-math may not see them.
 *
 * @param[in] width             Ion wavefront width (primaries per ion-pool fill); 0 is taken as 1.
 * @param[in] remaining         Primaries of the range not yet dispatched.
 * @param[in] neutron_capacity  Neutron-pool capacity [slots].
 * @param[in] neutron_count     Neutrons waiting in the pool.
 * @param[in] yield             Neutrons banked per primary (finite): the highest a dispatch of
 *                              this range has measured, or OSH_TRANSPORT_NEUTRON_YIELD_PRIOR.
 *                              Values below OSH_TRANSPORT_NEUTRON_YIELD_FLOOR are raised to it.
 *
 * @returns Primaries to dispatch now, at most one wavefront and at most
 *          @p remaining. Zero means drain first or the range is empty.
 */
size_t osh_transport_ion_dispatch_size(
    size_t width, size_t remaining, size_t neutron_capacity, size_t neutron_count, double yield);

/**
 * @brief Return a human-readable name for a transport family.
 *
 * @param[in] family  Family enum value.
 *
 * @returns Static name string, or "invalid" for an unknown enum value.
 */
char const *osh_transport_family_name(enum osh_transport_family family);

#ifdef __cplusplus
}
#endif

#endif /* OSH_TRANSPORT_SCHEDULER_H */
