#ifndef OSH_NEUTRON_POOL_H
#define OSH_NEUTRON_POOL_H

#include <stddef.h>
#include <stdint.h>

#include "common/osh_generation.h"
#include "openshieldhit/status.h"

#ifdef __cplusplus
extern "C" {
#endif

struct osh_rng; /* full definition in random/osh_rng.h */

/**
 * @file osh_neutron_pool.h
 * @brief Neutron secondary pool in SoA layout.
 *
 * @details
 * Neutrons produced by nuclear reactions (abrasion, Fermi break-up, (n,2n))
 * are not transported through the CSDA charged-particle loop.  They are
 * collected here and drained by the neutron transport kernel.
 *
 * Memory layout follows osh_particle_pool: a single contiguous slab holds all
 * arrays.  No species array is needed — all entries are neutrons.
 *
 * The pool is an append-only bag drained by the neutron transport kernel: new
 * secondaries are appended and dead entries (e == 0) are removed by
 * osh_neutron_pool_compact().  Call osh_neutron_pool_reset() before starting a
 * new transport run to clear any residual entries.
 */
struct osh_neutron_pool {
    /* SoA phase space */
    double *x;  /**< position x [cm]           */
    double *y;  /**< position y [cm]           */
    double *z;  /**< position z [cm]           */
    double *ux; /**< direction unit vector x   */
    double *uy; /**< direction unit vector y   */
    double *uz; /**< direction unit vector z   */
    double *e;  /**< kinetic energy [MeV]      */
    double *wt; /**< statistical weight        */

    /* Per-history metadata */
    uint64_t *prim_idx;  /**< beam-primary ancestor index              */
    uint8_t *gen;        /**< generation; saturates at OSH_GENERATION_MAX */
    struct osh_rng *rng; /**< per-slot RNG state (one stream/neutron)  */

    /* Bookkeeping */
    size_t n;         /**< live entries in [0, n)              */
    size_t capacity;  /**< allocated slots                     */
    size_t n_created; /**< neutrons produced, kept or dropped (diag) */
    size_t n_dropped; /**< neutrons lost to overflow   (diag) */

    /* Run totals of the neutron passes (diag), summed over every drain so one
     * summary per run replaces a log line per drain (issue #315). */
    size_t n_steps;        /**< transport steps taken             */
    size_t n_interactions; /**< nuclear interactions sampled      */
    size_t n_cutoff;       /**< neutrons ended below the cutoff   */
    size_t n_escaped;      /**< neutrons that left the geometry   */
};

/**
 * @brief Neutron-pool slots allocated per primary of the ion wavefront width.
 *
 * @details The family scheduler sizes each ion dispatch so that its projected
 * neutron production fits half the pool (osh_transport_ion_dispatch_size()), so
 * this ratio only sets how many primaries fit between neutron drains: 4 slots
 * per primary lets one full wavefront through at up to 2 neutrons per primary,
 * above the 1.6 that 800 MeV protons on thick lead give (issue #315).
 */
#define OSH_NEUTRON_POOL_SLOTS_PER_PRIMARY 4u

/**
 * @brief Smallest neutron-pool capacity, whatever the wavefront width [slots].
 *
 * @details A small width (a tiny --pool-capacity, or a run of few primaries)
 * would otherwise give a pool of a few dozen slots, where the neutron count of
 * a single dispatch fluctuates by a large fraction of the pool.  About 100 kB.
 */
#define OSH_NEUTRON_POOL_MIN_CAPACITY 1024u

/**
 * @brief Neutron-pool capacity for a given ion wavefront width.
 *
 * @details
 * max(OSH_NEUTRON_POOL_SLOTS_PER_PRIMARY × @p wavefront_width,
 * OSH_NEUTRON_POOL_MIN_CAPACITY), saturating instead of overflowing.  The pool
 * scales with the width (the --pool-capacity knob), not with the run's nstat:
 * the scheduler drains it whenever the next ion dispatch would not fit.
 *
 * @param[in] wavefront_width  Primaries per ion-pool fill.
 * @returns Capacity in neutron slots, never 0.
 */
size_t osh_neutron_pool_capacity_for_width(size_t wavefront_width);

/**
 * @brief Initialise an embedded neutron pool with the given capacity.
 *
 * Allocates the internal SoA slab but not the struct itself.  Destroy
 * with osh_neutron_pool_free().
 */
enum osh_status osh_neutron_pool_init(struct osh_neutron_pool *pool, size_t capacity);

/**
 * @brief Free the slab owned by an embedded neutron pool (in-place destructor).
 *
 * Frees the SoA slab but does NOT free the pool struct itself.  Safe to call
 * with NULL.  Zeroes all pointer fields after freeing.
 */
void osh_neutron_pool_free(struct osh_neutron_pool *pool);

/**
 * @brief Reset the pool before a transport run.
 *
 * Zeroes n and every diagnostic counter; does not free memory.
 */
void osh_neutron_pool_reset(struct osh_neutron_pool *pool);

/**
 * @brief Remove dead entries (e == 0) by in-place squeezing.
 *
 * Mirrors osh_particle_pool_compact().  Called at the end of each neutron
 * wavefront pass to remove killed neutrons before the next pass begins.
 */
void osh_neutron_pool_compact(struct osh_neutron_pool *pool);

#ifdef __cplusplus
}
#endif

#endif /* OSH_NEUTRON_POOL_H */
