/*
 * Unit tests for the ion dispatch budget of the family scheduler (issue #315).
 *
 * osh_transport_ion_dispatch_size() decides how many primaries the next ion
 * dispatch may inject so that the neutrons it is projected to bank fit in the
 * neutron pool.  The values below are chosen so every quotient is exact or far
 * from a rounding edge: the result depends only on integer counts and simple
 * quotients, so it can be asserted exactly.  Only finite yields are passed:
 * that is the function's contract, so the code stays correct under -ffast-math.
 */
#include <stddef.h>

#include "test_assert.h"
#include "transport/osh_transport_scheduler.h"

/* Pool of 1024 slots: OSH_TRANSPORT_NEUTRON_FILL_TARGET (0.5) leaves 512 to fill. */
#define POOL 1024u

static void test_empty_range_dispatches_nothing(void) {
    ASSERT_TRUE(osh_transport_ion_dispatch_size(100u, 0u, POOL, 0u, 1.0) == 0u);
    ASSERT_TRUE(osh_transport_ion_dispatch_size(100u, 0u, POOL, 300u, 1.0) == 0u);
}

/* With 62 slots left in the budget a short final fill can still run. */
static void test_short_tail_when_it_fits(void) {
    ASSERT_TRUE(osh_transport_ion_dispatch_size(100u, 62u, POOL, 450u, 1.0) == 62u);
    ASSERT_TRUE(osh_transport_ion_dispatch_size(100u, 63u, POOL, 450u, 1.0) == 0u);
}

/* A quiet first fill must never authorize several unchecked fills. */
static void test_recheck_occupancy_after_one_wavefront(void) {
    /* Water at offset 8 produces no neutrons in the first 16 primaries. */
    ASSERT_TRUE(osh_transport_ion_dispatch_size(64u, 19984u, POOL, 0u, 0.0) == 64u);
    /* Lead at offset 3 produces 12. Several fills can bank neutrons before a drain. */
    ASSERT_TRUE(osh_transport_ion_dispatch_size(64u, 984u, POOL, 12u, 0.75) == 64u);
    ASSERT_TRUE(osh_transport_ion_dispatch_size(64u, 920u, POOL, 464u, 0.75) == 64u);
    ASSERT_TRUE(osh_transport_ion_dispatch_size(64u, 856u, POOL, 465u, 0.75) == 0u);
}

/* Not one wavefront fits beside the neutrons waiting: dispatch nothing, drain first. */
static void test_drain_first_when_no_wavefront_fits(void) {
    /* 512 - 450 = 62 slots < one wavefront of 100. */
    ASSERT_TRUE(osh_transport_ion_dispatch_size(100u, 10000u, POOL, 450u, 1.0) == 0u);
    /* Past the fill target: no slots at all. */
    ASSERT_TRUE(osh_transport_ion_dispatch_size(100u, 10000u, POOL, 900u, 1.0) == 0u);
    /* Even a short rest of the range waits when it does not fit. */
    ASSERT_TRUE(osh_transport_ion_dispatch_size(100u, 80u, POOL, 500u, 1.0) == 0u);
}

/* From an empty pool a high yield gives a partial wavefront, and never nothing. */
static void test_empty_pool_always_progresses(void) {
    /* The prior (32/primary) on a 1024-slot pool: 16 primaries. */
    ASSERT_TRUE(osh_transport_ion_dispatch_size(100u, 10000u, POOL, 0u, OSH_TRANSPORT_NEUTRON_YIELD_PRIOR) == 16u);
    /* One primary is projected to overflow the pool: still dispatch one. */
    ASSERT_TRUE(osh_transport_ion_dispatch_size(100u, 10000u, POOL, 0u, 1000.0) == 1u);
    /* No pool room at all (zero capacity). */
    ASSERT_TRUE(osh_transport_ion_dispatch_size(100u, 10000u, 0u, 0u, 1.0) == 1u);
}

/* The yield is raised to the floor: 0 and negative both project 0.01/primary. */
static void test_yield_floor(void) {
    size_t const at_floor =
        osh_transport_ion_dispatch_size(1000u, 1000000u, POOL, 510u, OSH_TRANSPORT_NEUTRON_YIELD_FLOOR);

    /* The two remaining slots cannot accommodate a projection of ten. */
    ASSERT_TRUE(at_floor == 0u);
    ASSERT_TRUE(osh_transport_ion_dispatch_size(1000u, 1000000u, POOL, 510u, 0.0) == at_floor);
    ASSERT_TRUE(osh_transport_ion_dispatch_size(1000u, 1000000u, POOL, 510u, -3.0) == at_floor);
}

/* A width of 0 is taken as 1. */
static void test_zero_width_is_one(void) {
    ASSERT_TRUE(osh_transport_ion_dispatch_size(0u, 10000u, POOL, 0u, 1.0) == 1u);
    ASSERT_TRUE(osh_transport_ion_dispatch_size(0u, 10000u, POOL, 300u, 1.0) == 1u);
}

int main(void) {
    test_empty_range_dispatches_nothing();
    test_short_tail_when_it_fits();
    test_recheck_occupancy_after_one_wavefront();
    test_drain_first_when_no_wavefront_fits();
    test_empty_pool_always_progresses();
    test_yield_floor();
    test_zero_width_is_one();
    return 0;
}
