#include <stddef.h>

#include "test_assert.h"
#include "transport/osh_run_control.h"

/* ---- Callback stubs ------------------------------------------------------ */

static int cb_always_stop(void *user) {
    (void) user;
    return 1;
}

/* Reads the stop request out of its caller-owned context (an int *). */
static int cb_from_flag(void *user) {
    return *(int const *) user;
}

/* Edge-triggered dump source: returns the flag once, then clears it, mimicking a
 * read-and-clear SIGUSR1 adapter so one "signal" yields exactly one dump. */
static int cb_dump_edge(void *user) {
    int *f = (int *) user;
    if (*f) {
        *f = 0;
        return 1;
    }
    return 0;
}

/* ---- run_ctl_should_stop: defaults & NULL safety ------------------------- */

static void test_null_control_never_stops(void) {
    /* The un-controlled baseline: no policy means the run is never interrupted,
     * whatever the elapsed time or completed count. */
    ASSERT_TRUE(run_ctl_should_stop(NULL, 0.0, 0u) == 0);
    ASSERT_TRUE(run_ctl_should_stop(NULL, 1.0e9, 1000000u) == 0);
}

static void test_init_disables_everything(void) {
    struct osh_run_control ctl;
    osh_run_control_init(&ctl);

    ASSERT_TRUE(ctl.wall_budget_s == 0.0);
    ASSERT_TRUE(ctl.dump_every_s == 0.0);
    ASSERT_TRUE(ctl.dump_every_primaries == 0u);
    ASSERT_TRUE(ctl.should_stop == NULL);
    ASSERT_TRUE(ctl.should_stop_user == NULL);

    /* Zeroed control: unlimited budget, no callback → never stops. */
    ASSERT_TRUE(run_ctl_should_stop(&ctl, 0.0, 0u) == 0);
    ASSERT_TRUE(run_ctl_should_stop(&ctl, 123456.0, 42u) == 0);
}

/* ---- Wall-time budget boundary ------------------------------------------- */

static void test_wall_budget_boundary(void) {
    struct osh_run_control ctl;
    osh_run_control_init(&ctl);
    ctl.wall_budget_s = 10.0;

    /* Strictly below the budget: keep going. */
    ASSERT_TRUE(run_ctl_should_stop(&ctl, 0.0, 0u) == 0);
    ASSERT_TRUE(run_ctl_should_stop(&ctl, 9.999, 0u) == 0);

    /* At or past the budget: stop (>= boundary is inclusive). */
    ASSERT_TRUE(run_ctl_should_stop(&ctl, 10.0, 0u) == 1);
    ASSERT_TRUE(run_ctl_should_stop(&ctl, 10.0001, 0u) == 1);
    ASSERT_TRUE(run_ctl_should_stop(&ctl, 1.0e6, 0u) == 1);
}

static void test_zero_budget_is_unlimited(void) {
    struct osh_run_control ctl;
    osh_run_control_init(&ctl);
    ctl.wall_budget_s = 0.0; /* 0 means "no limit", not "stop immediately" */

    ASSERT_TRUE(run_ctl_should_stop(&ctl, 0.0, 0u) == 0);
    ASSERT_TRUE(run_ctl_should_stop(&ctl, 1.0e9, 0u) == 0);
}

/* ---- should_stop callback ------------------------------------------------ */

static void test_should_stop_callback(void) {
    struct osh_run_control ctl;
    int flag = 0;

    osh_run_control_init(&ctl);
    ctl.should_stop = cb_from_flag;
    ctl.should_stop_user = &flag;

    /* Callback returns 0, no budget: keep going. */
    ASSERT_TRUE(run_ctl_should_stop(&ctl, 5.0, 7u) == 0);

    /* Callback returns non-zero: stop regardless of elapsed time. */
    flag = 1;
    ASSERT_TRUE(run_ctl_should_stop(&ctl, 0.0, 0u) == 1);

    /* Back to 0 returns to "keep going" — the library re-asks every call. */
    flag = 0;
    ASSERT_TRUE(run_ctl_should_stop(&ctl, 0.0, 0u) == 0);
}

static void test_budget_and_callback_combine_or(void) {
    struct osh_run_control ctl;
    int flag = 0;

    osh_run_control_init(&ctl);
    ctl.wall_budget_s = 100.0;
    ctl.should_stop = cb_from_flag;
    ctl.should_stop_user = &flag;

    /* Neither trigger met. */
    ASSERT_TRUE(run_ctl_should_stop(&ctl, 1.0, 0u) == 0);

    /* Callback alone, well under budget. */
    flag = 1;
    ASSERT_TRUE(run_ctl_should_stop(&ctl, 1.0, 0u) == 1);

    /* Budget alone, callback returns 0. */
    flag = 0;
    ASSERT_TRUE(run_ctl_should_stop(&ctl, 100.0, 0u) == 1);
}

static void test_callback_without_user(void) {
    struct osh_run_control ctl;
    osh_run_control_init(&ctl);
    ctl.should_stop = cb_always_stop; /* ignores user; user stays NULL */

    ASSERT_TRUE(run_ctl_should_stop(&ctl, 0.0, 0u) == 1);
}

/* ---- run_ctl_poll_stop: the stop latch (issue #315) ---------------------- */

/* A stop source that reports a stop only once: the latch must keep it, because
 * the loop that saw it may not be the one deciding whether to launch more work. */
static void test_poll_stop_latches_one_shot_callback(void) {
    struct osh_run_control ctl;
    int flag = 0;

    osh_run_control_init(&ctl);
    ctl.should_stop = cb_from_flag;
    ctl.should_stop_user = &flag;

    ASSERT_TRUE(run_ctl_poll_stop(&ctl, 0.0, 0u) == 0);
    ASSERT_TRUE(run_ctl_stop_requested(&ctl) == 0);

    flag = 1;
    ASSERT_TRUE(run_ctl_poll_stop(&ctl, 0.0, 0u) == 1);

    /* The source went quiet again, but the stop stays latched. */
    flag = 0;
    ASSERT_TRUE(run_ctl_poll_stop(&ctl, 0.0, 0u) == 1);
    ASSERT_TRUE(run_ctl_stop_requested(&ctl) == 1);

    /* The plain query is unchanged: it re-asks the callback. */
    ASSERT_TRUE(run_ctl_should_stop(&ctl, 0.0, 0u) == 0);

    /* A new run re-arms the block. */
    osh_run_control_start(&ctl, 0.0);
    ASSERT_TRUE(run_ctl_stop_requested(&ctl) == 0);
    ASSERT_TRUE(run_ctl_poll_stop(&ctl, 0.0, 0u) == 0);
}

static void test_poll_stop_latches_wall_budget(void) {
    struct osh_run_control ctl;

    osh_run_control_init(&ctl);
    ctl.wall_budget_s = 10.0;

    ASSERT_TRUE(run_ctl_poll_stop(&ctl, 9.0, 0u) == 0);
    ASSERT_TRUE(run_ctl_poll_stop(&ctl, 10.0, 0u) == 1);
    /* Latched: an earlier elapsed time no longer matters. */
    ASSERT_TRUE(run_ctl_poll_stop(&ctl, 0.0, 0u) == 1);
}

static void test_poll_stop_null_and_query_only(void) {
    struct osh_run_control ctl;

    ASSERT_TRUE(run_ctl_poll_stop(NULL, 1.0e9, 0u) == 0);
    ASSERT_TRUE(run_ctl_stop_requested(NULL) == 0);

    /* The query never polls: an always-stop callback is not consulted. */
    osh_run_control_init(&ctl);
    ctl.should_stop = cb_always_stop;
    ASSERT_TRUE(run_ctl_stop_requested(&ctl) == 0);
    ASSERT_TRUE(run_ctl_poll_stop(&ctl, 0.0, 0u) == 1);
    ASSERT_TRUE(run_ctl_stop_requested(&ctl) == 1);
}

/* ---- start: records the monotonic baseline ------------------------------- */

static void test_start_records_baseline(void) {
    struct osh_run_control ctl;
    osh_run_control_init(&ctl);
    osh_run_control_start(&ctl, 1234.5);

    ASSERT_TRUE(ctl.t_start == 1234.5);
    /* Dump bookkeeping is run-relative (elapsed seconds), so it baselines at 0,
     * not the absolute start instant: the first time cadence fires once
     * dump_every_s has *elapsed*. */
    ASSERT_TRUE(ctl.last_dump_s == 0.0);
    ASSERT_TRUE(ctl.last_dump_primaries == 0u);
}

/* ---- run_ctl_should_dump: cadences, on-demand, bookkeeping ---------------- */

static void test_dump_null_and_disabled(void) {
    struct osh_run_control ctl;
    osh_run_control_init(&ctl);

    /* NULL control and an all-off control both never dump. */
    ASSERT_TRUE(run_ctl_should_dump(NULL, 1.0e9, 1000000u) == 0);
    ASSERT_TRUE(run_ctl_should_dump(&ctl, 1.0e9, 1000000u) == 0);
    ASSERT_TRUE(run_ctl_has_scheduled_dump(&ctl) == 0);
    ASSERT_TRUE(run_ctl_has_scheduled_dump(NULL) == 0);
}

static void test_dump_count_cadence(void) {
    struct osh_run_control ctl;
    osh_run_control_init(&ctl);
    osh_run_control_start(&ctl, 0.0);
    ctl.dump_every_primaries = 100u;

    ASSERT_TRUE(run_ctl_has_scheduled_dump(&ctl) == 1);

    /* Below the first cadence: no dump. */
    ASSERT_TRUE(run_ctl_should_dump(&ctl, 0.0, 50u) == 0);
    /* Reaching the cadence fires and rebases the counter to 100. */
    ASSERT_TRUE(run_ctl_should_dump(&ctl, 0.0, 100u) == 1);
    /* Next window: nothing until 100 more have completed. */
    ASSERT_TRUE(run_ctl_should_dump(&ctl, 0.0, 150u) == 0);
    ASSERT_TRUE(run_ctl_should_dump(&ctl, 0.0, 200u) == 1);
    /* An overshoot past a boundary still fires exactly once and rebases to the
     * observed count (self-correcting), not to last + cadence. */
    ASSERT_TRUE(run_ctl_should_dump(&ctl, 0.0, 450u) == 1);
    ASSERT_TRUE(ctl.last_dump_primaries == 450u);
    ASSERT_TRUE(run_ctl_should_dump(&ctl, 0.0, 500u) == 0);
}

static void test_dump_time_cadence(void) {
    struct osh_run_control ctl;
    osh_run_control_init(&ctl);
    osh_run_control_start(&ctl, 0.0);
    ctl.dump_every_s = 10.0;

    ASSERT_TRUE(run_ctl_has_scheduled_dump(&ctl) == 1);

    ASSERT_TRUE(run_ctl_should_dump(&ctl, 9.9, 0u) == 0);
    ASSERT_TRUE(run_ctl_should_dump(&ctl, 10.0, 0u) == 1); /* rebases last_dump_s to 10 */
    ASSERT_TRUE(run_ctl_should_dump(&ctl, 15.0, 0u) == 0);
    ASSERT_TRUE(run_ctl_should_dump(&ctl, 20.0, 0u) == 1);
    ASSERT_TRUE(ctl.last_dump_s == 20.0);
}

static void test_dump_on_demand_edge(void) {
    struct osh_run_control ctl;
    int flag = 0;

    osh_run_control_init(&ctl);
    osh_run_control_start(&ctl, 0.0);
    ctl.should_dump = cb_dump_edge;
    ctl.should_dump_user = &flag;

    /* On-demand alone is not a *scheduled* dump (no cadence). */
    ASSERT_TRUE(run_ctl_has_scheduled_dump(&ctl) == 0);

    /* No request: no dump. */
    ASSERT_TRUE(run_ctl_should_dump(&ctl, 1.0, 1u) == 0);
    /* One request → exactly one dump; the edge callback self-clears. */
    flag = 1;
    ASSERT_TRUE(run_ctl_should_dump(&ctl, 1.0, 1u) == 1);
    ASSERT_TRUE(run_ctl_should_dump(&ctl, 1.0, 1u) == 0);
}

static void test_dump_triggers_combine_or(void) {
    struct osh_run_control ctl;
    int flag = 0;

    osh_run_control_init(&ctl);
    osh_run_control_start(&ctl, 0.0);
    ctl.dump_every_s = 100.0;
    ctl.dump_every_primaries = 1000u;
    ctl.should_dump = cb_dump_edge;
    ctl.should_dump_user = &flag;

    /* None of the three met. */
    ASSERT_TRUE(run_ctl_should_dump(&ctl, 1.0, 10u) == 0);
    /* On-demand alone fires even though neither cadence is due. */
    flag = 1;
    ASSERT_TRUE(run_ctl_should_dump(&ctl, 1.0, 10u) == 1);
    /* Count cadence alone. */
    ASSERT_TRUE(run_ctl_should_dump(&ctl, 1.0, 1010u) == 1);
    /* Time cadence alone (elapsed rebased above to ~1s; +100 crosses it). */
    ASSERT_TRUE(run_ctl_should_dump(&ctl, 101.0, 1010u) == 1);
}

/* ---- NULL-safe lifecycle calls ------------------------------------------- */

static void test_null_lifecycle_calls_are_noops(void) {
    /* Must not crash. */
    osh_run_control_init(NULL);
    osh_run_control_start(NULL, 1.0);
}

int main(void) {
    test_null_control_never_stops();
    test_init_disables_everything();
    test_wall_budget_boundary();
    test_zero_budget_is_unlimited();
    test_should_stop_callback();
    test_budget_and_callback_combine_or();
    test_callback_without_user();
    test_poll_stop_latches_one_shot_callback();
    test_poll_stop_latches_wall_budget();
    test_poll_stop_null_and_query_only();
    test_start_records_baseline();
    test_dump_null_and_disabled();
    test_dump_count_cadence();
    test_dump_time_cadence();
    test_dump_on_demand_edge();
    test_dump_triggers_combine_or();
    test_null_lifecycle_calls_are_noops();
    return 0;
}
