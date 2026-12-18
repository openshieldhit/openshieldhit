#include "scoring/runtime/osh_scoring_filter_runtime.h"

#include <math.h>

#include "common/osh_const.h"
#include "scoring/runtime/osh_scoring_output_runtime.h"

static int filter_compare_int(unsigned int lhs, enum osh_scoring_filter_op op, unsigned int rhs);
static int filter_compare_double(double lhs, enum osh_scoring_filter_op op, double rhs);
static int filter_rule_passes(struct osh_scoring_filter_runtime_rule const *rule,
                              struct particle const *part,
                              struct step const *st,
                              double energy_mev);

int osh_scoring_page_passes_filters(struct osh_scoring_page_runtime const *page,
                                    struct particle const *part,
                                    struct step const *st) {
    return osh_scoring_page_passes_filters_at(page, part, st, st->p[3]);
}

int osh_scoring_page_passes_filters_at(struct osh_scoring_page_runtime const *page,
                                       struct particle const *part,
                                       struct step const *st,
                                       double energy_mev) {
    size_t i;

    for (i = 0; i < page->nflat_rules; ++i) {
        if (!filter_rule_passes(&page->flat_rules[i], part, st, energy_mev)) {
            return 0;
        }
    }
    return 1;
}

static int filter_compare_int(unsigned int lhs, enum osh_scoring_filter_op op, unsigned int rhs) {
    switch (op) {
    case OSH_SCORING_FILTER_OP_LT:
        return lhs < rhs;
    case OSH_SCORING_FILTER_OP_LE:
        return lhs <= rhs;
    case OSH_SCORING_FILTER_OP_GT:
        return lhs > rhs;
    case OSH_SCORING_FILTER_OP_GE:
        return lhs >= rhs;
    case OSH_SCORING_FILTER_OP_EQ:
        return lhs == rhs;
    case OSH_SCORING_FILTER_OP_NE:
        return lhs != rhs;
    default:
        return 0;
    }
}

static int filter_compare_double(double lhs, enum osh_scoring_filter_op op, double rhs) {
    double eps = 1.0e-10;

    switch (op) {
    case OSH_SCORING_FILTER_OP_LT:
        return lhs < rhs;
    case OSH_SCORING_FILTER_OP_LE:
        return lhs <= rhs;
    case OSH_SCORING_FILTER_OP_GT:
        return lhs > rhs;
    case OSH_SCORING_FILTER_OP_GE:
        return lhs >= rhs;
    case OSH_SCORING_FILTER_OP_EQ:
        return fabs(lhs - rhs) < eps;
    case OSH_SCORING_FILTER_OP_NE:
        return fabs(lhs - rhs) >= eps;
    default:
        return 0;
    }
}

/**
 * @brief Evaluate one compiled filter rule against the current particle step.
 *
 * @details
 * Species properties (Z, A, mass, PDG code) are read from @p part.
 * Per-history properties (energy, generation, primary index) are read from
 * @p st, which is filled by the transport engine for each scored step.
 *
 * @param[in] rule  Compiled filter rule.
 * @param[in] part  Species descriptor for the particle taking the step.
 * @param[in] st    Transport step carrying per-history context.
 *
 * @returns 1 if the rule passes, 0 otherwise.
 */
static int filter_rule_passes(struct osh_scoring_filter_runtime_rule const *rule,
                              struct particle const *part,
                              struct step const *st,
                              double energy_mev) {
    double mass_amu;

    switch (rule->field) {
    case OSH_SCORING_FILTER_FIELD_ID:
        return filter_compare_int((unsigned int) part->pdg, rule->op, (unsigned int) rule->value);
    case OSH_SCORING_FILTER_FIELD_Z:
        return filter_compare_int((unsigned int) part->z, rule->op, (unsigned int) rule->value);
    case OSH_SCORING_FILTER_FIELD_A:
        return filter_compare_int((unsigned int) part->a, rule->op, (unsigned int) rule->value);
    case OSH_SCORING_FILTER_FIELD_AMASS:
        return filter_compare_double(part->mass, rule->op, rule->value);
    case OSH_SCORING_FILTER_FIELD_AMU:
        mass_amu = part->mass / OSH_AMU;
        return filter_compare_double(mass_amu, rule->op, rule->value);
    case OSH_SCORING_FILTER_FIELD_E:
        return filter_compare_double(energy_mev, rule->op, rule->value);
    case OSH_SCORING_FILTER_FIELD_ENUC:
        if (part->a != 0u) {
            return filter_compare_double(energy_mev / (double) part->a, rule->op, rule->value);
        }
        return filter_compare_double(energy_mev, rule->op, rule->value);
    case OSH_SCORING_FILTER_FIELD_EAMU:
        mass_amu = part->mass / OSH_AMU;
        if (mass_amu > 0.0) {
            return filter_compare_double(energy_mev / mass_amu, rule->op, rule->value);
        }
        return filter_compare_double(energy_mev, rule->op, rule->value);
    case OSH_SCORING_FILTER_FIELD_GEN:
        return filter_compare_int((unsigned int) st->gen, rule->op, (unsigned int) rule->value);
    case OSH_SCORING_FILTER_FIELD_NPRIM:
        /* prim_idx is uint64_t; compare in double space against the (double)
         * rule value rather than truncating to unsigned int.  This is exact
         * for primary indices and thresholds up to 2^53 — far beyond any real
         * run — and never wraps at UINT_MAX the way a 32-bit cast would. */
        return filter_compare_double((double) st->prim_idx, rule->op, rule->value);
    default:
        return 0;
    }
}
