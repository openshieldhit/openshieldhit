#include "physics/atomic/osh_physics_strag_landau.h"

#include <math.h>
#include <stddef.h>

#include "physics/atomic/osh_physics_strag_landau_coeffs.h"

/* λ at the deviate u, given also s = 1 − u computed by the caller (so the upper
 * tail keeps its relative precision).  Band kinds match emit_landau.py:
 * 0 = ln(−ln u), 1 = −ln s, 2 = tail: λ = 1/s + poly(−ln s). */
static double _lan_lambda_us(double u, double s) {
    int ub;          /* selected band index (0..OSH_LAN_NB-1)          */
    int k;           /* polynomial power in the Horner loop             */
    double xn;       /* band variable mapped to ~[-1, 1]                */
    double lam;      /* result: universal Landau λ                      */
    double const *c; /* coefficient row for the selected band           */

    if (u < OSH_LAN_UMIN) {
        u = OSH_LAN_UMIN;
        s = 1.0 - OSH_LAN_UMIN;
    }
    if (s < OSH_LAN_SMIN) {
        s = OSH_LAN_SMIN;
    }

    for (ub = 0; ub < OSH_LAN_NB - 1; ++ub) {
        if (s >= osh_lan_slo[ub]) {
            break;
        }
    }
    if (osh_lan_kind[ub] == 0) {
        xn = log(-log(u));
    } else {
        xn = -log(s);
    }
    xn = (xn - osh_lan_xmid[ub]) / osh_lan_xhalf[ub];

    /* λ = Horner in xn over powers 0..deg (+ 1/s on the tail bands). */
    c = &osh_lan_coef[(size_t) ub * OSH_LAN_MAXP];
    lam = 0.0;
    for (k = osh_lan_deg[ub]; k >= 0; --k) {
        lam = lam * xn + c[k];
    }
    if (osh_lan_kind[ub] == 2) {
        lam += 1.0 / s;
    }
    return lam;
}

double osh_physics_strag_landau_lambda(double u) {
    return _lan_lambda_us(u, 1.0 - u);
}

double osh_physics_strag_landau_cut_log_s(double lambda_bar) {
    double step; /* uniform λ̄ grid spacing */
    double t;    /* position within the interval, in [0, 1] */
    double t2;
    double t3;
    double q; /* interpolated Q(λ̄) */
    int i;    /* interval index */

    if (lambda_bar < OSH_LAN_Q_LB_LO) {
        lambda_bar = OSH_LAN_Q_LB_LO;
    }
    if (lambda_bar > OSH_LAN_Q_LB_HI) {
        lambda_bar = OSH_LAN_Q_LB_HI;
    }
    step = (OSH_LAN_Q_LB_HI - OSH_LAN_Q_LB_LO) / (double) (OSH_LAN_QN - 1);
    t = (lambda_bar - OSH_LAN_Q_LB_LO) / step;
    i = (int) t;
    if (i > OSH_LAN_QN - 2) {
        i = OSH_LAN_QN - 2;
    }
    t -= (double) i;
    t2 = t * t;
    t3 = t2 * t;
    q = (2.0 * t3 - 3.0 * t2 + 1.0) * osh_lan_q[i] + (t3 - 2.0 * t2 + t) * step * osh_lan_dq[i]
        + (-2.0 * t3 + 3.0 * t2) * osh_lan_q[i + 1] + (t3 - t2) * step * osh_lan_dq[i + 1];
    return -(lambda_bar + q);
}

double osh_physics_strag_landau_dlambda_trunc(double lambda_bar, double u) {
    double s_cut; /* 1 − u_max: Landau mass above the cut */
    double lb;    /* λ̄ held to the tabulated range: the sampler's exact mean */

    lb = lambda_bar;
    if (lb < OSH_LAN_Q_LB_LO) {
        lb = OSH_LAN_Q_LB_LO;
    }
    if (lb > OSH_LAN_Q_LB_HI) {
        lb = OSH_LAN_Q_LB_HI;
    }
    s_cut = exp(osh_physics_strag_landau_cut_log_s(lb));
    /* u' = u·(1 − s_cut), s' = 1 − u' formed without cancellation. */
    return _lan_lambda_us(u * (1.0 - s_cut), (1.0 - u) + u * s_cut) - lb;
}
