"""Validate the *compiled C* straggling samplers against the exact distributions.

Builds src/physics/atomic/osh_physics_strag*.c into a temporary shared library,
calls it through ctypes, and measures what transport actually runs (no Python
re-implementation of the evaluator).  Ground truth:

- Vavilov: `vavilov_exact` (saddle-point Laplace inversion; cross-checked
  against the independent Fourier quadrature in its self-test);
- Landau: the DENLAN Landau distribution (scipy.stats.landau, affine-mapped as
  in emit_landau.py).

Metrics, over κ ∈ [1.05e-3, 9.5], β² ∈ [0.06, 0.97] (off the fit nodes) and u ∈ (0, 1):

- du      max |F_exact(λ_eff(u)) − u|: the CDF error, the headline metric.
          λ_eff is what transport samples (centred fluctuation + λ̄), so the
          centring offset counts; F is evaluated directly at it, so a u clamp
          shows up as |u − u_clamp| and is not hidden;
- dlam    |λ_eff(u) − λ_exact(u)| (max over u in [1e-3, 0.995] and rms; all κ
          and κ ≥ 2e-3, where the Vavilov fit is used alone), plus the raw
          evaluator's |λ_C − λ_exact| at the fit nodes;
- mono    λ_C non-decreasing on a dense u grid;
- jump    continuity of λ_C in κ at every κ-band edge, of the STRAGG 2
          dispatcher at both ends of the Landau/Vavilov blend, and of λ_C in u
          at every u-band edge; the du step at the Gaussian switch κ = 10;
- mean    |⟨λ⟩_sampler − λ̄| (Vavilov branch; Landau branch reported separately);
- gate    du and dlam of the truncated Landau, the Vavilov fit and the
          dispatcher near the Landau/Vavilov switch.

`--bench REV` adds a pinned-core speed comparison of
osh_physics_strag_vavilov_dlambda_log against git revision REV.

Usage:
    python3 tools/vavilov_fit/validate.py [--json out.json] [--bench main] [--quick]
"""

import argparse
import ctypes
import json
import os
import subprocess
import sys
import tempfile
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
SRC = ["osh_physics_strag.c", "osh_physics_strag_vavilov.c", "osh_physics_strag_landau.c"]
EULER = 0.5772156649015329


# ---- C library --------------------------------------------------------------


def build_lib(src_root, outdir, name="libstrag.so"):
    """Compile the straggling samplers under src_root into a shared library."""
    path = os.path.join(outdir, name)
    srcs = [os.path.join(src_root, "src", "physics", "atomic", f) for f in SRC]
    cmd = [
        "cc",
        "-O2",
        "-std=c11",
        "-shared",
        "-fPIC",
        "-I",
        os.path.join(src_root, "src"),
        "-I",
        os.path.join(src_root, "include"),
        *srcs,
        "-lm",
        "-o",
        path,
    ]
    subprocess.run(cmd, check=True)
    return path


class Strag:
    """ctypes view of the C straggling API."""

    def __init__(self, path):
        lib = ctypes.CDLL(path)
        d = ctypes.c_double
        for name, argt in (
            ("osh_physics_strag_vavilov_lambda_log", [d, d, d]),
            ("osh_physics_strag_vavilov_dlambda_log", [d, d, d]),
            ("osh_physics_strag_vavilov_lambda_mean_log", [d, d]),
            ("osh_physics_strag_landau_lambda", [d]),
            ("osh_physics_strag_landau_dlambda_trunc", [d, d]),
            ("osh_physics_strag_landau_cut_log_s", [d]),
            ("osh_physics_strag_dlambda_log", [d, d, d]),
            ("osh_physics_strag_lambda_bar_log", [d, d]),
        ):
            fn = getattr(lib, name)
            fn.restype = d
            fn.argtypes = argt
            setattr(self, name.replace("osh_physics_strag_", ""), fn)

    def lam(self, kappa, beta2, u):
        """Raw Vavilov evaluator λ(u)."""
        return np.array([self.vavilov_lambda_log(np.log(kappa), beta2, x) for x in np.atleast_1d(u)])

    def lam_eff(self, kappa, beta2, u):
        """λ as transport samples it: ΔE = ξ·(λ − ⟨λ⟩) ≡ ξ·(λ_eff − λ̄), so
        λ_eff = dispatcher fluctuation + λ̄.  Includes the centring offset."""
        lk = np.log(kappa)
        lb = self.lambda_bar_log(lk, beta2)
        return np.array([self.dlambda_log(lk, beta2, x) + lb for x in np.atleast_1d(u)])


# ---- exact references ---------------------------------------------------------


def _exact_F(args):
    from vavilov_exact import cdf_sf

    lam, kappa, beta2 = args
    F, Q = cdf_sf(lam, kappa, beta2)
    return F, Q


def du_metric(pool, kappa, beta2, u, lam_c):
    """|F_exact(λ_C(u)) − u|, using whichever of F and 1 − F is small."""
    res = pool.map(_exact_F, [(float(lc), kappa, beta2) for lc in lam_c], chunksize=4)
    out = []
    for (F, Q), ui in zip(res, u):
        out.append(abs(F - ui) if ui < 0.5 else abs((1.0 - ui) - Q))
    return np.array(out)


# ---- checks -------------------------------------------------------------------

U_DU = np.unique(
    np.concatenate([
        np.geomspace(1e-6, 1e-3, 4),
        np.geomspace(1e-3, 0.05, 6),
        np.linspace(0.06, 0.94, 12),
        1.0 - np.geomspace(1e-3, 0.05, 6)[::-1],
        1.0 - np.geomspace(1e-6, 1e-3, 4)[::-1],
    ])
)
KAPPA_V = np.geomspace(0.00105, 9.5, 11)  # off the cache κ nodes
KAPPA_LANDAU, KAPPA_BLEND = 1e-3, 2e-3  # STRAGG 2 dispatcher (osh_physics_strag.h)


def blend_weight(kappa):
    """Weight of the Vavilov fit in the STRAGG 2 dispatcher at κ."""
    return float(np.clip(np.log(kappa / KAPPA_LANDAU) / np.log(KAPPA_BLEND / KAPPA_LANDAU), 0.0, 1.0))


BETA2_V = np.array([0.06, 0.33, 0.62, 0.97])  # off the cache β² nodes
U_DL = np.unique(np.concatenate([np.geomspace(1e-3, 0.05, 6), np.linspace(0.08, 0.92, 15), 1.0 - np.geomspace(5e-3, 0.05, 5)]))


def _ppf_cell(args):
    from vavilov_exact import ppf

    ka, be = args
    return ppf(U_DL, ka, be)


def offnode_reference(pool):
    """Exact λ(u) at the off-node validation cells (KAPPA_V × BETA2_V × U_DL),
    computed once and cached in val_cache.npz (git-ignored)."""
    path = os.path.join(HERE, "val_cache.npz")
    if os.path.exists(path):
        c = np.load(path)
        if np.array_equal(c["kappa"], KAPPA_V) and np.array_equal(c["beta2"], BETA2_V) and np.array_equal(c["u"], U_DL):
            return c["lam"]
    tasks = [(float(ka), float(be)) for ka in KAPPA_V for be in BETA2_V]
    lam = np.array(pool.map(_ppf_cell, tasks, chunksize=1)).reshape(KAPPA_V.size, BETA2_V.size, U_DL.size)
    np.savez_compressed(path, kappa=KAPPA_V, beta2=BETA2_V, u=U_DL, lam=lam)
    return lam


def vavilov_accuracy(S, pool, cache, quick=False):
    """du over U_DU (all of (0,1)) and dlam against the cached reference rows."""
    kap = KAPPA_V[::2] if quick else KAPPA_V
    bet = BETA2_V[::2] if quick else BETA2_V
    worst_du, worst_at, rows = 0.0, None, []
    for ka in kap:
        for be in bet:
            lam_c = S.lam_eff(ka, be, U_DU)
            du = du_metric(pool, float(ka), float(be), U_DU, lam_c)
            i = int(np.argmax(du))
            rows.append({
                "kappa": float(ka),
                "beta2": float(be),
                "du_max": float(du[i]),
                "u_at": float(U_DU[i]),
                "du_body": float(du[(U_DU >= 1e-3) & (U_DU <= 0.995)].max()),
            })
            if du[i] > worst_du:
                worst_du, worst_at = float(du[i]), (float(ka), float(be), float(U_DU[i]))
    # dlam off the fit nodes (the acceptance metric) ...
    ref = offnode_reference(pool)
    doff, dvav = [], []
    for i, ka in enumerate(KAPPA_V):
        for j, be in enumerate(BETA2_V):
            doff.append(S.lam_eff(ka, be, U_DL) - ref[i, j])
            if ka >= KAPPA_BLEND:
                dvav.append(doff[-1])
    doff = np.abs(np.concatenate(doff))
    dvav = np.abs(np.concatenate(dvav))
    # ... and on the cache grid (fit nodes).
    K, B, U, L = cache["kappa"], cache["beta2"], cache["u"], cache["lam"]
    sel = (U >= 1e-3) & (U <= 0.995)
    d, draw = [], []
    for i, ka in enumerate(K):
        for j, be in enumerate(B):
            d.append(np.abs(S.lam_eff(ka, be, U[sel]) - L[i, j, sel]))
            draw.append(np.abs(S.lam(ka, be, U[sel]) - L[i, j, sel]))
    d, draw = np.concatenate(d), np.concatenate(draw)
    return {
        "du_max": worst_du,
        "du_max_at": worst_at,
        "du_body_max": max(r["du_body"] for r in rows),
        "du_max_vavilov_only": max(r["du_max"] for r in rows if r["kappa"] >= KAPPA_BLEND),
        "dlam_off_max": float(doff.max()),
        "dlam_off_rms": float(np.sqrt(np.mean(doff * doff))),
        "dlam_off_max_vavilov_only": float(dvav.max()),
        "dlam_off_rms_vavilov_only": float(np.sqrt(np.mean(dvav * dvav))),
        "dlam_max": float(d.max()),
        "dlam_rms": float(np.sqrt(np.mean(d * d))),
        "dlam_raw_max": float(draw.max()),
        "dlam_raw_rms": float(np.sqrt(np.mean(draw * draw))),
        "cells": rows,
    }


def monotone(S, quick=False):
    """Count decreasing steps of λ_C(u) on a dense u grid."""
    u = np.unique(
        np.concatenate([
            np.geomspace(1e-9, 1e-3, 400),
            np.linspace(1e-3, 0.999, 4000 if not quick else 800),
            1.0 - np.geomspace(1e-9, 1e-3, 400)[::-1],
        ])
    )
    worst, bad = 0.0, 0
    for ka in KAPPA_V:
        for be in BETA2_V:
            dl = np.diff(S.lam(ka, be, u))
            bad += int(np.sum(dl < -1e-12))
            worst = min(worst, float(dl.min()))
    return {"decreasing_steps": bad, "worst_step": worst}


def continuity(S, cdefs):
    """Jumps of λ_C across κ-band edges (raw and centred), at the STRAGG 2
    Landau/Vavilov switch, and across u-band edges."""
    u = np.linspace(0.0005, 0.9995, 400)
    b2s = (0.01, 0.06, 0.5, 0.99, 0.999)
    kj = 0.0
    for le in cdefs["khlog"][:-1]:
        for be in b2s:
            for x in u:
                a = S.vavilov_lambda_log(le + np.log1p(1e-9), be, x)
                b = S.vavilov_lambda_log(le + np.log1p(-1e-9), be, x)
                c = S.vavilov_dlambda_log(le + np.log1p(1e-9), be, x)
                e = S.vavilov_dlambda_log(le + np.log1p(-1e-9), be, x)
                kj = max(kj, abs(a - b), abs(c - e))
    # STRAGG 2 dispatcher at the two ends of the Landau/Vavilov blend: centred
    # fluctuation on both sides (the blend makes it continuous by construction).
    sw, sw_body = 0.0, 0.0
    for lk in (np.log(KAPPA_LANDAU), np.log(KAPPA_BLEND)):
        for be in b2s:
            for x in u:
                j = abs(S.dlambda_log(lk + 1e-9, be, x) - S.dlambda_log(lk - 1e-9, be, x))
                sw = max(sw, j)
                if 0.05 <= x <= 0.95:
                    sw_body = max(sw_body, j)
    # The Gaussian switch at κ = 10 is a model change, not a fit seam: report
    # the CDF distance between the Vavilov fit and N(λ̄, (1 − β²/2)/κ) there.
    from scipy.stats import norm

    gs = 0.0
    lk = np.log(10.0)
    for be in b2s:
        lb = S.lambda_bar_log(lk, be)
        sd = np.sqrt((1.0 - 0.5 * be) / 10.0)
        lam = np.array([S.dlambda_log(lk - 1e-9, be, x) for x in u]) + lb
        gs = max(gs, float(np.max(np.abs(norm.cdf((lam - lb) / sd) - u))))
    uj = 0.0
    for uh in cdefs["uhi"][:-1]:
        for ka in KAPPA_V:
            for be in b2s:
                uj = max(
                    uj,
                    abs(
                        S.vavilov_lambda_log(np.log(ka), be, uh * (1 + 1e-12))
                        - S.vavilov_lambda_log(np.log(ka), be, uh * (1 - 1e-12))
                    ),
                )
    return {
        "kappa_band_jump": kj,
        "switch_blend_jump": sw,
        "switch_blend_jump_body": sw_body,
        "gauss_switch_du": gs,
        "u_band_jump": uj,
    }


def means(S):
    """w·(⟨λ⟩_sampler − λ̄) over the Vavilov range (w the dispatcher's Vavilov
    weight: the truncated Landau that takes the rest has mean λ̄ exactly), the
    unweighted gap, and the Landau branch mean."""
    worst, at, raw = 0.0, None, 0.0
    for lk in np.linspace(np.log(KAPPA_LANDAU), np.log(9.99), 400):
        for be in np.linspace(0.05, 0.99, 8):
            gap = S.vavilov_lambda_mean_log(lk, be) - S.lambda_bar_log(lk, be)
            raw = max(raw, abs(gap))
            dv = blend_weight(np.exp(lk)) * gap
            if abs(dv) > worst:
                worst, at = abs(dv), (float(np.exp(lk)), float(be), float(dv))
    # STRAGG 2 below κ = 0.01: the dispatcher's mean fluctuation must vanish.  In
    # x = −ln(1 − u) the integrand is bounded (λ ≤ ~1/s_cut) and decays as e^{−x}.
    from scipy.integrate import quad

    lworst, lat = 0.0, None
    for ka in (1e-8, 1e-5, 1e-3, 5e-3, 0.0099):
        for be in (0.05, 0.5, 0.99):
            lk = np.log(ka)
            xcut = -S.landau_cut_log_s(S.lambda_bar_log(lk, be))
            f = lambda x, lk=lk, be=be: S.dlambda_log(lk, be, -np.expm1(-x)) * np.exp(-x)  # noqa: E731
            pts = [0.0, 0.357, 1.609, 5.3, 9.21, xcut, 60.0]
            pts = sorted(set(p for p in pts if p <= 60.0))
            m = sum(quad(f, a, b, limit=400, epsabs=1e-12, epsrel=1e-11)[0] for a, b in zip(pts[:-1], pts[1:]))
            if abs(m) > lworst:
                lworst, lat = abs(m), (ka, be, m)
    return {
        "vavilov_mean_minus_lambda_bar_max": worst,
        "at": at,
        "vavilov_mean_gap_unweighted_max": raw,
        "landau_branch_mean_max": lworst,
        "landau_at": lat,
    }


def _gate_row(pool, ka, be, U, lam_c, lam_ref, sampler):
    sel = (U >= 1e-3) & (U <= 0.995)
    dl = np.abs(lam_c[sel] - lam_ref[sel])
    du = du_metric(pool, float(ka), float(be), U, lam_c)
    body = (U >= 0.05) & (U <= 0.95)
    return {
        "sampler": sampler,
        "kappa": float(ka),
        "beta2": float(be),
        "dlam_max": float(dl.max()),
        "dlam_rms": float(np.sqrt(np.mean(dl * dl))),
        "du_max": float(du.max()),
        "du_body": float(du[body].max()),
    }


def landau_gate(S, pool, cache):
    """The STRAGG 2 Landau branch against the exact Vavilov, to place the switch.

    - below κ = 0.01 (gate κ): the dispatcher as transport runs it;
    - at cache κ nodes through the blend band and up to 0.01: the truncated
      Landau next to the Vavilov fit, both as λ_eff, against the exact rows."""
    if "gate_kappa" not in cache:
        return None
    out = []
    U, B = cache["u"], cache["beta2"]
    for i, ka in enumerate(cache["gate_kappa"]):
        for jj in range(0, B.size, 3):
            be = B[jj]
            out.append(_gate_row(pool, ka, be, U, S.lam_eff(ka, be, U), cache["gate_lam"][i, jj], "dispatch"))
    K = cache["kappa"]
    for i in sorted({int(np.argmin(np.abs(np.log(K / k)))) for k in (1e-3, 1.5e-3, 2e-3, 4.6e-3, 0.01)}):
        ka = K[i]
        lk = np.log(ka)
        for jj in range(0, B.size, 3):
            be = B[jj]
            lb = S.lambda_bar_log(lk, be)
            lam_l = np.array([S.landau_dlambda_trunc(lb, x) for x in U]) + lb
            out.append(_gate_row(pool, ka, be, U, lam_l, cache["lam"][i, jj], "landau"))
            out.append(_gate_row(pool, ka, be, U, S.lam_eff(ka, be, U), cache["lam"][i, jj], "vavilov"))
    return out


def header_defs(root):
    """Band edges from the generated Vavilov header (for the continuity scan)."""
    import re

    s = open(os.path.join(root, "src", "physics", "atomic", "osh_physics_strag_vavilov_coeffs.h")).read()

    def arr(n):
        m = re.search(r"%s\[\d*\] = \{(.*?)\};" % n, s, re.S)
        return [float(x) for x in m.group(1).replace("\n", " ").split(",") if x.strip()]

    return {"khlog": arr("osh_vav_khlog"), "uhi": arr("osh_vav_uhi")}


# ---- speed --------------------------------------------------------------------

BENCH_C = r"""
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
double osh_physics_strag_vavilov_dlambda_log(double, double, double);
#define N 4096
int main(void) {
    static double lk[N], b2[N], u[N];
    double acc = 0.0, best = 1e30, dt;
    struct timespec t0, t1;
    int i, rep, r;
    srand(12345);
    for (i = 0; i < N; ++i) {
        lk[i] = log(0.01) + (log(10.0) - log(0.01)) * rand() / (double) RAND_MAX;
        b2[i] = 0.05 + 0.94 * rand() / (double) RAND_MAX;
        u[i] = (rand() + 0.5) / ((double) RAND_MAX + 1.0);
    }
    for (rep = 0; rep < 21; ++rep) {
        clock_gettime(CLOCK_MONOTONIC, &t0);
        for (r = 0; r < 300; ++r)
            for (i = 0; i < N; ++i) acc += osh_physics_strag_vavilov_dlambda_log(lk[i], b2[i], u[i]);
        clock_gettime(CLOCK_MONOTONIC, &t1);
        dt = ((t1.tv_sec - t0.tv_sec) * 1e9 + (t1.tv_nsec - t0.tv_nsec)) / (300.0 * N);
        if (dt < best) best = dt;
    }
    printf("%.3f %.6e\n", best, acc);
    return 0;
}
"""


def bench(rev, cpu=2):
    """Best-of-21 ns/call for the working tree and for git revision `rev`,
    interleaved three times on one pinned core."""
    res = {"head": [], rev: []}
    with tempfile.TemporaryDirectory() as td:
        open(os.path.join(td, "b.c"), "w").write(BENCH_C)
        trees = {"head": ROOT, rev: os.path.join(td, "base")}
        subprocess.run(["git", "-C", ROOT, "worktree", "add", "--detach", "-q", trees[rev], rev], check=True)
        try:
            exe = {}
            for k, t in trees.items():
                srcs = [os.path.join(t, "src", "physics", "atomic", "osh_physics_strag_vavilov.c")]
                exe[k] = os.path.join(td, f"bench_{k.replace('/', '_')}")
                subprocess.run(
                    [
                        "cc",
                        "-O3",
                        "-std=gnu11",
                        "-I",
                        os.path.join(t, "src"),
                        "-I",
                        os.path.join(t, "include"),
                        os.path.join(td, "b.c"),
                        *srcs,
                        "-lm",
                        "-o",
                        exe[k],
                    ],
                    check=True,
                )
            for _ in range(3):
                for k in trees:
                    out = subprocess.run(["taskset", "-c", str(cpu), exe[k]], check=True, capture_output=True, text=True)
                    res[k].append(float(out.stdout.split()[0]))
        finally:
            subprocess.run(["git", "-C", ROOT, "worktree", "remove", "--force", trees[rev]], check=False)
    h, b = min(res["head"]), min(res[rev])
    return {"ns_head": h, f"ns_{rev}": b, "ratio": h / b}


# ---- main ---------------------------------------------------------------------


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--json", help="write the summary here")
    ap.add_argument("--bench", metavar="REV", help="speed comparison against git revision REV")
    ap.add_argument("--quick", action="store_true", help="coarser grids")
    args = ap.parse_args()

    sys.path.insert(0, HERE)
    cache = dict(np.load(os.path.join(HERE, "ref_cache.npz")))
    summary = {}
    with tempfile.TemporaryDirectory() as td, Pool(os.cpu_count()) as pool:
        S = Strag(build_lib(ROOT, td))
        summary["vavilov"] = vavilov_accuracy(S, pool, cache, args.quick)
        summary["monotone"] = monotone(S, args.quick)
        summary["continuity"] = continuity(S, header_defs(ROOT))
        summary["mean"] = means(S)
        summary["landau_gate"] = landau_gate(S, pool, cache)
    if args.bench:
        summary["speed"] = bench(args.bench)

    v, c, m = summary["vavilov"], summary["continuity"], summary["mean"]
    print(
        f"Vavilov  du max {v['du_max']:.2e} at (kappa, beta2, u) = {v['du_max_at']};"
        f" du for u in [1e-3, 0.995]: {v['du_body_max']:.2e}; du for kappa >= 2e-3 (no blend): {v['du_max_vavilov_only']:.2e}"
    )
    print(
        f"         dlam off-node (u in [1e-3, 0.995]) max {v['dlam_off_max']:.3e}, rms {v['dlam_off_rms']:.2e}"
        f" (kappa >= 2e-3: max {v['dlam_off_max_vavilov_only']:.3e}, rms {v['dlam_off_rms_vavilov_only']:.2e});"
        f" at fit nodes max {v['dlam_max']:.3e}, rms {v['dlam_rms']:.2e};"
        f" raw evaluator max {v['dlam_raw_max']:.3e}, rms {v['dlam_raw_rms']:.2e}"
    )
    print(
        f"monotone decreasing steps {summary['monotone']['decreasing_steps']} (worst {summary['monotone']['worst_step']:.1e})"
    )
    print(
        f"jumps    kappa-band {c['kappa_band_jump']:.1e}, u-band {c['u_band_jump']:.1e},"
        f" STRAGG 2 blend ends: {c['switch_blend_jump']:.2e} (u in [0.05, 0.95]: {c['switch_blend_jump_body']:.2e});"
        f" Gaussian switch at kappa=10: du {c['gauss_switch_du']:.2e}"
    )
    print(
        f"mean     max w*|<lam>_vav - lambda_bar| {m['vavilov_mean_minus_lambda_bar_max']:.2e} at {m['at']}"
        f" (unweighted {m['vavilov_mean_gap_unweighted_max']:.2e});"
        f" Landau branch max |<dlam>| {m['landau_branch_mean_max']:.1e} at {m['landau_at']}"
    )
    if summary["landau_gate"]:
        for g in summary["landau_gate"]:
            print(
                f"gate     {g['sampler']:8s} kappa={g['kappa']:.4g} beta2={g['beta2']:.2f}:"
                f" dlam max {g['dlam_max']:.3f} rms {g['dlam_rms']:.3f},"
                f" du max {g['du_max']:.1e} (body {g['du_body']:.1e})"
            )
    if args.bench:
        s = summary["speed"]
        print(f"speed    {s['ns_head']:.1f} ns vs {s[f'ns_{args.bench}']:.1f} ns ({args.bench}): ratio {s['ratio']:.3f}")
    if args.json:
        with open(args.json, "w") as fh:
            json.dump(summary, fh, indent=1)


if __name__ == "__main__":
    main()
