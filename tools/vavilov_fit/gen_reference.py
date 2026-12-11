"""Precompute a dense exact-Vavilov inverse-CDF reference table and cache it to
ref_cache.npz, so the coefficient fit does not re-run the quadrature.
Offline; the cache is a build artifact (git-ignored), regenerable from the exact
distribution in vavilov_exact.py (saddle-point Laplace inversion, `ppf`).

Two grids:
- the fit grid, κ ∈ [1e-3, 10] × β² ∈ [0.05, 0.99] × u ∈ [1e-6, 1 − 1e-6]: the
  u range reaches both tails, past the one-collision edge λ ≈ 1/κ, so the
  sampler's behaviour as u → 0 and u → 1 is defined by the fit rather than by a
  clamp;
- the gate grid, κ ∈ {1e-3, 2e-3, 5e-3}: exact Vavilov below the Vavilov fit
  range, used to judge the truncated-Landau branch (`validate.py`).
"""

import os
from multiprocessing import Pool

import numpy as np
from vavilov_exact import ppf

HERE = os.path.dirname(__file__)
# 21 nodes per decade over [1e-3, 10] (85 nodes): contains the earlier 22- and
# 64-node grids over [0.01, 10], whose rows an existing cache supplies (`_table`).
# The Vavilov fit reaches down to κ = 1e-3: below κ ≈ 0.01 the exact
# distribution still differs from any Landau form by O(κ·e^{β²}) in u.
KAPPA = np.geomspace(1e-3, 10.0, 85)
KAPPA_GATE = np.array([1e-3, 2e-3, 5e-3])
BETA2 = np.linspace(0.05, 0.99, 7)
# u grid: dense where λ varies fast (both tails), out to 1e-6 from either end.
U = np.unique(
    np.concatenate([
        np.geomspace(1e-6, 1e-3, 7),
        np.geomspace(1e-3, 0.05, 10),
        np.linspace(0.05, 0.95, 31),
        1.0 - np.geomspace(5e-3, 0.05, 8)[::-1],  # 0.95 .. 0.995
        1.0 - np.geomspace(1e-6, 5e-3, 15)[::-1],  # 0.995 .. 1 - 1e-6
    ])
)


def _ppf_cell(args):
    """One (κ, β²) inverse-CDF row over U — the parallel work unit."""
    ka, be = args
    return ppf(U, ka, be)


def _table(kappas, pool, old_kappa=None, old_lam=None):
    """λ[κ, β², u]; rows for κ already in (old_kappa, old_lam) are reused."""
    out = np.full((len(kappas), BETA2.size, U.size), np.nan)
    todo = []
    for i, ka in enumerate(kappas):
        hit = np.flatnonzero(np.isclose(old_kappa, ka, rtol=1e-12, atol=0.0)) if old_kappa is not None else []
        if len(hit):
            out[i] = old_lam[hit[0]]
        else:
            todo.append(i)
    tasks = [(float(kappas[i]), float(be)) for i in todo for be in BETA2]
    if tasks:
        rows = np.array(pool.map(_ppf_cell, tasks, chunksize=1)).reshape(len(todo), BETA2.size, U.size)
        out[todo] = rows
    print(f"{len(kappas) - len(todo)} of {len(kappas)} κ rows reused, {len(todo)} computed")
    return out


def main():
    out = os.path.join(HERE, "ref_cache.npz")
    old = {}
    if os.path.exists(out):
        c = np.load(out)
        if "gate_lam" in c.files and np.array_equal(c["u"], U) and np.array_equal(c["beta2"], BETA2):
            old = {k: c[k] for k in c.files}
    with Pool(os.cpu_count()) as pool:
        lam_gate = _table(KAPPA_GATE, pool, old.get("gate_kappa"), old.get("gate_lam"))
        lam = _table(KAPPA, pool, old.get("kappa"), old.get("lam"))
    np.savez_compressed(out, kappa=KAPPA, beta2=BETA2, u=U, lam=lam, gate_kappa=KAPPA_GATE, gate_lam=lam_gate)
    print(f"wrote {out}: lam {lam.shape}, gate_lam {lam_gate.shape}")


if __name__ == "__main__":
    main()
