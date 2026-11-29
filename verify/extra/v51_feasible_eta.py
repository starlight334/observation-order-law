"""Resolve the feasibility issue in the eta-sensitivity experiment.

Two different objects were being mixed:

  (a) a path of data-generating models, q(eta) = T(eta) p with p fixed.  Along
      such a path the estimand R = c'p does not move at all, so there is
      nothing to fit.

  (b) the sensitivity of a *reported* number to a wrong tuning parameter.
      Here q is the observed distribution, held fixed, and the coefficient
      beta(eta_hat) is recomputed for a grid of eta_hat.  No feasibility
      constraint applies: beta(eta_hat) is defined by T(eta_hat)^T beta = c
      for every invertible channel.

Theorem 13 belongs to (b).  This script establishes that, and then asks the
question that does carry content: over the set of eta_hat that remain
*admissible* (that is, T(eta_hat)^{-1} q is still a probability vector), how
large can the bias become?
"""

import itertools
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "verify_20261128")))
sys.stdout.reconfigure(encoding="utf-8")

from common import Report  # noqa: E402


def channel(etas):
    """Column-stochastic channel on 4 states, flip probabilities etas."""
    m = len(etas)
    states = list(itertools.product(range(2), repeat=m))
    idx = {s: i for i, s in enumerate(states)}
    d = len(states)
    T = np.zeros((d, d))
    for z in states:
        for x in states:
            p = 1.0
            for i in range(m):
                p *= (1.0 - etas[i]) if x[i] == z[i] else etas[i]
            T[idx[x], idx[z]] = p
    return T


def all_fail(m):
    c = np.zeros(2 ** m)
    c[0] = 1.0          # states() puts all-zeros first
    return c


def main():
    rep = Report("v51")
    m = 2
    c = all_fail(m)
    eta_true = np.array([0.10, 0.20])
    T_true = channel(eta_true)
    p_true = np.array([0.55, 0.10, 0.05, 0.30])   # a genuine probability vector
    q = T_true @ p_true
    R = float(c @ p_true)
    rep.close("R_true", R)
    rep.close("q_min", float(q.min()))
    rep.check("q_is_probability", abs(q.sum() - 1.0) < 1e-12 and q.min() > 0)

    # --- A. along a genuine data-generating path the estimand does not move --
    # q(e) = T(e) p_true, so p_true is recovered exactly and R = c'p is constant
    drift = 0.0
    for e in np.linspace(0.02, 0.45, 25):
        Te = channel([e, e])
        q_e = Te @ p_true
        p_back = np.linalg.solve(Te, q_e)
        drift = max(drift, abs(float(c @ p_back) - R), float(np.abs(p_back - p_true).max()))
    rep.close("A_path_drift", drift)
    rep.check("A_estimand_invariant", drift < 1e-12)

    # the mismatch case: q is fixed at eta_true, a different eta is assumed
    n_adm = 0
    for e in np.linspace(0.02, 0.45, 25):
        Te = channel([e, e])
        p_implied = np.linalg.solve(Te, q)
        if p_implied.min() >= -1e-12:
            n_adm += 1
    rep.close("A_admissible_count", float(n_adm))
    rep.check("A_some_paths_infeasible", n_adm < 25)

    # --- B. estimator sensitivity: q fixed, eta_hat swept --------------------
    grid = np.linspace(0.02, 0.48, 47)
    bias = np.zeros_like(grid)
    feasible = np.zeros_like(grid, dtype=bool)
    for j, e in enumerate(grid):
        Te = channel([e, e])
        beta = np.linalg.solve(Te.T, c)
        bias[j] = float(beta @ q) - R
        p_implied = np.linalg.solve(Te, q)
        feasible[j] = p_implied.min() >= -1e-12

    j_true = int(np.argmin(np.abs(grid - 0.15)))
    rep.close("B_bias_at_true", float(bias[j_true]))
    rep.check("B_bias_vanishes_at_truth", abs(bias[j_true]) < 1e-12)

    rep.close("B_max_abs_bias_all", float(np.abs(bias).max()))
    rep.close("B_max_abs_bias_feasible", float(np.abs(bias[feasible]).max()))
    rep.close("B_feasible_fraction", float(feasible.mean()))
    rep.check("B_feasible_restricts_bias",
              np.abs(bias[feasible]).max() < np.abs(bias).max())

    # --- C. conditional mean and variance are exact identities --------------
    n = 4000
    reps = 400
    rng = np.random.default_rng(20261130)
    e_hat = 0.30
    T_hat = channel([e_hat, e_hat])
    beta_hat = np.linalg.solve(T_hat.T, c)
    s_hat = float(beta_hat @ (np.diag(q) - np.outer(q, q)) @ beta_hat)
    R_bar = np.zeros(reps)
    for r in range(reps):
        counts = rng.multinomial(n, q)
        R_bar[r] = beta_hat @ (counts / n)
    rep.close("C_mean_gap", abs(float(R_bar.mean()) - float(beta_hat @ q)))
    rep.close("C_var_ratio", float(R_bar.var() * n) / s_hat)
    rep.check("C_mean_matches", abs(float(R_bar.mean()) - float(beta_hat @ q)) < 0.01)
    rep.check("C_var_matches", abs(float(R_bar.var() * n) / s_hat - 1.0) < 0.15)

    # --- D. how much does admissibility buy? -------------------------------
    j_worst_all = int(np.argmax(np.abs(bias)))
    idx_feas = np.where(feasible)[0]
    j_worst_feas = int(idx_feas[np.argmax(np.abs(bias[idx_feas]))])
    rep.close("D_worst_eta_all", float(grid[j_worst_all]))
    rep.close("D_worst_eta_feasible", float(grid[j_worst_feas]))
    rep.close("D_shrink_factor", float(np.abs(bias).max() / np.abs(bias[feasible]).max()))
    rep.check("D_feasibility_cuts_bias", np.abs(bias).max() / np.abs(bias[feasible]).max() > 10.0)

    # the bias is monotone in eta on the admissible part: report both ends
    lo, hi = idx_feas[0], idx_feas[-1]
    rep.close("D_bias_at_feasible_lo", float(bias[lo]))
    rep.close("D_bias_at_feasible_hi", float(bias[hi]))
    rep.check("D_bias_exceeds_five_pct_somewhere",
              bool((np.abs(bias[feasible]) > 0.05 * R).any()))

    out = os.path.join(HERE, "out", "v51.json")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    rep.write(out)
    bad = sum(1 for ch in rep.checks if not ch["pass_"])
    print("v51: %d checks, %d failed" % (len(rep.checks), bad))
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
