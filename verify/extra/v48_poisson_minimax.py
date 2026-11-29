"""v48: how loose is the two-point bound for the Poisson rare-target problem?

Theorem 12 gives inf sup E|theta_hat - theta| >= theta e^{-theta}/2, maximised at
theta = 1 to 1/(2e) = 0.183940.  That is a two-point argument, so it is only a
lower bound.  This script brackets the true minimax value on the box
theta in [0, M] by

  lower:  the Bayes risk of the least favourable prior found by multiplicative
          weights, with the exact posterior-median action (concave in the prior,
          so the maximum over priors is a valid lower bound on the minimax);
  upper:  the worst-case risk of the plug-in estimator theta_hat = N.

The point is not to get a sharp constant but to see whether 1/(2e) is the right
order or off by a fixed factor.
"""

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "verify_20261128"))
sys.stdout.reconfigure(encoding="utf-8")

from common import Report  # noqa: E402


def poisson_pmf(theta, nmax):
    """pmf of Poisson(theta) on 0..nmax, renormalised to absorb the tail."""
    k = np.arange(nmax + 1)
    if theta <= 0:
        p = (k == 0).astype(float)
    else:
        logp = -theta + k * math.log(theta) - np.array([math.lgamma(i + 1.0) for i in k])
        p = np.exp(logp)
    s = p.sum()
    return p / s if s > 0 else p


def posterior_median(theta_grid, weights):
    """Posterior median of theta on a grid, given unnormalised weights."""
    w = weights / weights.sum()
    c = np.cumsum(w)
    idx = int(np.searchsorted(c, 0.5))
    return float(theta_grid[min(idx, len(theta_grid) - 1)])


def bayes_risk(theta_grid, prior, nmax):
    """Bayes risk of the posterior-median rule, and its risk at each theta.

    The Bayes risk is sum_n sum_i joint[i,n] |a(n) - theta_i|; the per-theta
    risk is sum_n p(n|theta_i) |a(n) - theta_i|.  These are different objects
    and the previous version mixed them.
    """
    K = len(theta_grid)
    pmfs = np.stack([poisson_pmf(t, nmax) for t in theta_grid])   # K x (nmax+1)
    joint = prior[:, None] * pmfs                                 # K x (nmax+1)
    marg = joint.sum(axis=0)                                      # (nmax+1,)
    bayes = 0.0
    actions = np.zeros(nmax + 1)
    for n in range(nmax + 1):
        if marg[n] < 1e-15:
            continue
        a = posterior_median(theta_grid, joint[:, n])
        actions[n] = a
        bayes += float(np.sum(joint[:, n] * np.abs(a - theta_grid)))
    # risks = pmfs @ np.abs(actions[None, :] - theta_grid[:, None]).T
    risks = np.sum(pmfs * np.abs(actions[None, :] - theta_grid[:, None]), axis=1)
    return bayes, risks


def main():
    rep = Report("v48")
    M = 5.0
    K = 200
    nmax = 40
    theta = np.linspace(0.0, M, K + 1)
    rep.close("M", M)

    # plug-in estimator theta_hat = N : worst case over the grid
    plugin = np.zeros(K + 1)
    for i, t in enumerate(theta):
        k = np.arange(nmax + 1)
        plugin[i] = float(np.sum(poisson_pmf(t, nmax) * np.abs(k - t)))
    rep.close("plugin_sup", float(plugin.max()))
    rep.close("plugin_at_theta1", float(plugin[np.argmin(np.abs(theta - 1.0))]))

    # least favourable prior by multiplicative weights
    prior = np.ones(K + 1) / (K + 1)
    eta = 0.5
    best_lb = 0.0
    best_prior = prior.copy()
    for it in range(400):
        lb, risks = bayes_risk(theta, prior, nmax)
        if lb > best_lb:
            best_lb = lb
            best_prior = prior.copy()
        scale = max(risks.max(), 1e-12)
        w = prior * np.exp(eta * risks / scale)
        prior = w / w.sum()
        eta *= 0.995
    lb_final, risks_final = bayes_risk(theta, best_prior, nmax)
    ub_bayes_rule = float(risks_final.max())
    rep.close("bayes_lb", lb_final)
    rep.close("ub_bayes_rule", ub_bayes_rule)
    rep.close("plugin_sup", float(plugin.max()))
    rep.close("two_point_bound", 1.0 / (2.0 * math.e))
    rep.close("ratio_lb_over_two_point", lb_final / (1.0 / (2.0 * math.e)))
    rep.close("gap_ub_minus_lb", ub_bayes_rule - lb_final)
    rep.close("bayes_at_theta1", float(risks_final[np.argmin(np.abs(theta - 1.0))]))
    rep.close("prior_mass_below_half", float(best_prior[theta < 0.5].sum()))
    rep.check("lb_below_ub", lb_final <= ub_bayes_rule + 1e-12)
    rep.check("lb_beats_two_point", lb_final > 1.0 / (2.0 * math.e))
    rep.check("bracket_tight", ub_bayes_rule - lb_final < 0.15)

    out = os.path.join(HERE, "out", "v48.json")
    rep.write(out)
    import json
    data = json.load(open(out, encoding="utf-8"))
    print("checks", data["n_checks"], "failed", data["n_failed"])
    sys.exit(0 if data["n_failed"] == 0 else 1)


if __name__ == "__main__":
    main()
