"""v49: second-layer error when the flip rates are themselves estimated.

So far eta was assumed known.  In deployment it is estimated on a validation set
of size m, so the plug-in rule uses beta(eta_hat) instead of beta(eta).  The
delta method gives

    Var(Rhat) ~= sigma^2(eta)/n + g^T Sigma_eta g,     g_i = dR/deta_i,
    Sigma_eta = diag(eta_i (1-eta_i)/m).

The second term carries a factor (1-2 eta_i)^{-2} per member through T^{-1}, so
it must dominate near eta = 1/2 no matter how large n is.  This script checks the
decomposition by simulation and measures where the second term takes over.
"""

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "verify_20261128"))
sys.stdout.reconfigure(encoding="utf-8")

from common import Report  # noqa: E402


def channel(eta):
    """Flip channel for one binary member, column stochastic."""
    return np.array([[1.0 - eta, eta], [eta, 1.0 - eta]])


def full_channel(etas):
    T = np.array([[1.0]])
    for e in etas:
        T = np.kron(T, channel(e))
    return T


def beta_of(etas, c):
    T = full_channel(etas)
    return np.linalg.solve(T.T, c)


def main():
    rng = np.random.default_rng(20261130)
    rep = Report("v49b")

    m = 2
    etas = np.array([0.10, 0.20])
    c = np.array([0.0, 0.0, 0.0, 1.0])          # target: both members wrong
    p = np.array([0.40, 0.30, 0.20, 0.10])
    T = full_channel(etas)
    q = T @ p
    R = float(c @ p)
    beta = beta_of(etas, c)
    rep.close("R", R)
    rep.close("beta_check", float(abs(beta @ q - R)))

    sigma2 = float(np.sum(q * beta ** 2) - R ** 2)
    rep.close("sigma2", sigma2)

    # gradient of R with respect to eta, computed from beta(eta)
    grad = np.zeros(m)
    h = 1e-6
    for i in range(m):
        e_plus = etas.copy()
        e_minus = etas.copy()
        e_plus[i] += h
        e_minus[i] -= h
        bp = beta_of(e_plus, c)
        bm = beta_of(e_minus, c)
        grad[i] = float(q @ (bp - bm)) / (2 * h)
    rep.close("grad_eta1", grad[0])
    rep.close("grad_eta2", grad[1])

    n = 500
    mval = 200
    reps = 4000
    sig_eta2 = etas * (1.0 - etas) / mval
    term2 = float(np.sum(grad ** 2 * sig_eta2))
    term1 = sigma2 / n
    rep.close("term1", term1)
    rep.close("term2", term2)
    rep.close("predicted_var", term1 + term2)
    rep.close("ratio_term2_over_term1", term2 / term1)

    # simulation: eta known vs eta estimated
    est = np.zeros(reps)
    known = np.zeros(reps)
    for r in range(reps):
        counts = rng.multinomial(n, q)
        qhat = counts / n
        known[r] = beta @ qhat
        ehat = rng.binomial(mval, etas) / mval
        ehat = np.clip(ehat, 1e-4, 0.5 - 1e-4)
        est[r] = beta_of(ehat, c) @ qhat
    var_known = float(known.var())
    var_est = float(est.var())
    rep.close("sim_var_known", var_known)
    rep.close("sim_var_estimated", var_est)
    rep.close("sim_over_predicted", var_est / (term1 + term2))
    rep.check("known_matches_first_term", abs(var_known / term1 - 1.0) < 0.15)
    rep.check("estimated_matches_two_terms", abs(var_est / (term1 + term2) - 1.0) < 0.15)

    # where does the second layer take over?  term1 = sigma^2/n meets term2 = g' Sigma g
    n_star = sigma2 / term2
    rep.close("n_star", n_star)
    rep.close("ratio_at_n500", term2 / term1)

    # simulate exactly at the crossover to confirm the two terms are comparable there
    n2 = int(round(n_star))
    est2 = np.zeros(reps)
    known2 = np.zeros(reps)
    for r in range(reps):
        counts = rng.multinomial(n2, q)
        qhat = counts / n2
        known2[r] = beta @ qhat
        ehat = rng.binomial(mval, etas) / mval
        ehat = np.clip(ehat, 1e-4, 0.5 - 1e-4)
        est2[r] = beta_of(ehat, c) @ qhat
    ratio_at_star = float(est2.var()) / float(known2.var())
    rep.close("sim_ratio_at_n_star", ratio_at_star)
    rep.check("crossover_ratio_near_two", 1.4 < ratio_at_star < 2.6)
    rep.check("second_layer_small_at_n500", term2 / term1 < 0.2)

    # how the extra term grows as eta approaches 1/2 (true eta = (e, e))
    sweep = [0.10, 0.20, 0.30, 0.40, 0.45, 0.48]
    for e in sweep:
        et = np.array([e, e])
        b = beta_of(et, c)
        Tt = full_channel(et)
        qq = Tt @ p
        s2 = float(np.sum(qq * b ** 2) - (c @ p) ** 2)
        g = np.zeros(m)
        for i in range(m):
            ep = et.copy()
            em = et.copy()
            ep[i] += h
            em[i] -= h
            g[i] = float(qq @ (beta_of(ep, c) - beta_of(em, c))) / (2 * h)
        se2 = et * (1 - et) / mval
        t2 = float(np.sum(g ** 2 * se2))
        rep.close(f"sweep_eta{e:.2f}_term2", t2)
        rep.close(f"sweep_eta{e:.2f}_sigma2", s2)
        rep.check(f"sweep_monotone_{e:.2f}", t2 > 0)

    t48 = float(rep.claims["sweep_eta0.48_term2"])
    t10 = float(rep.claims["sweep_eta0.30_term2"])
    rep.close("growth_048_over_030", t48 / t10)
    rep.check("second_term_grows_fast", t48 / t10 > 30.0)

    out = os.path.join(HERE, "out", "v49b.json")
    rep.write(out)
    import json
    data = json.load(open(out, encoding="utf-8"))
    print("checks", data["n_checks"], "failed", data["n_failed"])
    sys.exit(0 if data["n_failed"] == 0 else 1)


if __name__ == "__main__":
    main()
