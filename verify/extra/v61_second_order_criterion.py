"""Second-order criterion for the plug-in variance formula.

The exact decomposition is

    Var(Rhat) = (1/n) E[ beta(etahat)' M_q beta(etahat) ] + Var( f(etahat) ),

with f(v) = beta(v)' q and M_q = diag(q) - q q'.  Expanding both pieces to
second order in delta = etahat - eta gives

    Var(Rhat) = sigma^2/n + g'Vg/mv + D/mv^2 + c1/(n mv) + o(mv^-2 + 1/(n mv))

with
    D  = tr((H V)^2)/2 + (tr(H V))^2/4,
    c1 = tr(J' M_q J V) + beta' M_q tr(Hb V),

where g = J' q is the gradient of f, H its Hessian, J = d beta / d eta and Hb
the Hessian of beta.  The first-order formula is the first two terms only, so its
relative error is

    eps = [ D/mv^2 + c1/(n mv) ] / [ sigma^2/n + g'Vg/mv ].

This script checks that formula against the exact decomposition of the same
configuration used before, and reports whether eps predicts the observed loss.
"""

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "verify_20261128")))
sys.stdout.reconfigure(encoding="utf-8")

from common import Report  # noqa: E402


def flip_channel(m, etas):
    d = 2 ** m
    T = np.zeros((d, d))
    for z in range(d):
        for x in range(d):
            pr = 1.0
            for i in range(m):
                zb = (z >> i) & 1
                xb = (x >> i) & 1
                pr *= etas[i] if xb != zb else (1.0 - etas[i])
            T[x, z] = pr
    return T


def beta_of(etas, c, m):
    return np.linalg.solve(flip_channel(m, etas).T, c)


def derivs(eta, c, m, q):
    """Return J (k x d) and the scalar Hessian H (k x k) of f = beta' q, and Hb (k x k x d)."""
    k = m
    e = 1e-5
    J = np.zeros((c.size, k))          # d x k: column i is d beta / d eta_i
    Hb = np.zeros((k, k, c.size))
    for i in range(k):
        ap = np.array(eta, float); ap[i] += e
        am = np.array(eta, float); am[i] -= e
        J[:, i] = (beta_of(ap, c, m) - beta_of(am, c, m)) / (2 * e)
        for j in range(k):
            bp = np.array(eta, float); bp[i] += e; bp[j] += e
            bm = np.array(eta, float); bm[i] -= e; bm[j] -= e
            cp = np.array(eta, float); cp[i] += e; cp[j] -= e
            cm = np.array(eta, float); cm[i] -= e; cm[j] += e
            Hb[i, j] = (beta_of(bp, c, m) - beta_of(cp, c, m)
                        - beta_of(cm, c, m) + beta_of(bm, c, m)) / (4 * e * e)
    H = np.einsum("abx,x->ab", Hb, q)
    return J, H, Hb


def latent(pi, hi, lo):
    """Covariance of ONE validation item's error vector, not of the latent class.

    E(j) is 0/1 with P(E_i = 1 | class) = eta_i(class), so

        Cov(E)_ii = E[eta_i (1 - eta_i)] + Var(eta_i over classes)
        Cov(E)_ij = Cov(eta_i, eta_j over classes),   i != j.

    The first piece is the binomial part and it is what an earlier version of
    this computation forgot; eta_hat has covariance Cov(E)/mv.
    """
    hi, lo = np.asarray(hi, float), np.asarray(lo, float)
    eta = pi * hi + (1 - pi) * lo
    between = pi * np.outer(hi, hi) + (1 - pi) * np.outer(lo, lo) - np.outer(eta, eta)
    within = np.diag(pi * hi * (1 - hi) + (1 - pi) * lo * (1 - lo))
    return eta, between + within


def main():
    rep = Report("v61")
    m, d = 2, 4
    c = np.zeros(d); c[d - 1] = 1.0
    p_true = np.array([0.10, 0.35, 0.40, 0.15])
    n, mv = 4000, 200
    rho = n / mv

    designs = {
        "corr": latent(0.5, [0.60, 0.60], [0.00, 0.00]),
        "indep": latent(0.5, [0.30, 0.30], [0.30, 0.30]),
    }
    exact_total = {"corr": 0.002520, "indep": 0.001909}   # from v60b
    exact_term2 = {"corr": 0.001530, "indep": 0.000963}
    for name, (eta, V) in designs.items():
        T = flip_channel(m, eta)
        q = T @ p_true
        R = float(c @ p_true)
        beta = beta_of(eta, c, m)
        J, H, Hb = derivs(eta, c, m, q)
        g = J.T @ q
        Mq = np.diag(q) - np.outer(q, q)
        sigma2 = float(beta @ Mq @ beta)

        quadratic = g @ V @ g / mv
        curv = float(np.trace((H @ V) @ (H @ V))) / (2 * mv ** 2)
        bias_term = (float(np.trace(H @ V)) / (2 * mv)) ** 2
        c1 = float(np.trace(J.T @ Mq @ J @ V)
                   + beta @ Mq @ np.einsum("abx,ab->x", Hb, V))
        cross = c1 / (n * mv)

        delta = sigma2 / n + quadratic
        pred2 = delta + curv + bias_term + cross
        eps = (curv + cross) / delta

        rep.close("sigma2_%s" % name, sigma2)
        rep.close("gVg_%s" % name, g @ V @ g)
        rep.close("quadratic_%s" % name, quadratic)
        rep.close("curvature_%s" % name, curv)
        rep.close("bias_sq_%s" % name, bias_term)
        rep.close("cross_%s" % name, cross)
        rep.close("delta_%s" % name, delta)
        rep.close("pred2_%s" % name, pred2)
        rep.close("eps_%s" % name, eps)
        rep.close("exact_total_%s" % name, exact_total[name])
        rep.close("exact_term2_%s" % name, exact_term2[name])
        rep.check("second_order_explains_most_%s" % name,
                  abs(pred2 / exact_total[name] - 1.0) < 0.25)

        rep.check("eps_is_a_lower_bound_%s" % name,
                  (delta / exact_total[name]) <= 1.0 / (1.0 + eps) + 1e-9)

    out = os.path.join(HERE, "out", "v61.json")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    rep.write(out)
    bad = sum(1 for x in rep.checks if not x["pass_"])
    print("v61: %d checks, %d failed" % (len(rep.checks), bad))
    sys.exit(0 if bad == 0 else 1)


if __name__ == "__main__":
    main()
