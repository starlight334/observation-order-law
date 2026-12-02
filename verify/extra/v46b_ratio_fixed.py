"""v46b: ratio targets under a general invertible channel.

v46 estimated  R = u^T p / v^T p  by  (u^T qhat)/(v^T qhat).  That is the right
thing only when T is the identity.  With q = T p the correct weights are
a = T^{-T} u, b = T^{-T} v, so that u^T p = a^T q and v^T p = b^T q, and

    R = a^T q / b^T q,   B = b^T q,   g = (a - R b) / B,
    Var(Rhat) ~ (1/n) * sum_x q_x g_x^2 .

Because (u - R v)^T p = 0, we get q^T g = 0, so the mean needs no subtraction.
This file checks the identity, the variance against simulation, the identity
channel special case, the size of the bias incurred by the naive formula, and
whether a log-scale interval really stays below one.
"""

import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "verify_20261128"))
sys.stdout.reconfigure(encoding="utf-8")

from common import Report  # noqa: E402


def random_invertible_channel(rng, d, weight=0.3):
    M = rng.random((d, d)) + 0.2
    M = M / M.sum(axis=0, keepdims=True)
    T = (1.0 - weight) * np.eye(d) + weight * M
    T = T / T.sum(axis=0, keepdims=True)
    return T


def ratio_stats(T, u, v, p):
    """All quantities for the ratio target under channel T."""
    q = T @ p
    a = np.linalg.solve(T.T, u)
    b = np.linalg.solve(T.T, v)
    B = float(v @ p)
    R = float(u @ p) / B
    g = (a - R * b) / B
    V = float(np.sum(q * g * g))
    return dict(q=q, a=a, b=b, B=B, R=R, g=g, V=V)


def main():
    rng = np.random.default_rng(20261130)
    rep = Report("v46b")

    d = 4
    T = random_invertible_channel(rng, d)
    p = rng.random(d)
    p = p / p.sum()
    u = rng.random(d)
    v = rng.random(d) + 0.5

    st = ratio_stats(T, u, v, p)
    q, a, b, B, R, g, V = (st["q"], st["a"], st["b"], st["B"],
                           st["R"], st["g"], st["V"])

    # ---------- A: the change of variable ----------
    rep.close("A_col_sum_dev", float(np.abs(T.sum(axis=0) - 1.0).max()))
    rep.close("A_det", float(np.linalg.det(T)))
    rep.close("A_u_p_minus_a_q", float(u @ p - a @ q))
    rep.close("A_v_p_minus_b_q", float(v @ p - b @ q))
    rep.check("A_invertible", abs(np.linalg.det(T)) > 1e-6)
    rep.check("A_numerator_identity", abs(u @ p - a @ q) < 1e-12)
    rep.check("A_denominator_identity", abs(v @ p - b @ q) < 1e-12)
    rep.check("A_B_positive", B > 0.0)

    # ---------- B: g is q-centred, variance formula ----------
    rep.close("B_q_dot_g", float(q @ g))
    rep.close("B_R", R)
    rep.close("B_veff", V)
    rep.check("B_g_is_q_centred", abs(q @ g) < 1e-12)

    n, reps = 20000, 2000
    draws = np.array([rng.multinomial(n, q) for _ in range(reps)], dtype=float) / n
    Rhat = (draws @ a) / (draws @ b)
    mc_var = float(Rhat.var(ddof=1))
    rep.close("B_mc_var", mc_var)
    rep.close("B_mc_var_times_n", mc_var * n)
    rep.close("B_ratio", mc_var * n / V)
    rep.check("B_mc_matches_formula", abs(mc_var * n / V - 1.0) < 0.10)
    rep.close("B_naive_formula_unscaled", float(R * (1 - R) / B))
    rep.check("B_naive_formula_disagrees",
              abs(R * (1 - R) / B - V) / V > 0.05)

    # ---------- C: identity channel reduces to R(1-R)/q_A ----------
    Ti = np.eye(d)
    mask_A = np.array([1.0, 1.0, 0.0, 0.0])
    mask_AB = np.array([1.0, 0.0, 0.0, 0.0])
    st_i = ratio_stats(Ti, mask_AB, mask_A, p)
    closed = st_i["R"] * (1 - st_i["R"]) / st_i["B"]
    rep.close("C_R", st_i["R"])
    rep.close("C_closed_form", closed)
    rep.close("C_formula_from_g", st_i["V"])
    rep.check("C_identity_channel_matches", abs(closed - st_i["V"]) < 1e-12)

    # ---------- D: bias of the naive estimator ----------
    naive_limit = float(u @ q) / float(v @ q)
    rep.close("D_true_R", R)
    rep.close("D_naive_limit", naive_limit)
    rep.close("D_naive_bias", naive_limit - R)
    rep.close("D_relative_bias", abs(naive_limit - R) / R)
    rep.check("D_naive_is_biased", abs(naive_limit - R) > 1e-3)

    # ---------- E: a log-scale interval need not stay below one ----------
    Rhat0 = 0.93
    se0 = 0.05
    upper_log = float(np.exp(np.log(Rhat0) + 1.96 * se0 / Rhat0))
    rep.close("E_upper_log_scale", upper_log)
    rep.close("E_upper_wald", min(1.0, Rhat0 + 1.96 * se0))
    rep.check("E_log_scale_can_exceed_one", upper_log > 1.0)
    rep.check("E_wald_exceeds_one_before_clipping", Rhat0 + 1.96 * se0 > 1.0)

    out = os.path.join(HERE, "out", "v46b.json")
    rep.write(out)
    data = json.load(open(out, encoding="utf-8"))
    print("checks", data["n_checks"], "failed", data["n_failed"])
    sys.exit(0 if data["n_failed"] == 0 else 1)


if __name__ == "__main__":
    main()
