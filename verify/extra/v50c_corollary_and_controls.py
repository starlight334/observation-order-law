import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "verify_20261128"))
sys.stdout.reconfigure(encoding="utf-8")

from common import Report  # noqa: E402
import simplex  # noqa: E402


def flip_channel(m, etas):
    mats = []
    for e in etas:
        mats.append(np.array([[1.0 - e, e], [e, 1.0 - e]]))
    T = np.array([[1.0]])
    for M in mats:
        T = np.kron(T, M)
    return T


def pattern_vector(m):
    idx = np.arange(2 ** m)
    return np.array([[(i >> j) & 1 for j in range(m)] for i in idx])


def all_fail_vector(m):
    x = pattern_vector(m)
    return (x.sum(axis=1) == m).astype(float)


def marginal_rows(m, r):
    rows = []
    labels = []
    x = pattern_vector(m)
    for mask in range(1, 2 ** m):
        members = [j for j in range(m) if (mask >> j) & 1]
        if len(members) > r:
            continue
        for vals in range(2 ** len(members)):
            row = np.ones(2 ** m)
            for k, j in enumerate(members):
                want = (vals >> k) & 1
                row = row * (x[:, j] == want)
            rows.append(row)
            labels.append((tuple(members), vals))
    rows.append(np.ones(2 ** m))
    labels.append(((), 0))
    return np.array(rows), labels


def width_of(y, A, c):
    A_eq = np.vstack([A, np.ones((1, A.shape[1]))])
    b_eq = np.concatenate([y, [1.0]])
    lo = simplex.linprog_min(c, A_eq=A_eq, b_eq=b_eq)
    hi = simplex.linprog_max(c, A_eq=A_eq, b_eq=b_eq)
    if lo["status"] != "optimal" or hi["status"] != "optimal":
        return None
    return float(hi["obj"] - lo["obj"])


def part_a(rep):
    m = 3
    x = pattern_vector(m)
    A1, _ = marginal_rows(m, 1)
    A2, _ = marginal_rows(m, 2)
    # additive target over pairs: sum of three pairwise "both members fail"
    c_pair = np.zeros(2 ** m)
    pairs = [(0, 1), (1, 2), (0, 2)]
    for (i, j) in pairs:
        c_pair = c_pair + ((x[:, i] == 1) & (x[:, j] == 1)).astype(float)
    # additive target over single members
    c_single = x.sum(axis=1).astype(float)
    p0 = np.array([0.32, 0.10, 0.12, 0.08, 0.09, 0.07, 0.11, 0.11])
    p0 = p0 / p0.sum()
    y1 = A1 @ p0
    y2 = A2 @ p0
    w_single_1 = width_of(y1, A1, c_single)
    w_pair_2 = width_of(y2, A2, c_pair)
    w_pair_1 = width_of(y1, A1, c_pair)
    rep.close("A_width_single_order1", w_single_1)
    rep.close("A_width_pair_order2", w_pair_2)
    rep.close("A_width_pair_order1", w_pair_1)
    rep.check("A_single_identified_at_order1", abs(w_single_1) < 1e-9)
    rep.check("A_pair_identified_at_order2", abs(w_pair_2) < 1e-9)
    rep.check("A_pair_not_identified_at_order1", w_pair_1 > 1e-3)

    # non-binary version: two members with three values each, order one
    ds = [3, 3]
    states = [(a, b) for a in range(3) for b in range(3)]
    A = []
    for j_val in range(3):
        A.append([1.0 if s[0] == j_val else 0.0 for s in states])
    for j_val in range(3):
        A.append([1.0 if s[1] == j_val else 0.0 for s in states])
    A.append([1.0] * 9)
    A = np.array(A)
    c_left = np.array([1.0 if s[0] == 2 else 0.0 for s in states])
    c_both = np.array([1.0 if s == (2, 2) else 0.0 for s in states])
    p0 = np.array([0.10, 0.12, 0.08, 0.09, 0.11, 0.10, 0.13, 0.09, 0.18])
    p0 = p0 / p0.sum()
    y = A @ p0
    w_left = width_of(y, A, c_left)
    w_both = width_of(y, A, c_both)
    rep.close("A_width_trinary_left_order1", w_left)
    rep.close("A_width_trinary_both_order1", w_both)
    rep.check("A_trinary_single_identified", abs(w_left) < 1e-9)
    rep.check("A_trinary_joint_not_identified", w_both > 1e-3)


def part_b(rep):
    # two members, identity channel, all-fail target
    m = 2
    c = all_fail_vector(m)
    p_dep = np.array([0.40, 0.10, 0.10, 0.40])
    p_ind = np.array([0.25, 0.25, 0.25, 0.25])
    out = {}
    for name, p in (("dep", p_dep), ("ind", p_ind)):
        beta = c.copy()                      # identity channel
        q = p.copy()
        R = float(beta @ q)
        var_true = float(np.sum(q * beta ** 2) - R ** 2)
        # marginals of the observed distribution
        q1 = np.array([q[0] + q[2], q[1] + q[3]])
        q2 = np.array([q[0] + q[1], q[2] + q[3]])
        # beta factorises as a product of one-coordinate functions; for the
        # all-fail indicator each factor is the failure indicator itself
        b1 = np.array([0.0, 1.0])
        b2 = np.array([0.0, 1.0])
        e1 = float(np.sum(q1 * b1 ** 2))
        e2 = float(np.sum(q2 * b2 ** 2))
        var_prod = e1 * e2 - R ** 2
        out[name] = (R, var_true, var_prod)
    rep.close("B_dep_var_true", out["dep"][1])
    rep.close("B_dep_var_product", out["dep"][2])
    rep.close("B_ind_var_true", out["ind"][1])
    rep.close("B_ind_var_product", out["ind"][2])
    rep.check("B_independent_agrees", abs(out["ind"][1] - out["ind"][2]) < 1e-12)
    rep.check("B_dependent_disagrees", abs(out["dep"][1] - out["dep"][2]) > 0.1)


def part_c(rep):
    m = 2
    c = all_fail_vector(m)
    mv = 200.0
    etas_list = [0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45]
    term1 = []
    term2 = []
    slopes = []
    for e in etas_list:
        T = flip_channel(m, [e, e])
        Tinv = np.linalg.inv(T)
        q = np.array([0.40, 0.15, 0.25, 0.20])   # skewed: R then depends on eta
        beta = Tinv.T @ c
        R = float(beta @ q)
        sigma2 = float(np.sum(q * beta ** 2) - R ** 2)
        # derivative of R with respect to each eta_i, holding q fixed
        g = np.zeros(m)
        for i in range(m):
            h = 1e-6
            a = [e, e]
            a[i] = e + h
            b = [e, e]
            b[i] = e - h
            Rp = float((np.linalg.inv(flip_channel(m, a)).T @ c) @ q)
            Rm = float((np.linalg.inv(flip_channel(m, b)).T @ c) @ q)
            g[i] = (Rp - Rm) / (2 * h)
        var_eta = e * (1.0 - e) / mv
        t2 = float(np.sum(g ** 2) * var_eta)
        term1.append(sigma2 / 500.0)
        term2.append(t2)
        slopes.append((1.0 - 2.0 * e, sigma2, t2, g[0]))
    term1 = np.array(term1)
    term2 = np.array(term2)
    x = np.log(np.array([s[0] for s in slopes]))
    s2 = float(np.polyfit(x, np.log(term1), 1)[0])
    ok = term2 > 0
    sE = float(np.polyfit(x[ok], np.log(term2[ok]), 1)[0])
    rep.close("C_slope_term1", s2)
    rep.close("C_slope_term2", sE)
    rep.close("C_slope_excess", sE - s2)
    rep.close("C_term1_eta010", term1[0])
    rep.close("C_term2_eta010", term2[0])
    rep.close("C_term2_eta045", term2[-1])
    rep.close("C_growth_term2", term2[-1] / term2[0])
    rep.close("C_ratio_term2_over_term1_at_045", term2[-1] / term1[-1])
    rep.check("C_term2_grows_by_orders", term2[-1] / term2[0] > 1e3)
    rep.check("C_term2_steeper", sE < s2 - 2.0)
    rep.check("C_crosses_over", term2[-1] > term1[-1])


def main():
    rep = Report("v50c")
    part_a(rep)
    part_b(rep)
    part_c(rep)
    out = os.path.join(HERE, "out", "v50c.json")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    rep.write(out)
    failed = sum(1 for c in rep.checks if not c["pass_"])
    print("%d checks, %d failed" % (len(rep.checks), failed))
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
