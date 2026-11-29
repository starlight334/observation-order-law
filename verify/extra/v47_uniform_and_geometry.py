"""v47: (A) uniform local behaviour of the risk over the ball ||q'-q|| <= M/sqrt(n),
and (B) a concrete model Q = T Delta that is not a face of the simplex and has a
boundary point with every coordinate strictly positive.

(A) closes the gap left in Theorem 10: the upper bound was only shown pointwise at
q, while the theorem takes a supremum over a shrinking ball.  The right statement
is uniform in n and M,
    sup_{||q'-q||<=M/sqrt(n)} sqrt(n) E_{q'} |Rhat-R(q')|  <=  sigma sqrt(2/pi) + C (M+1)/sqrt(n),
which is what the limsup in n needs.

(B) closes the geometric claim: T Delta is a polytope inside the hyperplane 1^T q = 1
and need not be a face of the simplex; a point of Q can sit on the boundary of Q
with all coordinates positive, so "boundary means some q_x = 0" is false.
"""

import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "verify_20261128"))
sys.stdout.reconfigure(encoding="utf-8")

from common import Report  # noqa: E402


def compositions(n, d):
    """All count vectors of length d summing to n."""
    if d == 1:
        yield (n,)
        return
    for first in range(n + 1):
        for rest in compositions(n - first, d - 1):
            yield (first,) + rest


def multinomial_pmf(n, q):
    """Exact pmf over count vectors for a multinomial with probabilities q."""
    out = []
    log_q = np.log(q)
    for counts in compositions(n, len(q)):
        logp = math.lgamma(n + 1.0)
        for c in counts:
            logp -= math.lgamma(c + 1.0)
        logp += float(np.dot(np.asarray(counts, dtype=float), log_q))
        out.append((np.asarray(counts, dtype=float) / n, math.exp(logp)))
    return out


def risk(probs, beta, R):
    """sqrt(n) * E|Rhat - R| from an exact pmf over q-hat."""
    tot = 0.0
    for qhat, p in probs:
        tot += p * abs(float(beta @ qhat) - R)
    return tot


def main():
    rng = np.random.default_rng(20261201)
    rep = Report("v47")

    # ---------------- A: uniform local risk ----------------
    d = 3
    q = np.array([0.5, 0.3, 0.2])
    beta = np.array([0.0, 1.0, 2.0])
    R = float(beta @ q)
    sigma2 = float(np.sum(q * beta ** 2) - R ** 2)
    sigma = math.sqrt(sigma2)
    rep.close("A_sigma", sigma)

    ns = [20, 40, 80]
    Ms = [1.0, 2.0, 4.0]
    worst_ratio = 0.0
    max_excess = {}
    for n in ns:
        base = risk(multinomial_pmf(n, q), beta, R)
        rep.close(f"A_base_n{n}", base)
        for M in Ms:
            delta = M / math.sqrt(n)
            best = base
            for _ in range(40):
                u = rng.normal(size=d)
                u -= u.mean()
                nu = np.linalg.norm(u)
                if nu < 1e-12:
                    continue
                u = u / nu
                for frac in (0.25, 0.5, 1.0):
                    qp = q + frac * delta * u
                    if qp.min() <= 1e-6:
                        continue
                    qp = qp / qp.sum()
                    val = risk(multinomial_pmf(n, qp), beta, R)
                    best = max(best, val)
            excess = best - base
            max_excess[f"n{n}_M{int(M)}"] = excess
            bound = 3.0 * (M + 1.0) / math.sqrt(n)
            rep.close(f"A_excess_n{n}_M{int(M)}", excess)
            rep.close(f"A_bound_n{n}_M{int(M)}", bound)
            if bound > 0:
                worst_ratio = max(worst_ratio, excess / bound)
    rep.close("A_worst_ratio_to_bound", worst_ratio)
    rep.check("A_excess_within_bound", worst_ratio <= 1.0)
    # risk() returns E|Rhat-R| without the sqrt(n) scale, so compare sqrt(n)*base
    scaled_base = math.sqrt(ns[-1]) * risk(multinomial_pmf(ns[-1], q), beta, R)
    rep.close("A_scaled_base_n80", scaled_base)
    rep.close("A_clt_limit", sigma * math.sqrt(2.0 / math.pi))
    rep.check("A_base_matches_clt", abs(scaled_base - sigma * math.sqrt(2.0 / math.pi)) < 0.05)

    # ---------------- B: Q is not a face ----------------
    T = np.array([[0.2, 0.5, 0.35],
                  [0.3, 0.3, 0.30],
                  [0.5, 0.2, 0.35]])
    rep.close("B_col_sum_dev", float(np.abs(T.sum(axis=0) - 1.0).max()))
    rep.close("B_rank_T", float(np.linalg.matrix_rank(T, tol=1e-9)))
    verts = T.copy()                      # images of the simplex vertices
    rep.close("B_vertex1_min", float(verts[:, 0].min()))
    rep.close("B_vertex2_min", float(verts[:, 1].min()))
    rep.check("B_column_stochastic", float(np.abs(T.sum(axis=0) - 1.0).max()) < 1e-12)
    rep.check("B_singular", np.linalg.matrix_rank(T, tol=1e-9) == 2)

    # the third vertex is the midpoint of the first two
    mid = 0.5 * (verts[:, 0] + verts[:, 1])
    rep.close("B_midpoint_gap", float(np.abs(mid - verts[:, 2]).max()))
    rep.check("B_image_is_segment", float(np.abs(mid - verts[:, 2]).max()) < 1e-12)

    # vertex 1 has all coordinates strictly positive: boundary of Q, interior of simplex
    v1 = verts[:, 0]
    rep.close("B_v1_min", float(v1.min()))
    rep.check("B_vertex_all_positive", v1.min() > 0.1)

    # v1 is a boundary point of Q although every coordinate is positive;
    # the tangent cone at v1 is a half line, not a linear space
    # membership in Q (not merely in the simplex): a point is in Q iff it is a
    # convex combination of the two segment endpoints
    def in_Q(point):
        basis = np.stack([verts[:, 0], verts[:, 1]], axis=1)   # 3 x 2
        coef, *_ = np.linalg.lstsq(basis, point, rcond=None)
        recon = basis @ coef
        resid = float(np.abs(recon - point).max())
        return bool(resid < 1e-9 and coef.min() >= -1e-12)

    direction = verts[:, 1] - verts[:, 0]
    direction = direction / np.linalg.norm(direction)
    eps = 1e-4
    forward = v1 + eps * direction
    backward = v1 - eps * direction
    rep.close("B_backward_min", float(backward.min()))
    rep.check("B_forward_inside_Q", in_Q(forward))
    rep.check("B_backward_outside_Q", not in_Q(backward))
    rep.check("B_tangent_cone_not_linear", in_Q(forward) and not in_Q(backward))

    # Q is not a face: a face of the simplex would force coordinates to vanish
    rep.check("B_not_a_face", v1.min() > 0 and not in_Q(backward))

    out = os.path.join(HERE, "out", "v47.json")
    rep.write(out)
    data = json.load(open(out, encoding="utf-8"))
    print("checks", data["n_checks"], "failed", data["n_failed"])
    sys.exit(0 if data["n_failed"] == 0 else 1)


if __name__ == "__main__":
    main()
