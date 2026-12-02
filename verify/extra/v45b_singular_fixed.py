"""v45b: identifiability and effective variance for a singular channel.

Convention fixed: q = T p with p, q column vectors, so T is COLUMN stochastic,
i.e. every column sums to one (1^T T = 1^T).  v45 checked row sums and is
superseded by this file.

Claim under test is NOT "c^T I^+ c is finite": the Moore-Penrose inverse always
exists, so that number is always finite and certifies nothing.  The claims are
  (i)   R = c^T p is a function of q  <=>  c in range(T^T)  <=>  {lam: T^T lam = c} nonempty;
  (ii)  when identifiable, the minimum-variance linear estimator of R has
        variance  c^T I^+ c - R^2,  I = T^T D^{-1} T,  D = diag(q),
        attained at lam* = D^{-1} T I^+ c, which satisfies T^T lam* = c;
  (iii) when not identifiable the pseudo-inverse still returns a finite number,
        but lam* violates the constraint and that number is not a variance.

T is built as W @ A with W column-stochastic (d x r) and A column-stochastic
(r x d) so that rank(T) <= r < d exactly, rather than being destroyed by
rounding.
"""

import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "verify_20261128"))
sys.stdout.reconfigure(encoding="utf-8")

from common import Report  # noqa: E402


def column_stochastic(rng, d, r):
    """T = W @ A, W: d x r, A: r x d, both with unit column sums, rank(T) <= r."""
    W = rng.random((d, r)) + 0.2
    W = W / W.sum(axis=0, keepdims=True)
    A = rng.random((r, d)) + 0.2
    A = A / A.sum(axis=0, keepdims=True)
    return W @ A, W, A


def pinv_hermitian(M, rel_tol=1e-9):
    """Pseudo-inverse of a symmetric PSD matrix via eigendecomposition."""
    w, V = np.linalg.eigh(M)
    cutoff = rel_tol * max(w.max(), 1e-300)
    inv_w = np.where(w > cutoff, 1.0 / np.maximum(w, cutoff), 0.0)
    return (V * inv_w) @ V.T


def min_var_weights(T, c, q):
    """lam* = D^{-1} T I^+ c, I = T^T D^{-1} T."""
    Dinv = np.diag(1.0 / q)
    I = T.T @ Dinv @ T
    Ipinv = pinv_hermitian(I)
    lam = Dinv @ T @ Ipinv @ c
    return lam, I, Ipinv


def main():
    rng = np.random.default_rng(20261129)
    rep = Report("v45b")

    d, r = 4, 3
    T, W, A = column_stochastic(rng, d, r)
    p = rng.random(d)
    p = p / p.sum()
    q = T @ p

    # ---------- A: convention ----------
    rep.close("A_col_sum_max_dev", float(np.abs(T.sum(axis=0) - 1.0).max()))
    rep.close("A_row_sum_max_dev", float(np.abs(T.sum(axis=1) - 1.0).max()))
    rep.close("A_q_sum", float(q.sum()))
    rep.close("A_q_min", float(q.min()))
    rep.close("A_rank_T", float(np.linalg.matrix_rank(T, tol=1e-9)))
    rep.check("A_is_column_stochastic",
              float(np.abs(T.sum(axis=0) - 1.0).max()) < 1e-12 and T.min() >= 0.0)
    rep.check("A_q_is_distribution",
              abs(q.sum() - 1.0) < 1e-12 and q.min() >= 0.0)
    rep.check("A_row_sums_not_one",
              float(np.abs(T.sum(axis=1) - 1.0).max()) > 1e-3)
    rep.check("A_rank_is_r", np.linalg.matrix_rank(T, tol=1e-9) == r)

    # ---------- B: identifiable case, c in range(T^T) ----------
    lam0 = rng.random(d)
    c = T.T @ lam0                       # in range(T^T) by construction
    R = float(c @ p)
    lam, I, Ipinv = min_var_weights(T, c, q)
    resid = float(np.abs(T.T @ lam - c).max())
    Veff = float(c @ Ipinv @ c - R * R)
    lamDlam = float(lam @ np.diag(q) @ lam)
    rep.close("B_max_residual", resid)
    rep.close("B_veff_formula", Veff)
    rep.close("B_lamDlam_minus_R2", lamDlam - R * R)
    rep.check("B_constraint_satisfied", resid < 1e-9)
    rep.check("B_identity_matches", abs(lamDlam - R * R - Veff) < 1e-9)

    n, reps = 20000, 2000
    draws = np.array([rng.multinomial(n, q) for _ in range(reps)], dtype=float) / n
    mc_var = float((draws @ lam).var(ddof=1))
    rep.close("B_mc_var", mc_var)
    rep.close("B_mc_var_times_n", mc_var * n)
    rep.close("B_mc_var_ratio", mc_var * n / Veff)
    rep.check("B_mc_matches_formula", abs(mc_var * n / Veff - 1.0) < 0.08)

    # optimality among feasible weights: perturbation must lie in ker(T^T)
    Tt = T.T
    proj = np.eye(d) - np.linalg.pinv(Tt, rcond=1e-12) @ Tt
    worst = 0.0
    best = 0.0
    checked = 0
    for _ in range(300):
        lam_alt = lam + proj @ rng.normal(size=d)
        if np.abs(Tt @ lam_alt - c).max() > 1e-9:
            continue
        checked += 1
        excess = float(lam_alt @ np.diag(q) @ lam_alt) - lamDlam
        worst = max(worst, excess)
        best = min(best, excess)
    rep.close("B_feasible_alternatives", float(checked))
    rep.close("B_min_excess_over_optimal", best)
    rep.close("B_max_excess_over_optimal", worst)
    rep.check("B_alternatives_checked", checked > 50)
    rep.check("B_no_feasible_beats_optimal", best >= -1e-12)
    rep.check("B_alternatives_are_worse", worst > 1e-6)

    # ---------- C: non-identifiable case ----------
    _, sA, VtA = np.linalg.svd(A)
    v = VtA[-1]                          # right null vector of A, hence of T
    rep.close("C_T_times_v_max", float(np.abs(T @ v).max()))
    c_in = T.T @ lam0
    c_in = c_in / np.linalg.norm(c_in)
    c_bad = v / np.linalg.norm(v) + 0.5 * c_in     # not in range(T^T)
    rep.check("C_bad_is_not_in_range",
              float(np.abs(T.T @ np.linalg.pinv(T.T, rcond=1e-12) @ c_bad - c_bad).max()) > 1e-6)
    lam_bad, _, Ipinv_bad = min_var_weights(T, c_bad, q)
    finite_val = float(c_bad @ Ipinv_bad @ c_bad)
    viol = float(np.abs(T.T @ lam_bad - c_bad).max())
    ls_resid = float(np.linalg.lstsq(T.T, c_bad, rcond=None)[1][0]
                     if np.linalg.lstsq(T.T, c_bad, rcond=None)[1].size else 0.0)
    rep.close("C_finite_number", finite_val)
    rep.close("C_constraint_violation", viol)
    rep.close("C_norm_c", float(np.linalg.norm(c_bad)))
    rep.check("C_number_is_finite_says_nothing", np.isfinite(finite_val))
    rep.check("C_constraint_violated", viol > 1e-6)

    eps = 0.01 * min(p[i] for i in range(d)) / max(abs(v).max(), 1e-12)
    p2 = p + eps * v
    R_a = float(c_bad @ p)
    R_b = float(c_bad @ p2)
    rep.close("C_q_gap", float(np.abs(T @ p2 - q).max()))
    rep.close("C_R_a", R_a)
    rep.close("C_R_b", R_b)
    rep.check("C_p2_is_distribution", abs(p2.sum() - 1.0) < 1e-12 and p2.min() >= -1e-15)
    rep.check("C_same_q_different_R", abs(R_a - R_b) > 1e-6)

    # ---------- D: concrete symmetric example, both conventions agree ----------
    Tsym = np.array([[0.5, 0.3, 0.2, 0.0],
                     [0.2, 0.4, 0.2, 0.2],
                     [0.2, 0.2, 0.4, 0.2],
                     [0.1, 0.1, 0.2, 0.6]])
    rep.check("D_both_conventions",
              float(np.abs(Tsym.sum(axis=0) - 1.0).max()) < 1e-9
              and float(np.abs(Tsym.sum(axis=1) - 1.0).max()) < 1e-9)
    p_sym = np.array([0.40, 0.30, 0.20, 0.10])
    q_sym = Tsym @ p_sym
    c_sym = np.array([1.0, 0.0, 0.0, 0.0])
    lam_sym, _, Ipinv_sym = min_var_weights(Tsym, c_sym, q_sym)
    R_sym = float(c_sym @ p_sym)
    V_sym = float(c_sym @ Ipinv_sym @ c_sym - R_sym * R_sym)
    rep.close("D_R", R_sym)
    rep.close("D_veff", V_sym)
    rep.close("D_constraint_residual", float(np.abs(Tsym.T @ lam_sym - c_sym).max()))
    rep.check("D_identifiable", float(np.abs(Tsym.T @ lam_sym - c_sym).max()) < 1e-9)

    out = os.path.join(HERE, "out", "v45b.json")
    rep.write(out)
    data = json.load(open(out, encoding="utf-8"))
    print("checks", data["n_checks"], "failed", data["n_failed"])
    sys.exit(0 if data["n_failed"] == 0 else 1)


if __name__ == "__main__":
    main()
