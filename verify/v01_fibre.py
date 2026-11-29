import os
import sys
from math import comb

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from common import atoms, fibre_bounds, parity, support_matrix, Report
from simplex import linprog_max, linprog_min

rng = np.random.default_rng(20261128)
rep = Report("v01_fibre")

for m in (3, 4, 5):
    N = 2 ** m
    A, labels = support_matrix(m, m - 1)
    w = parity(m)

    rank = np.linalg.matrix_rank(A, tol=1e-10)
    rep.check(f"m={m} rank(A)=2^m-1", rank == N - 1, f"rank={rank}, 2^m-1={N-1}")

    _, _, Vt = np.linalg.svd(A)
    null = Vt[-1]
    cos = abs(null @ w) / (np.linalg.norm(null) * np.linalg.norm(w))
    rep.check(f"m={m} kernel direction is proportional to (-1)^|z|", cos > 1 - 1e-10, f"|cos|={cos:.12f}")

    A_eq = np.vstack([A, np.ones((1, N))])

    for trial in range(6):
        p0 = rng.dirichlet(np.ones(N))
        y = A @ p0
        t_lo, t_hi = fibre_bounds(p0, m)
        g = t_hi - t_lo
        c = rng.normal(size=N)
        w_closed = abs(float(c @ w)) * g

        b_eq = np.append(y, 1.0)
        hi = linprog_max(c, A_eq=A_eq, b_eq=b_eq)
        lo = linprog_min(c, A_eq=A_eq, b_eq=b_eq)
        if hi['status'] == lo['status'] == 'optimal':
            w_lp = hi['obj'] - lo['obj']
            rep.check(f"m={m} trial{trial} closed-form width equals LP width",
                      abs(w_lp - w_closed) < 1e-7 * max(1.0, abs(w_closed)),
                      f"closed={w_closed:.10f} lp={w_lp:.10f}")
        else:
            rep.check(f"m={m} trial{trial} LP solved", False,
                      f"{hi['status']}/{lo['status']}")

        t = rng.uniform(t_lo, t_hi)
        rep.check(f"m={m} trial{trial} p0+tw still meets all low-order moments",
                  np.allclose(A @ (p0 + t * w), y, atol=1e-12))

    p0 = rng.dirichlet(np.ones(N))
    t_lo, t_hi = fibre_bounds(p0, m)
    rep.check(f"m={m} one atom is zero at each end of the fibre",
              abs((p0 + t_lo * w).min()) < 1e-12
              and abs((p0 + t_hi * w).min()) < 1e-12)

    p0 = rng.dirichlet(np.ones(N))
    p0[int(np.where(w > 0)[0][0])] = 0.0
    p0 = p0 / p0.sum()
    t_lo, t_hi = fibre_bounds(p0, m)
    g = t_hi - t_lo
    rep.check(f"m={m} zero atom yet gap > 0", g > 1e-6, f"g={g:.6f}")

    c = np.zeros(N)
    c[int(np.where(w > 0)[0][0])] = 1.0
    c[int(np.where(w < 0)[0][0])] = 1.0
    b_eq = np.append(A @ p0, 1.0)
    hi = linprog_max(c, A_eq=A_eq, b_eq=b_eq)
    lo = linprog_min(c, A_eq=A_eq, b_eq=b_eq)
    ok = hi['status'] == lo['status'] == 'optimal'
    w_lp = (hi['obj'] - lo['obj']) if ok else float('nan')
    rep.check(f"m={m} target with c'w = 0 has LP width zero", ok and abs(w_lp) < 1e-9,
              f"c'w={c@w:.2e}, g={g:.6f}, lp_width={w_lp:.2e}")

for m in (3, 4):
    N = 2 ** m
    p0 = np.full(N, 1.0 / N)
    t_lo, t_hi = fibre_bounds(p0, m)
    g = t_hi - t_lo
    rep.close(f"g_uniform_m{m}", g)
    c = np.zeros(N)
    c[0] = 1.0
    rep.close(f"width_atom0_uniform_m{m}", abs(float(c @ parity(m))) * g)

print("\n--- fibre dimension ---")
for m in (3, 4, 5):
    N = 2 ** m
    dims = {}
    for r in range(m):
        Ar, _ = support_matrix(m, r)
        dims[r] = int(N - np.linalg.matrix_rank(Ar, tol=1e-10))
    rep.note(f"fibre_dim_m{m}", dims)
    print(f"m={m}: " + ", ".join(f"r={k}:{v}" for k, v in dims.items()))
    for r in range(m):
        measured = dims[r]
        cand_a = N - 1 - sum(comb(m, k) for k in range(r + 1))
        cand_b = N - sum(comb(m, k) for k in range(r + 1))
        rep.check(f"m={m}, r={r} dimension = 2^m - sum C(m,k)", measured == cand_b,
                  f"measured={measured}, 2^m-sum={cand_b}, 2^m-1-sum={cand_a}")

HERE = os.path.dirname(os.path.abspath(__file__))
rep.write(os.path.join(HERE, "out", "v01.json"))
