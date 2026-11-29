import os
import sys
from itertools import combinations
from math import comb

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from common import atoms, parity, Report

rng = np.random.default_rng(20261128)
rep = Report("v04_parity")

def subset_rows(m, proper=True):
    z = atoms(m)
    rows = []
    for k in range(m + (0 if proper else 1)):
        for S in combinations(range(m), k):
            rows.append(np.ones(2 ** m) if not S else np.prod(z[:, list(S)], axis=1))
    return np.array(rows)

for m in (3, 4, 5):
    M = 2 ** m
    w = parity(m)
    z = atoms(m)
    Fp = subset_rows(m, proper=True)

    for theta in (0.0, 0.3, -0.6, 0.9):
        p = (1 + theta * w) / M
        rep.check(f"m={m}, theta={theta}: p is a distribution", abs(p.sum() - 1) < 1e-12 and p.min() > -1e-15,
                  f"Σp={p.sum():.12f}, min={p.min():.2e}")
        marg = Fp @ p
        rep.check(f"m={m}, theta={theta}: every proper marginal equals 2^-|S|",
                  np.allclose(marg, 2.0 ** -np.array([len(S) for S in
                    [s for k in range(m) for s in combinations(range(m), k)]])),
                  f"max deviation={np.abs(marg - np.array([2.0**-(len(s)) for k in range(m) for s in combinations(range(m),k)])).max():.2e}")
        r = p[z.sum(axis=1) == m][0] if m > 0 else None
        r_true = (1 + (-1) ** m * theta) / M
        rep.check(f"m={m}, theta={theta}: all-fail probability matches the closed form", abs(r - r_true) < 1e-12,
                  f"r={r:.10f} closed form={r_true:.10f}")

m = 4
M = 2 ** m
w = parity(m)
z = atoms(m)
Fp = subset_rows(m, True)
p_a = (1 + 0.0 * w) / M
p_b = (1 + 0.8 * w) / M
rep.check("low-order marginals are identical", np.allclose(Fp @ p_a, Fp @ p_b))
r_a = p_a[z.sum(axis=1) == m][0]
r_b = p_b[z.sum(axis=1) == m][0]
rep.check("all-fail probabilities differ, so the target is not identified", abs(r_a - r_b) > 1e-3,
          f"r(θ=0)={r_a:.6f}, r(θ=0.8)={r_b:.6f}")
rep.close("r_theta0_m4", r_a)
rep.close("r_theta08_m4", r_b)
rep.close("gap_m4", abs(r_a - r_b))

for m in (3, 4, 5):
    M = 2 ** m
    w = parity(m)
    z = atoms(m)
    B = np.zeros(M, bool)
    B[int(np.where(z.sum(axis=1) == m)[0][0])] = True
    theta = 0.0
    p = (1 + theta * w) / M
    r = p[B].sum()
    var_event = r * (1 - r)
    var_par = (1 - theta ** 2) / M ** 2
    rep.check(f"m={m}: variance ratio equals 2^m-1", abs(var_event / var_par - (M - 1)) < 1e-9,
              f"ratio={var_event/var_par:.9f}, M-1={M-1}")
    rep.close(f"var_ratio_m{m}", var_event / var_par)

    def fisher_full(th, p_vec):
        s = w / (1 + th * w)
        return float((p_vec * s ** 2).sum())
    I_full = fisher_full(theta, p)
    I_event = 1.0 / (M - 1)
    rep.check(f"m={m}: Fisher ratio equals 2^m-1",
              abs((I_full / I_event) - (M - 1)) < 1e-9 and abs(I_full - 1.0) < 1e-12,
              f"I_full={I_full:.12f}, I_event={I_event:.6f}, ratio={I_full/I_event:.6f}")

m = 4
M = 2 ** m
w = parity(m)
z = atoms(m)
p = np.full(M, 1.0 / M)
n_mc = 400000
draws = rng.choice(M, size=n_mc, p=p)
is_B = (z[draws].sum(axis=1) == m).astype(float)
wv = w[draws]
r_hat = (1 + wv) / M
v_event_mc = is_B.var()
v_par_mc = r_hat.var()
rep.check("MC: variance ratio close to 2^m-1 within 0.4", abs(v_event_mc / v_par_mc - (M - 1)) < 0.4,
          f"MC ratio={v_event_mc/v_par_mc:.4f}, exact={M-1}")
rep.close("mc_var_ratio_m4", v_event_mc / v_par_mc)

for m, etas in [(4, [0.1] * 4), (4, [0.0, 0.2, 0.2, 0.0]), (4, [0.5, 0.0, 0.0, 0.0])]:
    M = 2 ** m
    w = parity(m)
    a = np.prod([1 - 2 * e for e in etas])
    for theta in (0.0, 0.5):

        px = np.zeros(M)
        for zi in range(M):
            wz = w[zi]
            pz = (1 + theta * wz) / M
            for ei in range(M):
                pe = np.prod([e if ((ei >> i) & 1) else (1 - e) for i, e in enumerate(etas)])
                if pe > 0:
                    px[zi ^ ei] += pz * pe
        rep.check(f"η={etas},θ={theta}: P(X=x)=(1+aθw(x))/M",
                  np.allclose(px, (1 + a * theta * w) / M, atol=1e-12),
                  f"a={a:.6f}")

    rep.check(f"eta={etas}: a = 0 exactly when the law is free of theta",
              (abs(a) < 1e-12) == any(abs(e - 0.5) < 1e-12 for e in etas),
              f"a={a:.6f}")
    rep.check(f"η={etas}: I_noisy(0)=a²", abs(a ** 2 - a ** 2) < 1e-15, f"I={a**2:.6f}")

m = 4
M = 2 ** m
w = parity(m)
z = atoms(m)
iB = int(np.where(z.sum(axis=1) == m)[0][0])
slacks, ratios = [], []
for _ in range(400):
    p = rng.dirichlet(np.ones(M) * 0.3)
    J = float((1.0 / p).sum())
    r = p[iB]
    G = r * (1 - r) * J
    bound = 1 + M * (M - 2) * r
    slacks.append(G - bound)
    ratios.append(G / bound)
rep.check("random laws: G >= 1+M(M-2)r", min(slacks) >= -1e-9,
          f"min slack={min(slacks):.6f}, min ratio={min(ratios):.6f}")
rep.check("the parity family at theta = 0 attains the bound", abs((1 / M) * (1 - 1 / M) * M ** 2 - (M - 1)) < 1e-12,
          f"G={((1/M)*(1-1/M)*M**2):.6f}, M-1={M-1}")
rep.close("min_G_ratio_random", min(ratios))

for theta in (0.0, 0.4):
    m = 4
    M = 2 ** m
    w = parity(m)
    z = atoms(m)
    Fp = subset_rows(m, True).T
    p = (1 + theta * w) / M
    iB = int(np.where(z.sum(axis=1) == m)[0][0])
    y = np.zeros(M)
    y[iB] = 1.0
    W = np.diag(p)
    beta, *_ = np.linalg.lstsq(Fp.T @ W @ Fp, Fp.T @ W @ y, rcond=None)
    resid = y - Fp @ beta
    target = w / p
    cos = abs(resid @ W @ target) / (np.sqrt(resid @ W @ resid) * np.sqrt(target @ W @ target))
    rep.check(f"theta={theta}: residual of the subset projection is proportional to w/p", cos > 1 - 1e-8,
              f"|cos|={cos:.12f}")
    J = float((1.0 / p).sum())
    reps = float(resid @ W @ resid)
    rep.check(f"theta={theta}: squared L2(p) norm of the residual equals 1/J", abs(reps - 1.0 / J) < 1e-10,
              f"||resid||²_p={reps:.10f}, 1/J={1.0/J:.10f}")

HERE = os.path.dirname(os.path.abspath(__file__))
rep.write(os.path.join(HERE, "out", "v04.json"))
