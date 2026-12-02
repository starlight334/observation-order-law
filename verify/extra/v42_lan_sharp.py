"""Theorem 10: sharp constant for the lower bound via LAN + Gaussian shift.

Checks:
  A  KL quadratic: n * KL(q + h/sqrt n || q) -> ||h||^2_{q^-1} / 2
  B  LAN score: under q, log-likelihood ratio -> N(-||h||^2/2, ||h||^2)
  C  Gaussian shift: Bayes risk under N(0,tau^2) prior = sigma*sqrt(2k/pi), k=tau^2/(tau^2+sigma^2)
  D  Gaussian shift: linear estimator attains sigma*sqrt(2/pi) for every theta
  E  Achievability in the real model: sqrt(n) E|Rhat - R| -> sigma*sqrt(2/pi)
  F  Ratio to Theorem 9 constant sigma/(4 sqrt n)
  G  Asymptotic regime needs n >> 1/min_j p_j; compute min atom on the real caches
"""

import json
import math
import os
import sys

import numpy as np

sys.stdout.reconfigure(encoding="utf-8")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "verify_20261128"))
from common import Report  # noqa: E402

OUT = os.path.join(HERE, "out")
os.makedirs(OUT, exist_ok=True)

RNG = np.random.default_rng(20261129)


def channel(eta):
    return np.array([[1.0 - eta, eta], [eta, 1.0 - eta]])


def build(eta1, eta2):
    T = np.kron(channel(eta1), channel(eta2))
    c = np.zeros(4)
    c[3] = 1.0
    beta = np.linalg.solve(T.T, c)
    return T, c, beta


def kl(a, b):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    m = a > 0
    return float(np.sum(a[m] * np.log(a[m] / b[m])))


def main():
    rep = Report("v42_lan_sharp")
    eta = (0.10, 0.20)
    T, c, beta = build(*eta)
    p0 = np.array([0.40, 0.30, 0.20, 0.10])
    q = T @ p0
    R = float(c @ p0)
    sigma2 = float(np.sum(q * beta ** 2) - R ** 2)
    sigma = math.sqrt(sigma2)

    rep.close("sigma2", sigma2, 9)
    rep.close("sigma", sigma, 9)
    rep.close("R", R, 9)
    rep.close("gauss_abs_const", math.sqrt(2.0 / math.pi), 9)
    rep.close("sharp_lower", sigma * math.sqrt(2.0 / math.pi), 9)

    # direction with sum zero, normalised so that ||h||^2_{q^-1} = 1
    u = q * (beta - R)
    u = u / math.sqrt(float(np.sum(u ** 2 / q)))
    rep.check("direction_sum_zero", abs(float(np.sum(u))) < 1e-12,
              "1'h = %.3e" % float(np.sum(u)))
    rep.check("direction_norm_one", abs(float(np.sum(u ** 2 / q)) - 1.0) < 1e-12,
              "||h||^2_qinv = %.12f" % float(np.sum(u ** 2 / q)))

    # ---- A: KL is quadratic in 1/sqrt(n)
    row = []
    for n in (10, 100, 1000, 10000):
        qn = q + u / math.sqrt(n)
        row.append((n, n * kl(qn, q)))
    rep.check("A_kl_ratio_to_half", abs(row[-1][1] - 0.5) < 5e-3,
              "n*KL at n=10000 is %.9f (target 0.5)" % row[-1][1])
    rep.check("A_kl_monotone_in_n", all(row[i][1] <= row[i + 1][1] + 1e-12
                                        for i in range(len(row) - 1)),
              "n*KL: " + ", ".join("%.6f" % v for _, v in row))
    rep.close("A_kl_n10000", row[-1][1], 9)
    rep.close("A_kl_n10", row[0][1], 9)

    # ---- B: LAN, log-likelihood ratio under q
    n_lan = 2000
    reps = 20000
    qn = q + u / math.sqrt(n_lan)
    logr = np.log(qn / q)
    draws = RNG.multinomial(n_lan, q, size=reps).astype(float)
    lam = draws @ logr
    mean_lam = float(np.mean(lam))
    var_lam = float(np.var(lam))
    rep.close("B_lam_mean", mean_lam, 6)
    rep.close("B_lam_var", var_lam, 6)
    rep.check("B_lam_mean_near_minus_half", abs(mean_lam + 0.5) < 0.05,
              "mean %.6f vs -0.5" % mean_lam)
    rep.check("B_lam_var_near_one", abs(var_lam - 1.0) < 0.08,
              "var %.6f vs 1.0" % var_lam)

    # ---- C: Gaussian shift, Bayes risk under N(0, tau^2)
    gauss = math.sqrt(2.0 / math.pi)
    prior = []
    for tau in (0.001, 0.01, 0.1, 1.0, 10.0, 100.0, 1e4):
        k = tau ** 2 / (tau ** 2 + sigma2)
        prior.append((tau, sigma * math.sqrt(2.0 * k / math.pi)))
    rep.check("C_bayes_increasing", all(prior[i][1] <= prior[i + 1][1] + 1e-15
                                        for i in range(len(prior) - 1)),
              "Bayes risk rises with prior spread")
    rep.check("C_bayes_sup_equals_sharp",
              abs(prior[-1][1] - sigma * gauss) < 1e-8,
              "sup over priors %.9f vs sigma*sqrt(2/pi) %.9f"
              % (prior[-1][1], sigma * gauss))
    rep.close("C_bayes_tau1", prior[3][1], 9)
    rep.close("C_bayes_tau100", prior[5][1], 9)

    # ---- D: the linear estimator attains the constant for every theta
    th = np.array([-3.0, -1.0, 0.0, 0.7, 2.5])
    risks = []
    for t in th:
        z = RNG.normal(t, sigma, size=200000)
        risks.append(float(np.mean(np.abs(z - t))))
    worst = max(abs(r - sigma * gauss) for r in risks)
    rep.check("D_linear_attains", worst < 0.004,
              "max |risk - sigma*sqrt(2/pi)| over 5 thetas = %.6f" % worst)
    rep.close("D_risk_mean", float(np.mean(risks)), 6)

    # ---- E: achievability in the real model
    ach = []
    for n in (400, 1600, 6400, 25600):
        reps_e = 4000
        tot = 0.0
        hits = 0
        batch = 200
        left = reps_e
        while left > 0:
            b = min(batch, left)
            left -= b
            cnt = RNG.multinomial(n, q, size=b).astype(float)
            qhat = cnt / n
            rh = qhat @ beta
            tot += float(np.sum(np.abs(rh - R)))
            hits += b
        ach.append((n, math.sqrt(n) * tot / hits))
    rep.check("E_converges_up",
              all(ach[i][1] <= ach[i + 1][1] + 2e-3 for i in range(len(ach) - 1)),
              "sqrt(n)*E|Rhat-R|: " + ", ".join("%.6f" % v for _, v in ach))
    rep.check("E_matches_sharp_at_largest",
              abs(ach[-1][1] - sigma * gauss) < 0.02,
              "n=25600 gives %.6f vs %.6f" % (ach[-1][1], sigma * gauss))
    for n, v in ach:
        rep.close("E_sqrtn_abs_n%d" % n, v, 6)

    # ---- F: gap to Theorem 9
    ratio = 4.0 * math.sqrt(2.0 / math.pi)
    rep.check("F_theorem9_loose_by", 3.0 < ratio < 3.4,
              "sharp / Thm9 = %.6f" % ratio)
    rep.close("F_ratio_sharp_over_thm9", ratio, 6)
    rep.close("F_thm9_constant", sigma / 4.0, 9)

    # ---- G: regime n >> 1/min p
    Tinv_u = np.linalg.solve(T, u)
    n0 = (float(np.max(np.abs(Tinv_u))) / (2.0 * sigma * float(np.min(p0)))) ** 2
    pmin_syn = float(np.min(p0))
    rep.close("G_n0_synthetic", n0, 6)
    rep.close("G_pmin_synthetic", pmin_syn, 9)
    rep.close("G_inverse_pmin_synthetic", 1.0 / pmin_syn, 3)

    data_dir = os.path.abspath(os.path.join(
        HERE, "..", "..", "audit_before_fusion_20261126", "inputs", "实验数据"))
    names = ["pathmnist", "crc_val", "nct_crc"]
    files = {"pathmnist": "PathMNIST-7k_四个模型的封存预测缓存.npz",
             "crc_val": "CRC-VAL-7k_四个模型的封存预测缓存.npz",
             "nct_crc": "NCT-CRC-9k_四个模型的封存预测缓存.npz"}
    for nm in names:
        fp = os.path.join(data_dir, files[nm])
        if not os.path.exists(fp):
            rep.note("G_missing_" + nm, fp)
            continue
        z = np.load(fp)
        models = ["physics", "resnet18", "ctranspath", "phikon"]
        corr = np.stack([(z["pred_" + m] == z["y"]).astype(np.int8) for m in models], 1)
        codes = (corr @ (1 << np.arange(4))).astype(np.int64)
        cnt = np.bincount(codes, minlength=16).astype(float)
        prob = cnt / cnt.sum()
        nz = prob[prob > 0]
        pmin = float(np.min(nz))
        rep.close("G_pmin_" + nm, pmin, 9)
        rep.close("G_inverse_pmin_" + nm, 1.0 / pmin, 3)
        rep.note("G_n_" + nm, int(cnt.sum()))

    failed = sum(1 for x in rep.checks if not x["pass_"])
    print("checks=%d failed=%d" % (len(rep.checks), failed))
    rep.write(os.path.join(OUT, "v42.json"))
    sys.exit(0 if failed == 0 else 1)


if __name__ == "__main__":
    main()
