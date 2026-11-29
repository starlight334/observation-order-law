import os
import sys

import numpy as np

sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from common import Report
from simplex import linprog_min, linprog_max

DATA = os.path.abspath(os.path.join(HERE, "..", "data"))

MODELS = ["physics", "resnet18", "ctranspath", "phikon"]
DATASETS = [
    ("pathmnist", "pathmnist_predictions.npz"),
    ("crc_val", "crc_val_predictions.npz"),
    ("nct_crc", "nct_crc_predictions.npz"),
]
M = len(MODELS)
NPAT = 2 ** M

def load(fname):
    z = np.load(os.path.join(DATA, fname))
    y = z["y"]
    wrong = np.stack([z["pred_" + k] != y for k in MODELS], axis=1).astype(np.int64)
    return wrong

def empirical(wrong):
    idx = wrong.dot(1 << np.arange(wrong.shape[1]))
    counts = np.bincount(idx, minlength=NPAT).astype(float)
    return counts / counts.sum(), counts

def width_at(p, r):
    rows = []
    for S in range(1, NPAT):
        if bin(S).count("1") <= r:
            rows.append([1.0 if (z & S) == S else 0.0 for z in range(NPAT)])
    A = np.array(rows)
    b = A.dot(p)
    Aeq = np.vstack([A, np.ones((1, NPAT))])
    beq = np.append(b, 1.0)
    c = np.zeros(NPAT)
    c[NPAT - 1] = 1.0
    lo = linprog_min(c, A_eq=Aeq, b_eq=beq)
    hi = linprog_max(c, A_eq=Aeq, b_eq=beq)
    if lo["status"] != "optimal" or hi["status"] != "optimal":
        return None
    return float(hi["obj"] - lo["obj"])

def main():
    rep = Report("v35_real_data")

    for tag, fname in DATASETS:
        path = os.path.join(DATA, fname)
        if not os.path.exists(path):
            rep.note("missing_" + tag, fname)
            continue

        wrong = load(fname)
        n = wrong.shape[0]
        p, counts = empirical(wrong)
        rep.note("n_" + tag, int(n))

        R = float(p[NPAT - 1])
        indep = float(np.prod(wrong.mean(axis=0)))
        rep.close(tag + "_all_fail_rate", R)
        rep.close(tag + "_independent_baseline", indep)
        rep.close(tag + "_ratio", R / indep)

        w = {}
        for r in (1, 2, 3):
            val = width_at(p, r)
            w[r] = val
            rep.close(f"{tag}_width_r{r}", val if val is not None else float("nan"))

        even = [p[z] for z in range(NPAT) if bin(z).count("1") % 2 == 0]
        odd = [p[z] for z in range(NPAT) if bin(z).count("1") % 2 == 1]
        rep.close(tag + "_min_even", min(even))
        rep.close(tag + "_min_odd", min(odd))
        rep.close(tag + "_closed_form_sum", min(even) + min(odd))

        empty = [z for z in range(NPAT) if counts[z] == 0]
        zero_even = any(bin(z).count("1") % 2 == 0 for z in empty)
        zero_odd = any(bin(z).count("1") % 2 == 1 for z in empty)
        rep.note(tag + "_n_empty_patterns", len(empty))
        rep.check(tag + ": gap vanishes iff both parity classes hit a zero pattern",
                  (w[3] < 1e-12) == (zero_even and zero_odd),
                  f"gap {w[3]:.9f} zero_even {zero_even} zero_odd {zero_odd}")
        rep.check(tag + ": width non-increasing in order",
                  w[1] >= w[2] - 1e-9 and w[2] >= w[3] - 1e-9,
                  f"{w[1]:.6f} >= {w[2]:.6f} >= {w[3]:.6f}")
        rep.check(tag + ": closed form equals LP width at r = m-1",
                  abs((min(even) + min(odd)) - w[3]) < 1e-7,
                  f"{min(even) + min(odd):.9f} vs {w[3]:.9f}")
        rep.check(tag + ": width at r = m-1 below 2^(1-m)",
                  w[3] <= 0.5 + 1e-12, f"{w[3]:.6f}")

    rep.write(os.path.join(HERE, "out", "v35.json"))

if __name__ == "__main__":
    main()
