import json
import os
import sys
from itertools import combinations

import numpy as np

for _s in (sys.stdout, sys.stderr):
    if hasattr(_s, "reconfigure"):
        try:
            _s.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass

def atoms(m):
    return np.array([[(k >> i) & 1 for i in range(m)] for k in range(2 ** m)],
                    dtype=float)

def parity(m):
    z = atoms(m)
    return (-1.0) ** z.sum(axis=1)

def support_matrix(m, r):
    z = atoms(m)
    rows, labels = [], []
    for k in range(r + 1):
        for S in combinations(range(m), k):
            if len(S) == 0:
                rows.append(np.ones(2 ** m))
            else:
                rows.append(np.prod(z[:, list(S)], axis=1))
            labels.append(S)
    return np.array(rows), labels

def marginals(p, m, r):
    A, labels = support_matrix(m, r)
    return A @ p, A, labels

def fibre_bounds(p0, m):
    w = parity(m)
    even = w > 0
    odd = w < 0
    t_lo = -p0[even].min()
    t_hi = p0[odd].min()
    return t_lo, t_hi

class Report:

    def __init__(self, name):
        self.name = name
        self.checks = []
        self.claims = {}
        self.extra = {}

    def check(self, label, ok, detail=""):
        self.checks.append(dict(label=label, pass_=bool(ok), detail=str(detail)))
        print(("[PASS] " if ok else "[FAIL] ") + label + ("  " + str(detail) if detail else ""))
        return ok

    def close(self, label, value, nd=6):
        self.claims[label] = f"{float(value):.{nd}f}"
        print(f"  {label} = {self.claims[label]}")
        return value

    def note(self, key, value):
        self.extra[key] = value

    def write(self, path):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        payload = dict(
            script=self.name,
            n_checks=len(self.checks),
            n_failed=sum(1 for c in self.checks if not c["pass_"]),
            checks=self.checks,
            claims=self.claims,
            extra=self.extra,
        )
        with open(path, "w", encoding="utf-8") as f:
            json.dump(payload, f, ensure_ascii=False, indent=2)
        print(f"\nwrote {path}")
        print(f"{len(self.checks)} checks, {payload['n_failed']} failed")
        return payload
