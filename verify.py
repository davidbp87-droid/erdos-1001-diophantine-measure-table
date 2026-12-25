#!/usr/bin/env python3
"""Independent verification: exact Fraction interval union for N=100,200
(all A,c in results.csv), monotonicity in A and c, EST-regime sanity,
and a negative control (dropping coprimality must change the value)."""
import csv, math
from fractions import Fraction
from math import gcd

def S_exact(N, A, c, coprime=True):
    iv = []
    for y in range(N, int(c * N) + 1):
        for x in range(0, y + 1):
            if coprime and gcd(x, y) != 1:
                continue
            lo = Fraction(x, y) - A / (y * y)
            hi = Fraction(x, y) + A / (y * y)
            lo, hi = max(lo, Fraction(0)), min(hi, Fraction(1))
            if hi > lo:
                iv.append((lo, hi))
    iv.sort()
    total = Fraction(0); cl, cr = iv[0]
    for lo, hi in iv[1:]:
        if lo <= cr:
            cr = max(cr, hi)
        else:
            total += cr - cl; cl, cr = lo, hi
    return total + cr - cl

rows = list(csv.DictReader(open("results.csv")))
assert rows, "no rows"
checked = 0
for r in rows:
    N, A, c = int(r["N"]), Fraction(int(r["A_num"]), int(r["A_den"])), int(r["c"])
    S = float(r["S"])
    assert 0 < S <= 1, r
    if N in (100, 200):
        exact = S_exact(N, A, c)
        assert abs(float(exact) - S) < 5e-13, (r, float(exact))
        checked += 1
print(f"exact Fraction recomputation matched {checked} rows (N=100,200)")

# monotonicity in A (fixed N,c) and in c (fixed N,A)
from collections import defaultdict
by = defaultdict(list)
for r in rows:
    by[(r["N"], r["c"])].append((float(r["A_num"]) / float(r["A_den"]), float(r["S"])))
for k, v in by.items():
    v.sort(); assert all(v[i][1] <= v[i+1][1] + 1e-15 for i in range(len(v)-1)), k
by2 = defaultdict(dict)
for r in rows:
    by2[(r["N"], r["A_num"], r["A_den"])][int(r["c"])] = float(r["S"])
for k, v in by2.items():
    if 2 in v and 4 in v:
        assert v[4] >= v[2] - 1e-15, k
print("monotonicity in A and c: OK")

# EST regime: S(N) should approach 12 A log c / pi^2; check last N within 5%
for r in rows:
    if r["est_regime"] == "1" and int(r["N"]) >= 1600:
        assert abs(float(r["S"]) / float(r["f_est_EST"]) - 1) < 0.05, r
print("EST-regime convergence sanity: OK")

# negative control
s_cop = S_exact(100, Fraction(1, 4), 2, coprime=True)
s_all = S_exact(100, Fraction(1, 4), 2, coprime=False)
assert s_all > s_cop
print(f"negative control: non-coprime {float(s_all):.6f} > coprime {float(s_cop):.6f} OK")
print("ALL CHECKS PASS")
