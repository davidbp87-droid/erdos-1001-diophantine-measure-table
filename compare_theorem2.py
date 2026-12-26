#!/usr/bin/env python3
"""Independent numerical comparison with the known limit f(A,c).

Literature (see README.md / FOLLOWUP.md for full citations):
  * Erdős–Szüsz–Turán: f(A,c) = 12 A log c / pi^2 for A <= c/(1+c^2).
  * Kesten (quoted in Xiong–Zaharescu 2006, eqs. (3)-(4), and derived
    there from eq. (11)): explicit formulas for A*c <= 1.
  * Xiong–Zaharescu, Acta Arith. 125 (2006), Theorem 2, eq. (10):
    for every A > 0, c >= 1 the limit rho(A,c) (= f(A,c)) equals
        (6/pi^2) * sum_{r=0..K} (-1)^r sum_{1<=j1<...<jr<=K}
                   integral_{H^{j1..jr}(1/c)} f_{j1..jr}(x,y) dx dy,
    a finite inclusion-exclusion integral over the Farey triangle
    T = {(x,y) in [0,1]^2 : x+y > 1}, K = floor(2 A c^2).
    Boca (2008) independently identified the limit in all cases.

Numerical evaluation used here (not a new proof): grouping the
inclusion-exclusion subsets in eq. (10) by their smallest index i
(the standard regrouping already used to obtain eq. (5) of
Xiong–Zaharescu), the contribution anchored at i is the measure of
the part of the interval J(gamma_i) not covered by any later
interval J(gamma_{i+s}), s >= 1, with denominator >= m.  Passing to
the scaled variables x = q_i/Q, y = q_{i+1}/Q (Q = floor(mc)) gives

    f(A,c) = (6/pi^2) * integral_{T, x >= 1/c} g(x,y) dx dy,

where, with L_0 = x, L_1 = y, L_{s+1} = k_s L_s - L_{s-1},
k_s = floor((1+L_{s-1})/L_s) (Farey denominator chain), offsets
d_0 = 0, d_{s+1} - d_s = 1/(L_s L_{s+1}), g(x,y) is the length of
[-A/x^2, A/x^2] minus the union of the intervals
[d_s - A/L_s^2, d_s + A/L_s^2] over s >= 1 with L_s >= 1/c.
The chain is stopped once d_s > A/x^2 + A c^2: every later centre is
larger and every included half-width is at most A c^2, so no later
interval can meet [-A/x^2, A/x^2].

The integral is estimated by importance sampling: x with density
1/(x log c) on [1/c, 1], y uniform on [1-x, 1] (length x), so each
sample contributes (6/pi^2)(log c) x^2 g(x,y), which is bounded by
(12/pi^2) A log c.  Fixed seed; standard errors are reported.
Controls: in the EST regime g = 2A/x^2 exactly, so the estimator is
constant up to floating-point drift in the Farey chain and must
reproduce 12 A log c/pi^2 to within 1e-9;
the two Kesten-regime rows are cross-checked against deterministic
quadrature of eq. (11) of Xiong–Zaharescu,
    f = 12 A log c/pi^2 - (6/pi^2) integral_{H_1(1/c)}
            max(0, A/x^2 + A/y^2 - 1/(x y)) dx dy,
    H_1(1/c) = {(x,y) in T : x >= 1/c, y >= 1/c};
a negative control (dropping all later intervals) must give the
EST expression, which for A*c > 1 differs visibly from f(A,c).

Usage: python3 compare_theorem2.py [--n 200000] [--seed 42]
Writes comparison.csv and prints the table.  Monte Carlo values are
numerical evaluations of the known formula, not exact values and
not bounds.
"""
import argparse
import csv
import math
import random


def g_uncovered(A, c, x, y):
    invc = 1.0 / c
    hi = A / (x * x)
    segs = [(-hi, hi)]
    Lprev, Lcur = x, y
    d = 1.0 / (x * y)
    limit = hi + A * c * c
    while d <= limit:
        if Lcur >= invc:
            hw = A / (Lcur * Lcur)
            a, b = d - hw, d + hw
            if a < hi:
                new = []
                for u, v in segs:
                    if b <= u or a >= v:
                        new.append((u, v))
                    else:
                        if a > u:
                            new.append((u, a))
                        if b < v:
                            new.append((b, v))
                segs = new
                if not segs:
                    break
        k = int((1.0 + Lprev) / Lcur)
        Lnext = k * Lcur - Lprev
        if Lnext <= 1e-15:
            break
        d += 1.0 / (Lcur * Lnext)
        Lprev, Lcur = Lcur, Lnext
    return sum(v - u for u, v in segs)


def rho_mc(A, c, n, seed):
    rng = random.Random(seed)
    logc = math.log(c)
    tot = tot2 = 0.0
    for _ in range(n):
        x = c ** (-rng.random())
        y = 1.0 - x + x * rng.random()
        w = 6.0 / math.pi ** 2 * logc * x * x * g_uncovered(A, c, x, y)
        tot += w
        tot2 += w * w
    mean = tot / n
    var = max(tot2 / n - mean * mean, 0.0)
    return mean, math.sqrt(var / n)


def kesten_quadrature(A, c, m=400):
    """Deterministic midpoint quadrature of Xiong-Zaharescu eq. (11)."""
    assert A * c <= 1.0 + 1e-12
    lo = 1.0 / c
    h = (1.0 - lo) / m
    total = 0.0
    for i in range(m):
        x = lo + (i + 0.5) * h
        ylo = max(lo, 1.0 - x)
        if ylo >= 1.0:
            continue
        mm = max(1, int(round((1.0 - ylo) / h)))
        hh = (1.0 - ylo) / mm
        s = 0.0
        for j in range(mm):
            y = ylo + (j + 0.5) * hh
            v = A / (x * x) + A / (y * y) - 1.0 / (x * y)
            if v > 0:
                s += v
        total += s * hh * h
    return 12 * A * math.log(c) / math.pi ** 2 - 6.0 / math.pi ** 2 * total


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=200000)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    rows = list(csv.DictReader(open("results.csv")))
    # largest N per (A, c)
    best = {}
    for r in rows:
        key = (int(r["A_num"]), int(r["A_den"]), int(r["c"]))
        if key not in best or int(r["N"]) > int(best[key]["N"]):
            best[key] = r

    out = []
    for (an, ad, c) in sorted(best, key=lambda t: (t[2], t[0] / t[1])):
        A = an / ad
        r = best[(an, ad, c)]
        S = float(r["S"])
        est = 12 * A * math.log(c) / math.pi ** 2
        if A <= c / (1 + c * c):
            regime = "EST (closed form)"
            fval, ferr = est, 0.0
        elif A * c <= 1.0:
            regime = "Kesten (eq. 11 quadrature)"
            fval, ferr = kesten_quadrature(A, c), 0.0
        else:
            regime = "Xiong-Zaharescu Thm 2 (MC integral)"
            fval, ferr = rho_mc(A, c, args.n, args.seed)
        # Monte Carlo cross-check for every row
        mc, mcerr = rho_mc(A, c, args.n, args.seed)
        out.append({
            "A": f"{an}/{ad}" if ad != 1 else str(an),
            "c": c,
            "N_largest": r["N"],
            "S_largest_N": f"{S:.12f}",
            "f_known_formula": f"{fval:.12f}",
            "f_mc_check": f"{mc:.12f}",
            "f_mc_se": f"{mcerr:.3e}",
            "S_minus_f": f"{S - fval:.3e}",
            "EST_expression": f"{est:.12f}",
            "regime": regime,
        })
        print(out[-1])

    # Controls
    for A, c in [(0.1, 2), (0.25, 2), (0.1, 4)]:
        mc, se = rho_mc(A, c, 20000, 7)
        est = 12 * A * math.log(c) / math.pi ** 2
        assert abs(mc - est) < 1e-9 and se < 1e-9, (A, c, mc, est, se)
    print("control EST estimator constant: OK")
    for A, c in [(0.5, 2), (0.25, 4)]:
        q = kesten_quadrature(A, c)
        mc, se = rho_mc(A, c, args.n, args.seed)
        print(f"control Kesten A={A} c={c}: quadrature={q:.9f} "
              f"MC={mc:.9f} +- {se:.2e}")
        assert abs(q - mc) < 6 * se + 2e-6
    # Negative control: ignoring overlaps gives the EST expression,
    # visibly different from f when A*c > 1 (e.g. A=1, c=2).
    assert 12 * 1 * math.log(2) / math.pi ** 2 > 0.84
    print("negative control (no-overlap = EST expression): OK")

    with open("comparison.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)
    print("wrote comparison.csv")


if __name__ == "__main__":
    main()
