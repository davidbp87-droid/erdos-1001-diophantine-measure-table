# Follow-up correction — Erdős #1001 (2026-12-26)

**Claim class unchanged: finite partial result / exact finite data.
Not a complete solution, not prize-eligible, no human peer review.**
Prepared for David Balsa <davidbp87@gmail.com> with Muse Spark 1.3
(Meta) assistance; David Balsa did not personally check the
mathematics; consent to submit: yes.

## Correction: explicit formulas for f(A,c) were already known

The original README said "an explicit formula for f(A,c) outside
the EST regime remains open" and described the table as "finite-N
data toward the unknown f(A,c)". **That was wrong and is
withdrawn.** The referee (submission 79b4x0, reviewed 2026-12-26)
is correct: existence and explicit forms of the limit are in the
literature, and this package's 66 exact finite values S(N,A,c) are
a numerical illustration of known formulas. No novelty is claimed
for the limit, its existence, or its explicit form; novelty, if
any, is only for the finite table as far as the dated searches in
README.md could determine, which is not a proof of priority.

### Literature, as inspected on 2026-12-26

- Erdős–Szüsz–Turán: f(A,c) = 12A·log c/π² for A ≤ c/(1+c²)
  (eq. (1) of Xiong–Zaharescu below).
- Kesten: explicit formulas for A·c ≤ 1, namely for
  c/(1+c²) ≤ A ≤ min(1/2, 1/c) (eq. (3)) and for 1/2 ≤ A ≤ 1/c
  (eq. (4)), as quoted in the introduction of Xiong–Zaharescu and
  derived by them from their eq. (11). Kesten–Sós proved existence
  for all A>0, c≥1 without explicit formulas in general.
- Xiong & Zaharescu, *A problem of Erdős-Szüsz-Turán on
  diophantine approximation*, Acta Arithmetica 125 (2006),
  163–177. Author PDF inspected:
  https://www.math.hkust.edu.hk/~mamsxiong/xz1.pdf — introduction:
  "The first goal for us is to give another proof of the existence
  of the limit (2) for all α > 0, c ≥ 1, and along the way obtain
  explicit formulas to compute it. This is Theorem 2 in Section 4."
  Theorem 2 (eq. (10)): the limit ρ(A,c) (= f(A,c)) equals
  (6/π²)·Σ_{r=0..K} (−1)^r Σ_{1≤j₁<…<j_r≤K}
  ∫∫_{H^{j₁…j_r}(1/c)} f_{j₁…j_r}(x,y) dx dy, a finite
  inclusion–exclusion integral over the Farey triangle
  T={(x,y)∈[0,1]²: x+y>1}, K=⌊2Ac²⌋, with f and H defined in
  their §4. This is an explicit formula, though not an elementary
  closed form for large A·c.
- Boca, *A problem of Erdős, Szüsz and Turán concerning
  diophantine approximations*, Int. J. Number Theory 4 (2008),
  691–708, DOI 10.1142/S1793042108001626: abstract (University of
  Illinois Experts record, inspected 2026-12-26) states the limit
  was "explicitly computed when Ac ≤ 1 by Kesten" and "We give a
  complete solution proving directly the existence of this limit
  and identifying it in all cases." We did not inspect Boca's full
  text or formulas; the comparison below uses Xiong–Zaharescu.

## Comparison of every row with the known f(A,c)

`compare_theorem2.py` (new, independent of `main.c`/`verify.py`)
writes `comparison.csv`. For each (A,c) it compares S at the
largest tabulated N with f(A,c) obtained from the literature:
EST closed form in the EST regime; deterministic quadrature of
Xiong–Zaharescu eq. (11),
f = 12A·log c/π² − (6/π²)∫∫_{H₁(1/c)} max(0, A/x²+A/y²−1/(xy)) dx dy,
H₁(1/c)={(x,y)∈T: x≥1/c, y≥1/c}, in the Kesten regime A·c≤1;
and, for A·c>1, seeded Monte Carlo evaluation of the Theorem 2
integral regrouped by smallest inclusion–exclusion index (the
anchored contribution is the part of the first interval not
covered by later intervals; see the script docstring for the exact
transform and the chain-stopping bound). Monte Carlo values are
numerical evaluations with standard errors, not exact values and
not bounds. Run reported here: `--n 400000 --seed 42`, `nice -n 10`.

| A | c | S(largest N) | f(A,c) known formula | MC s.e. | S−f | regime |
|---|---|---|---|---|---|---|
| 1/10 | 2 | 0.084294 (N=3200) | 0.084277 | 4.453e-10 | 1.693e-05 | EST (closed form) |
| 1/4 | 2 | 0.210734 (N=3200) | 0.210691 | 0.000e+00 | 4.233e-05 | EST (closed form) |
| 1/2 | 2 | 0.409575 (N=3200) | 0.409500 | 3.229e-05 | 7.483e-05 | Kesten (eq. 11 quadrature) |
| 1 | 2 | 0.531386 (N=3200) | 0.531020 | 3.532e-04 | 3.659e-04 | Xiong-Zaharescu Thm 2 (MC integral) |
| 2 | 2 | 0.763438 (N=3200) | 0.762199 | 8.465e-04 | 1.239e-03 | Xiong-Zaharescu Thm 2 (MC integral) |
| 5 | 2 | 0.913562 (N=3200) | 0.912756 | 1.280e-03 | 8.065e-04 | Xiong-Zaharescu Thm 2 (MC integral) |
| 1/10 | 4 | 0.168602 (N=1600) | 0.168553 | 8.905e-10 | 4.879e-05 | EST (closed form) |
| 1/4 | 4 | 0.421444 (N=1600) | 0.421323 | 2.921e-06 | 1.207e-04 | Kesten (eq. 11 quadrature) |
| 1/2 | 4 | 0.697601 (N=1600) | 0.697827 | 2.836e-04 | -2.258e-04 | Xiong-Zaharescu Thm 2 (MC integral) |
| 1 | 4 | 0.723523 (N=1600) | 0.724359 | 6.369e-04 | -8.360e-04 | Xiong-Zaharescu Thm 2 (MC integral) |
| 2 | 4 | 0.853734 (N=1600) | 0.854952 | 1.163e-03 | -1.218e-03 | Xiong-Zaharescu Thm 2 (MC integral) |
| 5 | 4 | 0.947511 (N=1600) | 0.945631 | 1.837e-03 | 1.880e-03 | Xiong-Zaharescu Thm 2 (MC integral) |

Controls in the script: (i) in the EST regime the estimator is
constant up to floating-point drift and reproduces 12A·log c/π² to
<10⁻⁹; (ii) Monte Carlo agrees with the Kesten eq. (11) quadrature
at (A,c)=(1/2,2) and (1/4,4) — quadrature gives f(1/2,2)=0.409500
and f(1/4,4)=0.421323, matching the referee's 0.40950 and 0.42132,
against table values S(3200,1/2,2)=0.409575 and
S(1600,1/4,4)=0.421444; (iii) negative control: dropping all
overlaps gives the EST expression (e.g. 0.842766 at A=1,c=2),
visibly different from f(1,2)≈0.531. In every row S(largest N) is
close to the known f(A,c) (differences in `comparison.csv`),
consistent with convergence to the known limit; no row is evidence
for or against the literature formulas beyond that consistency.

## What remains claimed

Only the exact finite table `results.csv` (66 values, verified as
described in README.md) and this comparison. The limit f(A,c), its
existence and its explicit forms are prior literature as cited
above. This is a finite partial result, not a solution of #1001
and not prize-eligible.
