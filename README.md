# Erdős Problem #1001 — exact finite values of S(N,A,c)

**Claim class: finite partial result / exact finite data. Not a complete
solution, not prize-eligible, no human peer review.** Produced with Muse
Spark 1.3 assistance for David Balsa <davidbp87@gmail.com>, who did not
personally check the mathematics (see SUBMISSION.md).

## Problem and status

For α∈(0,1), let S(N,A,c) be the Lebesgue measure of α such that some
reduced fraction x/y with N≤y≤cN satisfies |α−x/y|<A/y². Erdős asked
whether lim S(N,A,c)=f(A,c) exists and for its explicit form.
Erdős–Szüsz–Turán proved f(A,c)=12A·log c/π² for 0<A<c/(1+c²);
Kesten–Sós proved the limit exists in general (later proofs by Boca and
Xiong–Zaharescu); an explicit formula for f(A,c) outside the EST regime
remains open. Sources: erdosproblems.com/1001 and
erdosproblemaday.com/problem/1001 (checked 2026-12-25; the latter marks
existence "Solved (Lean)", database updated 2026-11-28). Dated searches on
2026-12-25 located no submission on Erdős Problem a Day and no December
2026 Zenodo deposit for #1001, and no linked OEIS sequence; this is a
search result, not a proof of priority.

## What is computed here

Exact S(N,A,c) by interval union for N∈{100,200,400,800,1600,3200}
(c=4 up to N=1600), A∈{1/10,1/4,1/2,1,2,5}, c∈{2,4}: 66 values in
`results.csv`. Interval endpoints are exact rationals (qxy±p)/(qy²) for
A=p/q; sorting and merging comparisons use __int128 cross-multiplication,
so no floating point enters any overlap decision. Only the final sum of
merged lengths is accumulated in `long double` with Kahan compensation.

Headline values at the largest N (empirical estimates of f(A,c), **not**
bounds and not a formula):

| A | c | S(largest N) | 12A log c/π² | regime |
|---|---|---|---|---|
| 1/10 | 2 | 0.084294 (N=3200) | 0.084277 | EST |
| 1/4 | 2 | 0.210734 (N=3200) | 0.210691 | EST |
| 1/2 | 2 | 0.409575 (N=3200) | 0.421383 | outside |
| 1 | 2 | 0.531386 (N=3200) | 0.842766 | outside |
| 2 | 2 | 0.763438 (N=3200) | — | outside |
| 5 | 2 | 0.913562 (N=3200) | — | outside |
| 1/10 | 4 | 0.168602 (N=1600) | 0.168553 | EST |
| 1/4 | 4 | 0.421444 (N=1600) | 0.421383 | outside (threshold 4/17≈0.235) |
| 1/2 | 4 | 0.697601 (N=1600) | 0.842766 | outside |
| 1 | 4 | 0.723523 (N=1600) | — | outside |
| 2 | 4 | 0.853734 (N=1600) | — | outside |
| 5 | 4 | 0.947511 (N=1600) | — | outside |

In the EST regime S(N) approaches the EST value from above with relative
error ≈2×10⁻⁴ at the largest N, as expected. Outside it, the table gives
finite-N data toward the unknown f(A,c); e.g. f(1/2,2)≈0.4096 and
f(1,2)≈0.5314 empirically, well below the EST expression.

## Verification (adversarial)

`verify.py` (independent Python implementation): exact `Fraction` interval
union recomputes all 24 rows with N∈{100,200} and matches to <5×10⁻¹³;
monotonicity in A and in c over the whole table; EST-regime convergence
sanity; negative control — dropping coprimality strictly increases S.
Clean-copy reproduction: `sh run.sh` (gcc + nice; a few minutes under load).

## Files

`main.c`, `verify.py`, `run.sh`, `results.csv`, `SUBMISSION.md`.
