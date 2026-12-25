// Exact measure S(N,A,c) for Erdos problem #1001 by interval union.
// Intervals: (x/y - A/y^2, x/y + A/y^2) intersect (0,1), gcd(x,y)=1,
// N <= y <= cN, 0<=x<=y.  A=p/q rational.  Endpoints are exact rationals
// (q*x*y -+ p)/(q*y*y); sorting/merging comparisons use __int128 cross
// multiplication, so no floating point enters the combinatorial decisions.
// Only the final sum of merged lengths is accumulated in long double.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef struct { int64_t ln, ld, rn, rd; } Interval;
static Interval *iv;
static size_t niv, cap;

static int cmp_iv(const void *a, const void *b) {
    const Interval *A = a, *B = b;
    __int128 l = (__int128)A->ln * B->ld, r = (__int128)B->ln * A->ld;
    if (l != r) return l < r ? -1 : 1;
    l = (__int128)A->rn * B->rd; r = (__int128)B->rn * A->rd;
    if (l != r) return l < r ? -1 : 1;
    return 0;
}
static long gcdl(long a, long b){ while(b){ long t=a%b; a=b; b=t;} return a; }

static long double measure(long N, long p, long q, long cnum, long cden, size_t *nfrac) {
    long ymax = (long)((__int128)cnum * N / cden);
    niv = 0;
    for (long y = N; y <= ymax; y++) {
        for (long x = 0; x <= y; x++) {
            if (gcdl(x, y) != 1) continue;
            int64_t den = (int64_t)q * y * y;
            int64_t ln = (int64_t)q * x * y - p;
            int64_t rn = (int64_t)q * x * y + p;
            if (rn <= 0 || ln >= den) continue;          // outside (0,1)
            if (ln < 0) { ln = 0; }
            if (rn > den) { rn = den; }
            if (niv == cap) { cap = cap ? cap*2 : 1<<20; iv = realloc(iv, cap*sizeof *iv); if(!iv){perror("realloc"); exit(1);} }
            iv[niv++] = (Interval){ln, den, rn, den};
        }
    }
    *nfrac = niv;
    qsort(iv, niv, sizeof *iv, cmp_iv);
    long double total = 0, comp = 0;
    int64_t cln = iv[0].ln, cld = iv[0].ld, crn = iv[0].rn, crd = iv[0].rd;
    for (size_t i = 1; i < niv; i++) {
        __int128 l = (__int128)iv[i].ln * crd, r = (__int128)crn * iv[i].ld;
        if (l <= r) { // overlap/touch: extend right end if needed
            __int128 l2 = (__int128)iv[i].rn * crd, r2 = (__int128)crn * iv[i].rd;
            if (l2 > r2) { crn = iv[i].rn; crd = iv[i].rd; }
        } else {
            long double len = (long double)crn/crd - (long double)cln/cld;
            long double t = total + len; comp += (fabsl(total) >= fabsl(len)) ? (total-t)+len : (len-t)+total; total = t;
            cln = iv[i].ln; cld = iv[i].ld; crn = iv[i].rn; crd = iv[i].rd;
        }
    }
    long double len = (long double)crn/crd - (long double)cln/cld;
    total += len + comp;
    return total;
}

int main(void) {
    // A values p/q and c values
    long As[][2] = {{1,10},{1,4},{1,2},{1,1},{2,1},{5,1}};
    long cs[][2] = {{2,1},{4,1}};
    long Ns[] = {100,200,400,800,1600,3200};
    printf("N,A_num,A_den,c,S,f_est_EST,est_regime,n_intervals\n");
    const long double pi = acosl(-1.0L);
    for (int ci = 0; ci < 2; ci++)
      for (int ai = 0; ai < 6; ai++)
        for (int ni = 0; ni < 6; ni++) {
            long N = Ns[ni], p = As[ai][0], q = As[ai][1], cn = cs[ci][0], cd = cs[ci][1];
            if (N == 3200 && cn == 4) continue; // keep runtime/memory bounded
            size_t nf; long double S = measure(N, p, q, cn, cd, &nf);
            long double A = (long double)p/q, c = (long double)cn/cd;
            long double fest = 12.0L*A*logl(c)/(pi*pi);
            int regime = (A < c/(1+c*c)) ? 1 : 0;
            printf("%ld,%ld,%ld,%ld,%.15Lf,%.15Lf,%d,%zu\n", N, p, q, cn, S, fest, regime, nf);
            fflush(stdout);
        }
    return 0;
}
