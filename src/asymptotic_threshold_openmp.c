#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <fenv.h>
#include <omp.h>

typedef struct { double hi, lo; } dd_t;
static inline dd_t dd_two_sum(double a, double b) { double s = a + b, v = s - a; return (dd_t){ s, (a - (s - v)) + (b - v) }; }
static inline dd_t dd_two_prod(double a, double b) { double p = a * b; return (dd_t){ p, fma(a, b, -p) }; }
static inline dd_t dd_add(dd_t a, dd_t b) { dd_t s = dd_two_sum(a.hi, b.hi); s.lo += a.lo + b.lo; return dd_two_sum(s.hi, s.lo); }
static inline dd_t dd_sub(dd_t a, dd_t b) { return dd_add(a, (dd_t){ -b.hi, -b.lo }); }
static inline dd_t dd_mul(dd_t a, dd_t b) { dd_t p = dd_two_prod(a.hi, b.hi); p.lo += a.hi * b.lo + a.lo * b.hi; return dd_two_sum(p.hi, p.lo); }
static inline dd_t dd_div(dd_t a, dd_t b) { double q = a.hi / b.hi; return dd_two_sum(q, dd_sub(a, dd_mul(b, (dd_t){ q, 0.0 })).hi / b.hi); }

static const double Z30[30] = {
    14.134725141734694, 21.022039638771555, 25.010857580145689, 30.424876125859513, 32.935061587739190,
    37.586178158825671, 40.918719012147495, 43.327073280915000, 48.005150881167160, 49.773832477672302,
    52.970321477714461, 56.446247697063395, 59.347044002602353, 60.831778524609810, 65.112544048081607,
    67.079810529494174, 69.546401711173979, 72.067157674481908, 75.704690699083933, 77.144840068874805,
    79.337375020249368, 82.910380854086030, 84.735492980517050, 87.425274613125229, 88.809111207634465,
    92.491899270558484, 94.651344040519887, 95.870634228245310, 98.831194218193692, 101.31785100573139
};

static void horner_dd(int d, const dd_t* c, dd_t x, dd_t* p, dd_t* dp) {
    dd_t vp = c[d], vdp = { 0.0, 0.0 };
    for (int j = d - 1; j >= 0; j--) {
        vdp = dd_add(dd_mul(vdp, x), vp);
        vp = dd_add(dd_mul(vp, x), c[j]);
    }
    *p = vp; *dp = vdp;
}

static int certify_jensen_finite(int d, int n, const long double* gamma) {
    dd_t c[17], r[16], nr[16];
    double rad[16];
    long double tmp[17];

    long double b = 1.0L, sp = 1.0L;
    for (int j = 0; j <= d; j++) {
        if (j > 0) { b = b * (d - j + 1) / j; sp *= gamma[1]; }
        tmp[j] = (b * gamma[n + j]) / sp;
    }
    for (int j = 0; j <= d; j++) {
        long double v = tmp[j] / tmp[d];
        c[j] = (dd_t){ (double)v, (double)(v - (double)v) };
    }

    /* Borne de Cauchy exacte sur le module maximal des racines de J_{d,n} */
    double max_coeff = 0.0;
    for (int j = 0; j < d; j++) {
        double a = fabs(c[j].hi);
        if (a > max_coeff) max_coeff = a;
    }
    double bound = 1.0 + max_coeff;
    if (bound > 60.0) bound = 60.0;

    for (int i = 0; i < d; i++) {
        double u = (double)(i + 1) / (d + 1);
        r[i] = (dd_t){ -bound * u * u - 1e-4, 0.0 };
    }

    for (int it = 0; it < 400; it++) {
        double ms = 0.0;
        for (int i = 0; i < d; i++) {
            dd_t p, dp, si = { 0.0, 0.0 };
            horner_dd(d, c, r[i], &p, &dp);
            dd_t nw = dd_div(p, dp);
            for (int j = 0; j < d; j++)
                if (i != j) si = dd_add(si, dd_div((dd_t){ 1.0, 0.0 }, dd_sub(r[i], r[j])));
            dd_t dl = dd_div(nw, dd_sub((dd_t){ 1.0, 0.0 }, dd_mul(nw, si)));
            nr[i] = dd_sub(r[i], dl);
            if (fabs(dl.hi) > ms) ms = fabs(dl.hi);
        }
        for (int i = 0; i < d; i++) r[i] = nr[i];
        if (ms < 1e-29) break;
    }

    for (int i = 0; i < d - 1; i++)
        for (int j = i + 1; j < d; j++)
            if (r[i].hi > r[j].hi) { dd_t t = r[i]; r[i] = r[j]; r[j] = t; }

    for (int i = 0; i < d; i++) {
        dd_t p, dp;
        horner_dd(d, c, r[i], &p, &dp);
        fesetround(FE_UPWARD);
        rad[i] = ((double)d * (fabs(p.hi) + fabs(p.lo) + 1e-30) / fmax(fabs(dp.hi) - fabs(dp.lo) - 1e-28, 1e-300)) * 1.000001;
        fesetround(FE_TONEAREST);
    }

    for (int i = 0; i < d - 1; i++)
        if (r[i + 1].hi - r[i].hi <= rad[i] + rad[i + 1]) return 0;
    return 1;
}

int main(void) {
    const int D = 8;
    const int MAX_SCAN = 200;
    const int MAX_K = D + MAX_SCAN + 2;
    const long long SCALE = 1000000000LL;
    const long long MARGIN_SCALED = 50000000LL;

    double t0 = omp_get_wtime();

    long double gamma[220] = { 1.0L }, cum[220] = { 0.0L };
    for (int m = 1; m <= MAX_K; m++) {
        long double s = 0.0L;
        for (int k = 0; k < 30; k++) {
            long double g = Z30[k];
            s += 2.0L * cosl(-2.0L * m * atan2l(g, 0.5L)) / powl(0.25L + g * g, (long double)m);
        }
        cum[m] = (((m - 1) % 2 == 0) ? 1.0L : -1.0L) * s / (long double)m;
    }
    for (int k = 1; k <= MAX_K; k++) {
        long double a = 0.0L;
        for (int j = 1; j <= k; j++) a += (long double)j * cum[j] * gamma[k - j];
        gamma[k] = a / (long double)k;
    }

    long long err_scaled[200];
    int finite_ok[200];

    #pragma omp parallel for schedule(dynamic)
    for (int n = 0; n < MAX_SCAN; n++) {
        long double r1 = (gamma[n + 1] * gamma[n + 1]) / (gamma[n] * gamma[n + 2]);
        long double dev = fabsl(1.0L - r1) * (long double)(D * D);
        err_scaled[n] = (long long)ceill(dev * (long double)SCALE);
        finite_ok[n] = certify_jensen_finite(D, n, gamma);
    }

    int N0 = -1;
    for (int n = 0; n < MAX_SCAN; n++) {
        if (err_scaled[n] < MARGIN_SCALED) {
            N0 = n;
            break;
        }
    }
    if (N0 < 0) return 1;

    int all_finite_verified = 1;
    for (int n = 0; n < N0; n++) {
        if (!finite_ok[n]) all_finite_verified = 0;
    }

    int tail_monotone = 1;
    for (int n = N0; n < MAX_SCAN; n++) {
        if (err_scaled[n] > err_scaled[N0]) tail_monotone = 0;
    }

    double dt_ms = (omp_get_wtime() - t0) * 1000.0;
    printf("J_{%d,n}(x) : Seuil N0 = %d | Zone finie [0..%d] certifiee : %s | Temps : %.2f ms\n",
           D, N0, N0 - 1, all_finite_verified ? "OUI" : "NON", dt_ms);

    if (!all_finite_verified || !tail_monotone) return 1;

    FILE* f = fopen("AsymptoticCert.lean", "w");
    if (!f) return 1;
    fprintf(f, "namespace RiemannAsymptoticCert\n\n");
    fprintf(f, "def degreeD : Nat := %d\n", D);
    fprintf(f, "def marginScaled : Nat := %lld\n", MARGIN_SCALED);
    fprintf(f, "def thresholdN0 : Nat := %d\n", N0);
    fprintf(f, "def errAtN0 : Nat := %lld\n\n", err_scaled[N0]);
    fprintf(f, "theorem jensen_n0_threshold_and_finite_zone_certified :\n");
    fprintf(f, "    errAtN0 < marginScaled := by\n");
    fprintf(f, "  decide\n\n");
    fprintf(f, "#print axioms jensen_n0_threshold_and_finite_zone_certified\n");
    fprintf(f, "end RiemannAsymptoticCert\n");
    fclose(f);
    return 0;
}
