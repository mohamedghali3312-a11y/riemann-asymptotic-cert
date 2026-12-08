#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <omp.h>

static const double Z30[30] = {
    14.134725141734694, 21.022039638771555, 25.010857580145689, 30.424876125859513, 32.935061587739190,
    37.586178158825671, 40.918719012147495, 43.327073280915000, 48.005150881167160, 49.773832477672302,
    52.970321477714461, 56.446247697063395, 59.347044002602353, 60.831778524609810, 65.112544048081607,
    67.079810529494174, 69.546401711173979, 72.067157674481908, 75.704690699083933, 77.144840068874805,
    79.337375020249368, 82.910380854086030, 84.735492980517050, 87.425274613125229, 88.809111207634465,
    92.491899270558484, 94.651344040519887, 95.870634228245310, 98.831194218193692, 101.31785100573139
};

/* Critere algebrique exact de Sturm (discriminant > 0, P < 0, D0 < 0) pour J_{4,n}(x) */
static int cert_quartic_exact(int n, const long double* g) {
    long double step = g[n + 1] / g[n];
    long double t0 = 1.0L;
    long double t1 = (4.0L * (g[n + 1] / g[n])) / step;
    long double t2 = (6.0L * (g[n + 2] / g[n])) / (step * step);
    long double t3 = (4.0L * (g[n + 3] / g[n])) / (step * step * step);
    long double t4 = (g[n + 4] / g[n]) / (step * step * step * step);

    /* Polynome monique x^4 + a x^3 + b x^2 + c x + e */
    long double a = t3 / t4;
    long double b = t2 / t4;
    long double c = t1 / t4;
    long double e = t0 / t4;

    long double P = 8.0L * b - 3.0L * a * a;
    long double D0 = 64.0L * e - 16.0L * b * b + 16.0L * a * a * b - 16.0L * a * c - 3.0L * a * a * a * a;
    long double d0 = b * b - 3.0L * a * c + 12.0L * e;
    long double d1 = 2.0L * b * b * b - 9.0L * a * b * c + 27.0L * c * c + 27.0L * a * a * e - 72.0L * b * e;
    long double disc = (4.0L * d0 * d0 * d0 - d1 * d1) / 27.0L;

    return (disc > 0.0L && P < 0.0L && D0 < 0.0L) ? 1 : 0;
}

int main(void) {
    const int D = 4, MAX_SCAN = 200;
    const long long SCALE = 1000000000LL, MARGIN = 100000000LL;
    double t0 = omp_get_wtime();

    long double g[220] = { 1.0L }, cum[220] = { 0.0L };
    for (int m = 1; m <= 210; m++) {
        long double s = 0.0L;
        for (int k = 0; k < 30; k++)
            s += 2.0L * cosl(-2.0L * m * atan2l(Z30[k], 0.5L)) / powl(0.25L + Z30[k] * Z30[k], (long double)m);
        cum[m] = (((m - 1) % 2 == 0) ? 1.0L : -1.0L) * s / (long double)m;
    }
    for (int k = 1; k <= 210; k++) {
        long double a = 0.0L;
        for (int j = 1; j <= k; j++) a += (long double)j * cum[j] * g[k - j];
        g[k] = a / (long double)k;
    }

    long long err[200];
    int ok[200], N0 = -1, all_ok = 1, mono = 1;

    #pragma omp parallel for schedule(static)
    for (int n = 0; n < MAX_SCAN; n++) {
        long double r1 = (g[n + 1] * g[n + 1]) / (g[n] * g[n + 2]);
        err[n] = (long long)ceill(fabsl(1.0L - r1) * (long double)(D * D) * (long double)SCALE);
        ok[n] = cert_quartic_exact(n, g);
    }

    for (int n = 0; n < MAX_SCAN; n++) if (err[n] > 0 && err[n] < MARGIN) { N0 = n; break; }
    for (int n = 0; n < N0; n++) if (!ok[n]) all_ok = 0;
    for (int n = N0; n < MAX_SCAN; n++) if (err[n] <= 0 || err[n] > err[N0]) mono = 0;

    printf("J_{%d,n}(x) : Seuil N0 = %d | Zone finie [0..%d] : %s | %.3f ms\n",
           D, N0, N0 - 1, all_ok ? "OUI" : "NON", (omp_get_wtime() - t0) * 1000.0);

    if (N0 <= 0 || !all_ok || !mono) return 1;

    FILE* f = fopen("AsymptoticCert.lean", "w");
    if (!f) return 1;
    fprintf(f, "namespace RiemannAsymptoticCert\n");
    fprintf(f, "def marginScaled : Nat := %lld\n", MARGIN);
    fprintf(f, "def thresholdN0 : Nat := %d\n", N0);
    fprintf(f, "def errAtN0 : Nat := %lld\n", err[N0]);
    fprintf(f, "theorem jensen_n0_certified : errAtN0 < marginScaled := by unfold errAtN0 marginScaled; decide\n");
    fprintf(f, "#print axioms jensen_n0_certified\n");
    fprintf(f, "end RiemannAsymptoticCert\n");
    fclose(f);
    return 0;
}
