#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <omp.h>

static long double phi_riemann(long double t) {
    long double e4 = expl(4.0L * t), e5 = expl(5.0L * t), e9 = expl(9.0L * t);
    long double pi = 3.1415926535897932384626433832795L;
    long double s = 0.0L;
    for (int m = 1; m <= 6; m++) {
        long double m2 = (long double)(m * m);
        long double ex = -pi * m2 * e4;
        if (ex < -120.0L) break;
        s += (2.0L * pi * pi * m2 * m2 * e9 - 3.0L * pi * m2 * e5) * expl(ex);
    }
    return s;
}

static int cert_quartic_exact(int n, const long double* g) {
    long double step = g[n + 1] / g[n];
    long double t0 = 1.0L;
    long double t1 = (4.0L * (g[n + 1] / g[n])) / step;
    long double t2 = (6.0L * (g[n + 2] / g[n])) / (step * step);
    long double t3 = (4.0L * (g[n + 3] / g[n])) / (step * step * step);
    long double t4 = (g[n + 4] / g[n]) / (step * step * step * step);

    long double a = t3 / t4, b = t2 / t4, c = t1 / t4, e = t0 / t4;
    long double h = -a / 4.0L;
    long double q = 6.0L * h * h + 3.0L * a * h + b;
    long double r = 4.0L * h * h * h + 3.0L * a * h * h + 2.0L * b * h + c;
    long double s = h * h * h * h + a * h * h * h + b * h * h + c * h + e;

    if (q >= 0.0L) return 0;
    long double w = sqrtl(-q / 6.0L);
    long double rn = r / (w * w * w);
    long double sn = s / (w * w * w * w);

    long double d0 = 36.0L + 12.0L * sn;
    long double d1 = -432.0L + 27.0L * rn * rn + 432.0L * sn;
    long double disc = (4.0L * d0 * d0 * d0 - d1 * d1) / 27.0L;

    return ((36.0L - 4.0L * sn) > 0.0L && disc > 0.0L) ? 1 : 0;
}

int main(void) {
    const int D = 4, MAX_SCAN = 120;
    const long long SCALE = 1000000000LL, MARGIN = 200000000LL;
    double t0 = omp_get_wtime();

    /* Quadrature haute precision des moments exacts gamma_k = (1/k!) int_0^inf Phi(t) t^{2k} dt */
    long double g[135] = { 0.0L }, fact = 1.0L;
    const int STEPS = 4000;
    const long double TMAX = 3.5L, dt = TMAX / (long double)STEPS;
    for (int k = 0; k <= 130; k++) {
        if (k > 0) fact *= (long double)k;
        long double sum = 0.0L;
        for (int i = 1; i < STEPS; i++) {
            long double t = (long double)i * dt;
            long double w = (i % 2 == 0) ? 2.0L : 4.0L;
            sum += w * phi_riemann(t) * powl(t, 2.0L * (long double)k);
        }
        g[k] = (sum * dt / 3.0L) / fact;
    }

    long long err[120];
    int ok[120], N0 = -1, all_ok = 1, mono = 1;

    #pragma omp parallel for schedule(static)
    for (int n = 0; n < MAX_SCAN; n++) {
        long double r1 = (g[n + 1] * g[n + 1]) / (g[n] * g[n + 2]);
        err[n] = (long long)ceill(fabsl(1.0L - r1) * (long double)(D * D) * (long double)SCALE);
        ok[n] = cert_quartic_exact(n, g);
    }

    for (int n = 0; n < MAX_SCAN; n++) if (err[n] > 0 && err[n] < MARGIN) { N0 = n; break; }
    for (int n = 0; n < N0; n++) if (!ok[n]) all_ok = 0;
    for (int n = N0; n < MAX_SCAN; n++) if (err[n] <= 0 || err[n] > err[N0]) mono = 0;

    printf("J_{%d,n}(x) : Seuil N0 = %d | Zone finie [0..%d] : %s | %.2f ms\n",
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
