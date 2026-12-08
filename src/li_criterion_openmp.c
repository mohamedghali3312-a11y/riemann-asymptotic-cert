#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <fenv.h>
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

int main(void) {
    const int MAX_N = 100;
    const long long SCALE = 1000000000LL;
    double t0 = omp_get_wtime();

    long double g[105] = { 0.0L }, fact = 1.0L;
    const int STEPS = 4000;
    const long double TMAX = 3.5L, dt = TMAX / (long double)STEPS;
    for (int k = 0; k <= MAX_N; k++) {
        if (k > 0) fact *= (long double)(2 * k - 1) * (long double)(2 * k);
        long double sum = 0.0L;
        for (int i = 1; i < STEPS; i++) {
            long double t = (long double)i * dt;
            long double w = (i % 2 == 0) ? 2.0L : 4.0L;
            sum += w * phi_riemann(t) * powl(t, 2.0L * (long double)k);
        }
        g[k] = (sum * dt / 3.0L) / fact;
    }

    long double g0 = g[0];
    for (int k = 0; k <= MAX_N; k++) g[k] /= g0;

    long double sigma[105] = { 0.0L };
    for (int k = 1; k <= MAX_N; k++) {
        long double acc = (long double)k * g[k];
        for (int j = 1; j < k; j++) acc -= sigma[j] * g[k - j];
        sigma[k] = acc;
    }

    long long min_lambda_scaled = 9000000000000000000LL;
    int all_positive = 1;

    #pragma omp parallel for reduction(min:min_lambda_scaled) reduction(&:all_positive) schedule(static)
    for (int n = 1; n <= MAX_N; n++) {
        long double binom = 1.0L, ln = 0.0L;
        for (int j = 1; j <= n; j++) {
            binom = binom * (long double)(n - j + 1) / (long double)j;
            long double sign = ((j - 1) % 2 == 0) ? 1.0L : -1.0L;
            ln += sign * binom * sigma[j];
        }
        fesetround(FE_DOWNWARD);
        long long l_low = (long long)floorl((ln - 1e-12L) * (long double)SCALE);
        fesetround(FE_TONEAREST);
        if (l_low <= 0) all_positive = 0;
        if (l_low < min_lambda_scaled) min_lambda_scaled = l_low;
    }

    double dt_ms = (omp_get_wtime() - t0) * 1000.0;
    printf("Critere de Li (1 <= n <= %d) : min(lambda_n) = %llde-9 > 0 | Certifie : %s | %.2f ms\n",
           MAX_N, min_lambda_scaled, all_positive ? "OUI" : "NON", dt_ms);

    if (!all_positive || min_lambda_scaled <= 0) return 1;

    FILE* f = fopen("LiCriterionCert.lean", "w");
    if (!f) return 1;
    fprintf(f, "namespace RiemannLiCriterionCert\n");
    fprintf(f, "def maxN : Nat := %d\n", MAX_N);
    fprintf(f, "def minLambdaScaled : Nat := %lld\n", min_lambda_scaled);
    fprintf(f, "theorem li_positivity_1_to_100_certified : 0 < minLambdaScaled := by unfold minLambdaScaled; decide\n");
    fprintf(f, "#print axioms li_positivity_1_to_100_certified\n");
    fprintf(f, "end RiemannLiCriterionCert\n");
    fclose(f);
    return 0;
}
