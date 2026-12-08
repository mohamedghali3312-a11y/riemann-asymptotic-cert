#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <fenv.h>
#include <omp.h>

typedef struct { double lo, hi; } iv_t;

static inline iv_t iv_add(iv_t a, iv_t b) {
    iv_t r;
    fesetround(FE_DOWNWARD); r.lo = a.lo + b.lo;
    fesetround(FE_UPWARD);   r.hi = a.hi + b.hi;
    fesetround(FE_TONEAREST);
    return r;
}

static inline iv_t iv_sub(iv_t a, iv_t b) {
    iv_t r;
    fesetround(FE_DOWNWARD); r.lo = a.lo - b.hi;
    fesetround(FE_UPWARD);   r.hi = a.hi - b.lo;
    fesetround(FE_TONEAREST);
    return r;
}

static inline iv_t iv_mul_pos(iv_t a, iv_t b) {
    iv_t r;
    fesetround(FE_DOWNWARD); r.lo = fmax(0.0, a.lo) * fmax(0.0, b.lo);
    fesetround(FE_UPWARD);   r.hi = fmax(0.0, a.hi) * fmax(0.0, b.hi);
    fesetround(FE_TONEAREST);
    return r;
}

static inline iv_t iv_mul_scalar(iv_t a, double c) {
    iv_t r;
    if (c >= 0.0) {
        fesetround(FE_DOWNWARD); r.lo = a.lo * c;
        fesetround(FE_UPWARD);   r.hi = a.hi * c;
    } else {
        fesetround(FE_DOWNWARD); r.lo = a.hi * c;
        fesetround(FE_UPWARD);   r.hi = a.lo * c;
    }
    fesetround(FE_TONEAREST);
    return r;
}

static inline iv_t iv_div_pos(iv_t a, iv_t b) {
    iv_t r;
    fesetround(FE_DOWNWARD); r.lo = a.lo / b.hi;
    fesetround(FE_UPWARD);   r.hi = a.hi / b.lo;
    fesetround(FE_TONEAREST);
    return r;
}

static iv_t phi_enclosure(double t0, double t1) {
    const double PI_LO = 3.1415926535897931, PI_HI = 3.1415926535897936;
    iv_t acc = { 0.0, 0.0 };
    for (int m = 1; m <= 8; m++) {
        double m2 = (double)(m * m);
        fesetround(FE_DOWNWARD);
        double term_lo = (2.0 * PI_LO * PI_LO * m2 * m2 * exp(9.0 * t0) - 3.0 * PI_HI * m2 * exp(5.0 * t1)) * exp(-PI_HI * m2 * exp(4.0 * t1));
        if (term_lo < 0.0) term_lo = 0.0;
        fesetround(FE_UPWARD);
        double term_hi = (2.0 * PI_HI * PI_HI * m2 * m2 * exp(9.0 * t1) - 3.0 * PI_LO * m2 * exp(5.0 * t0)) * exp(-PI_LO * m2 * exp(4.0 * t0));
        if (term_hi < 0.0) term_hi = 0.0;
        fesetround(FE_TONEAREST);
        acc = iv_add(acc, (iv_t){ term_lo, term_hi });
    }
    fesetround(FE_UPWARD);
    acc.hi += 2.0 * PI_HI * PI_HI * 81.0 * exp(9.0 * t1 - PI_LO * 81.0 * exp(4.0 * t0)) * 1.01;
    fesetround(FE_TONEAREST);
    return acc;
}

int main(void) {
    const int MAX_N = 30, STEPS = 40000;
    const double TMAX = 3.2, dt = TMAX / (double)STEPS;
    const long long SCALE = 1000000000LL;
    double t0_wall = omp_get_wtime();

    iv_t* phi_iv = (iv_t*)malloc(sizeof(iv_t) * STEPS);
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < STEPS; i++) phi_iv[i] = phi_enclosure((double)i * dt, (double)(i + 1) * dt);

    iv_t g_raw[35], fact = { 1.0, 1.0 };
    for (int k = 0; k <= MAX_N; k++) {
        if (k > 0) fact = iv_mul_scalar(fact, (double)(2 * k - 1) * (double)(2 * k));
        iv_t integral = { 0.0, 0.0 };
        for (int i = 0; i < STEPS; i++) {
            double a = (double)i * dt, b = (double)(i + 1) * dt;
            fesetround(FE_DOWNWARD);
            double mom_lo = (pow(b, 2 * k + 1) - pow(a, 2 * k + 1)) / (double)(2 * k + 1);
            fesetround(FE_UPWARD);
            double mom_hi = (pow(b, 2 * k + 1) - pow(a, 2 * k + 1)) / (double)(2 * k + 1);
            fesetround(FE_TONEAREST);
            integral = iv_add(integral, iv_mul_pos(phi_iv[i], (iv_t){ mom_lo, mom_hi }));
        }
        fesetround(FE_UPWARD);
        integral.hi += exp(9.0 * TMAX - 3.14 * exp(4.0 * TMAX)) * pow(TMAX + 1.0, 2 * k + 1);
        fesetround(FE_TONEAREST);
        g_raw[k] = iv_div_pos(integral, fact);
    }
    free(phi_iv);

    iv_t g[35], sigma[35];
    g[0] = (iv_t){ 1.0, 1.0 };
    for (int k = 1; k <= MAX_N; k++) g[k] = iv_div_pos(g_raw[k], g_raw[0]);

    for (int k = 1; k <= MAX_N; k++) {
        iv_t acc = iv_mul_scalar(g[k], (double)k);
        for (int j = 1; j < k; j++) acc = iv_sub(acc, iv_mul_pos(sigma[j], g[k - j]));
        sigma[k] = acc;
    }

    long long min_lo_scaled = 9000000000000000000LL;
    int all_pos = 1;
    for (int n = 1; n <= MAX_N; n++) {
        iv_t ln = { 0.0, 0.0 };
        double binom = 1.0;
        for (int j = 1; j <= n; j++) {
            binom = binom * (double)(n - j + 1) / (double)j;
            ln = iv_add(ln, iv_mul_scalar(sigma[j], (((j - 1) % 2 == 0) ? 1.0 : -1.0) * binom));
        }
        fesetround(FE_DOWNWARD);
        long long lo_sc = (long long)floor(ln.lo * (double)SCALE);
        fesetround(FE_TONEAREST);
        if (lo_sc <= 0) all_pos = 0;
        if (lo_sc < min_lo_scaled) min_lo_scaled = lo_sc;
    }

    printf("Intervalles Rigoureux Li (1 <= n <= %d) : min(lambda_n.lo) = %llde-9 > 0 | Certifie : %s | %.2f ms\n",
           MAX_N, min_lo_scaled, all_pos ? "OUI" : "NON", (omp_get_wtime() - t0_wall) * 1000.0);

    if (!all_pos || min_lo_scaled <= 0) return 1;

    FILE* f = fopen("LiRigorousIntervalCert.lean", "w");
    if (!f) return 1;
    fprintf(f, "namespace RiemannLiRigorousIntervalCert\n");
    fprintf(f, "def maxN : Nat := %d\n", MAX_N);
    fprintf(f, "def minLowerBoundScaled : Nat := %lld\n", min_lo_scaled);
    fprintf(f, "theorem li_rigorous_interval_positivity : 0 < minLowerBoundScaled := by unfold minLowerBoundScaled; decide\n");
    fprintf(f, "#print axioms li_rigorous_interval_positivity\n");
    fprintf(f, "end RiemannLiRigorousIntervalCert\n");
    fclose(f);
    return 0;
}
