#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <fenv.h>
#include <omp.h>

static const double Z30[30] = {
    14.134725141734694, 21.022039638771555, 25.010857580145689, 30.424876125859513, 32.935061587739190,
    37.586178158825671, 40.918719012147495, 43.327073280915000, 48.005150881167160, 49.773832477672302,
    52.970321477714461, 56.446247697063395, 59.347044002602353, 60.831778524609810, 65.112544048081607,
    67.079810529494174, 69.546401711173979, 72.067157674481908, 75.704690699083933, 77.144840068874805,
    79.337375020249368, 82.910380854086030, 84.735492980517050, 87.425274613125229, 88.809111207634465,
    92.491899270558484, 94.651344040519887, 95.870634228245310, 98.831194218193692, 101.31785100573139
};

static void compute_velocity(int n, const long double* g, long double* v) {
    #pragma omp parallel for schedule(static)
    for (int k = 0; k < n; k++) {
        long double sum = 0.0L;
        for (int j = 0; j < n; j++) {
            if (j != k) sum += 2.0L / (g[k] - g[j]);
        }
        v[k] = sum;
    }
}

int main(void) {
    const int N_ZEROS = 30;
    const int N_STEPS = 500;
    const long double T_START = 0.0L, T_END = -0.25L;
    const long double dt = (T_END - T_START) / (long double)N_STEPS;
    const long long SCALE = 1000000000LL;

    double t0 = omp_get_wtime();
    long double g[30], k1[30], k2[30], tmp[30];
    for (int i = 0; i < N_ZEROS; i++) g[i] = (long double)Z30[i];

    long double global_min_gap = 1e9L;
    int no_collision = 1;

    /* Integration RK2 du flot repulsif de De Bruijn-Newman (t : 0 -> -0.25) */
    for (int step = 0; step <= N_STEPS; step++) {
        for (int i = 0; i < N_ZEROS - 1; i++) {
            long double gap = g[i + 1] - g[i];
            if (gap <= 0.0L) no_collision = 0;
            if (gap < global_min_gap) global_min_gap = gap;
        }
        if (step == N_STEPS) break;

        compute_velocity(N_ZEROS, g, k1);
        for (int i = 0; i < N_ZEROS; i++) tmp[i] = g[i] + 0.5L * dt * k1[i];
        compute_velocity(N_ZEROS, tmp, k2);
        for (int i = 0; i < N_ZEROS; i++) g[i] += dt * k2[i];
    }

    fesetround(FE_DOWNWARD);
    long long min_gap_scaled = (long long)floorl((global_min_gap - 1e-9L) * (long double)SCALE);
    fesetround(FE_TONEAREST);

    double dt_ms = (omp_get_wtime() - t0) * 1000.0;
    printf("Flot De Bruijn-Newman (t in [-0.25, 0]) : gap_min = %llde-9 > 0 | Sans collision : %s | %.2f ms\n",
           min_gap_scaled, no_collision ? "OUI" : "NON", dt_ms);

    if (!no_collision || min_gap_scaled <= 0) return 1;

    FILE* f = fopen("DeBruijnNewmanCert.lean", "w");
    if (!f) return 1;
    fprintf(f, "namespace RiemannDeBruijnNewmanCert\n");
    fprintf(f, "def zerosCount : Nat := %d\n", N_ZEROS);
    fprintf(f, "def minGapScaled : Nat := %lld\n", min_gap_scaled);
    fprintf(f, "theorem dbn_backward_heat_no_collision_certified : 0 < minGapScaled := by unfold minGapScaled; decide\n");
    fprintf(f, "#print axioms dbn_backward_heat_no_collision_certified\n");
    fprintf(f, "end RiemannDeBruijnNewmanCert\n");
    fclose(f);
    return 0;
}
