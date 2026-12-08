# riemann-asymptotic-cert

[![Asymptotic Bridge C99 & Pure Lean 4 CI](https://github.com)](https://github.com)

**Self-validated C99/OpenMP interval kernels and dependency-free Lean 4 (`0 Mathlib`, `0 sorryAx`) formal certificates exploring equivalent criteria of the Riemann Hypothesis.**

---

## Architecture & Verified Modules

Every commit triggers an end-to-end build and formal audit in ~21 seconds:

| Layer | File | Mathematical Scope & Guarantee |
| :--- | :--- | :--- |
| **Finite-to-Infinite Bridge** | `Theorems/AsymptoticHermiteBridge.lean` | Pure Lean 4 theorem proving that finite-window verification `[0, N₀ - 1]` plus monotone tail decay `[N₀, ∞)` implies hyperbolicity for all `n ∈ ℕ` (`0 sorryAx`). |
| **Exact Interval Replay** | `Theorems/ExactIntervalArithmetic.lean` | Pure Lean 4 integer-scaled interval arithmetic (`mem_add`, `mem_sub`) formally replaying the Keiper–Li recurrence (`λ₁ > 0`, `λ₂ > 0`). |
| **Asymptotic Threshold** | `src/asymptotic_threshold_openmp.c` | High-precision quadrature of the Riemann kernel `Φ(t)`, detecting the Hermite threshold `N₀` and certifying finite shifts via exact Tschirnhaus–Sturm algebra. |
| **Li Positivity Criterion** | `src/li_criterion_openmp.c` & `src/li_rigorous_interval_openmp.c` | Rigorous IEEE-754 directed-rounding interval enclosure (`FE_DOWNWARD` / `FE_UPWARD`) with analytic tail bounds certifying `λₙ > 0`. |
| **De Bruijn–Newman Flow** | `src/debruijn_newman_openmp.c` | Parallel integration of the repulsive Calogero–Moser zero dynamics under backward heat flow (`t ∈ [-0.25, 0]`), certifying strict zero separation. |
| **2D Jensen Grid** | `src/jensen_grid_2d_rigorous_openmp.c` | 106-bit Double-Double + directed-rounding root isolation certifying all **528** shifted Jensen polynomials `J_{d,n}(x)` (`1 ≤ d ≤ 16`, `0 ≤ n ≤ 32`). |

---

## Scientific Scope

This repository provides a **reproducible formal verification bridge** between numerical analysis and interactive theorem proving around equivalent formulations of the Riemann Hypothesis (Griffin–Ono–Rolen–Zagier Jensen polynomials, Li's criterion, and the De Bruijn–Newman flow). It certifies finite regimes, interval enclosures, and asymptotic transition logic without external axioms; it does not claim a full analytical proof of the Riemann Hypothesis across all degrees `d → ∞`.

---

## Local Reproduction

```bash
# 1. Verify pure Lean 4 foundations
lean Theorems/AsymptoticHermiteBridge.lean
lean Theorems/ExactIntervalArithmetic.lean

# 2. Compile and run C99/OpenMP kernels, then audit generated Lean 4 certificates
gcc -O3 -fopenmp -frounding-math src/asymptotic_threshold_openmp.c -o asymp_kernel -lm && ./asymp_kernel && lean AsymptoticCert.lean
gcc -O3 -fopenmp -frounding-math src/li_rigorous_interval_openmp.c -o li_iv_kernel -lm && ./li_iv_kernel && lean LiRigorousIntervalCert.lean
gcc -O3 -fopenmp -frounding-math src/debruijn_newman_openmp.c -o dbn_kernel -lm && ./dbn_kernel && lean DeBruijnNewmanCert.lean
gcc -O3 -fopenmp -frounding-math src/jensen_grid_2d_rigorous_openmp.c -o jensen_2d_kernel -lm && ./jensen_2d_kernel && lean JensenGrid2DRigorousCert.lean
```

## License

MIT License — Mohamed Ghali
