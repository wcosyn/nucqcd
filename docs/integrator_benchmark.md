# Integrator benchmark (2026-11-23)

Roadmap step 6 asks whether `rombergerN` and `numint::cube_romb` can be removed, after a benchmark
that checks the author's memory: that the adaptive integrators did better, especially on
multidimensional integrands with non-trivial boundaries or cuts. This file records the benchmark.
Program: `progs/benchmark/integrators.cpp` (`bin/integrators A`, `B`, `C`), built with `BUILD_PROGS`.
Machine: 12 cores, Release build (`-O3 -march=native`), one core per run (Cuba with `CUBACORES=0`).

The integrators:

| Name | Where | Method | Stops when |
|---|---|---|---|
| `rombergerN` | `Tools/Core/Utilfunctions.hpp` | 1D Romberg, nested per dimension | relative change < `acc`, or absolute change < `acc`·1e-7, or the result is < 1e-5 of a running `estimate`; at most `max` steps (code: 3 to 8); returns 0 for intervals shorter than 1e-6 |
| `cube_romb` | `Integrator/numint/cube_romb.cpp` | Romberg on the full N-dim grid, all dimensions refined together | converged, or 12 refinement levels (`EMAXITER`); no limit on evaluations |
| `cube_adaptive` | `Integrator/numint/numint2adapt.hpp` → `hcubature` of cubature (until 2026-11 the bundled `Integrator/adaptive/cubature.c`, S. G. Johnson, 2010, with a local `minEval`; now the downloaded 1.0.4 patched to behave the same, see ROADMAP step 7) | h-adaptive Genz-Malik cubature | all components below the absolute *or* relative tolerance, or `maxEval` reached; **returns 0 (success) in both cases**, and the wrapper discards the error estimate |
| Cuhre | Cuba 4.2.1 via `numint::cuhre` | globally adaptive cubature | converged, or `maxEval` (`fail` = 1) |

## Part A: test integrands with known values on [0,1]³

Requested relative precisions 1e-3, 1e-5, 1e-7; `maxEval` 2·10⁷ for `cube_adaptive` and Cuhre;
`rombergerN` with 3 to 8 steps per dimension, as in the code. Relative error with respect to the exact
value (for the Glauber-like case: nested GSL Gauss-Kronrod, 1e-11). "flag": the integrator's own
failure report. Condensed (full table: run `bin/integrators A`):

| Integrand | Prec | `rombergerN` | `cube_romb` | `cube_adaptive` | Cuhre |
|---|---|---|---|---|---|
| smooth exp(−r²) | 1e-3 | 5e-7 (729) | 8e-10 (4913) | 2e-7 (166) | 2e-11 (381) |
| | 1e-7 | 7e-13 (4·10⁴) | 5e-13 (4·10⁴) | 2e-11 (3664) | 2e-11 (381) |
| step: inside the unit sphere | 1e-3 | 4e-4 (1.4·10⁵) | 3e-4 (4·10⁴) | **1.5e-3 (2·10⁷, flag 0)** | 1.3e-4 (2.6·10⁵) |
| | 1e-5 | 2.3e-5 (1.3·10⁷) | 2.6e-8 (1.1·10⁹, 16 s) | **1.5e-3 (2·10⁷, flag 0)** | 1.6e-6 (2·10⁷, flag 1) |
| | 1e-7 | 2.8e-5 (1.3·10⁷) | **0.98 (overflow bug, flag `EMAXITER`)** | **1.5e-3 (flag 0)** | 1.6e-6 (flag 1) |
| kink: (1−r²) inside the sphere | 1e-3 | 1.4e-5 | 1e-4 | 2e-5 (2·10⁷, flag 0) | 1.8e-4 |
| | 1e-7 | 1.3e-7 (4·10⁵) | 1.9e-8 (1.7·10⁷) | **2e-5 (2·10⁷, flag 0)** | 1e-5 (flag 1) |
| narrow peak (σ = 0.02) | 1e-3 | 1.3e-4 | 6e-15 | 1.6e-4 (8284) | **0.99 (misses the peak, flag 0)** |
| | 1e-7 | 3.1e-7 | 5e-14 | 5e-10 (8·10⁵) | 6e-5 |
| simplex mapped onto the cube | 1e-7 | 2e-11 | 2e-11 | 2e-10 | 1e-11 |
| Glauber-like: Woods-Saxon over b, φ, z with a cut | 1e-3 | 8e-5 | 8e-7 | 1.5e-4 (4522) | 2e-5 |
| | 1e-5 | 7e-8 (1.4·10⁶) | 1.5e-6 (2.7·10⁵) | 1.1e-6 (2·10⁷, flag 0) | 1.3e-6 (10⁵) |
| | 1e-7 | 3e-8 (6.7·10⁶) | 1.1e-10 (1.4·10⁸, 5 s) | **1.1e-6 (2·10⁷, flag 0)** | 9e-8 (7.8·10⁶) |

(numbers in brackets: evaluations)

Upstream cubature 1.0.4 (`hcubature`, `pcubature`; compiled separately for this comparison, not part of
nucqcd) on the same integrands, `maxEval` 2·10⁷:

- `hcubature` is practically the same as the bundled 2010 code on smooth integrands (identical results
  for the peak and the simplex). On the step it stalls at 3.5e-3 (its own estimate: 3.6e-4); on the
  kink it **reports convergence while being wrong** (at 1e-5: estimated 1e-5, true 6.3e-4, after
  3.2·10⁵ evaluations). It also returns 0 when `maxEval` is reached.
- `pcubature` (p-adaptive Clenshaw-Curtis) is excellent on smooth integrands (1e-15 on the simplex) and
  better than `hcubature` on the kink (3e-9 at 1e-7), but **misses the narrow peak completely** (27
  evaluations, error 1.0).

## Part B: the real integrands, through the classes' `integrator` flag

### Glauber grid (`GlauberGridThick`, carbon, 12×6×3 grid, 1500 MeV proton)

Max. relative deviation of 4 grid points (FSI factor with and without CT) from `cube_adaptive` at
1e-6; every grid computed from scratch (empty `NUCQCD_GRID_DIR`).

| Proton | Method | Prec | Deviation | Time |
|---|---|---|---|---|
| along z | `cube_adaptive` | 1e-3 | 6.6e-5 | 0.4 s |
| | `cube_romb` | 1e-3 | 1.1e-4 | 580 s |
| | `cube_adaptive` | 1e-5 | 3e-7 | 12 s |
| | `cube_romb` | 1e-5 | — | > 2 h (stopped) |
| θ = 0.5 rad | `cube_adaptive` | 1e-3 | 1.1e-3 | 76 s |
| | `cube_romb` | 1e-3 | 1.3e-3 | 16 s |
| | `cube_adaptive` | 1e-5 | 0 (same as the reference) | 123 s |
| | `cube_romb` | 1e-5 | — | > 600 s (stopped) |

The grid code caps `cube_adaptive` at 2·10⁶ (5·10⁶ with CT) evaluations per grid point. Raising the cap
100×: the along-z reference at 1e-6 takes 2850 s instead of 81 s (the deviations above stay the same,
so the capped reference is good to ~1e-7), and the off-axis reference does not finish in 2 hours. So
**off-axis grids are limited by the evaluation cap, not by the requested precision**: requesting 1e-5
or 1e-6 gives the same grid, whose accuracy is about 1e-3 (the deviation of both methods at 1e-3). This
matches the author's memory that off-axis grids are slow (see "Speed of the Glauber grids" in the
ROADMAP).

### A(e,e'p) cross section (`EMQECross` → `EMQEHadronCurrent`, carbon, Q² = 1.8 GeV², p_m ≈ 150 MeV/c)

The amplitude integral is a 3D integral of 12 complex amplitudes (24 components). `cube_adaptive`
needs *all* components converged, so it runs until `maxEval` (the argument of `getDiffCross`) whatever
the requested precision: the results at 1e-3, 1e-5 and 1e-6 are identical and take the same time; the
absolute tolerance 1e-8 is not the reason (removing it changes nothing). **The accuracy is set by
`maxEval`**: plane wave and RMSGA, relative deviation from `maxEval` = 2·10⁷:

| Shell | FSI | 2·10³ | 2·10⁴ | 2·10⁵ | 2·10⁶ | time at 2·10⁴ |
|---|---|---|---|---|---|---|
| 0 (1s½) | plane wave | 7e-4 | 1.4e-5 | 3.6e-7 | 7e-8 | 0.04 s |
| 0 | RMSGA | 1.1e-3 | 1.9e-5 | 9.3e-6 | 2.4e-6 | 0.05 s |
| 1 (1p3/2) | plane wave | 2.3e-3 | 3.0e-5 | 1.6e-7 | 8.5e-8 | 0.09 s |
| 1 | RMSGA | 1.1e-3 | 1.0e-4 | 1.7e-5 | 3.4e-6 | 0.10 s |

The programs mostly pass 2·10⁴ (`progs/onenucl`, `progs/Obstest`), i.e. 1e-5 to 1e-4.
`cube_romb` on the same cross section (plane wave, relative to `cube_adaptive` with 2·10⁶): at 1e-3
1.6e-6 / 1.7e-5 (0.4 s / 1.2 s), at 1e-5 6.8e-7 / 8.7e-8 (3 s / 40 s) for shells 0 / 1.

## Conclusions

1. **The memory "adaptive is better for cuts" is not confirmed by these tests.** For integrands with a
   step or a kink inside the domain, the h-adaptive cubature (`cube_adaptive`, and upstream `hcubature`
   too) is the *least* reliable: it stalls at `maxEval` with errors of 1e-5 to 1.5e-3 and reports
   success, or (1.0.4) claims a convergence it has not reached. Romberg (`cube_romb`, `rombergerN`)
   converges there, at a high price. It may be that older versions of the code or other integrands
   behaved differently.
2. **Speed:** for smooth integrands and narrow peaks, `cube_adaptive` is by far the cheapest; for the
   along-z Glauber grid it is 1400× faster than `cube_romb` at the same accuracy. `cube_romb`'s cost
   explodes with precision in 3D (all dimensions refined together), and it has no evaluation limit.
   For the off-axis grid at 1e-3, `cube_romb` was faster (16 s against 76 s, similar accuracy). For the
   A(e,e'p) amplitudes the two are comparable at equal accuracy (`cube_romb` at 1e-3: 1.6e-6 in 0.4 s;
   `cube_adaptive` with 2·10⁵ evaluations: 3.6e-7 in 0.3 s; shell 0, plane wave).
3. **Cuhre** is good on smooth integrands and steps, but misses narrow peaks at loose tolerance (as does
   `pcubature`) without reporting it.
4. **Removing `cube_romb` is not recommended** on this evidence: it is the robust choice for
   discontinuous integrands, and competitive for the A(e,e'p) amplitudes and off-axis grids at modest
   precision (it needs the overflow fix #60 for high precision in 3D). `rombergerN` (flag 0) is
   mostly commented out in the classes; its ad hoc stopping rules (absolute 1e-7·acc, 1e-5 of a running
   estimate, zero for intervals < 1e-6) make its precision hard to state; the hard-coded uses
   (`InclusiveCrossRes`, `RhoDeuteron`, `RhoTCross`, `OneGlauberGrid`, `DistMomDistrGrid`) could move to
   `cube_romb` or `cube_adaptive` case by case, with value changes to be checked.
5. **The requested precision often does not control the accuracy.** The evaluation caps do: `maxEval`
   in `getDiffCross` for A(e,e'p), and the hard-coded 2·10⁶/5·10⁶ in the Glauber grids. Callers get no
   warning, because the `numint` wrapper of `cube_adaptive` returns 0 and drops the error estimate.
   Worth fixing independently of the integrator choice (see the ROADMAP).
6. **Unbundling cubature (step 7):** moving to upstream 1.0.4 does not improve accuracy (worse on kinks);
   it is a maintenance question only. Done 2026-11-26: the build downloads 1.0.4 (its rule to choose the dimension to split is the difference measured above,
   it changes results of integrands with steps by 1e-6 to 1e-2; `-DCUBATURE_LEGACY_SPLIT=yes` selects the 2010 rule and reproduces the old results bit for bit). `pcubature` could be considered for smooth integrands.

Bugs found: `cube_romb` 32-bit overflow beyond 10 refinement levels in 3D (#60).

## Part D: the other Cuba methods (2026-11-29)

After `numint::cube` got Cuhre, Vegas, Suave and Divonne (#118) the same benchmark was run for them
(`bin/integrators D`; `E` repeats `cube_adaptive` on the real integrands with the code of the day). Cuba's
defaults (`CubaOptions`; Sobol numbers for Vegas, Suave and Divonne, so the runs are reproducible),
`CUBACORES=0`. **Times of Part B are not comparable with the table above**: since then the off-axis grids use
the frame of the particle (#97) and the grid points are filled by four processes (`NUCQCD_CORES`, #104); all
methods of Part D and E ran under the same conditions. Deviations are from `cube_adaptive` at 1e-6, as before.

### Test integrands (Part A; relative error, evaluations; `maxEval` 2·10⁷, "cap": stopped there, flag 1)

| Integrand | Prec | Vegas | Suave | Divonne |
|---|---|---|---|---|
| smooth exp(−r²) | 1e-5 | 8e-7 (7·10⁵) | 7e-5 (2·10⁶) | 8e-9 (1.6·10⁵) |
| step: inside the unit sphere | 1e-3 | 8e-5 (4.5·10⁵) | 4.5e-4 (10⁵) | 4.2e-4 (4.7·10⁴) |
| | 1e-5 | 5e-5 (cap) | **7.8e-3 (cap)** | 7.3e-6 (1.2·10⁶) |
| | 1e-7 | 5e-5 (cap) | **7.8e-3 (cap)** | **1.9e-3 (cap)** |
| kink: (1−r²) inside the sphere | 1e-5 | 2.5e-6 (cap) | 9.6e-4 (7·10⁶) | 1.4e-6 (3.6·10⁵) |
| narrow peak (σ = 0.02) | 1e-3 | 3e-4 (1.4·10⁵) | **6.1e-3 (flag 0)** | 3.3e-5 (2.6·10⁴) |
| | 1e-5 | 1.2e-5 (cap) | **6.8e-3 (cap)** | 1.2e-7 (1.2·10⁶) |
| Glauber-like, Woods-Saxon with a cut | 1e-5 | 2.2e-6 (cap) | 3e-5 (cap) | 2.6e-6 (6·10⁵) |

- **Divonne** is the best of the three, and on the step, kink and peak better than `cube_adaptive` (which stalls
  at 1.5e-3 on the step and 2e-5 on the kink) at 1e-5 with about 10⁶ evaluations. At the tightest request (1e-7) it
  does not converge (Cuba's `fail` = number of regions that did not), and the step is then *worse* (1.9e-3) than
  at 1e-5: more evaluations did not help, its error estimate is not reliable there.
- **Vegas** has an error floor of 1e-5 to 1e-4 whatever is requested: from 1e-5 on it runs to the cap (0.5 s) and reports
  `fail` = 1. Fine for 1e-3.
- **Suave is not reliable**: on the peak it reports convergence (flag 0) at 1e-3 with an error of 6.1e-3, and the step stays at
  7.8e-3 even at the cap.

### Real integrands (Part B)

Glauber grid, carbon 12×6×3, 1500 MeV proton: deviation (time) from `cube_adaptive` at 1e-6 (22.8 s along z, 50.9 s at θ = 0.5 rad):

| Proton | Prec | `cube_adaptive` | Cuhre | Divonne | Vegas | Suave |
|---|---|---|---|---|---|---|
| along z | 1e-3 | 6e-5 (0.14 s) | 1e-3 (0.26 s) | 9e-5 (1.7 s) | 1e-4 (3.3 s) | > 600 s |
| | 1e-5 | 3e-7 (4.2 s) | 1.2e-5 (1.7 s) | 3.6e-6 (15 s) | 2.8e-5 (31 s) | > 600 s |
| θ = 0.5 rad | 1e-3 | 7e-5 (0.7 s) | 6e-4 (1.3 s) | 4.9e-5 (5.4 s) | 1.3e-4 (32 s) | > 600 s |
| | 1e-5 | 1.2e-5 (31 s) | 1.4e-5 (24 s) | 3e-7 (67 s) | 3.1e-5 (63 s) | > 600 s |

A(e,e'p) plane-wave cross section (carbon, Q² = 1.8 GeV², p_m ≈ 150 MeV/c; the reference and `cube_adaptive` both run to the
evaluation cap, so they agree exactly): deviation (time), shell 0 / shell 1, at 1e-3: Cuhre 6e-7 / 2e-7 (2.8 s / 7.9 s, the
reference takes 2.6 s / 7.7 s), **Divonne 1.3e-6 / 1.5e-6 (0.9 s / 3.1 s)**, Vegas 2.4e-5 / 2.3e-5 (2.9 s / 8.3 s), Suave 2.8e-3 / 6e-5
(4.8 s / 12 s). At 1e-5 the numbers are the same for Cuhre and Vegas (they stop at the cap), Divonne gets 3.7e-7 / 4.6e-5
(3.7 s / 7.9 s: slower and, for shell 1, less accurate than at 1e-3) and Suave 1.1e-5 / 2.1e-4.

### Conclusions

1. **No reason to replace `cube_adaptive` as the default for the Glauber grids**: it is faster and more accurate than
   Cuhre at 1e-3 (0.14 s against 0.26 s, 6e-5 against 1e-3 along z) and about equal at 1e-5 (Cuhre is faster along z, 1.7 s
   against 4.2 s, but less accurate, 1.2e-5 against 3e-7; at θ = 0.5 rad the two are the same within the noise).
   Divonne, Vegas and Suave are slower on the grids, Suave by more than two orders of magnitude.
2. **Divonne is worth trying where the integrand has cuts or the cross section is wanted at modest precision**: about
   3× faster than `cube_adaptive` on the A(e,e'p) amplitude at 1e-3 (same accuracy, 1e-6), and clearly the most accurate method
   on the step, kink and peak at 1e-5. Its results at the tightest requests should not be trusted blindly (see above).
   This would change values at the 1e-6 level for the cross section, so the default stays `cube_adaptive`; since 2026-11-30 Divonne is
   selectable as an option (`integration_method("divonne")`; the optional integrator argument of `A_QE_cross`, `transp`, `transp_jlab12`
   and `JlabPAC16_calc`) and documented as **the fastest option for the A(e,e'p) amplitude** in the classes `EMQECross`/`EMQEHadronCurrent`.
3. **Vegas and Suave are not recommended**: the Monte Carlo error cannot be driven below 1e-5 to 1e-4 and Suave's estimate is
   unreliable. They remain available in `numint::cube` for completeness.
4. The grid and cross-section classes call `numint::cube` and so drop Cuba's `fail`, error estimate and `prob` (only
   `numint::cube_cuba` returns them, in a `CubaReport`): the same caveat as for `cube_adaptive` (conclusion 5 above). Using a
   Cuba method in production therefore needs the report to be checked, at least for Suave and Divonne.
5. Limits of this benchmark: two real integrands, one nucleus, deviations against a `cube_adaptive` reference (good to ~1e-7
   along z, limited by the evaluation cap off axis), one run per entry.

## Part F: the accuracy of the Glauber phase versus the nucleus (2026-11-29)

The author's experience was that heavier nuclei needed a smaller requested precision (or a higher floor of evaluations), because the
phase is a product of many factors. Nothing in the code depends on A: the grid classes take `prec` from the caller and use a fixed floor
(`min_eval` 2000) and cap (2·10⁶, 5·10⁶ with CT); the programs choose `prec` themselves (`pionestimate`: 1e-5 for carbon, 1e-6 for the other
nuclei; `transp`, `rhoset` and others: command line; `sdiff_Q2*`: 1e-4; `A_QE_cross` and the `Obstest` programs: 1e-5).
`bin/integrators F [nuclei] [thin|thick]` measures it: a 1500 MeV proton, 4×4×3 grids, `cube_adaptive`, the phase (RMSGA) at four points
compared with the same grid at 1e-8 (`GlauberGrid` is the thin nucleus, the product of the factors of all shells with every m squared,
`productOfShells`; `GlauberGridThick` integrates the density once). Four processes fill the grid points.

**Off axis (θ = 0.5 rad), maximum relative deviation of the phase, floor 2000:**

| Requested prec | He thin | He thick | C thin | C thick | Fe thin | Fe thick | Pb thin | Pb thick |
|---|---|---|---|---|---|---|---|---|
| 1e-2 | 2.8e-4 | 2.9e-4 | 1.7e-4 | 2.4e-4 | 1.1e-1 | 2.1e-1 | 1.0e-1 | 3.5e-1 |
| 1e-3 | 1.8e-5 | 1.3e-5 | 7e-5 | 9e-5 | **4.8e-2** | **9.9e-2** | **3.6e-2** | **4.9e-2** |
| 1e-4 | 1.1e-5 | 7.8e-6 | 2.6e-5 | 3.3e-5 | **4.8e-2** | **9.9e-2** | **1.3e-2** | **3.0e-2** |
| 1e-5 | 3e-6 | 3e-6 | 6e-7 | 5e-7 | 9e-8 | 5e-8 | 7e-7 | 5e-7 |
| 1e-6 | 5e-9 | 0 | 3e-9 | 0 | 8e-9 | 0 | 1e-7 | 0 |

Time (s) at 1e-3 / 1e-5: thin He 0.03 / 0.2, C 0.4 / 1.4, Fe 2.5 / 10, Pb 9 / 170; thick He 0.2 / 6, C 0.15 / 7, Fe 0.2 / 5.5, Pb 1.0 / 9.
Along the z axis (thick grid only) there is no problem at any A: Fe 1.2e-4 and Pb 8e-4 at 1e-3, 1e-6 at 1e-5.

- **For A ≳ 50 off axis, requested precisions of 1e-3 and 1e-4 leave errors of 1% to 10%** that are the same at both
  (Fe: 4.8e-2 and 4.8e-2; the integrator stops early on a wrong value), and only 1e-5 is right (better than 1e-6). He and C are fine at 1e-3.
- **The thin and the thick grid show the same problem**, with errors of the same size, so the product over the A−1 factors of the thin grid is not what
  causes it here (it may add to it; no difference was seen). The common cause is the integrand: in the coordinates of the particle the profile
  function is narrow (about 0.5 fm) compared with a nucleus whose range grows as A^(1/3), so 2000 evaluations do not sample it.
- **A higher floor of evaluations is the better remedy.** `min_eval` temporarily overridden by an environment variable (not in the code; the reference
  at 1e-8 with the same floor), thick grid, θ = 0.5 rad, deviation (time):

| | floor 2000 (now) | floor 2·10⁴ | floor 2·10⁵ |
|---|---|---|---|
| Fe, prec 1e-3 | 9.9e-2 (0.18 s) | 9.9e-2 (0.30 s) | **4.6e-8 (1.4 s)** |
| Fe, prec 1e-5 | 4.9e-8 (5.5 s) | 4.9e-8 | 4.6e-8 (6.5 s) |
| Pb, prec 1e-3 | 4.9e-2 (0.96 s) | 4.9e-2 (1.3 s) | **7.8e-6 (2.0 s)** |
| Pb, prec 1e-4 | 3.0e-2 (6.0 s) | 3.0e-2 (7.1 s) | 7.8e-6 (7.3 s) |
| Pb, prec 1e-5 | 4.6e-7 (9.1 s) | 4.6e-7 | 2.6e-7 (10.8 s) |

  A floor of 2·10⁴ (10×) does not help, 2·10⁵ (100×) cures it at every precision from 1e-2 to 1e-5, and is cheaper than asking for 1e-5 at the
  old floor (Fe 1.4 s against 5.5 s, Pb 2.0 s against 9.1 s).
- **Recommendation:** for A ≳ 50 use a requested precision of 1e-5 or smaller; if the floor of evaluations becomes a parameter of the grid classes (ROADMAP),
  set it to about 2·10⁵ for heavy nuclei. Changing the default would change grids at the 1e-2 level for heavy nuclei and is the author's decision. The
  result of an earlier calculation for a heavy nucleus at 1e-3 or 1e-4 should be checked.
- Limits: one particle (a proton of 1500 MeV), one angle, four grid points, a 4×4×3 grid, one run per entry; the cap and floor of the classes
  are as of 2026-11-29. The error estimate of `numint::cube` (#125) is no help here: the integrator reports convergence while being wrong.
