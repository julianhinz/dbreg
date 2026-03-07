# Improvements

## Scope

This note collects the GLM benchmark work done during the recent `dbglm`
investigation and the engineering conclusions that follow from it.

The benchmarks below focus on four estimators:

- `dbglm(engine = "r")`
- `dbglm(engine = "hybrid")`
- `fixest::fepois()`
- `glmhdfe()`

Unless stated otherwise, the model family is Poisson with log link and the
reported coefficient is the slope on the single continuous regressor.

## Benchmark Caveats

- `glmhdfe` was benchmarked from the local repository at
  `/Users/julianhinz/Repositories/R_glmhdfe`.
- In this environment, `lfe` is not installed, so `glmhdfe` could not be
  installed as a package. For simple column-only formulas, it was sourced
  directly with a one-line patch to its model-frame extraction.
- `fixest` may drop singletons or only-zero FE groups that other methods keep
  unless separation handling is perfectly aligned. When coefficients differ
  slightly, sample differences are the first thing to check.

## Summary

The current picture is stable across all tests:

1. `dbglm(engine = "r")` is the right `dbglm` speed path only when SQL
   compression is very strong.
2. `dbglm(engine = "hybrid")` is correct and memory-safer than the old streamed
   design, but it is not yet competitive on weak- or mid-compression problems.
3. `fixest` is the fastest estimator in the in-memory regimes we tested.
4. `glmhdfe` is materially faster than the current `dbglm` implementations on
   weak- and mid-compression problems.

## High-Compression Regime

Best-case benchmark: repeated `fixest::trade` PPML with
`Euros ~ dist_km | Origin + Destination`.

- `10,000,000` rows compressed to `210` cells.
- `dbglm(engine = "r")`: `0.204s`
- `fixest::fepois()`: `6.753s`
- coefficient absolute difference: about `8.5e-08`

Takeaway:

- When the compressed support is tiny relative to raw `N`, `dbglm(engine = "r")`
  is excellent.
- This is the regime where the package does something that `fixest` cannot:
  turn a very large raw table into a very small estimation problem.

## Weak-Compression Regime

Synthetic Poisson FE model:

- formula: `y ~ x | fe1 + fe2 + fe3`
- `x` effectively unique by row
- compression ratio: `1.0`

Representative benchmark at `1,000,000` rows:

- `dbglm(engine = "r")`: `38.275s`
- `dbglm(engine = "hybrid")`: `66.474s`
- `dbglm(engine = "duckdb")`: `69.237s`
- `fixest::fepois()`: `0.550s`

Takeaway:

- With no compression benefit, `dbglm` loses badly on speed.
- The backend engines are not the answer here.
- The right comparator in this regime is `glmhdfe`-style fully in-memory
  estimation, not more SQL iteration.

## FE-Dimension Scaling

Synthetic weak-compression benchmark with `100k` and `250k` rows, varying only
the number of FE dimensions.

| Rows | FE dims | `dbglm(r)` | `dbglm(hybrid)` | `fixest` |
| ---: | ---: | ---: | ---: | ---: |
| 100k | 2 | `2.788s` | `2.170s` | `0.033s` |
| 250k | 2 | `6.489s` | `5.170s` | `0.054s` |
| 100k | 4 | `5.282s` | `10.456s` | `0.041s` |
| 250k | 4 | `12.402s` | `26.050s` | `0.107s` |
| 100k | 6 | `7.981s` | `22.631s` | `0.065s` |
| 250k | 6 | `20.950s` | `56.464s` | `0.151s` |
| 100k | 8 | `10.897s` | `37.913s` | `0.101s` |
| 250k | 8 | `26.789s` | `94.281s` | `0.229s` |

Takeaway:

- `hybrid` can beat `r` with only two FE dimensions.
- It degrades quickly as the number of FE dimensions rises.
- The current bottleneck is FE-dimension scaling, not coefficient accuracy.

## `glmhdfe` Comparison

Low-row comparison against the local `R_glmhdfe` implementation.

| Rows | FE dims | `dbglm(r)` | `dbglm(hybrid)` | `fixest` | `glmhdfe` fit-only | `glmhdfe` + vcov |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 100k | 2 | `3.092s` | `2.169s` | `0.038s` | `0.282s` | `0.291s` |
| 250k | 2 | `6.817s` | `5.343s` | `0.060s` | `0.292s` | `0.433s` |
| 100k | 4 | `5.142s` | `10.738s` | `0.043s` | `0.332s` | `0.394s` |
| 250k | 4 | `13.683s` | `26.465s` | `0.104s` | `0.653s` | `0.729s` |

Takeaway:

- `glmhdfe` is much faster than both current `dbglm` engines in the weak-
  compression in-memory regime.
- The main architectural reason is clear from the source:
  `glmhdfe` updates FE in-place on a keyed `data.table`, keeps the IRLS loop in
  memory, and treats vcov as a separate step.

## Gravity-Style Panel Benchmark

Synthetic trade-gravity panel:

- `200 x 200 x 10 = 400,000` observations
- formula:
  `value ~ ln_tau | origin_year + destination_year + origin_destination`
- FE coefficients: `43,997`
- compression ratio: `1.0`

Results:

- `fixest::fepois()`: `0.327s`
- `glmhdfe()` fit-only: `2.165s`
- `glmhdfe()` with vcov: `2.535s`
- `dbglm(engine = "hybrid")`: `13.442s`
- `dbglm(engine = "r")`: `69.900s`

Takeaway:

- This is exactly the kind of FE structure where current `dbglm` is weakest.
- `hybrid` is much better than `r`, but still far behind `glmhdfe` and
  `fixest`.

## Mid-Compression Benchmarks

### 500k rows, 6 FE dimensions

- compressed rows: `89,733`
- compression ratio: `0.179466`

Results:

- `fixest::fepois()`: `0.742s`
- `glmhdfe()`: `1.397s`
- `dbglm(engine = "r")`: `7.217s`
- `dbglm(engine = "hybrid")`: `20.605s`

### 5M rows, same design

- compressed rows: `819,167`
- compression ratio: `0.163833`

Results:

- `fixest::fepois()`: `5.699s`
- `glmhdfe()`: `8.049s`
- `dbglm(engine = "r")`: `69.900s`
- `dbglm(engine = "hybrid")`: `182.845s`

Takeaway:

- Moderate compression helps `dbglm(engine = "r")`, but not nearly enough to
  catch `fixest` or `glmhdfe`.
- `hybrid` is not the right engine in this regime.

## What The Benchmarks Teach Us

1. DuckDB should remain the compression engine, not the main iterative fit
   engine.
2. The `r` engine should remain the default speed path for strongly compressed
   problems.
3. The current `hybrid` engine is not yet good enough to be the general
   weak-/mid-compression solution.
4. The remaining hot spots in `hybrid` are absorbed crossproduct calculations,
   especially:
   - preliminary absorbed collinearity
   - absorbed Hessian / vcov work
5. `glmhdfe` is the best reference architecture for the weak-compression case:
   fully in-memory, grouped FE updates, small native IRLS solve, vcov separated
   from point estimation.

## Priority Improvements

1. Pre-sort FE ids and store group boundaries for the native hybrid path.
   The current implementation still rescans rows too naively across FE
   dimensions.
2. Make vcov lazy or optional in `dbglm`.
   This is a large share of runtime in the non-compression regimes.
3. Rework the native absorbed crossproduct code so it scales better in the
   number of FE dimensions.
4. Share diagnostics inside `engine = "auto"` instead of recomputing them
   before the actual fit.
5. Keep `engine = "duckdb"` as a memory fallback, not a performance path.

## Recommendation

For now, users should think about `dbglm` like this:

- very high compression: use `dbglm(engine = "r")`
- weak or mid compression with data that fit in RAM: prefer `fixest`, and
  `glmhdfe` is a strong structural reference
- weak compression with memory pressure: `dbglm(engine = "duckdb")` or
  `engine = "hybrid"` may still be useful, but not for speed
