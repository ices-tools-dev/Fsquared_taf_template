---
title: Configuration
---

# Configuration reference

The settings you normally edit, and the [lags](https://github.com/ices-tools-dev/Fsquared_taf_template#lags-describing-your-advice-cycle) of your advice cycle, are in the README. This page is the full reference.

## Settings

All in `config.R`, which can use `run` to derive defaults. They are checked
by `check_settings()` and `check_refpts()`.

| Setting | Default | Meaning |
|---|---|---|
| `Blim`, `Btrigger` | **EDIT** | Biomass reference points, units of `ssb(run)`. `Blim` can also be one value per iteration of `run` (or per OM iteration, length `it`), e.g. when derived from each assessment iteration |
| `stkname` | `name(run)` | Stock name |
| `iy` | last year of `run` | First (intermediate) year of projections |
| `dl`, `ml`, `af` | 1, 1, 1 | Data lag, management lag, advice frequency. **Review for every stock**, see [Lags](https://github.com/ices-tools-dev/Fsquared_taf_template#lags-describing-your-advice-cycle) |
| `dy` | `iy - dl` | Last data year |
| `fy` | `iy + 50` | Final projection year |
| `pys` | last 6 years | Years over which risk and catch are evaluated |
| `srmodels` | `"segreg"` | Any of `"segreg"`, `"bevholt"`, `"ricker"`; or `"segreg_blim"` alone (breakpoint fixed at Blim, slope estimated) |
| `sr_years` | all years | SR pairs used to fit the SR model |
| `spryrs` | all years | Years for SPR0 |
| `sr_rho` | `NULL` | `NULL`: AR(1) with estimated ρ; `0`: no autocorrelation |
| `conditioning_ny` | 5 | Recent years used for future biology and selectivity |
| `conditioning_fun` | `"sample"` | `"sample"` (resample years per iteration, as EqSim), `"mean"` or `"geomean"` |
| `bcv_sa` | 0 | CV of the error on SSB in the shortcut assessment (EqSim default) |
| `fcv_sa`, `fphi_sa` | 0.212, 0.423 | CV and autocorrelation of the error on F (EqSim defaults, WKMSYREF4) |
| `recyrs_mp` | -2 | Years of recruitment for the forecast geometric mean |
| `cores` | `min(6, available)` | Parallel workers; results do not depend on it, only run time and memory |
| `fg_mp` | 24 values, 0 to max historical Fbar | F grid for Fmsy; `data.R` warns if it ends below 2 × Fmax per recruit (stock possibly lightly fished) |
| `fg_refine` | 12 | Extra F values in a second grid pass, near the catch maximum and the 5% risk crossing (0: none) |
| `fp05_search` | `"interp"` | Search for F05_noAR and Fp05: `"interp"` (interpolation, faster) or `"bisect"` (`tunebisect()`, reference method); see [below](#fp05-search-and-f-grid) |
| `it` | 1000 | Iterations; **>= 1000 for advice** |
| `seed` | 987 | Random seed |
| `mc_halfwidth` | 0.01 | Half-width wanted for the 95% interval of P(SSB < Blim) at Fp05 |

> ⚠️ **Not yet tested:** only the defaults above have been run, plus quick
> runs (10 iterations) of the example stock with `srmodels = "segreg_blim"`,
> and with a 5-iteration `run`, per-iteration Blim and
> `srmodels = c("segreg", "bevholt")`. Untested: `"bevholt"` or `"ricker"`
> with a 1-iteration `run`; `sr_years` shorter than all years; `sr_rho = 0`;
> `conditioning_fun = "mean"` with the full run, `"geomean"`, and `"sample"`
> beyond a quick run; `cores = 1`; a real
> multi-iteration assessment (e.g. a4a MCMC).

## Fp05 search and F grid

By default (`fp05_search = "interp"`), `model_fsquared.R` finds the
reference points with fewer simulations than with bisection:

* **F05_noAR** (5% risk without Btrigger, where the Fp05 search starts) is
  interpolated where P(SSB < Blim) of the constant-F grid crosses 5%,
  instead of a separate bisection.
* **Fp05** is found by `fsq_tune()`: it interpolates between the runs so far
  (regula falsi on the logit of P), with a bisection step as a fallback.
  Same target and tolerance (`tune_tol`) as `tunebisect()`; it stops with
  an error if 5% is outside the search range or not reached within 12 runs.
  The steps are saved as `tune_trace` in `model/fsquared.rda`.

`fp05_search = "bisect"` uses `mse::tunebisect()` for both (the reference
method); its F05_noAR search starts from the grid F values either side of
where P(SSB < Blim) reaches 5%.

The F grid runs in two passes: 24 values from 0 to `fg_max` (`fg_mp`), then
`fg_refine = 12` more, about half between the grid neighbours of the maximum
median catch and the rest where P(SSB < Blim) first reaches 5%. Fmsy is the
grid F with the highest median catch, so its precision is the grid step
there; Fp05 is tuned to `tune_tol` and does not depend on the grid. The grid
size is fixed, so results do not depend on `cores`. A stock with a high
`fg_max` (above about 2) may need a larger `fg_mp`.

**Comparison** (North Sea sole, `it = 1000`, 50 projection years, seed 987,
12 cores, `conditioning_fun = "mean"`):

| | `"bisect"`, 60 grid values | `"interp"`, 24 + 12 grid values |
|---|---|---|
| Fp05 (P(SSB < Blim)) | 0.241 (0.054) | 0.239 (0.052) |
| Fmsy (capped at Fp05) | 0.241 | 0.239 |
| Fmsy range | 0.156–0.241 | 0.159–0.239 |
| F05_noAR | 0.220 | 0.222 |
| Simulations (`mp()` runs) | 72 | 37 |
| Run time | 2.5 h | 1.4 h |

Both runs use the same random draws: the risk curves agree, and the Fp05
values differ only in where each search stopped within `tune_tol` (P = 0.05
lies at F of about 0.238). Rounded as ICES does, both give Fp05 = Fmsy =
0.24.

## Parallel computing

`model_fsquared.R` runs on `cores` workers (`multicore` where forking is
supported, `multisession` on Windows; sequential with `cores = 1`). To debug, run sequentially:

```r
plan(sequential)
```

Progress bars come from `progressr`; turn them off with
`handlers(global = FALSE)`.

> ⚠️ **Not yet tested:** `multicore` on Linux, macOS, running sequentially,
> and turning off progress bars. Only `multisession` on Windows (4 workers)
> has been run.
