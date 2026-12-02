
# `Fsquared`: ICES F reference points (Fp05, Fmsy) with FLR, as a TAF template

`Fsquared` (F²) estimates the fishing mortality reference points used in
the ICES advice rule, **Fp05** and **Fmsy**, for an age-structured
stock. It takes as input an `FLStock` containing the inputs and outputs
of your stock assessment, builds a stochastic operating model, and runs
a *shortcut* management strategy evaluation of the ICES advice rule over
a range of F targets. You need to run your assessment first (SAM, a4a,
SS3, …), then use F² on its output.

The template follows the
[TAF](https://www.ices.dk/data/assessment-tools/Pages/transparent-assessment-framework.aspx)
([R package](https://github.com/ices-tools-prod/TAF)) structure, so a
complete analysis runs with `taf.boot()` + `sourceTAF()`, inputs and
settings are checked before anything is simulated, and every table and
figure is written to `data/`, `output/` and `report/`.

**Authors**: Iago Mosqueira (WMR), John Trochta (IMR), Ernesto Jardim
(IPMA), Arni Magnusson (SPC), Max Cardinale (SLU), Dorleta Garcia
(ICES), Colin Millar (ICES).

> ⚠️ **Testing status (December 2026).** This version has been run end
> to end only on Windows 11 with R 4.5.3, the pinned FLR packages, the
> example stock (North Sea sole), default settings and the quick mode
> (10 iterations). Parts of this README not covered by that run are
> marked **⚠️ Not yet tested**. Please report what works for you in the
> [issues](https://github.com/ices-tools-dev/Fsquared_taf_template/issues).

> 📋 **Open issues for review.** Methods and choices that still need a
> decision, a test or a closer look are listed in
> **[OPEN_ISSUES.md](OPEN_ISSUES.md)**. Please read it before relying on
> the results, and add to it.

## Contents

**Getting started**

1.  [Quick start](#quick-start): the whole analysis in five steps
2.  [What F² computes](#what-f²-computes): the reference points and the
    simulation behind them

**Step by step**, in the order you will need them

3.  [Installation](#installation)
4.  [Inputs: what F² needs from your
    assessment](#inputs-what-f²-needs-from-your-assessment)
5.  [Settings](#settings), including the
    [lags](#lags-describing-your-advice-cycle) of your advice cycle
6.  [Operational guidance](#operational-guidance): test run, full run,
    parallel computing
7.  [Checks](#checks): reading the input and [projection checks
    (proposed, beta)](#projection-checks-proposed-beta)

**Reference**

8.  [Structure of the template](#structure-of-the-template)
9.  [Technical notes](#technical-notes)
10. [Troubleshooting](#troubleshooting)
11. [Asking for help](#asking-for-help)
12. [Open issues](OPEN_ISSUES.md)

# Quick start

1.  **Install** R (\>= 4.2), TAF and the FLR packages (see
    [Installation](#installation)).
2.  **Get the template**: download or clone this repository, open R in
    its root folder, and check your packages against the validated
    versions:
    `source("utilities_software.R"); check_fsquared_software()`.
3.  **Add your stock**: replace `boot/initial/data/run.rda` with a file
    holding your assessment as an `FLStock` called `run` (see
    [Inputs](#inputs-what-f²-needs-from-your-assessment)), and update
    `boot/DATA.bib`.
4.  **Edit `config.R`**: at least `Blim`, `Btrigger`, `srmodels` and the
    lags `dl`, `ml`, `af` (lines marked `EDIT`; see
    [Settings](#settings)).
5.  **Run**, first a quick test, then in full (see [Operational
    guidance](#operational-guidance)):

``` r
library(TAF)
taf.boot(software = FALSE)    # copy boot/initial/data -> boot/data

Sys.setenv(FSQ_QUICK = "true") # first: 10 iterations, short grid (minutes)
sourceTAF("data")              # input checks, stops on problems
sourceTAF("model")
sourceTAF("output")
sourceTAF("report")

Sys.setenv(FSQ_QUICK = "false")# then: the full run (hours)
sourceAll()                    # data, model, output, report
```

> ⚠️ **Not yet tested:** the full run (`FSQ_QUICK = "false"`, \>= 500
> iterations); its run time is an estimate.

Results: `output/refpts.csv` (Fp05, Fmsy, Fmsy range),
`output/settings.csv`, `output/fgrid.csv`,
`output/projection_checks.csv`, `report/report_fsquared.md`,
`data/input_checks.csv` and the figures in `report/` (see
[Outputs](#outputs-output-report)). Read the [Checks](#checks) before
using the reference points.

# What F² computes

| Reference point | How F² computes it |
|----|----|
| **Fp05** | F target of the ICES advice rule (hockey stick with MSY Btrigger) for which the mean probability of SSB \< Blim over the performance years `pys` is 5%. Found by bisection (`tunebisect()`, default) or, with `fp05_search = "interp"`, by interpolating between runs (`fsq_tune()`, faster). |
| **Fmsy** | F giving the maximum median long-term catch at constant F (no Btrigger), from a grid of F values (`fg_mp`), **capped at Fp05** as in the ICES guidelines. |
| F05 without AR | F giving 5% risk at constant F; reported for reference and used to start the Fp05 search. |
| B0, Blim/B0 | B0: mean SSB over `pys` with F = 0 in the OM (unfished SSB under the SR and current biology). ICES guidelines (WKNEWREF 2024) ask for the derivation of Blim to be reviewed if Blim \< 15% of B0. |

Reference points are also reported with ICES rounding
(`icesAdvice::icesRound()`) in `output/refpts_ices.csv`.

## Simulation set-up

- **Operating model (OM)**: the assessment `FLStock` replicated `it`
  times, or, if `run` holds iterations from the assessment uncertainty
  (e.g. a4a MCMC, SS3 MVLN), those iterations resampled to `it`.
  Recruitment from stock–recruitment models bootstrapped with
  `FLSRTMB::bootstrapSR()` (point estimates) or fitted with `fmle()` to
  the SR pairs of each assessment iteration; best model by likelihood
  per iteration. Optionally segmented regression with the breakpoint
  fixed at Blim (`"segreg_blim"`, EqSim `SegregBlim`). Log-normal AR(1)
  deviances (default). Future weights, maturity, M and selectivity from
  the last `conditioning_ny` years, averaged or resampled.
- **Management procedure (MP)**, the ICES advice cycle:
  - *Estimation* (`shortcut.sa`): the “assessment” is the OM SSB with
    log-normal error of CV `bcv_sa` (default 0, as EqSim); there is no
    observation error model.
  - *HCR* (`hockeystick.hcr`): ICES advice rule, F target reduced
    linearly below Btrigger.
  - *Implementation* (`tac.is`): short-term forecast to the advice year,
    with geometric-mean recruitment (`recyrs_mp`) and error on F
    (`fcv_sa`, `fphi_sa`; default the EqSim values 0.212 and 0.423),
    giving a TAC that is applied to the OM.
- Lags: data lag `dl`, management lag `ml`, advice every `af` years.
- Risk and catch are averaged over the performance years `pys` at the
  end of the projection, taken to represent the long term.

# Installation

F² depends on FLR packages that change frequently and are rarely tagged.
`boot/SOFTWARE.bib` therefore pins each package to the **commit
validated with this template** (WKTSAT3, December 2026). There are two
ways to install.

## Option 1, quick: binaries from r-universe

``` r
install.packages(c("TAF", "testthat", "icesAdvice"),
  repos = "https://cloud.r-project.org")

install.packages(c("FLCore", "ggplotFL", "FLasher", "FLBRP", "FLSRTMB", "mse",
  "msemodules", "mseviz"),
  repos = c(FLR = "https://flr.r-universe.dev",
    CRAN = "https://cloud.r-project.org"))
```

`icesAdvice` (CRAN) is only used for ICES rounding of the reported
reference points; it is not pinned in `boot/SOFTWARE.bib`.

r-universe always serves the latest versions. `data.R` compares them
with `boot/SOFTWARE.bib` and stops if a package is missing or older, and
warns if it is newer than validated. You can run the check yourself:

``` r
source("utilities_software.R")
check_fsquared_software()
```

> ⚠️ **Not yet tested:** a fresh installation with these commands. The
> template was run with packages installed in October 2026, which match
> the pins; the warning for newer versions has not been triggered yet.

## Option 2, reproducible: the pinned versions

For benchmarks and final advice, install exactly the pinned commits into
`boot/library`. The scripts then load packages from there automatically.

``` r
library(TAF)
taf.boot(software = TRUE)
```

This compiles from source, which on Windows needs
[Rtools](https://cran.r-project.org/bin/windows/Rtools/), and takes a
while.

> ⚠️ **Not yet tested:** `taf.boot(software = TRUE)` with this
> `SOFTWARE.bib`, i.e. building the pinned commits and loading them from
> `boot/library`.

# Inputs: what F² needs from your assessment

`boot/data/run.rda` must contain an `FLStock` called **`run`** with

- a single unit, season and area, and either the assessment **point
  estimates** (1 iteration, as EqSim) or **iterations from the
  assessment uncertainty** (e.g. a4a MCMC, SS3 MVLN draws). Iterations
  are resampled to the `it` OM iterations and the SR model is fitted to
  each (see [Assessment iterations as
  input](#assessment-iterations-as-input));
- complete (no `NA`), non-negative `stock.n`, `harvest`, `m`, `mat`,
  `stock.wt`, `catch.n`, `catch.wt`, `landings.n`, `landings.wt`,
  `discards.n`, `discards.wt`, `harvest.spwn`, `m.spwn` for **all**
  years. Stocks without discards need `discards.n = 0`, not `NA`;
- `units(harvest(run))` equal to `"f"`, a valid `minfbar`–`maxfbar`
  range and, usually, a plus group;
- optionally an `FLPar` called `refpts` with `Blim` and `Btrigger`, used
  only to cross-check the values in `config.R`.

`data.R` checks all of this (see [Input checks](#input-checks)) and
stops with a message naming the problem.

## Getting `run` from your assessment

> ⚠️ **Not yet tested:** none of these conversions has been run with
> this template. They follow the SAM and a4a TAF templates and the
> `ss3om` package; check the result with the input checks in `data.R`.

``` r
# SAM (stockassessment), as in the SAM TAF template
library(FLfse)
run <- SAM2FLStock(fit, catch_estimate = TRUE)

# a4a, as in the a4a TAF template (model.R already creates 'run')
run <- stk + fit

# SS3: read the model folder; check seasons/units are collapsed
library(ss3om)
run <- readFLSss3("path/to/ss3/run")

# Any of the above, then
units(harvest(run)) <- "f"
refpts <- FLPar(Blim = 30828, Btrigger = 42838)
save(run, refpts, file = "boot/initial/data/run.rda")
```

**SS3 and time-varying M.** In `ss3om` up to version 0.5.7,
`readFLSss3()` takes natural mortality from the biology of the final
year (SS3’s `endgrowth`), so M that varies between years (e.g. M blocks
or predation M) is replaced by the final-year values for **all** years.
`harvest` is derived from Z − M, so F is wrong too, and the resulting
`FLStock` does not reproduce the SS3 SSB (found for Central Baltic
herring by M. Cardinale). If your SS3 model has time-varying M, use an
`ss3om` version with the fix (at the time of writing, the fork
`Henning-Winker/ss3om`) or set `m(run)` and `harvest(run)` from the SS3
report, and check `report/om_backcast.png`: with its own recruitment and
Fbar, the `FLStock` should reproduce the assessment SSB.

# Settings

All in `config.R`, which can use `run` to derive defaults. They are
checked by `check_settings()` and `check_refpts()`.

| Setting | Default | Meaning |
|----|----|----|
| `Blim`, `Btrigger` | **EDIT** | Biomass reference points, units of `ssb(run)`. `Blim` can also be one value per iteration of `run` (or per OM iteration, length `it`), e.g. when derived from each assessment iteration |
| `stkname` | `name(run)` | Stock name |
| `iy` | last year of `run` | First (intermediate) year of projections |
| `dl`, `ml`, `af` | 1, 1, 1 | Data lag, management lag, advice frequency. **Review for every stock**, see [Lags](#lags-describing-your-advice-cycle) |
| `dy` | `iy - dl` | Last data year |
| `fy` | `iy + 50` | Final projection year |
| `pys` | last 6 years | Years over which risk and catch are evaluated |
| `srmodels` | `"segreg"` | Any of `"segreg"`, `"bevholt"`, `"ricker"`; or `"segreg_blim"` alone (breakpoint fixed at Blim, slope estimated) |
| `sr_years` | all years | SR pairs used to fit the SR model |
| `spryrs` | all years | Years for SPR0 |
| `sr_rho` | `NULL` | `NULL`: AR(1) with estimated ρ; `0`: no autocorrelation |
| `conditioning_ny` | 5 | Recent years used for future biology and selectivity |
| `conditioning_fun` | `"mean"` | `"mean"`, `"geomean"` or `"sample"` (resample years) |
| `bcv_sa` | 0 | CV of the error on SSB in the shortcut assessment (EqSim default) |
| `fcv_sa`, `fphi_sa` | 0.212, 0.423 | CV and autocorrelation of the error on F (EqSim defaults, WKMSYREF4) |
| `recyrs_mp` | -2 | Years of recruitment for the forecast geometric mean |
| `cores` | 60% of cores | Parallel workers |
| `fg_mp` | 0 to max historical Fbar | F grid for Fmsy; `data.R` warns if it ends below 2 × Fmax per recruit (stock possibly lightly fished) |
| `fg_refine` | 0 | Extra F values in a second grid pass, near the catch maximum and the 5% risk crossing |
| `fp05_search` | `"bisect"` | Search for F05_noAR and Fp05: `"bisect"` (`tunebisect()`) or `"interp"` (see below) |
| `it` | `max(25, 50 * cores)` | Iterations; **\>= 500 for advice** |
| `seed` | 987 | Random seed |
| `mc_halfwidth` | 0.01 | Half-width wanted for the 95% interval of P(SSB \< Blim) at Fp05 |

> ⚠️ **Not yet tested:** only the defaults above have been run, plus
> quick runs (10 iterations) of the example stock with
> `srmodels = "segreg_blim"`, and with a 5-iteration `run`,
> per-iteration Blim and `srmodels = c("segreg", "bevholt")`. Untested:
> `"bevholt"` or `"ricker"` with a 1-iteration `run`; `sr_years` shorter
> than all years; `sr_rho = 0`; `conditioning_fun = "geomean"` or
> `"sample"`; `cores = 1`; a real multi-iteration assessment (e.g. a4a
> MCMC).

## Lags: describing your advice cycle

`dl`, `ml` and `af` define how far the advice lags behind the true state
of the stock, and thus **affect Fp05**. Every extra year between the
last data year and the year the TAC applies widens the gap between the
true stock status and what the advice assumed: longer lags can give a
higher P(SSB \< Blim) at a given F, and a lower Fp05. **Copying another
stock’s values, or keeping the defaults unchecked, can bias the
reference points.** Check them against your working group’s timetable:

- **`dl` (data lag)**: years from the last year of catch data to the
  year the assessment is carried out.
- **`ml` (management lag)**: years from the assessment to the year the
  advice (TAC) applies to.
- **`af` (frequency)**: years between assessments; the TAC is held for
  `af` years.

### Common scenarios

| Advice cycle | `dl` | `ml` | `af` | Tested |
|----|----|----|----|----|
| Assessment in year y with catch data to y-1, advice for y+1 (most ICES stocks) | 1 | 1 | 1 | Yes: quick run (10 iterations), example stock |
| As above, but advice given every two years (biennial advice) | 1 | 1 | 2 | No |
| Catch data only available two years late, advice for the next year | 2 | 1 | 1 | Quick run only, before the Fp05 search fix |

In-year advice (assessment early in year y, TAC for the same year y,
i.e. `ml = 0`) cannot be simulated: `mse` requires
`management_lag >= 1`, and the input checks stop the run if `ml` is 0.

An in-year survey does not change `dl` in this shortcut MSE, because the
shortcut estimates SSB in the last data year. Its benefit can instead be
reflected in a smaller `bcv_sa`. `iy` is the year of the first simulated
assessment; it only affects the start of the projections, not the
long-term reference points.

# Operational guidance

## Test first, then run in full

Run with `Sys.setenv(FSQ_QUICK = "true")` first: 10 iterations, a
6-value F grid and 30 projection years. Results will be rough; the aim
is to see the whole workflow run and to read the checks. Then run with
at least 500 iterations (1000 is better if memory allows) and a grid
length that is a multiple of `cores`.

## Faster search for Fp05 (optional)

With `fp05_search = "interp"`, `model_fsquared.R` finds the same
reference points with fewer simulations:

- **F05_noAR** (5% risk without Btrigger, where the Fp05 search starts)
  is interpolated where P(SSB \< Blim) of the constant-F grid crosses
  5%, instead of a separate bisection.
- **Fp05** is found by `fsq_tune()`: it interpolates between the runs so
  far (regula falsi on the logit of P), with a bisection step as a
  fallback. Same target and tolerance (`tune_tol`) as `tunebisect()`; it
  stops with an error if 5% is outside the search range or not reached
  within 12 runs. The steps are saved as `tune_trace` in
  `model/fsquared.rda`.

Use it with a coarse grid and a second pass, e.g.
`fg_mp <- seq(0, fg_max, length = 12)` and `fg_refine <- 12`. In a test
with `it = 100` it was about 3 times faster on 4 to 12 cores, with Fp05
within the tolerance of the bisection result. ⚠️ Not yet tested at
`it >= 500`.

## Parallel computing

`model_fsquared.R` runs on `cores` workers (`multicore` where forking is
supported, `multisession` on Windows; sequential with `cores = 1`). To
debug, run sequentially:

``` r
plan(sequential)
```

Progress bars come from `progressr`; turn them off with
`handlers(global = FALSE)`.

> ⚠️ **Not yet tested:** `multicore` on Linux, macOS, running
> sequentially, and turning off progress bars. Only `multisession` on
> Windows (4 workers) has been run.

## Unit tests

``` sh
Rscript tests/run_tests.R
```

The tests check that the input checks catch broken inputs and that every
FLR package used is pinned. They run in about a minute and need only
`FLCore`, `FLSRTMB`, `parallelly` and `testthat`.

> ⚠️ **Not yet tested:** running the tests in an R library holding only
> these packages; they were run with the full FLR stack installed.

# Checks

F² checks its inputs before simulating, and the simulations afterwards.
Input checks can stop the run; projection checks only warn.

## Input checks

Written to `data/input_checks.csv`. Each check is `PASS`, `WARN` or
`FAIL`; any `FAIL` stops `data.R`. Checks are of two kinds only:

- **`FAIL`: preconditions.** Without them the code stops or returns
  wrong results without an error:
  - **FLStock**: class; one unit, season and area; no `NA` or negative
    values in any slot used; maturity and spawning fractions within \[0,
    1\], with some mature ages; `harvest` units; fbar range; SSB and
    recruitment \> 0.
  - **Settings**: all present; years, lags, SR models, `sr_rho`,
    conditioning options, CVs, F grid, iterations and cores within what
    the functions accept.
  - **Reference points**: Btrigger is a single positive number; Blim is
    positive, one value or one per iteration.
- **`WARN`: ICES guidance and consistency.** The analysis runs but may
  not follow ICES practice: `bcv_sa = fcv_sa = 0` (no assessment/advice
  error), fewer than 500 iterations, Blim not below Btrigger (in every
  iteration), Blim outside the observed SSB range (often a units error),
  Blim/Btrigger different from the `refpts` stored with the input.

The number of iterations in `run` is reported (`PASS`) but never fails:
point estimates and assessment iterations are both accepted.

Each check in `utilities_checks.R` is marked `[A]` (precondition) or
`[B]` (guidance) with its reason. Please follow the same rule when
adding checks.

## Outputs (`output/`, `report/`)

| File | Contents |
|----|----|
| `output/refpts.csv` | Blim, Btrigger, Fp05, P(SSB \< Blim) at Fp05 with its 95% Monte Carlo interval (`PBlim_at_Fp05_lower95`, `PBlim_at_Fp05_upper95`), risk 1 and risk 3 at F = 0 (`Risk1_at_F0`, `Risk3_at_F0`), Fmsy (capped and uncapped), **Fmsy range** (`Fmsy_lower`, `Fmsy_upper`: F giving \>= 95% of the maximum median catch, capped at Fp05), F05 without AR, B0 and Blim/B0 (medians over iterations), number of input iterations, whether Blim varies by iteration (`Blim` is then the median) |
| `output/refpts_ices.csv` | Blim, Btrigger, Fp05, Fmsy, Fmsy range and B0, unrounded and with ICES rounding (`icesAdvice::icesRound()`) |
| `output/backcast.csv` | Backcast of the input `FLStock` over its last 20 years, with its own recruitment and either its catch or its Fbar: SSB and Fbar as ratios to the assessment (1 = identical) |
| `output/settings.csv` | Every setting in `config.R` used in the run; long vectors as `min-max (n=..)` |
| `output/fgrid.csv` | By F target: 5%, 50% and 95% quantiles of catch, SSB and realised F (pooled over iterations and `pys`), and mean P(SSB \< Blim) |
| `output/projection_checks.csv` | PASS/WARN of the projection checks below |
| `output/performance_tune.csv` | All ICES statistics at Fp05 |
| `report/fgrid_summary.png` | EqSim-style catch, SSB and realised F vs F target (median, 5-95% band, Fmsy blue, Fp05 red dashed); also as `fgrid_catch.png` (with the Fmsy range), `fgrid_ssb.png`, `fgrid_freal.png` |
| `report/fgrid_pblim.png` | P(SSB \< Blim) vs F target |
| `report/sr_bootstrap.png` | Observed SR pairs with the bootstrapped fits, coloured by model, with the share of iterations choosing each model |
| `report/tune_*.png` | Trajectories and trade-offs at Fp05 |
| `report/om_*.png`, `ssb_fp05.png` | Figures of the projection checks |
| `report/om_biology_*.png` | OM weights (stock, catch), maturity, M and selectivity by age: last 20 years and the future set by `conditioning_ny`/`conditioning_fun`, median, 50% and 90% intervals over iterations and 5 example iterations |
| `report/om_backcast.png` | The backcast above. The Fbar backcast tests that numbers, F and M in `run` are consistent (e.g. catches the `ss3om` M problem in [Getting run](#getting-run-from-your-assessment)); the catch backcast also needs the assessment to fit the catch closely, which state-space models such as SAM do not, so drift there is expected. Report only, no check |
| `report/report_fsquared.md` | The tables above and the main figures in one file |

> ⚠️ **Not yet tested:** these figures and the Fmsy range have only been
> checked with the quick run of the example stock (10 iterations), not
> with a full run or another stock.

## Projection checks (proposed, beta)

> 🧪 **Proposed, not standard.** These checks are a first proposal. They
> are not established ICES diagnostics, their thresholds are
> provisional, and they only warn. Use them as prompts for a closer
> look, not as pass/fail criteria. Comments are welcome in the
> [issues](https://github.com/ices-tools-dev/Fsquared_taf_template/issues).

Written to `output/projection_checks.csv`, with figures in `report/`
(`om_f0_pblim.png`, `om_recruitment.png`, `ssb_fp05.png`). Fp05 and Fmsy
rest on two assumptions: the operating model is plausible for the stock,
and the risk and catch averaged over `pys` are long-term values
estimated precisely enough. Each check targets one of them:

| Check | Why it matters | Current rule (else `WARN`; `INFO`: value reported only) |
|----|----|----|
| **Risk without fishing**: at F = 0, risk 1 (mean annual P(SSB \< Blim) over `pys`, the definition used to tune Fp05, as in EqSim) and risk 3 (largest annual P(SSB \< Blim) in `pys`) | Risk reached with no fishing at all; the larger it is, the lower Fp05. Not necessarily an error (see below). If risk 1 at F = 0 is 5% or more, no F meets the precautionary criterion and `model.R` stops. | `INFO`: reported in % |
| **Recruitment at historical SSB** | Projected at the historical mean SSB, the SR model should give recruitment like that observed. | projected / historical median within ±20% |
| **SSB stable in `pys`**, at Fp05 | Results averaged over `pys` are meant to be long-term. If SSB is still trending, they depend on the starting stock and on `fy`. | trend in median SSB (log-linear fit) \< 1% per year |
| **Tuning converged** | Numerical: the bisection found an F whose P(SSB \< Blim) is 5% *in these iterations*. | \|P − 0.05\| \<= `tune_tol` (0.005) |
| **Monte Carlo error** of P(SSB \< Blim) at Fp05 | Sampling: the iterations are a sample of the OM, and P has an error that tuning cannot remove. The message gives the range in which the true risk likely lies (95% interval) for the iterations run. | half-width of the interval \<= `mc_halfwidth` (0.01) |
| **Grid edges** | Fmsy at either end of `fg_mp` may be an artefact of the grid. | Fmsy not at an end of `fg_mp`; Fp05 \<= max(`fg_mp`) |
| **Blim / B0** | **ICES guidance** (WKNEWREF 2024, revised guidelines): if Blim is below 15% of B0, the derivation of Blim should be critically reviewed. B0 is the mean SSB over `pys` at F = 0. | median Blim/B0 \>= 0.15 |

`output/refpts.csv` reports risk 1 and risk 3 at F = 0 (`Risk1_at_F0`,
`Risk3_at_F0`) and the 95% interval of P(SSB \< Blim) at Fp05
(`PBlim_at_Fp05_lower95`, `PBlim_at_Fp05_upper95`) with the reference
points.

**How to read them:**

- **Risk at F = 0 is not necessarily an error.** An OM conditioned on a
  low-productivity regime (e.g. a low recruitment plateau above the
  breakpoint), or with high or strongly autocorrelated recruitment
  variability, can legitimately give risk \> 0 without fishing. Report
  it with Fp05. Check Blim, `srmodels` and `sr_years` only if this is
  not intended.
- **Tuning and Monte Carlo error answer different questions.** With a
  fixed seed, P(SSB \< Blim) is a deterministic function of F over the
  same iterations, so tuning can reach 5% ± `tune_tol` with any number
  of iterations. The SE, from the per-iteration proportion of `pys`
  years below Blim, measures how well those iterations represent the OM:
  the true risk at Fp05 lies within P ± 1.96 SE with about 95%
  probability. With the default `mc_halfwidth` (0.01) that is about
  4–6%. The interval narrows only with the square root of the
  iterations: in a 100-iteration run of the example stock it was ± 2.4%,
  so ± 1% needs about 580 iterations, ± 0.5% about 2,300, and ± 0.1%
  about 58,000. The tuning tolerance (0.005) is kept below the sampling
  error.
- **All thresholds are provisional** (±20%, 1% per year,
  `mc_halfwidth`), except Blim/B0 \>= 0.15, which is ICES guidance. The
  checks give no measure of the uncertainty of Fp05 itself, only of
  P(SSB \< Blim) at Fp05.

All of these checks ran in the quick test, but only the Monte Carlo
error check has been seen to warn. The stop at F = 0 was tested with an
artificially high Blim. ⚠️ **Not yet tested:** the warnings of the other
checks in a real run.

# Structure of the template

| File | Stage | What it does |
|----|----|----|
| `boot/initial/data/run.rda` | input | Your assessment `FLStock` `run` (+ optional `refpts`) |
| `boot/DATA.bib` | input | Declares the input file for TAF |
| `boot/SOFTWARE.bib` | input | FLR packages pinned to validated versions |
| **`config.R`** | input | **All user settings, the only script you normally edit** |
| `data.R` | data | Software check, input checks |
| `model.R` → `model_fsquared.R` | model | OM conditioning, OM checks, F grid, Fp05 tuning |
| `output.R` → `output_fsquared.R` | output | Fmsy, Fp05, projection checks, tables |
| `report.R` → `report_fsquared.R` | report | Figures |
| `utilities_checks.R` |  | Input and settings checks |
| `utilities_software.R` |  | Package loading and version checks |
| `utilities_fsquared.R` |  | ICES performance statistics (`icestats`); OM iterations, SR fits (`fit_sr_om()`), backcast (`backcast_run()`) |
| `OPEN_ISSUES.md` |  | Methods and choices still to be agreed or tested |
| `tests/` |  | Unit tests (`Rscript tests/run_tests.R`) |

# Technical notes

## `bias.correct` in `rlnormar1()`

This argument switches the log-normal bias correction (subtracting
$0.5\sigma^2$ from the log mean) on or off. The SR parameters from
`bootstrapSR()` (and from `fmle()` or `"segreg_blim"`, used with
assessment iterations or a fixed breakpoint) are **not** estimated with
that correction, so the template uses `rlnormar1(bias.correct = FALSE)`.
Older `FLCore` versions defaulted to `TRUE`, so always set it
explicitly.

`srrTMB()`, called by `bootstrapSR()`, also has a `bias.correct`
argument, but it is **not** the log-normal correction: it corrects for a
uniform logistic prior on Blim/B0 and only applies to `segreg`.
Whichever value you use there, keep `rlnormar1(bias.correct = FALSE)`.

## Setting the shortcut assessment error

The defaults are the ICES EqSim values agreed at WKMSYREF4 (ICES 2016):
error on F with `fcv_sa = 0.212` and `fphi_sa = 0.423`, and no separate
error on SSB (`bcv_sa = 0`). WKNEWREF 2024 notes that, because the
template does a short-term forecast in every simulated year, it is
enough to characterise the uncertainty of the assessment. Stock-specific
values can replace the defaults (SUGGESTED - NOT STANDARD); `bcv_sa`
should then reflect the uncertainty of SSB in the last data year of your
assessment:

``` r
# SAM: 95% CI of SSB -> SD of log(SSB)
tab <- ssbtable(fit)
bcv_sa <- (log(tab[nrow(tab), "High"]) - log(tab[nrow(tab), "Low"])) /
  (2 * 1.96)

# a4a: from simulations of the fit
sims <- stk + simulate(fit, 500)
bcv_sa <- c(sqrt(iterVars(log(ssb(sims)[, ac(dy)]))))

# SS3: CV of SSB and F in the last data year from the derived quantities
# (r4ss::SS_output() or ss3om::readOutputss3()), as in the Central Baltic
# herring example (M. Cardinale)
out <- ss3om::readOutputss3("path/to/ss3/run")
dq <- out$derived_quants
bcv_sa <- with(dq, StdDev / Value)[dq$Label == paste0("SSB_", dy)]
fcv_sa <- with(dq, StdDev / Value)[dq$Label == paste0("F_", dy)]
```

> ⚠️ **Not yet tested:** none of these snippets has been run on a real
> SAM, a4a or SS3 fit.

If `run` holds assessment iterations, the spread of SSB between them is
already assessment uncertainty in the OM; adding `bcv_sa` on top counts
part of it twice. A consistent retrospective pattern (Mohn’s ρ)
indicates bias that the shortcut does not represent; consider it in
sensitivity runs.

## Assessment iterations as input

If `run` has several iterations (e.g. a4a MCMC, SS3 MVLN draws via
`ss3diags2::ss3mvln()`), `model_fsquared.R`

- resamples them to the `it` OM iterations (without replacement if there
  are at least `it`, otherwise with replacement; the index is saved as
  `idx`);
- fits each SR model in `srmodels` with `fmle()` to the SR pairs of each
  assessment iteration and keeps the one with the largest likelihood, as
  in the megrim example (D. Garcia, M. Altuna); σR and ρ come from the
  residuals of that fit. `bootstrapSR()` is not used, because the
  iterations already carry the uncertainty about the SR pairs;
- uses Blim per iteration if `Blim` in `config.R` has one value per
  iteration of `run` (e.g. a breakpoint or empirical Blim computed for
  each MCMC draw).

The F search starts from the first iteration. Reference points are
single values over all iterations, as for point estimates.

## Stock-recruitment from the assessment model

When the assessment estimates the SR relationship internally, the OM can
use those parameters instead of fitting new ones. Replace the
`fit_sr_om()` call in `model_fsquared.R` with an `FLPar` of the same
form: one column per OM iteration with `a`, `b`, `m` (1 Beverton–Holt, 2
Ricker, 3 segmented regression, as in `FLCore::mixed()`), `sigmaR` and
`rho`.

``` r
mkpars <- function(a, b, m, sigmaR, rho) FLPar(array(rbind(a, b, m, sigmaR,
  rho), dim = c(5, length(a)), dimnames = list(params = c("a", "b", "m",
  "sigmaR", "rho"), iter = seq_along(a))))

# a4a fit with an internal Beverton-Holt SR model ('fits', with iterations),
# as in the megrim example
srs <- lapply(idx, function(i) as(iter(fits, i), "FLSR"))
res <- lapply(srs, function(s) c(residuals(s)))
srpars <- mkpars(sapply(srs, function(s) c(params(s)["a"])),
  sapply(srs, function(s) c(params(s)["b"])), 1,
  sapply(res, function(r) sqrt(mean(r^2, na.rm = TRUE))),
  sapply(res, function(r) acf(r, lag.max = 1, plot = FALSE,
    na.action = na.pass)$acf[2]))

# SS3 Beverton-Holt: steepness and R0 fixed at the SS3 values, SPR0 from the
# SS3 unfished SSB and recruitment (B0/R0), as in the Central Baltic herring
# example. mean(spr0y(run)) differs when weights or M vary over time
dq <- out$derived_quants
spr0 <- dq$Value[dq$Label == "SSB_unfished"] / dq$Value[dq$Label == "Recr_unfished"]
sr <- ss3om::readFLSRss3("path/to/ss3/run")
bh <- srrTMB(as.FLSR(run, model = bevholtSV), spr0 = spr0,
  s = c(params(sr)["s"]), s.est = FALSE, r0 = c(c(params(sr)["R0"]), 1e-6))
srpars <- mkpars(rep(c(params(bh)["a"]), it), rep(c(params(bh)["b"]), it), 1,
  sigmaR = out$sigma_R_in, rho = 0)  # rho: e.g. from the main-period devs
```

> ⚠️ **Not yet tested:** neither snippet has been run in the template.

## Sensitivity: stochastic biology (not part of the template)

`conditioning_fun = "sample"` resamples whole recent years of weights,
maturity, M and selectivity (as EqSim). M. Cardinale (SLU) proposed a
parametric alternative for Central Baltic herring: log weight- and
M-at-age detrended, with age-specific AR(1) and correlated innovations
across ages, centred on a recent mean (`CBH_stochastic_biology_fast.R`).
It is under review for a future option (see
[OPEN_ISSUES.md](OPEN_ISSUES.md)); for now it can be used as a
sensitivity run by overwriting the future years of `stock.wt`,
`catch.wt` and `m` in `stock(om)` after `fwdWindow()` in
`model_fsquared.R`. Compare Fp05 and Fmsy with the default run.

# Troubleshooting

- **`data.R` stops with input check failures**: read the messages, or
  `data/input_checks.csv`. Each names the slot or setting and what to
  do.
- **Packages missing or older than validated**: see
  [Installation](#installation).
- **P(SSB \< Blim) \> 0 with F = 0**: see the [projection
  checks](#projection-checks-proposed-beta). Check first that Blim,
  `srmodels` and `sr_years` are what you intended; if they are, the risk
  may be a real property of the OM (e.g. a low-productivity regime) and
  should be reported rather than “fixed”.
- **`model.R` stops with “With F = 0, P(SB\<Blim) over pys is already
  …”**: no F gives 5% risk, so Fp05 is not defined for this OM. See the
  previous point; the risk by year is saved in `model/om_f0.rda`.
- **`model.R` stops with “… lies outside the tuning range”**: the F
  giving 5% risk is outside the search range. Widen it in
  `model_fsquared.R` (`tune_range`, or the range of `tune0`; with
  `fp05_search = "interp"`, extend `fg_mp`); check `output/fgrid.csv`
  from a quick run. ⚠️ Not yet tested: this message has not been
  triggered since the fix.
- **Tuning reached 5% only roughly**: with few iterations P(SSB \< Blim)
  changes in steps too coarse to land within the tolerance; increase
  `it`.
- **Fmsy at the edge of the grid**, or `settings.grid.max` warns: raise
  `fg_max` (or set `fg_mp`) in `config.R`.
- **Different results on another computer**: compare
  `data/software.csv`, or use `taf.boot(software = TRUE)` (⚠️ not yet
  tested).

# Asking for help

Report problems with this template at
<https://github.com/ices-tools-dev/Fsquared_taf_template/issues>, and
problems in a particular FLR package on its repository under
<https://github.com/flr/>.

**License**: code under the EUPL 1.2. This document is licensed under a
Creative Commons Attribution-ShareAlike 4.0 International Public
License.
