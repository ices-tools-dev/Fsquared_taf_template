
- [`Fsquared`: ICES F reference points (Fp05, Fmsy) with FLR, as a TAF
  template](#fsquared-ices-f-reference-points-fp05-fmsy-with-flr-as-a-taf-template)
- [Quick start](#quick-start)
- [What F² computes](#what-f²-computes)
  - [Simulation set-up](#simulation-set-up)
- [Structure of the template](#structure-of-the-template)
- [Inputs: what F² needs from your
  assessment](#inputs-what-f²-needs-from-your-assessment)
  - [Getting `run` from your
    assessment](#getting-run-from-your-assessment)
- [Settings](#settings)
  - [Lags: describing your advice
    cycle](#lags-describing-your-advice-cycle)
- [Checks](#checks)
  - [Input checks
    (`data/input_checks.csv`)](#input-checks-datainput_checkscsv)
  - [Projection checks (`output/projection_checks.csv`,
    `report/om_*.png`)](#projection-checks-outputprojection_checkscsv-reportom_png)
- [Installation](#installation)
  - [Option 1, quick: binaries from
    r-universe](#option-1-quick-binaries-from-r-universe)
  - [Option 2, reproducible: the pinned
    versions](#option-2-reproducible-the-pinned-versions)
- [Operational guidance](#operational-guidance)
  - [Test first, then run in full](#test-first-then-run-in-full)
  - [Parallel computing](#parallel-computing)
  - [Unit tests](#unit-tests)
- [Technical notes](#technical-notes)
  - [`bias.correct` in `rlnormar1()`](#biascorrect-in-rlnormar1)
  - [Setting the shortcut assessment error (SUGGESTED - NOT
    STANDARD)](#setting-the-shortcut-assessment-error-suggested---not-standard)
- [Troubleshooting](#troubleshooting)
- [Asking for help](#asking-for-help)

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
    lags `dl`, `ml`, `af` (lines marked `EDIT`).
5.  **Run**:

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

Results: `output/refpts.csv` (Fp05, Fmsy),
`output/projection_checks.csv`, `data/input_checks.csv` and the figures
in `report/`.

# What F² computes

| Reference point | How F² computes it |
|----|----|
| **Fp05** | F target of the ICES advice rule (hockey stick with MSY Btrigger) for which the mean probability of SSB \< Blim over the performance years `pys` is 5%. Found by bisection (`tunebisect()`). |
| **Fmsy** | F giving the maximum median long-term catch at constant F (no Btrigger), from a grid of F values (`fg_mp`), **capped at Fp05** as in the ICES guidelines. ⚠️ The capping has not yet been triggered in a test run (Fmsy \< Fp05 in the example). |
| F05 without AR | F giving 5% risk at constant F; reported for reference and used to start the Fp05 search. |

## Simulation set-up

- **Operating model (OM)**: the assessment `FLStock` replicated `it`
  times. Recruitment from stock–recruitment models bootstrapped with
  `FLSRTMB::bootstrapSR()` (best model by likelihood per iteration) with
  log-normal AR(1) deviances (default). Future weights, maturity, M and
  selectivity from the last `conditioning_ny` years, averaged or
  resampled.
- **Management procedure (MP)**, the ICES advice cycle:
  - *Estimation* (`shortcut.sa`): the “assessment” is the OM SSB with
    log-normal error of CV `bcv_sa`; there is no observation error
    model.
  - *HCR* (`hockeystick.hcr`): ICES advice rule, F target reduced
    linearly below Btrigger.
  - *Implementation* (`tac.is`): short-term forecast to the advice year,
    with geometric-mean recruitment (`recyrs_mp`) and error on F
    (`fcv_sa`, `fphi_sa`), giving a TAC that is applied to the OM.
- Lags: data lag `dl`, management lag `ml`, advice every `af` years.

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
| `utilities_fsquared.R` |  | ICES performance statistics (`icestats`) |
| `tests/` |  | Unit tests (`Rscript tests/run_tests.R`) |

# Inputs: what F² needs from your assessment

`boot/data/run.rda` must contain an `FLStock` called **`run`** with

- the assessment **point estimates** (1 iteration), a single unit,
  season and area;
- complete (no `NA`), non-negative `stock.n`, `harvest`, `m`, `mat`,
  `stock.wt`, `catch.n`, `catch.wt`, `landings.n`, `landings.wt`,
  `discards.n`, `discards.wt`, `harvest.spwn`, `m.spwn` for **all**
  years. Stocks without discards need `discards.n = 0`, not `NA`;
- `units(harvest(run))` equal to `"f"`, a valid `minfbar`–`maxfbar`
  range and, usually, a plus group;
- optionally an `FLPar` called `refpts` with `Blim` and `Btrigger`, used
  only to cross-check the values in `config.R`.

`data.R` checks all of this (see `data/input_checks.csv`) and stops with
a message naming the problem.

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

# Settings

All in `config.R`, which can use `run` to derive defaults. They are
checked by `check_settings()` and `check_refpts()`.

| Setting | Default | Meaning |
|----|----|----|
| `Blim`, `Btrigger` | **EDIT** | Biomass reference points, units of `ssb(run)` |
| `stkname` | `name(run)` | Stock name |
| `iy` | last year of `run` | First (intermediate) year of projections |
| `dl`, `ml`, `af` | 1, 1, 1 | Data lag, management lag, advice frequency. **Review for every stock**, see [Lags](#lags-describing-your-advice-cycle) |
| `dy` | `iy - dl` | Last data year |
| `fy` | `iy + 50` | Final projection year |
| `pys` | last 6 years | Years over which risk and catch are evaluated |
| `srmodels` | `"segreg"` | Any of `"segreg"`, `"bevholt"`, `"ricker"` |
| `sr_years` | all years | SR pairs used to fit the SR model |
| `spryrs` | all years | Years for SPR0 |
| `sr_rho` | `NULL` | `NULL`: AR(1) with estimated ρ; `0`: no autocorrelation |
| `conditioning_ny` | 5 | Recent years used for future biology and selectivity |
| `conditioning_fun` | `"mean"` | `"mean"`, `"geomean"` or `"sample"` (resample years) |
| `bcv_sa` | 0.5 | CV of the error on SSB in the shortcut assessment |
| `fcv_sa`, `fphi_sa` | 0.5, 0 | CV and autocorrelation of the error on F |
| `recyrs_mp` | -2 | Years of recruitment for the forecast geometric mean |
| `cores` | 60% of cores | Parallel workers |
| `fg_mp` | 0–1.5 | F grid for Fmsy |
| `it` | `max(25, 50 * cores)` | Iterations; **\>= 500 for advice** |
| `seed` | 987 | Random seed |

> ⚠️ **Not yet tested:** only the defaults above have been run.
> Untested: `srmodels` other than `"segreg"` (alone or several
> together); `sr_years` shorter than all years; `sr_rho = 0`;
> `conditioning_fun = "geomean"` or `"sample"`; `cores = 1`.

## Lags: describing your advice cycle

`dl`, `ml` and `af` are key parameters: they define far how behind our
perception of the stock is behind the TACs, and thus **affect Fp05**.
Every extra year between the last data and the year the TAC allows a
wider gap between the true stock status and what the advice assumed, and
longer lags can give higher P(SSB \< Blim) at a given F, and lower Fp05.
**Copying another stock’s values, or keeping the defaults unchecked, can
bias the reference points.** Check them against your working group’s
timetable:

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

# Checks

F² checks its inputs before simulating, and the simulations afterwards.
Input checks can stop the run; projection checks only warn.

## Input checks (`data/input_checks.csv`)

Each check is `PASS`, `WARN` or `FAIL`; any `FAIL` stops `data.R`.
Checks are of two kinds only:

- **`FAIL`: preconditions.** Without them the code stops or returns
  wrong results without an error:
  - **FLStock**: class; one iteration, unit, season and area; no `NA` or
    negative values in any slot used; maturity and spawning fractions
    within \[0, 1\], with some mature ages; `harvest` units; fbar range;
    SSB and recruitment \> 0.
  - **Settings**: all present; years, lags, SR models, `sr_rho`,
    conditioning options, CVs, F grid, iterations and cores within what
    the functions accept.
  - **Reference points**: Blim and Btrigger are single positive numbers.
- **`WARN`: ICES guidance and consistency.** The analysis runs but may
  not follow ICES practice: `bcv_sa = 0` (no assessment error), fewer
  than 500 iterations, Blim not below Btrigger, Blim outside the
  observed SSB range (often a units error), Blim/Btrigger different from
  the `refpts` stored with the input.

Each check in `utilities_checks.R` is marked `[A]` (precondition) or
`[B]` (guidance) with its reason. Please follow the same rule when
adding checks.

## Projection checks (`output/projection_checks.csv`, `report/om_*.png`)

- **P(SSB \< Blim) with F = 0** should stay near 0; otherwise Blim and
  the SR model are inconsistent.
- **Recruitment at historical SSB** should resemble historical
  recruitment.
- **Inter-annual change in SSB** should be small in `pys`; otherwise
  increase `fy`.
- **Tuning** reached P(SSB \< Blim) = 5% within tolerance.
- **Monte Carlo error** of P(SSB \< Blim): increase `it` until 2 × SE
  \<= 0.01.
- **Fmsy not at the edge** of `fg_mp`, and Fp05 inside the grid.

All of these ran in the quick test, but only the Monte Carlo error check
has been seen to warn. ⚠️ **Not yet tested:** the warnings of the other
checks.

# Installation

F² depends on FLR packages that change frequently and are rarely tagged.
`boot/SOFTWARE.bib` therefore pins each package to the **commit
validated with this template** (WKTSAT3, December 2026). There are two
ways to install.

## Option 1, quick: binaries from r-universe

``` r
install.packages(c("TAF", "testthat"), repos = "https://cloud.r-project.org")

install.packages(c("FLCore", "ggplotFL", "FLasher", "FLBRP", "FLSRTMB", "mse",
  "msemodules", "mseviz"),
  repos = c(FLR = "https://flr.r-universe.dev",
    CRAN = "https://cloud.r-project.org"))
```

r-universe always serves the latest versions. `data.R` compares them
with `boot/SOFTWARE.bib` and stops if a package is missing or older, and
warns if it is newer than validated. You can run the check yourself:

> ⚠️ **Not yet tested:** a fresh installation with these commands. The
> template was run with packages installed in October 2026, which match
> the pins; the warning for newer versions has not been triggered yet.

``` r
source("utilities_software.R")
check_fsquared_software()
```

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

# Operational guidance

## Test first, then run in full

Run with `Sys.setenv(FSQ_QUICK = "true")` first: 10 iterations, a
6-value F grid and 30 projection years. Results will be rough; the aim
is to see the whole workflow run and to read the checks. Then run with
at least 500 iterations (1000 is better if memory allows) and a grid
length that is a multiple of `cores`.

## Parallel computing

`model_fsquared.R` runs on `cores` workers (`multicore` on Linux,
`multisession` elsewhere). To debug, run sequentially:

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

# Technical notes

## `bias.correct` in `rlnormar1()`

This argument switches the log-normal bias correction (subtracting
$0.5\sigma^2$ from the log mean) on or off. The SR parameters from
`bootstrapSR()` are **not** estimated with that correction, so the
template uses `rlnormar1(bias.correct = FALSE)`. Older `FLCore` versions
defaulted to `TRUE`, so always set it explicitly.

`srrTMB()`, called by `bootstrapSR()`, also has a `bias.correct`
argument, but it is **not** the log-normal correction: it corrects for a
uniform logistic prior on Blim/B0 and only applies to `segreg`.
Whichever value you use there, keep `rlnormar1(bias.correct = FALSE)`.

## Setting the shortcut assessment error (SUGGESTED - NOT STANDARD)

`bcv_sa` should reflect the uncertainty of SSB in the last data year of
your assessment:

``` r
# SAM: 95% CI of SSB -> SD of log(SSB)
tab <- ssbtable(fit)
bcv_sa <- (log(tab[nrow(tab), "High"]) - log(tab[nrow(tab), "Low"])) /
  (2 * 1.96)

# a4a: from simulations of the fit
sims <- stk + simulate(fit, 500)
bcv_sa <- c(sqrt(iterVars(log(ssb(sims)[, ac(dy)]))))
```

> ⚠️ **Not yet tested:** neither snippet has been run on a real SAM or
> a4a fit.

A consistent retrospective pattern (Mohn’s ρ) indicates bias that the
shortcut does not represent; consider it in sensitivity runs. For the
error on F, the ICES EqSim defaults are `fcv_sa = 0.212` and
`fphi_sa = 0.423`.

# Troubleshooting

- **`data.R` stops with input check failures**: read the messages, or
  `data/input_checks.csv`. Each names the slot or setting and what to
  do.
- **Packages missing or older than validated**: see
  [Installation](#installation).
- **P(SSB \< Blim) \> 0 with F = 0**: Blim is not consistent with the SR
  model. Revisit Blim, `srmodels` or `sr_years`.
- **`model.R` stops with “… lies outside the tuning range”**: the F
  giving 5% risk is outside the search range. Widen it in
  `model_fsquared.R` (`tune_range`, or the range of `tune0`); check
  `output/fgrid.csv` from a quick run. ⚠️ Not yet tested: this message
  has not been triggered since the fix.
- **Tuning reached 5% only roughly**: `it` is too small; increase it.
- **Fmsy at the edge of the grid**: extend `fg_mp`.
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
