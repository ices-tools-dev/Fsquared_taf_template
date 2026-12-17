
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

**Manual**: method, input and configuration reference, diagnostics and
troubleshooting are in [`docs/`](docs/index.md) (GitHub Pages). This
README is the runbook: install, edit, run, verify, update.

**Maintainer**: TBD, contact via the
[issues](https://github.com/ices-tools-dev/Fsquared_taf_template/issues).
No tagged releases yet; the version is the git commit.

## Contents

1.  [Purpose and scope](#purpose-and-scope)
2.  [Before you start](#before-you-start)
3.  [Project map](#project-map)
4.  [First successful run](#first-successful-run)
5.  [Adapt the template](#adapt-the-template), including the
    [lags](#lags-describing-your-advice-cycle)
6.  [Annual update](#annual-update)
7.  [Success and validation](#success-and-validation)
8.  [Support and links](#support-and-links)

# Purpose and scope

Intended users: assessment working groups that have an age-structured
assessment (SAM, a4a, SS3, …) and need **Fp05** and **Fmsy** for the
ICES advice rule. The example stock is North Sea sole. The simulation
behind the numbers is described in the [manual](docs/method.md).

| Reference point | How F² computes it |
|----|----|
| **Fp05** | F target of the ICES advice rule (hockey stick with MSY Btrigger) for which the mean probability of SSB \< Blim over the performance years `pys` is 5%. Found by interpolating between runs (`fsq_tune()`, default) or, with `fp05_search = "bisect"`, by bisection (`tunebisect()`, slower). |
| **Fmsy** | F giving the maximum median long-term catch at constant F (no Btrigger), from a grid of F values (`fg_mp`), **capped at Fp05** as in the ICES guidelines. |
| F05 without AR | F giving 5% risk at constant F; reported for reference and used to start the Fp05 search. |
| B0, Blim/B0 | B0: mean SSB over `pys` with F = 0 in the OM (unfished SSB under the SR and current biology). ICES guidelines (WKNEWREF 2024) ask for the derivation of Blim to be reviewed if Blim \< 15% of B0. |

Reference points are also reported with ICES rounding
(`icesAdvice::icesRound()`) in `output/refpts_ices.csv`.

# Before you start

- **Software**: R (\>= 4.2), the
  [TAF](https://github.com/ices-tools-prod/TAF) package and the FLR
  packages below. On Windows, the pinned build needs
  [Rtools](https://cran.r-project.org/bin/windows/Rtools/).
- **Input**: an `FLStock` called `run` with the inputs and outputs of
  your assessment (single unit, season and area; complete, non-negative
  slots; `units(harvest(run)) == "f"`), saved in
  `boot/initial/data/run.rda`, and your `Blim` and `Btrigger`. Full
  requirements and how to get `run` from SAM, a4a or SS3: [manual,
  Inputs](docs/inputs.md).
- **Source of truth**: your assessment. Do not edit `boot/data/`; it is
  copied from `boot/initial/data/`.

## Installation

F² depends on FLR packages that change frequently and are rarely tagged.
`boot/SOFTWARE.bib` therefore pins each package to the **commit
validated with this template** (WKTSAT3, December 2026). There are two
ways to install.

### Option 1, quick: binaries from r-universe

``` r
install.packages(c("TAF", "icesAdvice"),
  repos = getOption("repos"))   # your default CRAN mirror

install.packages(c("FLCore", "ggplotFL", "FLasher", "FLBRP", "FLSRTMB", "mse",
  "msemodules", "mseviz"),
  repos = c(FLR = paste0("https:", "//flr.r-universe.dev"),
    getOption("repos")))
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

### Option 2, reproducible: the pinned versions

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

# Project map

Each stage reads the previous one and writes one folder. A script
finishing is not enough: check the artifact.

| Stage | Script | Produces |
|----|----|----|
| BOOT: declare and restore | `taf.boot()` | `boot/data/` (from `boot/DATA.bib`), `boot/library/` if `software = TRUE` (from `boot/SOFTWARE.bib`) |
| DATA: check inputs | `data.R` | `data/input_checks.csv`, `data/software.csv` |
| MODEL: OM, F grid, Fp05 search | `model.R` | `model/fsquared.rda` |
| OUTPUT: reference points, checks | `output.R` | `output/refpts.csv`, `output/refpts_ices.csv`, `output/fgrid.csv`, `output/projection_checks.csv`, … |
| REPORT: figures | `report.R` | `report/*.png`, `report/report_fsquared.md` |
| VERIFY | input checks, projection checks, tests | see [Success and validation](#success-and-validation) |

**Source files** (edit only those marked) and helpers:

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

# First successful run

Run the quick test first (10 iterations, short grid, minutes), then the
full run (hours). From the template root:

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

Why quick first: results are rough, but the whole workflow runs and you
can read the checks before spending hours. For advice use at least 1000
iterations (`it`).

**Success looks like**: `data/input_checks.csv` without `FAIL`;
`output/refpts.csv` with Fp05, Fmsy and the Fmsy range;
`report/report_fsquared.md` and the figures in `report/`; no unexplained
`WARN` in `output/projection_checks.csv`. Then read [Success and
validation](#success-and-validation).

> **Run time:** the full run of the example (`it = 1000`, 12 cores) took
> 1.4 h on a laptop (AMD Ryzen AI Max PRO 390), with
> `conditioning_fun = "mean"`; with the default 6 cores expect roughly
> twice the grid time. ⚠️ Not yet run at `it = 1000` with
> `conditioning_fun = "sample"` (the default).

**Fp05 search**: by default (`fp05_search = "interp"`) Fp05 is found by
interpolating between runs, on a 24 + 12 value F grid. At `it = 1000`
this gave the same reference points as bisection (`"bisect"`) with a
60-value grid in 57% of the time: [manual,
Configuration](docs/configuration.md#fp05-search-and-f-grid).

# Adapt the template

`config.R` is the only script you normally edit (lines marked `EDIT`).
Values and files to replace for your stock:

| What | Where | Note |
|----|----|----|
| Assessment `FLStock` `run` | `boot/initial/data/run.rda` | [Inputs](docs/inputs.md) |
| Input declaration | `boot/DATA.bib` | Update for your file |
| `Blim`, `Btrigger` | `config.R` | **EDIT**; units of `ssb(run)`; `Blim` can be one value per iteration |
| `dl`, `ml`, `af` | `config.R` | **Review for every stock**, see [Lags](#lags-describing-your-advice-cycle) |
| `srmodels` | `config.R` | `"segreg"` (default), `"bevholt"`, `"ricker"`, or `"segreg_blim"` alone |
| `it`, `seed`, `cores`, `fp05_search` | `config.R` | `it` \>= 500 for advice |

All other settings (`pys`, `sr_years`, `conditioning_*`, `bcv_sa`,
`fcv_sa`, `fg_mp`, …) have defaults and are described in the [manual,
Configuration](docs/configuration.md). Settings are checked by
`check_settings()` and `check_refpts()`.

> ⚠️ **Not yet tested:** only the defaults, plus quick runs (10
> iterations) with `srmodels = "segreg_blim"`, and with a 5-iteration
> `run`, per-iteration Blim and `srmodels = c("segreg", "bevholt")`.
> Other options are listed in the [manual](docs/configuration.md).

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

The advice rule compares Btrigger with SSB at the start of the TAC year,
from a short-term forecast from the last data year (geometric-mean
recruitment, status quo F), as in ICES advice. An in-year survey does
not change `dl` in this shortcut MSE; its benefit can instead be
reflected in a smaller `bcv_sa`. `iy` is the year of the first simulated
assessment; it only affects the start of the projections, not the
long-term reference points.

# Annual update (PROVISIONAL)

1.  Rerun your assessment with the new data year and save the new
    `FLStock` as `boot/initial/data/run.rda`; update `boot/DATA.bib` if
    the file changed.
2.  Revisit `Blim`, `Btrigger` and the lags (`dl`, `ml`, `af`) if the
    advice cycle or the reference points changed.
3.  `taf.boot(software = FALSE)`, then the quick run: `data.R` must pass
    the input checks.
4.  Full run (`FSQ_QUICK = "false"`, `it` \>= 500).
5.  Compare `output/refpts.csv` with last year’s (keep a copy), explain
    changes, and read `output/projection_checks.csv`.
6.  Check `data/software.csv` against `boot/SOFTWARE.bib` (or rebuild
    with `taf.boot(software = TRUE)`) so results stay comparable.

# Success and validation

A run is successful when:

- `data/input_checks.csv` has no `FAIL`, and every `WARN` is understood;
- `output/refpts.csv` (and `output/refpts_ices.csv`, ICES rounding)
  exist;
- `output/projection_checks.csv` has no unexplained `WARN`;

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
  error), fewer than 1000 iterations, Blim not below Btrigger (in every
  iteration), Blim outside the observed SSB range (often a units error),
  Blim/Btrigger different from the `refpts` stored with the input.

The number of iterations in `run` is reported (`PASS`) but never fails:
point estimates and assessment iterations are both accepted.

Each check in `utilities_checks.R` is marked `[A]` (precondition) or
`[B]` (guidance) with its reason. Please follow the same rule when
adding checks.

## Expected outputs

| File | Contents |
|----|----|
| `output/refpts.csv` | Blim, Btrigger, Fp05 (with P(SSB \< Blim) and its 95% Monte Carlo interval), Fmsy, **Fmsy range**, F05 without AR, B0, Blim/B0, risk at F = 0 |
| `output/refpts_ices.csv` | The main reference points with ICES rounding (`icesAdvice::icesRound()`) |
| `output/settings.csv` | Every setting used in the run |
| `output/fgrid.csv`, `report/fgrid_*.png` | Catch, SSB, realised F and P(SSB \< Blim) by F target |
| `report/report_fsquared.md` | Tables and main figures in one file |

The full list, with the figures, is in [manual, Outputs and
diagnostics](docs/diagnostics.md).

> ⚠️ **Not yet tested:** these figures and the Fmsy range have only been
> checked with the quick run of the example stock (10 iterations), not
> with a full run or another stock.

## Projection checks (proposed, beta)

> 🧪 **Proposed, not standard.** These checks are a first proposal. They
> are not established ICES diagnostics, their thresholds are
> provisional, and they only warn. Use them as prompts for a closer
> look, not as pass/fail criteria.

`output/projection_checks.csv` reports risk without fishing, recruitment
at historical SSB, SSB stability over `pys`, tuning convergence, Monte
Carlo error of P(SSB \< Blim) at Fp05, grid edges and Blim/B0 (ICES
guidance: review Blim if \< 15% of B0). What each means and how to read
it: [manual, Outputs and
diagnostics](docs/diagnostics.md#projection-checks-proposed-beta). ⚠️
**Not yet tested:** the warnings of most of these checks in a real run.

## Unit tests

Unit tests of the checks are not part of this repository yet. The checks
themselves run in every run: the input checks in `data.R` and the
projection checks in `output.R`.

# Support and links

- **Manual**: [docs/](docs/index.md) (method, inputs, configuration,
  diagnostics).
- **Troubleshooting**: [manual](docs/troubleshooting.md). The most
  common: `data.R` stops with input check failures (read the messages or
  `data/input_checks.csv`); packages missing or older than validated
  (see [Before you start](#before-you-start)); different results on
  another computer (compare `data/software.csv`).
- **Open issues for review**: [OPEN_ISSUES.md](OPEN_ISSUES.md).
- **Issues**: [GitHub
  issues](https://github.com/ices-tools-dev/Fsquared_taf_template/issues);
  problems in a particular FLR package on its repository under
  [github.com/flr](https://github.com/flr/).
- **Maintainer**: TBD (see the issues). Authors are listed at the top.

**License**: code under the EUPL 1.2. This document is licensed under a
Creative Commons Attribution-ShareAlike 4.0 International Public
License.
