---
title: Inputs
---

# Inputs: what F² needs from your assessment

`boot/data/run.rda` must contain an `FLStock` called **`run`** with

* a single unit, season and area, and either the assessment **point
  estimates** (1 iteration, as EqSim) or **iterations from the assessment
  uncertainty** (e.g. a4a MCMC, SS3 MVLN draws). Iterations are resampled to
  the `it` OM iterations and the SR model is fitted to each (see
  [Assessment iterations as input](method.md#assessment-iterations-as-input));
* complete (no `NA`), non-negative `stock.n`, `harvest`, `m`, `mat`,
  `stock.wt`, `catch.n`, `catch.wt`, `landings.n`, `landings.wt`,
  `discards.n`, `discards.wt`, `harvest.spwn`, `m.spwn` for **all** years.
  Stocks without discards need `discards.n = 0`, not `NA`;
* `units(harvest(run))` equal to `"f"`, a valid `minfbar`–`maxfbar` range and,
  usually, a plus group;
* optionally an `FLPar` called `refpts` with `Blim` and `Btrigger`, used only
  to cross-check the values in `config.R`.

`data.R` checks all of this (see [Input checks](https://github.com/ices-tools-dev/Fsquared_taf_template#input-checks)) and stops
with a message naming the problem.

## Getting `run` from your assessment

> ⚠️ **Not yet tested:** none of these conversions has been run with this
> template. They follow the SAM and a4a TAF templates and the `ss3om`
> package; check the result with the input checks in `data.R`.

```r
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
`readFLSss3()` takes natural mortality from the biology of the final year
(SS3's `endgrowth`), so M that varies between years (e.g. M blocks or
predation M) is replaced by the final-year values for **all** years.
`harvest` is derived from Z − M, so F is wrong too, and the resulting
`FLStock` does not reproduce the SS3 SSB (found for Central Baltic herring
by M. Cardinale). If your SS3 model has time-varying M, use an `ss3om`
version with the fix (at the time of writing, the fork
`Henning-Winker/ss3om`) or set `m(run)` and `harvest(run)` from the SS3
report, and check `report/om_backcast.png`: with its own recruitment and
Fbar, the `FLStock` should reproduce the assessment SSB.
