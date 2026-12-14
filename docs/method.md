---
title: Method
---

# Method and technical notes

## Simulation set-up

* **Operating model (OM)**: the assessment `FLStock` replicated `it` times,
  or, if `run` holds iterations from the assessment uncertainty (e.g. a4a
  MCMC, SS3 MVLN), those iterations resampled to `it`. Recruitment from
  stock–recruitment models bootstrapped with `FLSRTMB::bootstrapSR()`
  (point estimates) or fitted with `fmle()` to the SR pairs of each
  assessment iteration; best model by likelihood per iteration. Optionally
  segmented regression with the breakpoint fixed at Blim (`"segreg_blim"`,
  EqSim `SegregBlim`). Log-normal AR(1) deviances (default). Future weights,
  maturity, M and selectivity from the last `conditioning_ny` years, averaged
  or resampled.
* **Management procedure (MP)**, the ICES advice cycle:
  * *Estimation* (`shortcut.sa_stf`, in `utilities_fsquared.R`): the
    "assessment" is the OM stock up to the last data year, projected to the
    start of the advice (TAC) year with geometric-mean recruitment
    (`recyrs_mp`) and status quo F, as in the ICES short-term forecast. The
    forecast SSB, with log-normal error of CV `bcv_sa` (default 0, as
    EqSim), is what the advice rule compares with Btrigger. There is no
    observation error model. Until December 2026 the template used
    `msemodules::shortcut.sa`, which passes SSB in the last data year, i.e.
    two years before the TAC year with `dl = 1`, `ml = 1`.
  * *HCR* (`hockeystick.hcr`): ICES advice rule, F target reduced linearly
    below Btrigger.
  * *Implementation* (`tac.is`): short-term forecast to the advice year, with
    geometric-mean recruitment (`recyrs_mp`) and error on F (`fcv_sa`,
    `fphi_sa`; default the EqSim values 0.212 and 0.423), giving a TAC that
    is applied to the OM.
* Lags: data lag `dl`, management lag `ml`, advice every `af` years.
* Risk and catch are averaged over the performance years `pys` at the end of
  the projection, taken to represent the long term.

## Technical notes

### `bias.correct` in `rlnormar1()`

This argument switches the log-normal bias correction (subtracting
$0.5\sigma^2$ from the log mean) on or off. The SR parameters from
`bootstrapSR()` (and from `fmle()` or `"segreg_blim"`, used with assessment
iterations or a fixed breakpoint) are **not** estimated with that correction,
so the template uses `rlnormar1(bias.correct = FALSE)`. Older `FLCore` versions defaulted to
`TRUE`, so always set it explicitly.

`srrTMB()`, called by `bootstrapSR()`, also has a `bias.correct` argument,
but it is **not** the log-normal correction: it corrects for a uniform
logistic prior on Blim/B0 and only applies to `segreg`. Whichever value you
use there, keep `rlnormar1(bias.correct = FALSE)`.

### Setting the shortcut assessment error

The defaults are the ICES EqSim values agreed at WKMSYREF4 (ICES 2016):
error on F with `fcv_sa = 0.212` and `fphi_sa = 0.423`, and no separate
error on SSB (`bcv_sa = 0`). WKNEWREF 2024 notes that, because the template
does a short-term forecast in every simulated year, it is enough to
characterise the uncertainty of the assessment. Stock-specific values can
replace the defaults (SUGGESTED - NOT STANDARD); `bcv_sa` should then reflect
the uncertainty of SSB in the last data year of your assessment:

```r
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

> ⚠️ **Not yet tested:** none of these snippets has been run on a real SAM,
> a4a or SS3 fit.

Iterations in `run` and the shortcut error are different sources of
uncertainty:

* **Iterations in `run`** describe uncertainty about the true starting stock
  in the OM and about productivity (i.e. SR is fitted per iteration).
* **`bcv_sa`, `fcv_sa` and `fphi_sa`** describe the error of each future
  assessment and advice relative to the OM, drawn again in every simulated
  year.

So do not set `bcv_sa` to 0 because `run` has iterations. The risk of
counting error twice lies between `bcv_sa` and the F error instead: the
EqSim defaults put the assessment error into the F error (`bcv_sa = 0`). If
you add a stock-specific `bcv_sa`, consider whether `fcv_sa` should then be
modified (e.g. smaller).

> ⚠️ **To check:** how WKMSYREF4 (ICES 2016) derived `Fcv` and `Fphi`, and
> whether they were meant to include the error on SSB.

A consistent retrospective pattern (Mohn's ρ) indicates bias that the
shortcut does not represent; consider it in sensitivity runs.

### Assessment iterations as input

If `run` has several iterations (e.g. a4a MCMC, SS3 MVLN draws via
`ss3diags2::ss3mvln()`), `model_fsquared.R`

* resamples them to the `it` OM iterations (without replacement if there are
  at least `it`, otherwise with replacement; the index is saved as `idx`);
* fits each SR model in `srmodels` with `fmle()` to the SR pairs of each
  assessment iteration and keeps the one with the largest likelihood, as in
  the megrim example (D. Garcia, M. Altuna); σR and ρ come from the residuals
  of that fit. `bootstrapSR()` is not used, because the iterations already
  carry the uncertainty about the SR pairs;
* uses Blim per iteration if `Blim` in `config.R` has one value per iteration
  of `run` (e.g. a breakpoint or empirical Blim computed for each MCMC draw).

The F search starts from the first iteration. Reference points are single
values over all iterations, as for point estimates.

### Stock-recruitment from the assessment model

When the assessment estimates the SR relationship internally, the OM can use
those parameters instead of fitting new ones. Replace the `fit_sr_om()` call
in `model_fsquared.R` with an `FLPar` of the same form: one column per OM
iteration with `a`, `b`, `m` (1 Beverton–Holt, 2 Ricker, 3 segmented
regression, as in `FLCore::mixed()`), `sigmaR` and `rho`.

```r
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

### Sensitivity: stochastic biology (not part of the template)

`conditioning_fun = "sample"` resamples whole recent years of weights,
maturity, M and selectivity (as EqSim). M. Cardinale (SLU) proposed a
parametric alternative for Central Baltic herring: log weight- and M-at-age
detrended, with age-specific AR(1) and correlated innovations across ages,
centred on a recent mean (`CBH_stochastic_biology_fast.R`). It is under
review for a future option (see [OPEN_ISSUES.md](https://github.com/ices-tools-dev/Fsquared_taf_template/blob/main/OPEN_ISSUES.md)); for now it
can be used as a sensitivity run by overwriting the future years of
`stock.wt`, `catch.wt` and `m` in `stock(om)` after `fwdWindow()` in
`model_fsquared.R`. Compare Fp05 and Fmsy with the default run.
