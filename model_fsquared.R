# model_fsquared.R - runs Fsquared search for Ftarget
# Fsquared/model_fsquared.R

#===============================================================================
# Fsquared - estimation of F reference points for the ICES advice rule
# Authors: participants of ICES MGWG workshop on the validation of new tool for refpts
#	  Iago Mosqueira (WMR) <iago.mosqueira@wur.nl>
#	  Ernesto Jardim (IPMA) <ernesto.jardim@ipma.pt>
#	  John Trochta (IMR) <john.tyler.trochta@hi.no>
#	  Arni Magnusson (SPC) <arnim@spc.int>
#	  Max Cardinale (SLU) <massimiliano.cardinale@slu.se>
#	  Dorleta Garcia (ICES) <dorleta.garcia@ices.dk>
#	  Colin Millar (ICES) <colin.millar@ices.dk>
#
# Distributed under the terms of the EUPL 1.2
#===============================================================================

# Before: data/input.rda (run, settings; created and checked by data.R)
# After:  model/fsquared.rda
#   - om:      operating model, FLom
#   - srpars:  SR parameters per iteration (a, b, m, sigmaR, rho), FLPar
#   - fgrid:   constant-F runs over fg_mp (+ fg_refine values), FLmses
#   - tune0:   F giving P(SB<Blim) = 5% without Btrigger, FLmse
#              (fp05_search = "bisect"; NULL with "interp")
#   - F05_noAR: F giving P(SB<Blim) = 5% without Btrigger
#   - tune:    F giving P(SB<Blim) = 5% with Btrigger (Fp05), FLmse
#   - tune_trace: F and P(SB<Blim) at each step of the "interp" search
#   - om_checks: OM diagnostics (F=0 risk by year, recruitment, B0,
#                backcast of the input)
#   - PBlim_F0:  P(SB<Blim) at F=0, mean over pys
#   - tune_tol:  tolerance of the Fp05 search
#   - idx, Blim_it: input iteration and Blim of each OM iteration

library(TAF)
mkdir("model")

source("utilities_software.R")
load_fsquared_packages(c("mse", "msemodules", "FLBRP", "FLasher", "FLSRTMB"))

source("utilities_fsquared.R")

# LOAD validated inputs and settings (see config.R)
load("data/input.rda")

set.seed(seed)

# OM ITERATIONS: point estimates propagated, or assessment iterations
# resampled (idx: input iteration used by each OM iteration)
nrun <- dims(run)$iter
idx <- om_iter_index(nrun, it)

# Reference points used by the OM: values in config.R, Blim per iteration
Blim_it <- blim_iters(Blim, idx, nrun)
refpts <- if (length(unique(Blim_it)) == 1)
  FLPar(c(Blim = Blim_it[1], Btrigger = Btrigger)) else
  FLPar(array(rbind(Blim_it, Btrigger), dim = c(2, it), dimnames = list(
    params = c("Blim", "Btrigger"), iter = seq_len(it))))

# PARALLEL setup via doFuture: forked workers where supported (Linux, macOS
# outside RStudio), background R sessions otherwise (Windows); no workers
# with 1 core
if (cores == 1) {
  plan(sequential)
} else if (parallelly::supportsMulticore()) {
  plan(multicore, workers=cores)
} else {
  plan(multisession, workers=cores)
}

options(doFuture.rng.onMisuse="ignore")

#===============================================================================
# OM conditioning
#===============================================================================

# TEST internal consistency of the input: backcast with its own recruitment
# and catch (or Fbar) should reproduce SSB and Fbar (report only)
backcast <- backcast_run(run)

# Stock-recruitment relationship(s)
# To use SR parameters estimated by the assessment model (e.g. SS3, a4a),
# see README, 'Stock-recruitment from the assessment model'.

# FIT and SELECT model by largest logLik, on SR pairs in sr_years:
# bootstrapped pairs (1 iteration), the pairs of each assessment iteration,
# or segmented regression with breakpoint at Blim (see fit_sr_om())
srpars <- fit_sr_om(window(run, start=min(sr_years), end=max(sr_years)),
  idx=idx, models=srmodels, blim=Blim_it,
  spr0=mean(spr0y(run)[, ac(spryrs)]))

# GENERATE future deviances: lognormal, autocorrelated unless sr_rho = 0.
# bootstrapSR() estimates parameters without the lognormal bias correction,
# so bias.correct must be FALSE (see README)
srdevs <- rlnormar1(sdlog=srpars$sigmaR,
  rho=if (is.null(sr_rho)) srpars$rho else sr_rho,
  years=seq(dy, fy), bias.correct=FALSE)

# BUILD FLom, OM FLR object
om <- FLom(stock=om_stock(run, idx), refpts=refpts, model="mixedsrr",
  params=srpars, deviances=srdevs, name=stkname)

# SETUP om future: weights, maturity, M and selectivity from the last
# conditioning_ny years, averaged ("mean") or resampled ("sample")
om <- fwdWindow(om, end=fy, nsq=conditioning_ny, fun=conditioning_fun)

#===============================================================================
# OM diagnostic(s), plotted in report.R and checked in output.R
#===============================================================================

# TEST Blim with F=0 projection
f0 <- fwd(om, control=fwdControl(quant='fbar', value=0, year=seq(iy + 1, fy)))

# COMPUTE P(SB<Blim) in time with no fishing
# Risk at F=0 is the part of the 5% reached without any fishing. It is often
# ~0, but can be a real property of the OM (e.g. a low-productivity regime,
# variable or autocorrelated recruitment), not necessarily an error in Blim
om_f0 <- performance(f0, statistics=icestats["PBlim"])[,
  .(PBlim=mean(data)), by=year]

# STOP if no F can give 5% risk: P(SB<Blim) at F=0, averaged over pys as in
# the Fp05 criterion, already reaches 5%
PBlim_F0 <- om_f0[year %in% pys, mean(PBlim)]
if (PBlim_F0 >= 0.05) {
  save(om_f0, file="model/om_f0.rda")
  stop("With F = 0, P(SB<Blim) over pys is already ", round(PBlim_F0, 3),
    ", so no F gives 5% risk and Fp05 is not defined for this OM. This can ",
    "be a real property of the OM (e.g. a low-productivity regime); if it ",
    "is not intended, check Blim, srmodels and sr_years. P(SB<Blim) by year ",
    "is in model/om_f0.rda.", call. = FALSE)
}

# TEST Recruitment predictions
# If SSB is projected to the level of the historical period used to estimate
# the S/R parameters, recruitment should be similar to recruitment during the
# same period
ssbhistorical <- fwd(om, control=fwdControl(quant='ssb_nextyear',
  value=mean(ssb(om)[,ac(sr_years)]), year=seq(iy + 1, fy-1)))

om_rec <- list(
  projected = c(rec(ssbhistorical)[, ac(fy-1)]),
  historical = c(iterMedians(rec(ssbhistorical)[, ac(sr_years)])))

# B0: mean SSB over pys with F = 0, per iteration (unfished SSB under the
# OM's SR and current biology). ICES (WKNEWREF 2024) asks Blim to be
# reviewed if below 15% of B0; checked in output.R
B0 <- c(yearMeans(ssb(f0)[, ac(pys)]))

# Biomass stability in pys is checked in output.R on the Fp05 run

om_checks <- list(f0=om_f0, rec=om_rec, B0=B0, backcast=backcast)

#===============================================================================
# MP
#===============================================================================

# SET intermediate year + start of runs, lags and frequency
mseargs <- list(iy=iy, fy=fy, data_lag=dl, management_lag=ml, frq=af)

# SET shortcut estimator uncertainty: F and SSB deviances and auto-correlation
# Note your SSB deviances and auto-correlation have very little impact on the P(SB<Blim)
sdevs <- shortcut_devs(om, SSBcv=bcv_sa, Fcv=fcv_sa, Fphi=fphi_sa)

# SETUP standard ICES advice rule, initially without Btrigger (constant F)
arule <- mpCtrl(

  # (est)imation method: shortcut + short-term forecast of SSB at the start
  # of the advice year (utilities_fsquared.R), + SSB deviances
  est = mseCtrl(method=shortcut.sa_stf,
    args=list(SSBdevs=sdevs$SSB, recyrs=recyrs_mp)),

  # hcr: hockeystick (fbar ~ ssb | lim, trigger, target, min)
  hcr = mseCtrl(method=hockeystick.hcr,
    args=list(lim=0, trigger=0, target=NA, min=0,
    metric="ssb", output="fbar")),

  # (i)mplementation (sys)tem: tac.is (C ~ F)
  isys = mseCtrl(method=tac.is, args=list(recyrs=recyrs_mp, Fdevs=sdevs$F))
)

#===============================================================================
# Run simulations
#===============================================================================

# RUN over Ftarget grid, constant F (no Btrigger): used for Fmsy, and with
# fp05_search = "interp" also for F05_noAR
run_fgrid <- function(fs) mps(om, ctrl=arule, args=mseargs,
  hcr=list(target=fs), names=paste0("F", fs))

# COMPUTE performance over pys: catch for Fmsy, P(SB<Blim) for Flim/Fp05
perf_fgrid <- function(g) {
  performance(g) <- performance(g,
    statistics=icestats[c("C", "SB", "F", "PBlim")], years=pys, type="arule")
  g
}

fgrid <- perf_fgrid(run_fgrid(fg_mp))

# REFINE: second pass with fg_refine extra F values near the maximum median
# catch and where P(SB<Blim) first reaches 5% (none if fg_refine = 0)
fg_extra <- fsq_refine_grid(fgrid_pblim(performance(fgrid)), n=fg_refine)
if (length(fg_extra) > 0) {
  fgrid2 <- run_fgrid(fg_extra)
  fgrid <- perf_fgrid(FLmses(setNames(c(fgrid@.Data, fgrid2@.Data),
    c(names(fgrid), names(fgrid2)))))
  rm(fgrid2)
}

# TOLERANCE of the Fp05 search: tuning stops when P(SB<Blim) over pys is
# within 0.05 +- tune_tol in these iterations (numerical error). Keep it below
# the sampling error, mc_halfwidth in config.R. Provisional value
tune_tol <- 0.005

# FIND F05_noAR, the F giving P(B < Blim) = 5% WITHOUT Btrigger, which
# starts the Fp05 search, and then Fp05, the Ftarget giving mean
# P(B < Blim) = 5% WITH Btrigger. Btrigger can only lower F, so Fp05 is at
# least F05_noAR: search from there to twice that value, or to the grid F
# above the 5% crossing if higher (F05_noAR near 0 gives a too narrow range)

# BRACKET F05_noAR from the F grid: the grid F values either side of where
# P(B < Blim) first reaches 5%. Stops with what to change in config.R if it
# does not cross 5% inside the grid
fgrid_risk <- fgrid_pblim(performance(fgrid))
tune0_range <- fsq_bracket(fgrid_risk$F, fgrid_risk$PBlim, target=0.05)

if (fp05_search == "bisect") {

  # "bisect": both found with mse::tunebisect(), one run per step. The
  # F05_noAR search starts from the grid bracket, not from a multiple of
  # Fmsy(segreg) from FLBRP, which can be 0 (range 0 - 0) when yield per
  # recruit has no maximum

  tune0 <- tunebisect(om, control=arule, args=mseargs,
    tune=list(target=tune0_range),
    statistic=icestats["PBlim"], prob=0.05, tol=tune_tol, years=pys)

  # tunebisect() only warns and returns the two end runs (an FLmses) if the
  # 5% risk is not reached within the range: stop here with a clear message
  check_tuning <- function(x, range, what, hint) {
    if (is(x, "FLmses"))
      stop(what, " lies outside the tuning range (", paste(round(range, 3),
        collapse = " - "), "). ", hint, call. = FALSE)
    invisible(x)
  }
  check_tuning(tune0, tune0_range, "F with 5% risk without Btrigger",
    paste("The range comes from the F grid, so P(SB<Blim) differs between",
      "the grid and the tuning runs: increase it, or use fp05_search =",
      "\"interp\" in config.R."))
  F05_noAR <- args(control(tune0, "hcr"))$target

  # SET Btrigger
  args(arule$hcr)$trigger <- Btrigger

  tune_range <- c(F05_noAR, max(2 * F05_noAR, tune0_range[2]))
  tune <- tunebisect(om, control=arule, args=mseargs,
    tune=list(target=tune_range),
    statistic=icestats["PBlim"], prob=0.05, tol=tune_tol, years=pys)
  check_tuning(tune, tune_range, "Fp05", paste("Fp05 is above 2 x F05_noAR",
    "or below F05_noAR: check Btrigger in config.R."))
  tune_trace <- NULL

} else {

  # "interp": F05_noAR interpolated where the grid's P(B < Blim) crosses
  # 5%; Fp05 by interpolating between runs (regula falsi on the logit
  # scale, bisection fallback), see fsq_solve()
  tune0 <- NULL
  F05_noAR <- fsq_cross(fgrid_risk$F, fgrid_risk$PBlim, target=0.05)

  # SET Btrigger
  args(arule$hcr)$trigger <- Btrigger

  # Lower end: the largest grid F below F05_noAR, whose risk is < 5% also
  # with Btrigger
  tune_range <- c(max(fgrid_risk[F < F05_noAR & PBlim < 0.05, F]),
    max(round(2 * F05_noAR, 4), tune0_range[2]))
  tuning <- fsq_tune(om, control=arule, args=mseargs, range=tune_range,
    years=pys, prob=0.05, tol=tune_tol, maxit=12)
  tune <- tuning$run
  tune_trace <- tuning$trace
  print(tune_trace)
}

# COMPUTE performance
performance(tune) <- performance(tune, statistics=icestats, years=pys,
  type="arule", run="tune")

# CHECK Fp05 value
args(control(tune, "hcr"))$target

# SAVE
save(fgrid, om, srpars, tune, tune0, F05_noAR, tune_trace, om_checks,
  PBlim_F0, tune_tol, mseargs, idx, Blim_it, file="model/fsquared.rda")
