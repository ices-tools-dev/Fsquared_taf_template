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
#   - srpars:  bootstrapped SR parameters, FLPar
#   - fgrid:   constant-F runs over fg_mp, FLmses (for Fmsy)
#   - tune0:   F giving P(SB<Blim) = 5% without Btrigger, FLmse
#   - tune:    F giving P(SB<Blim) = 5% with Btrigger (Fp05), FLmse
#   - om_checks: OM diagnostics (F=0 risk by year, recruitment)
#   - PBlim_F0:  P(SB<Blim) at F=0, mean over pys
#   - tune_tol:  tolerance of the Fp05 search

library(TAF)
mkdir("model")

source("utilities_software.R")
load_fsquared_packages(c("mse", "msemodules", "FLBRP", "FLasher", "FLSRTMB"))

source("utilities_fsquared.R")

# LOAD validated inputs and settings (see config.R)
load("data/input.rda")

# Reference points used by the OM: values in config.R
refpts <- FLPar(c(Blim = Blim, Btrigger = Btrigger))

set.seed(seed)

# PARALLEL setup via doFuture
if(os.linux()) {
  plan(multicore, workers=cores)
} else {
  plan(multisession, workers=cores)
}

options(doFuture.rng.onMisuse="ignore")

#===============================================================================
# OM conditioning
#===============================================================================

# Stock-recruitment relationship(s)
# The file utilities_fsquared.R has code examples to condition the OM
# using stock recruitment parameters estimated by the stock assessment
# model, like SS3, SAM and a4a.

# BOOTSTRAP and SELECT model by largest logLik, on SR pairs in sr_years
srpars <- bootstrapSR(window(run, start=min(sr_years), end=max(sr_years)),
  iters=it, spr0=mean(spr0y(run)[, ac(spryrs)]), models=srmodels,
  verbose=FALSE)

# GENERATE future deviances: lognormal, autocorrelated unless sr_rho = 0.
# bootstrapSR() estimates parameters without the lognormal bias correction,
# so bias.correct must be FALSE (see README)
srdevs <- rlnormar1(sdlog=srpars$sigmaR,
  rho=if (is.null(sr_rho)) srpars$rho else sr_rho,
  years=seq(dy, fy), bias.correct=FALSE)

# BUILD FLom, OM FLR object
om <- FLom(stock=propagate(run, it), refpts=refpts, model="mixedsrr",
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

# Biomass stability in pys is checked in output.R on the Fp05 run

om_checks <- list(f0=om_f0, rec=om_rec)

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

  # (est)imation method: shortcut.sa + SSB deviances
  est = mseCtrl(method=shortcut.sa,
    args=list(SSBdevs=sdevs$SSB)),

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

# RUN over Ftarget grid, constant F (no Btrigger): used for Fmsy
fgrid <- mps(om, ctrl=arule, args=mseargs, hcr=list(target=fg_mp),
  names=paste0("F", fg_mp))

# COMPUTE performance over pys: catch for Fmsy, P(SB<Blim) for Flim/Fp05
performance(fgrid) <- performance(fgrid,
  statistics=icestats[c("C", "SB", "F", "PBlim")], years=pys, type="arule")

# TOLERANCE of the Fp05 search: tuning stops when P(SB<Blim) over pys is
# within 0.05 +- tune_tol in these iterations (numerical error). output.R
# also asks the Monte Carlo error to be <= 2 * tune_tol (2 * SE), so that the
# numerical error stays smaller than the sampling error. Provisional values
tune_tol <- 0.005

# GET Ftarget search start from FMSY(run, segreg)
rps <- brp(FLBRP(run, sr=fmle(as.FLSR(run, model="segreg"),
  control=list(trace=0))))

# FIND F giving P(B < Blim) = 5% WITHOUT Btrigger; starting point for Fp05
tune0 <- tunebisect(om, control=arule, args=mseargs,
  tune=list(target=round(mean(fmsy(rps)), 3) * c(0.50, 1.50)),
  statistic=icestats["PBlim"], prob=0.05, tol=tune_tol, years=pys)

# tunebisect() only warns and returns the two end runs (an FLmses) if the
# 5% risk is not reached within the range: stop here with a clear message
check_tuning <- function(x, range, what) {
  if (is(x, "FLmses"))
    stop(what, " lies outside the tuning range (", paste(round(range, 3),
      collapse = " - "), "). Widen the range in model_fsquared.R.",
      call. = FALSE)
  invisible(x)
}
check_tuning(tune0, round(mean(fmsy(rps)), 3) * c(0.50, 1.50),
  "F with 5% risk without Btrigger")

# SET Btrigger
args(arule$hcr)$trigger <- refpts(om)$Btrigger

# FIND Fp05: Ftarget that gives mean P(B < Blim) = 5% WITH Btrigger.
# Btrigger can only lower F, so Fp05 is at least the F found above: search
# from there to twice that value
tune_range <- args(control(tune0)$hcr)$target * c(1, 2)
tune <- tunebisect(om, control=arule, args=mseargs,
  tune=list(target=tune_range),
  statistic=icestats["PBlim"], prob=0.05, tol=tune_tol, years=pys)
check_tuning(tune, tune_range, "Fp05")

# COMPUTE performance
performance(tune) <- performance(tune, statistics=icestats, years=pys,
  type="arule", run="tune")

# CHECK Fp05 value
args(control(tune, "hcr"))$target

# SAVE
save(fgrid, om, srpars, tune, tune0, om_checks, PBlim_F0, tune_tol, mseargs,
  file="model/fsquared.rda")
