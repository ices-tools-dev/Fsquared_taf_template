# config.R - ALL user settings for the Fsquared analysis
# Fsquared_taf_template/config.R

# Distributed under the terms of the EUPL-1.2

# This is the only script most users need to edit. It is sourced by data.R
# AFTER the assessment output has been loaded, so the FLStock 'run' can be
# used to derive defaults. Every value is checked by check_settings() and
# check_refpts() (utilities_checks.R) before any simulation is run; problems
# are reported in data/input_checks.csv.
#
# Lines marked 'EDIT' are stock-specific and must be reviewed for every stock.

# -- STOCK

# Name of the stock, used in object names and tables
stkname <- name(run)

# EDIT: Blim and MSY Btrigger, same units as ssb(run).
# Blim can be one value, or one value per iteration of 'run' when 'run' holds
# assessment iterations and Blim was derived for each of them (e.g. from the
# SR pairs of each MCMC draw). Btrigger is a single value
Blim <- 34788
Btrigger <- 48340

# -- YEARS AND LAGS
#
# EDIT: iy, dl, ml and af describe YOUR advice cycle and change Fp05: every
# extra year of lag between data and implementation lets SSB drift further
# from what the advice was based on, raising P(SSB < Blim). Do not keep the
# defaults without checking them against your working group's timetable.
# See 'Lags: describing your advice cycle' in README.md for examples.

# Initial year of projections: the year the first simulated assessment and
# advice take place
iy <- dims(run)$maxyear

# Data lag: years between the last year of data used by the assessment and
# the year the assessment is done (1: assessment in y uses data up to y-1)
dl <- 1

# Management lag: years between the assessment and the year the advice
# applies to (1: advice given in y is for y+1)
ml <- 1

# Assessment (advice) frequency, in years (2: biennial advice)
af <- 1

# Last data year
dy <- iy - dl

# Final year of projections. Check the 'IAC(B)' diagnostic in report/ to make
# sure biomass has stabilised well before the years in 'pys'
fy <- iy + 50

# Years over which performance (P(SB<Blim), catch) is averaged
pys <- seq(fy - 5, fy)

# -- OPERATING MODEL: stock-recruitment

# EDIT: SR models; the best (largest logLik) is chosen per iteration.
#   "segreg", "bevholt", "ricker": fitted with FLSRTMB::bootstrapSR() to
#     bootstrapped SR pairs (1-iteration 'run'), or with fmle() to the SR
#     pairs of each iteration (multi-iteration 'run')
#   "segreg_blim": segmented regression with the breakpoint fixed at Blim
#     (EqSim 'SegregBlim'); only the slope is estimated. Use it on its own
srmodels <- c("segreg")

# Years of SR pairs used to fit the SR model(s). Restrict this to one
# regime if recruitment productivity has shifted
sr_years <- seq(dims(run)$minyear, iy)

# Years used to compute SPR0 for the SR model
spryrs <- seq(dims(run)$minyear, iy)

# Autocorrelation of future recruitment deviances:
#   NULL - use rho estimated by bootstrapSR() (default, AR1 recruitment)
#   0    - no autocorrelation (sensitivity, or if rho is not significant)
sr_rho <- NULL

# -- OPERATING MODEL: future biology and selectivity

# Number of recent years used to condition future weights, maturity, M and
# selectivity
conditioning_ny <- 5

# How those years are used: "mean" (fixed average) or "sample"
# (resample years per iteration, as EqSim does; keeps inter-annual
# variability)
conditioning_fun <- "mean"

# -- MANAGEMENT PROCEDURE

# Shortcut assessment/advice error. Defaults are the EqSim values agreed at
# WKMSYREF4 (ICES 2016) and used in the megrim example: Fcv = 0.212,
# Fphi = 0.423, SSBcv = 0. Replace them with stock-specific values where the
# assessment provides them (see README, 'Setting the shortcut assessment
# error'). If 'run' holds assessment iterations, part of the SSB error is
# already in them: do not add it again through bcv_sa

# CV of the shortcut estimation error on SSB (log scale)
bcv_sa <- 0

# CV and autocorrelation of the shortcut error on F
fcv_sa <- 0.212
fphi_sa <- 0.423

# Years for geometric mean recruitment in the short-term forecast (negative:
# relative to the last data year)
recyrs_mp <- -2

# -- COMPUTING

# Number of cores. Results do not depend on it; more than 6 gains little,
# and 1 works (sequential, slower)
cores <- min(6, parallelly::availableCores())

# Grid of F targets for the constant-F runs (Fmsy search): from 0 to the
# largest historical Fbar, rounded up to 0.1. data.R warns if this ends below
# 2 x Fmax from yield per recruit (stock possibly lightly fished); then set
# the upper limit here by hand
fg_max <- ceiling(max(fbar(run)) * 10) / 10
# the 60 values do not depend on cores, so results do not either
fg_mp <- seq(0, fg_max, length = 60)

# Extra F values in a second pass of the grid, near the maximum median catch
# and where P(SB<Blim) first reaches 5% (0: none). Useful with a coarse
# fg_mp, e.g. 12 values + fg_refine = 12
fg_refine <- 0

# Search for F05_noAR (F with 5% risk without Btrigger) and Fp05:
#   "bisect": mse::tunebisect() for both (reference method)
#   "interp": F05_noAR interpolated from the F grid, Fp05 by interpolating
#     between runs (regula falsi). Same target and tolerance, fewer runs:
#     about 3 times faster with a 12 + 12 grid
fp05_search <- "bisect"

# Number of iterations: >= 1000 for advice. Run time grows about linearly
# with it
it <- 1000

# Random seed
seed <- 987

# Precision wanted for P(SB<Blim) at Fp05: half-width of its 95% Monte Carlo
# interval. output.R warns if the iterations run give a wider interval
mc_halfwidth <- 0.01

# QUICK test run: few iterations, short grid. Use it to check that the whole
# workflow runs before launching the full analysis. Switch on with
#   Sys.setenv(FSQ_QUICK = "true")   or set quick <- TRUE
quick <- isTRUE(as.logical(Sys.getenv("FSQ_QUICK", "FALSE")))

if (quick) {
  cores <- min(cores, 4)
  it <- 10
  fg_mp <- seq(0, fg_max, length = 6)
  fy <- iy + 30
  pys <- seq(fy - 5, fy)
}
