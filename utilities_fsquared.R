# utilities_fsquared.R - Performance statistics, OM conditioning helpers
# Fsquared_taf_template/utilities_fsquared.R

# Distributed under the terms of the EUPL-1.2

# ICES performance statistics {{{ ----

icestats <- list(

  # C
  C=list(~C, name="Catch (t)",
    desc="Catch in tonnes"),

  # L
  L=list(~L, name="Landings (t)",
    desc="Landings in tonnes"),

  # D
  D=list(~D, name="Discards (t)",
    desc="Discards in tonnes"),

  # SB
  SB=list(~SB, name="SB (t)",
    desc="Spawning stock biomass"),

  # R
  R=list(~R, name="Recruits (1e3)",
    desc="Recruitment in numbers"),
  
  # F
  F=list(~F, name="bar(F)",
    desc="Fishing mortality"),

  # cv(C)
  cvC=list(~sqrt(iterVars(C)) / iterMeans(C), name="cv(C)",
    desc="CV of catch per year"),

  # AVVC
  AAVC=list(~abs(C[, -1] - C[, -dim(C)[2]]) / C[, -dim(C)[2]],
    name="AAV(C)", desc="Average annual variability in catch"),

  # IACC
  IACC=list(~100 * (C[, -1] - C[, -dim(C)[2]]) / C[, -dim(C)[2]],
    name="IAC(C)",
    desc="Percentage inter-annual change in catch"),

  # IACB
  IACB=list(~100 * (SB[, -1] - SB[, -dim(SB)[2]]) / SB[, -dim(SB)[2]], name="IAC(B)", desc="Percentage inter-annual change in biomass"),

  # P(SB<SBlim)
  PBlim=list(~iterMeans((SB/Blim) < 1)  , name="P(SB<SB[lim])",
    desc="Probability that spawner biomass is below Blim"),

  # P(SB>SBtrigger)
  PBtrigger=list(~iterMeans((SB/Btrigger) > 1), name="P(SB>B[trigger])",
    desc="Probability that spawner biomass is above Btrigger"),

  # P(SB < SBlim) at least once over the years evaluated
  risk2 = list(~iterMeans(yearSums((SB / Blim) < 1) > 0),
    name="once(P(SB<B[limit]))",
    desc="ICES Risk 2, probability that spawner biomass is below Blim at least once")
)

# }}}

# OM iterations from the input FLStock {{{

#' Index of the input iteration used by each of the 'it' OM iterations:
#' all 1 for point estimates; a sample of the assessment iterations otherwise
om_iter_index <- function(nrun, it) {
  if (nrun == 1)
    return(rep(1L, it))
  if (nrun >= it) sort(sample(nrun, it)) else sample(nrun, it, replace = TRUE)
}

#' FLStock with one iteration per OM iteration
om_stock <- function(run, idx) {
  if (dims(run)$iter == 1)
    return(propagate(run, length(idx)))
  stk <- run[, , , , , idx]
  dimnames(stk) <- list(iter = seq_along(idx))
  stk
}

#' Blim for each OM iteration: a single value, one value per input
#' iteration (resampled as the stock) or one value per OM iteration
blim_iters <- function(Blim, idx, nrun) {
  if (length(Blim) == 1)
    return(rep(Blim, length(idx)))
  if (nrun > 1 && length(Blim) == nrun)
    return(Blim[idx])
  Blim
}
# }}}

# Stock-recruitment for the OM {{{

# sigmaR (MLE, as bootstrapSR()) and lag-1 autocorrelation of log residuals
.sr_stats <- function(res) {
  res <- res[!is.na(res)]
  c(sigmaR = sqrt(mean(res^2)), rho = if (length(res) > 2)
    acf(res, lag.max = 1, plot = FALSE)$acf[2] else 0)
}

# Segmented regression with the breakpoint fixed at Blim (EqSim SegregBlim):
# log(R) = log(a) + log(min(SSB, Blim)) + e, so the MLE of log(a) is the mean
# of log(R / min(SSB, Blim)). Returns log(a)
.segreg_blim_loga <- function(ssb, rec, blim)
  mean(log(rec / pmin(ssb, blim)))

#' SR parameters for the OM ("mixedsrr"), one set per OM iteration
#'
#' FLPar with a, b, m (1 bevholt, 2 ricker, 3 segreg), sigmaR and rho.
#' * 1-iteration run: FLSRTMB::bootstrapSR() on bootstrapped SR pairs.
#' * run with assessment iterations: fmle() to the SR pairs of each
#'   iteration, best model by logLik (as in the megrim example).
#' * "segreg_blim": slope only, breakpoint at the Blim of each OM iteration,
#'   on bootstrapped SR pairs (1 iteration) or the pairs of each iteration.
#'   rho is computed on the residuals of the observed pairs in time order.
#'
#' @param run FLStock windowed to the SR years
#' @param idx input iteration of each OM iteration (om_iter_index())
#' @param models SR models (config.R srmodels)
#' @param blim Blim of each OM iteration (blim_iters())
#' @param spr0 SPR0 passed to bootstrapSR()
fit_sr_om <- function(run, idx, models, blim, spr0) {

  it <- length(idx)
  nrun <- dims(run)$iter

  if (nrun == 1 && !("segreg_blim" %in% models))
    return(bootstrapSR(run, iters = it, spr0 = spr0, models = models,
      verbose = FALSE))

  sr <- as.FLSR(run)
  pars <- matrix(NA_real_, 5, it,
    dimnames = list(params = c("a", "b", "m", "sigmaR", "rho"), iter = NULL))

  if ("segreg_blim" %in% models) {
    for (i in seq_len(it)) {
      s <- c(iter(ssb(sr), idx[i])); r <- c(iter(rec(sr), idx[i]))
      ok <- !is.na(s) & !is.na(r)
      s <- s[ok]; r <- r[ok]
      j <- if (nrun == 1) sample(length(s), replace = TRUE) else seq_along(s)
      la <- .segreg_blim_loga(s[j], r[j], blim[i])
      res <- log(r / pmin(s, blim[i])) - la
      pars[, i] <- c(exp(la), blim[i], 3, .sr_stats(res))
    }
  } else {
    fit1 <- function(u) {
      x <- iter(sr, u)
      fits <- lapply(models, function(m) {
        model(x) <- switch(m, segreg = segreg(), bevholt = bevholt(),
          ricker = ricker())
        f <- tryCatch(suppressWarnings(fmle(x, control = list(trace = 0))),
          error = function(e) NULL)
        if (is.null(f) || anyNA(params(f)) || !is.finite(c(logLik(f))))
          NULL else f
      })
      ok <- !vapply(fits, is.null, TRUE)
      if (!any(ok))
        stop("No SR model in srmodels could be fitted to input iteration ",
          u, call. = FALSE)
      best <- which(ok)[which.max(vapply(fits[ok],
        function(f) c(logLik(f)), 0))]
      f <- fits[[best]]
      c(c(params(f)["a"]), c(params(f)["b"]),
        match(models[best], c("bevholt", "ricker", "segreg")),
        .sr_stats(c(residuals(f))))
    }
    us <- sort(unique(idx))
    fu <- vapply(us, fit1, numeric(5))
    pars[] <- fu[, match(idx, us)]
  }
  FLPar(array(pars, dim = dim(pars), dimnames = list(params = rownames(pars),
    iter = seq_len(it))))
}
# }}}

# Backcast of the input FLStock {{{

#' Internal consistency of 'run': project its last 'nyears' years with its
#' own recruitment and either its catch or its Fbar, and compare SSB and Fbar
#' with the assessment (ratios, 1 = identical). The Fbar backcast checks
#' that numbers, F and M are consistent (e.g. time-varying M lost when
#' reading SS3 output); the catch backcast also needs the assessment to fit
#' the catch closely, which is not expected of e.g. SAM. First iteration only.
#'
#' @return data.frame: year, target ("catch" or "fbar"), ssb and fbar ratios;
#'   no rows for a projection that failed
backcast_run <- function(run, nyears = 20) {
  x <- iter(run, 1)
  x <- window(x, start = max(dims(x)$minyear, dims(x)$maxyear - nyears))
  yrs <- as.numeric(dimnames(x)$year)[-1]
  recs <- rec(x)[, ac(yrs)]
  bc <- function(quant, value) tryCatch(suppressWarnings(fwd(x, sr = recs,
    control = fwdControl(year = yrs, quant = quant, value = value))),
    error = function(e) NULL)
  ratio <- function(s, target) if (is.null(s)) NULL else data.frame(
    year = yrs, target = target,
    ssb = c(ssb(s)[, ac(yrs)] / ssb(x)[, ac(yrs)]),
    fbar = c(fbar(s)[, ac(yrs)] / fbar(x)[, ac(yrs)]))
  rbind(
    ratio(bc("catch", c(quantSums(catch.n(x) * catch.wt(x))[, ac(yrs)])),
      "catch"),
    ratio(bc("fbar", c(fbar(x)[, ac(yrs)])), "fbar"))
}
# }}}
