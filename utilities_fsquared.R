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

# fsq_cross {{{

#' F at which a risk curve first reaches a target, by linear interpolation
#'
#' Used to get F05_noAR, the constant F giving P(SB<Blim) = 5%, from the F
#' grid instead of a separate tuning run.
#'
#' @param F F targets
#' @param p statistic at each F, e.g. mean P(SB<Blim)
#' @param target value to reach
#' @return F where p first reaches target; NA if p never reaches it, or
#'   already reaches it at the lowest F
fsq_cross <- function(F, p, target = 0.05) {
  o <- order(F)
  F <- F[o]; p <- p[o]
  i <- which(p >= target)[1]
  if (is.na(i) || i == 1)
    return(NA_real_)
  F[i - 1] + (target - p[i - 1]) * (F[i] - F[i - 1]) / (p[i] - p[i - 1])
}
# }}}

# fsq_bracket {{{

#' Range of F around the first crossing of a risk target on the F grid
#'
#' Search range for F05_noAR (constant F, no Btrigger): the grid F values
#' either side of where p first reaches target, widened by 'pad' grid steps
#' on each side (within the grid) against noise between runs. Stops with a
#' message saying what to change in config.R if p never crosses target.
#'
#' @param F F targets
#' @param p statistic at each F, e.g. mean P(SB<Blim)
#' @param target value to reach
#' @param pad extra grid steps on each side
#' @return c(lower, upper), lower < upper
fsq_bracket <- function(F, p, target = 0.05, pad = 1) {
  o <- order(F)
  F <- F[o]; p <- p[o]
  i <- which(p >= target)[1]
  if (is.na(i))
    stop("P(SB<Blim) stays below ", target, " over the whole F grid (",
      paste(round(range(F), 3), collapse = " - "), "), max ",
      round(max(p), 3), ": raise fg_max (or extend fg_mp) in config.R.",
      call. = FALSE)
  if (i == 1)
    stop("P(SB<Blim) is already ", round(p[1], 3), " (>= ", target,
      ") at the lowest grid F (", F[1], "): start fg_mp at 0 in config.R; ",
      "if it is still >= ", target, " at F = 0, check Blim.", call. = FALSE)
  c(F[max(1, i - 1 - pad)], F[min(length(F), i + pad)])
}
# }}}

# fgrid_pblim {{{

#' Mean P(SB<Blim) and median catch by F target from performance(fgrid)
#'
#' @param perf data.table from performance(fgrid); 'run' holds the names
#'   given in mps(), paste0("F", F)
#' @return data.table with columns F, PBlim, catch_median, sorted by F
fgrid_pblim <- function(perf) {
  out <- perf[, .(PBlim = mean(data[statistic == "PBlim"]),
    catch_median = median(data[statistic == "C"])), by = run]
  out[, F := as.numeric(sub("^F", "", run))]
  out <- out[order(F), .(F, PBlim, catch_median)]
  out
}
# }}}

# fsq_refine_grid {{{

#' Extra F values for the second pass of the F grid
#'
#' Places about half of 'n' points between the neighbours of the maximum
#' median catch (Fmsy and its range) and the rest between the two grid
#' points where mean P(SB<Blim) first reaches 'target' (F05_noAR, which
#' brackets the Fp05 search). If the risk never crosses 'target' inside the
#' grid, all points go to the catch maximum.
#'
#' @param tab data.table/data.frame with columns F, PBlim, catch_median,
#'   e.g. from fgrid_pblim()
#' @param n number of extra F values (0: none)
#' @param target risk level
#' @param digits F values are rounded to this many decimals
#' @return sorted numeric vector of new F values, not already in tab$F
fsq_refine_grid <- function(tab, n, target = 0.05, digits = 4) {
  if (n < 1)
    return(numeric(0))
  o <- order(tab$F)
  F <- tab$F[o]; catch <- tab$catch_median[o]; p <- tab$PBlim[o]
  k <- length(F)
  inside <- function(lo, hi, m)
    if (m < 1 || hi <= lo) numeric(0) else seq(lo, hi, length = m + 2)[-c(1, m + 2)]
  im <- which.max(catch)
  ic <- which(p >= target)[1]
  ncatch <- if (is.na(ic) || ic == 1) n else ceiling(n / 2)
  res <- inside(F[max(1, im - 1)], F[min(k, im + 1)], ncatch)
  if (ncatch < n)
    res <- c(res, inside(F[ic - 1], F[ic], n - ncatch))
  res <- round(res, digits)
  sort(setdiff(unique(res), round(F, digits)))
}
# }}}

# fsq_solve {{{

#' Find x where a noisy increasing probability fn(x) equals 'prob'
#'
#' Regula falsi with the Illinois modification, on the logit scale (P vs F
#' is S-shaped), with a bisection step whenever the interpolated point falls
#' in the outer 5% of the bracket. Both ends of 'range' are evaluated first;
#' as in mse::tunebisect(), the search stops when |P - prob| <= tol, and
#' stops with an error if 'prob' is not inside the range.
#'
#' @param fn function of x returning list(run = <any>, p = <probability>)
#' @param range lower and upper x
#' @param prob target probability
#' @param tol tolerance on |P - prob|
#' @param maxit maximum number of evaluations after the two ends
#' @param ftol stop, with a warning, when the bracket is narrower than this
#'   and return the evaluated point closest to prob (latest on ties)
#' @param eps P is clamped to [eps, 1 - eps] before the logit
#' @param what label for messages
#' @return list(run, x, p, trace = data.frame(step, x, p))
fsq_solve <- function(fn, range, prob = 0.05, tol = 0.005, maxit = 12,
  ftol = 1e-4, eps = 1e-3, what = "Fp05", verbose = TRUE) {

  trace <- data.frame(step = integer(0), x = numeric(0), p = numeric(0))
  best <- NULL
  ev <- function(x) {
    r <- fn(x)
    trace[nrow(trace) + 1, ] <<- list(nrow(trace) + 1L, x, r$p)
    if (verbose)
      message(sprintf("[%d] %s: %.4f  P = %.4f", nrow(trace), what, x, r$p))
    res <- list(run = r$run, x = x, p = r$p)
    if (is.null(best) || abs(r$p - prob) <= abs(best$p - prob))
      best <<- res
    res
  }
  done <- function(r) c(r, list(trace = trace))
  g <- function(p) qlogis(min(max(p, eps), 1 - eps)) - qlogis(prob)

  a <- range[1]; b <- range[2]
  ra <- ev(a)
  if (abs(ra$p - prob) <= tol) return(done(ra))
  rb <- ev(b)
  if (abs(rb$p - prob) <= tol) return(done(rb))
  if ((ra$p - prob) * (rb$p - prob) > 0)
    stop(what, " lies outside the tuning range (", paste(round(range, 3),
      collapse = " - "), "): P(SB<Blim) = ", round(ra$p, 3), " and ",
      round(rb$p, 3), ".", call. = FALSE)
  # orient so that ga < 0 < gb
  if (ra$p > rb$p) { tmp <- a; a <- b; b <- tmp; tmp <- ra; ra <- rb; rb <- tmp }
  ga <- g(ra$p); gb <- g(rb$p)
  side <- 0

  for (k in seq_len(maxit)) {
    x <- a - ga * (b - a) / (gb - ga)
    lo <- min(a, b); w <- abs(b - a)
    if (!is.finite(x) || x < lo + 0.05 * w || x > lo + 0.95 * w)
      x <- (a + b) / 2
    r <- ev(x)
    if (abs(r$p - prob) <= tol) return(done(r))
    gx <- g(r$p)
    if (gx < 0) {
      a <- x; ga <- gx
      if (side == -1) gb <- gb / 2
      side <- -1
    } else {
      b <- x; gb <- gx
      if (side == 1) ga <- ga / 2
      side <- 1
    }
    if (abs(b - a) < ftol) {
      warning(what, ": bracket narrower than ", ftol, " without |P - ", prob,
        "| <= ", tol, " (P is too coarse with few iterations?); using the ",
        "closest run, P = ", round(best$p, 4), call. = FALSE)
      return(done(best))
    }
  }
  stop(what, " not found within maxit = ", maxit, " runs; closest P = ",
    round(best$p, 4), " at ", round(best$x, 4), ".", call. = FALSE)
}
# }}}

# fsq_tune {{{

#' Tune the hcr 'target' so that mean P(SB<Blim) over 'years' equals 'prob'
#'
#' Drop-in for mse::tunebisect() on the hcr target, using fsq_solve().
#' Every evaluation is one mp() call.
#'
#' @return list(run = FLmse at the solution, x, p, trace)
fsq_tune <- function(om, control, args, range, years, prob = 0.05,
  tol = 0.005, maxit = 12, ...) {
  n <- dims(om)$iter * length(years)
  fn <- function(x) {
    ctrl <- control
    args(ctrl$hcr)$target <- x
    run <- mp(om, ctrl = ctrl, args = args, verbose = FALSE)
    p <- performance(run, statistics = icestats["PBlim"],
      years = list(years))[year %in% years, mean(data, na.rm = TRUE)]
    list(run = run, p = p)
  }
  fsq_solve(fn, range = range, prob = prob, tol = tol, maxit = maxit,
    eps = 0.5 / n, ...)
}
# }}}

# shortcut.sa_stf {{{

#' Shortcut assessment with a short-term forecast
#'
#' As msemodules::shortcut.sa, but the SSB passed to the advice rule is the
#' SSB at the start of the first management year (mys[1]), as in the ICES
#' advice rule, not the SSB in the last data year (dy). The stock is
#' projected from dy + 1 to mys[1] with geometric mean recruitment over
#' 'recyrs' and status quo F (mean Fbar over the last 'fsqyrs' data years),
#' the same assumptions as mse::tac.is. The forecast is written in the dy
#' slot, which is the one hockeystick.hcr reads. Valid for any data lag.
#' For stocks spawning after 1 January, SSB in mys[1] is computed with
#' status quo F in that year, not the advised F.
#' Adapted from S. Fischer (WKFOREPROJ, December 2026).
#'
#' @param recyrs years for GM recruitment, as in tac.is (-2: drop the last 2)
#' @param fsqyrs number of last data years for status quo F
shortcut.sa_stf <- function(stk, idx, metric = "ssb", SSBdevs = met %=% 1,
  devs = SSBdevs, recyrs = -2, fsqyrs = 1, args, tracking, ...) {

  spread(args)
  stk <- window(stk, end = dy)
  met <- unitSums(do.call(metric, c(list(stk), list(...))))

  # recruitment years, as in tac.is
  yrs <- dimnames(stk)$year
  ryrs <- if (is.character(recyrs)) setdiff(yrs, recyrs) else
    if (all(recyrs < 0)) rev(rev(yrs)[if (length(recyrs) == 1)
      -seq(abs(recyrs)) else recyrs]) else rev(rev(yrs)[seq(recyrs)])
  gm <- exp(yearMeans(log(unitSums(rec(stk))[, ryrs])))
  fsq <- c(yearMeans(unitMeans(fbar(stk)[, ac(seq(dy - fsqyrs + 1, dy))])))

  # project every year from dy + 1 to the first management year
  fut <- fwd(fwdWindow(stk, end = mys[1], nsq = nsqy),
    sr = predictModel(model = rec ~ a, params = FLPar(a = gm)),
    control = fwdControl(lapply(seq(dy + 1, mys[1]), function(y)
      list(year = y, quant = "fbar", value = fsq))))

  met[, ac(dy)] <- unitSums(do.call(metric,
    c(list(fut), list(...))))[, ac(mys[1])]
  ind <- FLQuants(met * window(devs, start = y0, end = dy))
  names(ind) <- metric

  track(tracking, "conv.est", year = ay, biol = stock) <- 1
  list(stk = stk, ind = ind, tracking = tracking)
}
# }}}

