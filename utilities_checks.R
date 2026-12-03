# utilities_checks.R - Validation of Fsquared inputs and settings
# Fsquared_taf_template/utilities_checks.R

# Distributed under the terms of the EUPL-1.2

# Every check returns rows of a data.frame with columns
#   check   short identifier
#   status  "PASS", "WARN", "FAIL", or "INFO" (a value reported, not judged)
#   message what was found and, if not PASS, what to do about it
# report_checks() prints them and stops if any check FAILs.
#
# Checks are kept to two kinds, marked in the comments:
#   [A] precondition: without it the Fsquared code fails, or returns wrong
#       results without an error. Always FAIL.
#   [B] ICES guidance or consistency: the analysis runs but may not meet
#       ICES practice. Always WARN.
# Please keep to this rule when adding checks.

# Settings that config.R must define, and that are passed to model.R
fsq_settings <- c("stkname", "Blim", "Btrigger", "iy", "dl", "ml", "af", "dy",
  "fy", "pys", "srmodels", "sr_years", "spryrs", "sr_rho", "conditioning_ny",
  "conditioning_fun", "bcv_sa", "fcv_sa", "fphi_sa", "recyrs_mp", "cores",
  "fg_mp", "fg_refine", "fp05_search", "it", "seed", "mc_halfwidth")

# SR models supported: FLSRTMB::bootstrapSR() or fmle() models, and
# segmented regression with the breakpoint fixed at Blim (fit_sr_blim())
fsq_srmodels <- c("segreg", "bevholt", "ricker", "segreg_blim")

# .chk {{{
.chk <- function(check, ok, fail = "FAIL", msg_ok = "", msg_bad = "") {
  data.frame(check = check, status = if (isTRUE(ok)) "PASS" else fail,
    message = if (isTRUE(ok)) msg_ok else msg_bad, stringsAsFactors = FALSE)
}
# }}}

# check_run: the FLStock {{{

#' Check that the assessment output contains everything Fsquared needs
#'
#' @param run FLStock with the assessment estimates: point estimates
#'   (1 iteration) or iterations from the assessment uncertainty
check_run <- function(run) {

  # [A] FLom() and fwdWindow() need an FLStock
  if (!is(run, "FLStock"))
    return(.chk("run.class", FALSE, msg_bad = paste0(
      "'run' must be an FLStock, not a '", class(run)[1], "'. See README ",
      "'Getting run from your assessment'.")))

  out <- list(.chk("run.class", TRUE, msg_ok = "'run' is an FLStock"))
  dms <- dims(run)
  rng <- range(run)

  # Information only: point estimates (as EqSim) or assessment iterations
  # (e.g. a4a MCMC, SS3 MVLN), resampled to 'it' OM iterations in model.R
  out$iter <- .chk("run.iter", TRUE, msg_ok = if (dms$iter == 1)
    "1 iteration (point estimates): propagated to 'it' OM iterations" else
    paste0(dms$iter, " iterations (assessment uncertainty): resampled to ",
      "'it' OM iterations, SR fitted to each"))

  # [A] ssb(), fbar() and the projections assume one unit, season and area
  # (conversions from SS3 often keep seasons or units)
  out$dims <- .chk("run.dims", dms$unit == 1 && dms$season == 1 &&
    dms$area == 1, msg_ok = "single unit, season and area",
    msg_bad = "Fsquared needs a single unit, season and area")

  # [A] NAs propagate through fwd() and ssb(); negative values are
  # impossible and break the log scale used for recruitment and errors
  req <- c("stock.n", "harvest", "m", "mat", "stock.wt", "catch.n",
    "catch.wt", "landings.n", "landings.wt", "discards.n", "discards.wt",
    "harvest.spwn", "m.spwn")
  for (s in req) {
    x <- slot(run, s)
    nas <- sum(is.na(x))
    nayrs <- if (nas > 0) unique(range(as.numeric(dimnames(x)$year[
      apply(is.na(x@.Data), 2, any)]))) else NULL
    out[[paste0("na.", s)]] <- .chk(paste0("run.na.", s), nas == 0,
      msg_ok = "no NAs",
      msg_bad = paste0(nas, " NA(s) in ", s, " (years ",
        paste(nayrs, collapse = "-"),
        "). Fill them (e.g. 0 discards, or values from the assessment)."))
    neg <- sum(x < 0, na.rm = TRUE)
    out[[paste0("neg.", s)]] <- .chk(paste0("run.neg.", s), neg == 0,
      msg_ok = "no negative values",
      msg_bad = paste0(neg, " negative value(s) in ", s))
  }

  # [A] proportions by definition; without mature ages SSB is 0
  out$mat <- .chk("run.mat.range", all(mat(run) >= 0 & mat(run) <= 1,
    na.rm = TRUE), msg_ok = "mat within [0, 1]",
    msg_bad = "mat must be a proportion within [0, 1]")
  out$mat0 <- .chk("run.mat.any", any(mat(run) > 0, na.rm = TRUE),
    msg_ok = "some ages mature", msg_bad = "no mature ages: SSB is 0")
  out$spwn <- .chk("run.spwn", all(harvest.spwn(run) >= 0 &
    harvest.spwn(run) <= 1 & m.spwn(run) >= 0 & m.spwn(run) <= 1,
    na.rm = TRUE), msg_ok = "harvest.spwn and m.spwn within [0, 1]",
    msg_bad = "harvest.spwn and m.spwn must be within [0, 1]")

  # [A] FLCore computes SSB and catch differently for 'f' and 'hr'
  out$units <- .chk("run.harvest.units", units(harvest(run)) %in% c("f", "hr"),
    msg_ok = paste0("harvest units are '", units(harvest(run)), "'"),
    msg_bad = paste0("units(harvest(run)) is '", units(harvest(run)),
      "'; must be 'f' (or 'hr'). Set with units(harvest(run)) <- 'f'"))

  # [A] fbar() and the F targets need the fbar age range; FLCore's own
  # validity check does not catch a missing range
  fb <- rng[c("minfbar", "maxfbar")]
  out$fbar <- .chk("run.fbar", !anyNA(fb) && fb[1] <= fb[2] &&
    fb[1] >= rng["min"] && fb[2] <= rng["max"],
    msg_ok = paste0("fbar ages ", fb[1], "-", fb[2]),
    msg_bad = paste0("fbar range (", fb[1], "-", fb[2], ") missing or ",
      "outside ages ", rng["min"], "-", rng["max"],
      ". Set range(run, c('minfbar','maxfbar'))."))

  # [A] bootstrapSR() fits on log(rec) and log(ssb)
  if (all(sapply(out, `[[`, "status") != "FAIL")) {
    out$ssb <- .chk("run.ssb", all(ssb(run) > 0), msg_ok = "SSB > 0",
      msg_bad = "SSB is zero in some years: SR fit will fail")
    out$rec <- .chk("run.rec", all(rec(run) > 0), msg_ok = "recruitment > 0",
      msg_bad = "recruitment is zero in some years: SR fit will fail")
  }

  do.call(rbind, unname(out))
}
# }}}

# check_settings {{{

#' Check the settings defined in config.R
#'
#' @param s named list of settings (see fsq_settings)
#' @param run the FLStock the settings refer to
check_settings <- function(s, run) {

  # [A] otherwise R stops mid-run with "object not found"
  miss <- setdiff(fsq_settings, names(s))
  if (length(miss) > 0)
    return(.chk("settings.present", FALSE, msg_bad = paste0(
      "config.R does not define: ", paste(miss, collapse = ", "))))

  out <- list(.chk("settings.present", TRUE, msg_ok = "all settings defined"))
  dms <- dims(run)
  yrs <- seq(dms$minyear, dms$maxyear)
  isint <- function(x, lo = 0) is.numeric(x) && length(x) == 1 &&
    !is.na(x) && x == round(x) && x >= lo

  # [A] years and lags as mse::mp() and fwdWindow() need them
  out$iy <- .chk("settings.iy", isint(s$iy) && s$iy %in% yrs,
    msg_ok = paste0("iy = ", s$iy),
    msg_bad = paste0("iy (", s$iy, ") must be a year in run (", dms$minyear,
      "-", dms$maxyear, ")"))
  out$lags <- .chk("settings.lags", isint(s$dl) && isint(s$ml, 1) &&
    isint(s$af, 1), msg_ok = paste0("dl=", s$dl, ", ml=", s$ml, ", af=", s$af),
    msg_bad = "dl must be an integer >= 0, ml and af integers >= 1 (mse needs management_lag >= 1)")
  out$fy <- .chk("settings.fy", isint(s$fy) && s$fy > s$iy,
    msg_ok = paste0(s$fy - s$iy, " projection years"),
    msg_bad = "fy must be a year after iy")
  out$pys <- .chk("settings.pys", length(s$pys) > 0 &&
    all(s$pys > s$iy & s$pys <= s$fy),
    msg_ok = paste0("performance years ", min(s$pys), "-", max(s$pys)),
    msg_bad = "pys must be projection years, within (iy, fy]")

  # [A] values accepted by bootstrapSR(), rlnormar1() and fwdWindow()
  out$srm <- .chk("settings.srmodels", length(s$srmodels) > 0 &&
    all(s$srmodels %in% fsq_srmodels),
    msg_ok = paste(s$srmodels, collapse = ", "),
    msg_bad = paste0("srmodels must be some of: ",
      paste(fsq_srmodels, collapse = ", ")))
  # [A] fit_sr_blim() fits only the fixed-breakpoint model
  out$srb <- .chk("settings.srmodels.segreg_blim",
    !("segreg_blim" %in% s$srmodels) || length(s$srmodels) == 1,
    msg_ok = "", msg_bad = "'segreg_blim' must be used on its own in srmodels")
  out$sry <- .chk("settings.sr_years", length(s$sr_years) > 0 &&
    all(s$sr_years %in% yrs), msg_ok = paste0("SR fitted to ",
      min(s$sr_years), "-", max(s$sr_years)),
    msg_bad = "sr_years must be years within run")
  out$spr <- .chk("settings.spryrs", length(s$spryrs) > 0 &&
    all(s$spryrs %in% yrs),
    msg_ok = paste0("SPR0 years ", min(s$spryrs), "-", max(s$spryrs)),
    msg_bad = "spryrs must be years within run")
  out$rho <- .chk("settings.sr_rho", is.null(s$sr_rho) ||
    (is.numeric(s$sr_rho) && length(s$sr_rho) == 1 && abs(s$sr_rho) < 1),
    msg_ok = if (is.null(s$sr_rho)) "rho estimated by bootstrapSR" else
      paste0("rho fixed at ", s$sr_rho),
    msg_bad = "sr_rho must be NULL or a number in (-1, 1) (stationary AR1)")
  out$cny <- .chk("settings.conditioning_ny", isint(s$conditioning_ny, 1) &&
    s$conditioning_ny <= dms$year,
    msg_ok = paste0("last ", s$conditioning_ny, " years"),
    msg_bad = "conditioning_ny must be an integer between 1 and no. of years")
  out$cfun <- .chk("settings.conditioning_fun",
    length(s$conditioning_fun) == 1 &&
    s$conditioning_fun %in% c("mean", "geomean", "sample"),
    msg_ok = s$conditioning_fun,
    msg_bad = "conditioning_fun must be 'mean', 'geomean' or 'sample'")

  # [A] error CVs cannot be negative; |phi| < 1 for a stationary AR1
  out$cv <- .chk("settings.cvs", all(sapply(s[c("bcv_sa", "fcv_sa")],
    function(x) is.numeric(x) && length(x) == 1 && x >= 0)) &&
    abs(s$fphi_sa) < 1, msg_ok = paste0("SSB cv=", s$bcv_sa, ", F cv=",
      s$fcv_sa, ", F phi=", s$fphi_sa),
    msg_bad = "bcv_sa and fcv_sa must be >= 0 and |fphi_sa| < 1")
  # [B] ICES guidelines (and EqSim) include assessment/advice error. EqSim
  # defaults put it all on F (Fcv = 0.212, SSBcv = 0), so only both = 0 warns
  out$cv0 <- .chk("settings.cvs.zero", s$bcv_sa > 0 || s$fcv_sa > 0,
    fail = "WARN", msg_ok = "", msg_bad = paste0("bcv_sa = fcv_sa = 0: no ",
      "assessment/advice error, Fp05 will be optimistic. Use the EqSim ",
      "defaults or values derived from the assessment."))
  out$rmp <- .chk("settings.recyrs_mp", is.numeric(s$recyrs_mp) &&
    all(s$recyrs_mp == round(s$recyrs_mp)), msg_ok = paste(s$recyrs_mp,
      collapse = ", "), msg_bad = "recyrs_mp must be integer(s)")

  # [A] computing
  out$grid <- .chk("settings.fg_mp", is.numeric(s$fg_mp) &&
    length(s$fg_mp) >= 2 && all(s$fg_mp >= 0),
    msg_ok = paste0(length(s$fg_mp), " F values, ", min(s$fg_mp), "-",
      max(s$fg_mp)), msg_bad = "fg_mp must be >= 2 non-negative F values")
  out$refine <- .chk("settings.fg_refine", isint(s$fg_refine, 0),
    msg_ok = paste(s$fg_refine, "extra F values"),
    msg_bad = "fg_refine must be a single integer >= 0")
  out$search <- .chk("settings.fp05_search", length(s$fp05_search) == 1 &&
    s$fp05_search %in% c("bisect", "interp"), msg_ok = s$fp05_search,
    msg_bad = "fp05_search must be \"bisect\" or \"interp\"")
  # [A] the grid must reach Fmsy and Fp05. Fmax from yield per recruit (no SR
  # needed) is a rough upper guide to Fmsy; a grid ending below 2 x Fmax, e.g.
  # for a stock that has only been lightly fished, may miss them
  fmax_ypr <- tryCatch(median(c(FLBRP::refpts(FLBRP::brp(
    FLBRP::FLBRP(run)))["fmax", "harvest"]), na.rm = TRUE),
    error = function(e) NA)
  out$gridmax <- if (is.finite(fmax_ypr)) .chk("settings.grid.max",
    max(s$fg_mp) >= 2 * fmax_ypr, fail = "WARN",
    msg_ok = paste0("F grid ends at ", max(s$fg_mp), ", Fmax per recruit = ",
      round(fmax_ypr, 3)),
    msg_bad = paste0("F grid ends at ", max(s$fg_mp), ", below 2 x Fmax per ",
      "recruit (", round(2 * fmax_ypr, 3), "). The stock may have been lightly ",
      "fished, and Fmsy or Fp05 may lie above the grid: raise fg_max in ",
      "config.R")) else .chk("settings.grid.max", FALSE, fail = "WARN",
    msg_bad = paste0("Fmax per recruit not defined (flat yield per recruit): ",
      "check that fg_mp reaches beyond Fmsy and Fp05"))
  out$mch <- .chk("settings.mc_halfwidth", is.numeric(s$mc_halfwidth) &&
    length(s$mc_halfwidth) == 1 && s$mc_halfwidth > 0 &&
    s$mc_halfwidth < 0.05, msg_ok = "",
    msg_bad = "mc_halfwidth must be a single value in (0, 0.05)")
  out$it <- .chk("settings.it", isint(s$it, 2), msg_ok = paste0(s$it,
    " iterations"), msg_bad = "it must be an integer >= 2")
  # [B] ICES guidance: >= 1000 iterations for advice (EqSim uses 1000)
  out$it1000 <- .chk("settings.it.final", s$it >= 1000, fail = "WARN",
    msg_ok = "", msg_bad = paste0(s$it, " iterations is fine for testing; ",
      "use >= 1000 for reference points used in advice"))
  out$cores <- .chk("settings.cores", isint(s$cores, 1) &&
    s$cores <= parallelly::availableCores(), msg_ok = paste0(s$cores,
      " cores"), msg_bad = paste0("cores must be between 1 and ",
      parallelly::availableCores()))

  res <- do.call(rbind, unname(out))
  res[!(res$status == "PASS" & res$message == ""), ]
}
# }}}

# check_refpts {{{

#' Check Blim and Btrigger against the assessment and any refpts supplied
#'
#' Blim can be a single value or one value per iteration: of length
#' dims(run)$iter (resampled with the stock in model.R) or of length 'it'.
check_refpts <- function(Blim, Btrigger, run, refpts = NULL, it = 1) {

  sb <- c(ssb(run))
  nrun <- dims(run)$iter
  out <- list()

  # [A] the OM and the advice rule need positive values, one Btrigger and
  # one Blim per OM iteration (or a single Blim)
  nok <- unique(c(1, if (nrun > 1) nrun, it))
  out$num <- .chk("refpts.values", is.numeric(Blim) && is.numeric(Btrigger) &&
    length(Blim) %in% nok && length(Btrigger) == 1 && !anyNA(Blim) &&
    all(Blim > 0) && isTRUE(Btrigger > 0),
    msg_ok = paste0("Blim=", if (length(Blim) == 1) Blim else paste0(
      "median ", round(median(Blim)), " (", length(Blim), " values)"),
      ", Btrigger=", Btrigger),
    msg_bad = paste0("Btrigger must be a single positive number and Blim ",
      "positive, of length ", paste(nok, collapse = " or ")))
  if (out$num$status == "FAIL")
    return(out$num)

  # [B] ICES definitions: MSY Btrigger >= Bpa > Blim
  out$order <- .chk("refpts.order", all(Blim < Btrigger), fail = "WARN",
    msg_ok = "Blim < Btrigger", msg_bad = paste0("Blim should be smaller ",
      "than Btrigger (ICES: MSY Btrigger >= Bpa > Blim)",
      if (length(Blim) > 1) paste0(" in all iterations (",
        sum(Blim >= Btrigger), " are not)")))
  # [B] mainly catches unit errors (e.g. tonnes vs thousand tonnes)
  mb <- median(Blim)
  out$range <- .chk("refpts.Blim.range", mb > min(sb) && mb < max(sb),
    fail = "WARN", msg_ok = paste0("Blim within observed SSB (",
      round(min(sb)), "-", round(max(sb)), ")"),
    msg_bad = paste0("Blim outside the observed SSB range (", round(min(sb)),
      "-", round(max(sb)), "); check units"))

  # [B] consistency with the reference points stored with the input
  if (!is.null(refpts) && is(refpts, "FLPar")) {
    for (p in intersect(c("Blim", "Btrigger"), dimnames(refpts)$params)) {
      v <- median(c(refpts[p]))
      given <- median(get(p))
      out[[p]] <- .chk(paste0("refpts.match.", p),
        isTRUE(abs(given / v - 1) < 1e-3), fail = "WARN", msg_ok = "",
        msg_bad = paste0(p, " in config.R (", given, ") differs from ",
          "refpts in the input (", round(v, 1), ")"))
    }
  }
  res <- do.call(rbind, unname(out))
  res[!(res$status == "PASS" & res$message == ""), ]
}
# }}}

# report_checks {{{

#' Print check results and stop if any FAILed
report_checks <- function(checks, stop_on_fail = TRUE,
  label = "Input checks") {
  n <- table(factor(checks$status, levels = c("PASS", "WARN", "FAIL",
    "INFO")))
  message(sprintf("%s: %d PASS, %d WARN, %d FAIL", label, n["PASS"],
    n["WARN"], n["FAIL"]))
  if (n["INFO"] > 0)
    for (i in which(checks$status == "INFO"))
      message(sprintf("  [INFO] %s: %s", checks$check[i], checks$message[i]))
  bad <- checks[!checks$status %in% c("PASS", "INFO"), ]
  if (nrow(bad) > 0)
    for (i in seq_len(nrow(bad)))
      message(sprintf("  [%s] %s: %s", bad$status[i], bad$check[i],
        bad$message[i]))
  if (stop_on_fail && n["FAIL"] > 0)
    stop("Input checks failed, see messages above and data/input_checks.csv",
      call. = FALSE)
  invisible(checks)
}
# }}}
