# utilities_tables.R - Builders for the Fsquared output tables
# Fsquared_taf_template/utilities_tables.R

# Distributed under the terms of the EUPL-1.2

# Plain data.frame / data.table helpers, kept apart from output_fsquared.R so
# they can be unit tested without running the simulations.

# Short descriptions of the settings in config.R (see fsq_settings)
fsq_settings_desc <- c(
  stkname = "Stock name",
  Blim = "Blim (SSB units)",
  Btrigger = "MSY Btrigger used in the advice rule",
  iy = "First projection (assessment) year",
  dl = "Data lag (years)",
  ml = "Management lag (years)",
  af = "Advice frequency (years)",
  dy = "Last data year",
  fy = "Final projection year",
  pys = "Performance years",
  srmodels = "SR models bootstrapped (best logLik per iteration)",
  sr_years = "Years of SR pairs used in the fit",
  spryrs = "Years used for SPR0",
  sr_rho = "Autocorrelation of recruitment deviances",
  conditioning_ny = "Recent years conditioning future biology/selectivity",
  conditioning_fun = "Use of those years ('mean' or 'sample')",
  bcv_sa = "CV of shortcut error on SSB",
  fcv_sa = "CV of shortcut error on F",
  fphi_sa = "Autocorrelation of shortcut error on F",
  recyrs_mp = "Years of GM recruitment in short-term forecast",
  cores = "Cores used",
  fg_mp = "F grid for constant-F runs (Fmsy)",
  fg_refine = "Extra F values near the catch maximum and the 5% risk crossing",
  fp05_search = "Search for F05_noAR and Fp05 ('bisect' or 'interp')",
  it = "Iterations",
  seed = "Random seed",
  mc_halfwidth = "Half-width wanted for the 95% interval of P(SB<Blim) at Fp05")

# format_setting {{{

#' One-line summary of a setting value
#'
#' NULL is spelled out, numeric vectors longer than 3 are summarised as
#' 'min-max (n=..)', other vectors are comma-separated.
format_setting <- function(x, name = "") {
  if (is.null(x))
    return(if (name == "sr_rho") "NULL (estimated by bootstrapSR)" else "NULL")
  if (is.function(x))
    return(paste(deparse(x), collapse = " "))
  if (is.numeric(x) && length(x) > 3) {
    rng <- signif(range(x), 6)
    return(paste0(rng[1], "-", rng[2], " (n=", length(x), ")"))
  }
  if (is.numeric(x))
    x <- signif(x, 6)
  paste(as.character(x), collapse = ", ")
}
# }}}

# settings_table {{{

#' Table of the simulation settings
#'
#' @param s named list of settings, e.g. mget(fsq_settings)
#' @return data.frame with columns setting, value, description
settings_table <- function(s) {
  nms <- names(s)
  data.frame(setting = nms,
    value = vapply(nms, function(n) format_setting(s[[n]], n), ""),
    description = unname(ifelse(nms %in% names(fsq_settings_desc),
      fsq_settings_desc[nms], "")),
    row.names = NULL, stringsAsFactors = FALSE)
}
# }}}

# fgrid_summary {{{

#' Summary of the constant-F runs by F target
#'
#' Quantiles are taken over all iterations and performance years pooled, as
#' in EqSim.
#'
#' @param perf data.table from performance(fgrid) with a numeric column 'F'
#'   (the F target) and statistics "C", "SB", "F" and "PBlim"
#' @param probs quantiles for the lower, central and upper columns
#' @return data.table, one row per F target
fgrid_summary <- function(perf, probs = c(0.05, 0.5, 0.95)) {
  lab <- c(C = "catch", SB = "ssb", F = "freal")
  qs <- perf[statistic %in% names(lab), .(
    q05 = quantile(data, probs[1], names = FALSE),
    median = quantile(data, probs[2], names = FALSE),
    q95 = quantile(data, probs[3], names = FALSE)), by = .(F, statistic)]
  qs[, statistic := lab[statistic]]
  wide <- dcast(qs, F ~ statistic, value.var = c("q05", "median", "q95"),
    sep = "|")
  # q05|catch -> catch_q05
  setnames(wide, names(wide)[-1], sub("^(.*)\\|(.*)$", "\\2_\\1",
    names(wide)[-1]))
  cols <- c("F", as.vector(t(outer(lab, c("q05", "median", "q95"),
    paste, sep = "_"))))
  out <- merge(wide[, ..cols],
    perf[statistic == "PBlim", .(PBlim = mean(data)), by = F], by = "F")
  setorder(out, F)
  out
}
# }}}

# fmsy_range {{{

#' F range giving at least a fraction of the maximum median catch
#'
#' Bounds are linearly interpolated between grid points where the median
#' catch crosses frac * max(median catch), as in EqSim's Fmsy ranges.
#'
#' @param F F targets (sorted)
#' @param catch median catch at each F
#' @param frac fraction of maximum catch (0.95 for ICES Fmsy ranges)
#' @return named numeric: lower, upper
fmsy_range <- function(F, catch, frac = 0.95) {
  o <- order(F)
  F <- F[o]; catch <- catch[o]
  thr <- frac * max(catch)
  imax <- which.max(catch)
  cross <- function(i, j)
    F[i] + (thr - catch[i]) * (F[j] - F[i]) / (catch[j] - catch[i])
  # walk out from the maximum until catch drops below the threshold
  lo <- imax
  while (lo > 1 && catch[lo - 1] >= thr) lo <- lo - 1
  hi <- imax
  while (hi < length(F) && catch[hi + 1] >= thr) hi <- hi + 1
  c(lower = if (lo > 1) cross(lo - 1, lo) else F[1],
    upper = if (hi < length(F)) cross(hi, hi + 1) else F[length(F)])
}
# }}}

# sr_curves {{{

# Model codes used by FLCore 'mixedsrr' (parameter m)
fsq_mixed_models <- c("1" = "bevholt", "2" = "ricker", "3" = "segreg")

#' Predicted recruitment of each bootstrap iteration over an SSB grid
#'
#' @param pars data.frame with one row per iteration and columns a, b, m
#'   (mixedsrr parameters, e.g. from as.data.frame of srpars)
#' @param ssb SSB values to predict at
#' @return data.frame iter, model, ssb, rec
sr_curves <- function(pars, ssb) {
  do.call(rbind, lapply(seq_len(nrow(pars)), function(i) {
    a <- pars$a[i]; b <- pars$b[i]; m <- pars$m[i]
    rec <- switch(as.character(m),
      "1" = a * ssb / (b + ssb),
      "2" = a * ssb * exp(-b * ssb),
      "3" = ifelse(ssb <= b, a * ssb, a * b),
      rep(NA_real_, length(ssb)))
    data.frame(iter = i, model = unname(fsq_mixed_models[as.character(m)]),
      ssb = ssb, rec = rec)
  }))
}
# }}}

# md_table {{{

#' Markdown pipe table from a data.frame
md_table <- function(x) {
  x <- as.data.frame(x)
  fmt <- function(v) if (is.numeric(v)) format(v, digits = 4) else
    as.character(v)
  body <- vapply(seq_len(nrow(x)), function(i)
    paste0("| ", paste(vapply(x, function(v) fmt(v)[i], ""),
      collapse = " | "), " |"), "")
  c(paste0("| ", paste(names(x), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(x)), collapse = "|"), "|"), body)
}
# }}}
