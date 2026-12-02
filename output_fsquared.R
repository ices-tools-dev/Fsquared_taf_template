# output_fsquared.R - Reference points, projection checks and tables
# Fsquared/output_fsquared.R

#===============================================================================
# Fsquared - estimation of F reference points for the ICES advice rule
# Authors: participants of workshop on the validation of new tool for refpts
#   Iago Mosqueira (WMR) <iago.mosqueira@wur.nl>
#	  Ernesto Jardim (IPMA) <ernesto.jardim@ipma.pt>
#	  John Trochta (IMR) <john.tyler.trochta@hi.no>
#	  Arni Magnusson (SPC) <arnim@spc.int>
#	  Max Cardinale (SLU) <massimiliano.cardinale@slu.se>
#	  Dorleta Garcia (ICES) <dorleta.garcia@ices.dk>
#	  Colin Millar (ICES) <colin.millar@ices.dk>
#
# Distributed under the terms of the EUPL 1.2
#===============================================================================

# Before: data/input.rda, model/fsquared.rda
# After:  output/refpts.csv              Blim, Btrigger, Fp05, Fmsy, ranges, B0
#         output/refpts_ices.csv         the same, with ICES rounding
#         output/backcast.csv            backcast of the input FLStock
#         output/settings.csv            simulation settings (config.R)
#         output/projection_checks.csv   PASS/WARN/FAIL of simulation checks
#         output/fgrid.csv               5/50/95% catch, SSB, realised F and
#                                        mean P(SB<Blim) by F target
#         output/performance_tune.csv    all statistics at Fp05
#         output/fsquared_output.rda     the above, for report.R

library(TAF)
mkdir("output")

source("utilities_software.R")
load_fsquared_packages(c("data.table", "mse", "msemodules", "icesAdvice"))

source("utilities_fsquared.R")
source("utilities_checks.R")
source("utilities_tables.R")

load("data/input.rda")
load("model/fsquared.rda")

# -- SETTINGS used in the simulations (config.R, as validated by data.R)

settings <- settings_table(mget(fsq_settings))

# -- F GRID: 5%, 50% and 95% quantiles of catch, SSB and realised F (pooled
# over iterations and pys), and mean P(SB<Blim), by F target

perf <- performance(fgrid)
# 'run' holds the names given in mps(): paste0("F", fg_mp)
perf[, F := as.numeric(sub("^F", "", run))]

fgrid_table <- fgrid_summary(perf)

# -- REFERENCE POINTS

# Fp05: F target of the advice rule (with Btrigger) giving P(SB<Blim) = 5%
Fp05 <- args(control(tune, "hcr"))$target
PBlim_Fp05 <- mean(performance(tune)[statistic == "PBlim", data])

# Fmsy: F maximising median long-term catch at constant F (EqSim convention),
# then capped at Fp05 as in the ICES guidelines
Fmsy_uncapped <- fgrid_table[which.max(catch_median), F]
Fmsy <- min(Fmsy_uncapped, Fp05)

# Fmsy range: F giving >= 95% of the maximum median catch (EqSim), with
# both bounds capped at Fp05
frange <- pmin(fmsy_range(fgrid_table$F, fgrid_table$catch_median,
  frac = 0.95), Fp05)

# F giving P(SB<Blim) = 5% at constant F, without Btrigger
F05_noAR <- args(control(tune0, "hcr"))$target

# -- PROPOSED PROJECTION CHECKS (beta)
# Not (yet) established as standard diagnostics, thresholds are provisional
# and they only warn. See README, 'Projection checks (proposed, beta)'

# Monte Carlo error of P(SB<Blim) at Fp05: the per-iteration proportion of
# pys years below Blim has mean PBlim_Fp05; its SE across iterations accounts
# for the correlation between years within an iteration. 2 * SE is about the
# half-width of a 95% interval. Target: 2 * SE <= 2 * tune_tol (see model.R)
piter <- c(yearMeans(ssb(tune)[, ac(pys)] %/% refpts(om)$Blim < 1))
mcse <- sd(piter) / sqrt(length(piter))
mc_target <- 2 * tune_tol
it_needed <- ceiling(it * (2 * mcse / mc_target)^2 / 10) * 10

# Biomass stability at Fp05: trend in median SSB over pys, % per year, from a
# log-linear fit. Medians across iterations, so recruitment variability does
# not bias it as a mean of yearly % changes would
ssb_fp05 <- as.data.frame(iterMedians(ssb(tune)[, ac(seq(iy, fy))]))[,
  c("year", "data")]
ssb_pys <- ssb_fp05[ssb_fp05$year %in% pys, ]
ssb_trend <- 100 * (exp(coef(lm(log(data) ~ year, data=ssb_pys))[["year"]]) - 1)

# Recruitment at historical SSB vs historical recruitment
rrat <- median(om_checks$rec$projected) / median(om_checks$rec$historical)

# B0 (mean SSB over pys at F = 0) and Blim/B0, medians over iterations
B0 <- median(om_checks$B0)
Blim_B0 <- median(Blim_it / om_checks$B0)

# Backcast of the input: largest deviation from the assessment in the last
# 10 years (ratio 1 = identical), by projection target
bcast <- om_checks$backcast
bcast_dev <- if (is.null(bcast)) NULL else {
  b <- bcast[bcast$year > max(bcast$year) - 10, ]
  sapply(split(b, b$target), function(d)
    max(abs(c(d$ssb, d$fbar) - 1), na.rm = TRUE))
}

refpts_table <- data.frame(
  stock = stkname,
  Blim = median(Blim_it), Blim_varies = length(unique(Blim_it)) > 1,
  Btrigger = Btrigger,
  Fp05 = round(Fp05, 3),
  PBlim_at_Fp05 = round(PBlim_Fp05, 4),
  PBlim_at_Fp05_mc95 = round(2 * mcse, 4),
  PBlim_at_F0 = round(PBlim_F0, 4),
  Fmsy = round(Fmsy, 3),
  Fmsy_uncapped = round(Fmsy_uncapped, 3),
  Fmsy_capped_by_Fp05 = Fmsy_uncapped > Fp05,
  Fmsy_lower = round(frange[["lower"]], 3),
  Fmsy_upper = round(frange[["upper"]], 3),
  F05_noAR = round(F05_noAR, 3),
  B0 = round(B0),
  Blim_B0 = round(Blim_B0, 3),
  iterations = it,
  input_iterations = dims(run)$iter,
  performance_years = paste(range(pys), collapse = "-"))

projection_checks <- rbind(
  # Part of the 5% reached with no fishing. Can be a real property of the OM
  # (e.g. a low-productivity regime), not necessarily an error. model.R stops
  # if it is >= 0.05, as Fp05 is then not defined
  .chk("proj.F0.PBlim", PBlim_F0 <= 0.01, fail = "WARN",
    msg_ok = paste0("P(SB<Blim) at F=0 (mean over pys) = ", round(PBlim_F0, 3)),
    msg_bad = paste0("P(SB<Blim) at F=0 (mean over pys) is ",
      round(PBlim_F0, 3), ": ", round(100 * PBlim_F0 / 0.05), "% of the 5% ",
      "risk is reached without fishing, which lowers Fp05. This can be a real ",
      "property of the OM (e.g. a low-productivity regime, variable or ",
      "autocorrelated recruitment); if not intended, check Blim, srmodels ",
      "and sr_years. Report it with Fp05.")),
  .chk("proj.recruitment", abs(rrat - 1) < 0.2, fail = "WARN",
    msg_ok = paste0("median projected/historical recruitment = ",
      round(rrat, 2)),
    msg_bad = paste0("At historical SSB, projected recruitment is ",
      round(rrat, 2), " x historical: check the SR fit and sr_years.")),
  # Results averaged over pys are taken as long-term values
  .chk("proj.ssb.trend", abs(ssb_trend) < 2, fail = "WARN",
    msg_ok = paste0("median SSB at Fp05 changes by ", round(ssb_trend, 1),
      "% per year in pys"),
    msg_bad = paste0("median SSB at Fp05 changes by ", round(ssb_trend, 1),
      "% per year in pys, so the results may depend on the starting stock: ",
      "increase fy. With few iterations this can also be noise.")),
  # Numerical convergence of the bisection, in these iterations
  .chk("proj.tune.Fp05", abs(PBlim_Fp05 - 0.05) <= tune_tol, fail = "WARN",
    msg_ok = paste0("P(SB<Blim) at Fp05 = ", round(PBlim_Fp05, 4)),
    msg_bad = paste0("tuning did not reach 0.05 +- ", tune_tol, " (",
      round(PBlim_Fp05, 4), "): widen the tune range or add iterations.")),
  # Sampling error: how well the iterations represent the OM
  .chk("proj.mcse", 2 * mcse <= mc_target, fail = "WARN",
    msg_ok = paste0("P(SB<Blim) at Fp05 = ", round(PBlim_Fp05, 3), " +- ",
      round(2 * mcse, 3), " (2 x Monte Carlo SE)"),
    msg_bad = paste0("P(SB<Blim) at Fp05 = ", round(PBlim_Fp05, 3), " +- ",
      round(2 * mcse, 3), " (2 x Monte Carlo SE) with ", it, " iterations; ",
      "about ", it_needed, " iterations would give +- ", mc_target, ".")),
  .chk("proj.Fmsy.edge", !(Fmsy_uncapped %in% range(fg_mp)), fail = "WARN",
    msg_ok = paste0("Fmsy (", Fmsy_uncapped, ") inside the F grid"),
    msg_bad = paste0("Fmsy is at the edge of the grid (", Fmsy_uncapped,
      "): extend fg_mp.")),
  .chk("proj.Fp05.grid", Fp05 <= max(fg_mp), fail = "WARN", msg_ok = "",
    msg_bad = "Fp05 is above max(fg_mp): extend the grid."),
  # [B] ICES guidelines (WKNEWREF 2024, Annex 3): review the derivation of
  # Blim if it is below 15% of B0
  .chk("proj.Blim.B0", Blim_B0 >= 0.15, fail = "WARN",
    msg_ok = paste0("Blim/B0 = ", round(Blim_B0, 2), " (B0 = ", round(B0),
      ", mean SSB over pys at F = 0)"),
    msg_bad = paste0("Blim/B0 = ", round(Blim_B0, 2), " is below 0.15: ICES ",
      "guidelines ask for the derivation of Blim to be critically reviewed ",
      "(B0 = ", round(B0), ", mean SSB over pys at F = 0)."))
)
projection_checks <- projection_checks[!(projection_checks$status == "PASS" &
  projection_checks$message == ""), ]

report_checks(projection_checks, stop_on_fail = FALSE,
  label = "Projection checks")

# -- TABLES

performance_tune <- as.data.frame(performance(tune)[,
  .(mean=mean(data), median=median(data)), by=.(statistic, name)])

# Reference points with ICES rounding (icesAdvice::icesRound), for advice
# sheets and benchmark reports; unrounded values are in refpts.csv
rp <- c(Blim = median(Blim_it), Btrigger = Btrigger, Fp05 = Fp05,
  Fmsy = Fmsy, Fmsy_lower = frange[["lower"]], Fmsy_upper = frange[["upper"]],
  B0 = B0)
refpts_ices <- data.frame(name = names(rp), value = unname(rp),
  ices_rounded = vapply(unname(rp), function(v) as.character(icesRound(v)), ""))

# Backcast of the input FLStock, ratios to the assessment (1 = identical)
backcast <- if (is.null(bcast)) data.frame() else bcast

write.taf(refpts_table, file = "refpts.csv", dir = "output", quote = TRUE)
write.taf(refpts_ices, dir = "output", quote = TRUE)
write.taf(backcast, dir = "output", quote = TRUE)
write.taf(settings, dir = "output", quote = TRUE)
write.taf(projection_checks, dir = "output", quote = TRUE)
write.taf(as.data.frame(fgrid_table), file = "fgrid.csv", dir = "output")
write.taf(performance_tune, dir = "output", quote = TRUE)

save(refpts_table, refpts_ices, settings, projection_checks, fgrid_table,
  performance_tune, Fp05, Fmsy, ssb_fp05, backcast, bcast_dev,
  file = "output/fsquared_output.rda")

print(refpts_table)
