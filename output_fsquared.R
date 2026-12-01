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
# After:  output/refpts.csv              Blim, Btrigger, Fp05, Fmsy, ranges
#         output/settings.csv            simulation settings (config.R)
#         output/projection_checks.csv   PASS/WARN/FAIL of simulation checks
#         output/fgrid.csv               5/50/95% catch, SSB, realised F and
#                                        mean P(SB<Blim) by F target
#         output/performance_tune.csv    all statistics at Fp05
#         output/fsquared_output.rda     the above, for report.R

library(TAF)
mkdir("output")

source("utilities_software.R")
load_fsquared_packages(c("data.table", "mse", "msemodules"))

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
piter <- c(yearMeans(ssb(tune)[, ac(pys)] < Blim))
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

refpts_table <- data.frame(
  stock = stkname,
  Blim = Blim, Btrigger = Btrigger,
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
  iterations = it,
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
    msg_bad = "Fp05 is above max(fg_mp): extend the grid.")
)
projection_checks <- projection_checks[!(projection_checks$status == "PASS" &
  projection_checks$message == ""), ]

report_checks(projection_checks, stop_on_fail = FALSE,
  label = "Projection checks")

# -- TABLES

performance_tune <- as.data.frame(performance(tune)[,
  .(mean=mean(data), median=median(data)), by=.(statistic, name)])

write.taf(refpts_table, file = "refpts.csv", dir = "output", quote = TRUE)
write.taf(settings, dir = "output", quote = TRUE)
write.taf(projection_checks, dir = "output", quote = TRUE)
write.taf(as.data.frame(fgrid_table), file = "fgrid.csv", dir = "output")
write.taf(performance_tune, dir = "output", quote = TRUE)

save(refpts_table, settings, projection_checks, fgrid_table,
  performance_tune, Fp05, Fmsy, ssb_fp05, file = "output/fsquared_output.rda")

print(refpts_table)
