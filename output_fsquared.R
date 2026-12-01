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
# After:  output/refpts.csv              Blim, Btrigger, Fp05, Fmsy
#         output/projection_checks.csv   PASS/WARN/FAIL of simulation checks
#         output/fgrid.csv               median catch, SSB and P(SB<Blim) by F
#         output/performance_tune.csv    all statistics at Fp05
#         output/fsquared_output.rda     the above, for report.R

library(TAF)
mkdir("output")

source("utilities_software.R")
load_fsquared_packages(c("data.table", "mse", "msemodules"))

source("utilities_fsquared.R")
source("utilities_checks.R")

load("data/input.rda")
load("model/fsquared.rda")

# -- F GRID: median catch, SSB and mean P(SB<Blim) over pys, by F

perf <- performance(fgrid)
# 'run' holds the names given in mps(): paste0("F", fg_mp)
perf[, F := as.numeric(sub("^F", "", run))]

fgrid_table <- merge(
  dcast(perf[statistic %in% c("C", "SB"), .(data=median(data)),
    by=.(F, statistic)], F ~ statistic, value.var="data"),
  perf[statistic == "PBlim", .(PBlim=mean(data)), by=F], by="F")
setnames(fgrid_table, c("C", "SB"), c("catch_median", "ssb_median"))
setorder(fgrid_table, F)

# -- REFERENCE POINTS

# Fp05: F target of the advice rule (with Btrigger) giving P(SB<Blim) = 5%
Fp05 <- args(control(tune, "hcr"))$target
PBlim_Fp05 <- mean(performance(tune)[statistic == "PBlim", data])

# Fmsy: F maximising median long-term catch at constant F (EqSim convention),
# then capped at Fp05 as in the ICES guidelines
Fmsy_uncapped <- fgrid_table[which.max(catch_median), F]
Fmsy <- min(Fmsy_uncapped, Fp05)

# F giving P(SB<Blim) = 5% at constant F, without Btrigger
F05_noAR <- args(control(tune0, "hcr"))$target

refpts_table <- data.frame(
  stock = stkname,
  Blim = Blim, Btrigger = Btrigger,
  Fp05 = round(Fp05, 3),
  PBlim_at_Fp05 = round(PBlim_Fp05, 4),
  Fmsy = round(Fmsy, 3),
  Fmsy_uncapped = round(Fmsy_uncapped, 3),
  Fmsy_capped_by_Fp05 = Fmsy_uncapped > Fp05,
  F05_noAR = round(F05_noAR, 3),
  iterations = it,
  performance_years = paste(range(pys), collapse = "-"))

# -- SUGGESTED PROJECTION CHECKS
# These are not (yet) established as standard diagnostics
# Included primarily as example checks

# Monte Carlo error of P(SB<Blim) at Fp05: per-iteration proportion of
# years below Blim, its standard error across iterations
sbt <- ssb(tune)[, ac(pys)]
piter <- c(yearMeans(sbt < Blim))
mcse <- sd(piter) / sqrt(length(piter))

# Biomass stability: mean |IAC(B)| at F=0 in the performance years
iacb <- om_checks$iacb[year %in% pys, mean(abs(IACB), na.rm=TRUE)]

# F=0 risk
pf0 <- om_checks$f0[year %in% pys, max(PBlim)]

# Recruitment at historical SSB vs historical recruitment
rrat <- median(om_checks$rec$projected) / median(om_checks$rec$historical)

projection_checks <- rbind(
  .chk("proj.F0.PBlim", pf0 <= 0.01, fail = "WARN",
    msg_ok = paste0("P(SB<Blim) at F=0 is ", round(pf0, 3)),
    msg_bad = paste0("P(SB<Blim) reaches ", round(pf0, 3), " with F=0: Blim ",
      "is not consistent with the SR model. Revisit Blim or srmodels/sr_years.")),
  .chk("proj.recruitment", abs(rrat - 1) < 0.2, fail = "WARN",
    msg_ok = paste0("median projected/historical recruitment = ",
      round(rrat, 2)),
    msg_bad = paste0("At historical SSB, projected recruitment is ",
      round(rrat, 2), " x historical: check the SR fit and sr_years.")),
  .chk("proj.iacb", iacb < 5, fail = "WARN",
    msg_ok = paste0("mean |IAC(B)| at F=0 in pys = ", round(iacb, 1), "%"),
    msg_bad = paste0("Biomass still changing (", round(iacb, 1), "% per ",
      "year) in pys: increase fy.")),
  .chk("proj.tune.Fp05", abs(PBlim_Fp05 - 0.05) <= 0.005, fail = "WARN",
    msg_ok = paste0("P(SB<Blim) at Fp05 = ", round(PBlim_Fp05, 4)),
    msg_bad = paste0("tuning did not reach 5% (", round(PBlim_Fp05, 4),
      "): widen the tune range or add iterations.")),
  .chk("proj.mcse", 2 * mcse <= 0.01, fail = "WARN",
    msg_ok = paste0("Monte Carlo SE of P(SB<Blim) = ", round(mcse, 4)),
    msg_bad = paste0("Monte Carlo SE of P(SB<Blim) is ", round(mcse, 4),
      " with ", it, " iterations: increase 'it' so 2*SE <= 0.01.")),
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
write.taf(projection_checks, dir = "output", quote = TRUE)
write.taf(as.data.frame(fgrid_table), file = "fgrid.csv", dir = "output")
write.taf(performance_tune, dir = "output", quote = TRUE)

save(refpts_table, projection_checks, fgrid_table, performance_tune, Fp05,
  Fmsy, file = "output/fsquared_output.rda")

print(refpts_table)
