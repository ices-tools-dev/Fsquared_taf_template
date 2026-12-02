# report_fsquared.R - Figures for the Fsquared analysis
# Fsquared/report_fsquared.R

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

# Before: data/input.rda, model/fsquared.rda,
#         output/fsquared_output.rda
# After:  report/*.png, report/report_fsquared.md

library(TAF)
mkdir("report")

source("utilities_software.R")
load_fsquared_packages(c("data.table", "ggplotFL", "mse", "msemodules",
  "mseviz"))

source("utilities_fsquared.R")
source("utilities_tables.R")

load("data/input.rda")
load("model/fsquared.rda")
load("output/fsquared_output.rda")

theme_set(theme_bw())

# Blim for lines in figures: median over iterations if it varies
Blim <- median(Blim_it)

save_plot <- function(p, name, width = 8, height = 6) {
  taf.png(name, width = width * 200, height = height * 200, res = 200)
  print(p)
  dev.off()
}

# -- OM DIAGNOSTICS

save_plot(ggplot(om_checks$f0[year >= iy], aes(year, PBlim)) + geom_line() +
  annotate("rect", xmin = min(pys), xmax = max(pys), ymin = -Inf,
    ymax = Inf, alpha = 0.15) +
  geom_hline(yintercept = 0.05, linetype = 2) +
  labs(x = "", y = "P(SB < Blim)", title = "Projection with F = 0",
    subtitle = paste("Risk without fishing; dashed: 5%, shaded: performance",
      "years. Any risk here lowers Fp05")),
  "om_f0_pblim")

save_plot(ggplot(ssb_fp05, aes(year, data)) + geom_line() +
  annotate("rect", xmin = min(pys), xmax = max(pys), ymin = -Inf,
    ymax = Inf, alpha = 0.15) +
  geom_hline(yintercept = Blim, linetype = 2) +
  expand_limits(y = 0) +
  labs(x = "", y = "Median SSB", title = "Median SSB at Fp05",
    subtitle = paste("Shaded: performance years, SSB should be stable there;",
      "dashed: Blim")),
  "ssb_fp05")

save_plot(ggplot(data.frame(rec = om_checks$rec$projected), aes(log(rec))) +
  geom_density() +
  geom_vline(xintercept = log(om_checks$rec$historical), linetype = 2) +
  labs(x = "log(recruitment)", title = "Projected recruitment at historical SSB",
    subtitle = "Dashed: median historical recruitment"), "om_recruitment")

# Future biology and selectivity in the OM, as set by fwdWindow()
# (conditioning_ny, conditioning_fun): median, 50% and 90% intervals over
# iterations and 5 example iterations, with the last 20 historical years
bio_years <- ac(seq(max(dims(om)$minyear, dy - 20), fy))
bio_slots <- list(stock.wt = stock.wt(stock(om)), catch.wt = catch.wt(stock(om)),
  mat = mat(stock(om)), m = m(stock(om)),
  selectivity = harvest(stock(om)) %/% apply(harvest(stock(om)), 2:6, max))
bio_q <- rbindlist(lapply(names(bio_slots), function(s) {
  x <- bio_slots[[s]][, bio_years]
  q <- as.data.table(as.data.frame(quantile(x, c(0.05, 0.25, 0.5, 0.75, 0.95),
    na.rm = TRUE)))
  dcast(q, age + year ~ iter, value.var = "data")[, slot := s]
}))
setnames(bio_q, c("5%", "25%", "50%", "75%", "95%"),
  c("q05", "q25", "q50", "q75", "q95"))
bio_ex <- rbindlist(lapply(names(bio_slots), function(s)
  as.data.table(as.data.frame(iter(bio_slots[[s]][, bio_years],
    seq_len(min(5, it)))))[, slot := s]))

for (s in names(bio_slots))
  save_plot(ggplot(bio_q[slot == s], aes(year)) +
    geom_ribbon(aes(ymin = q05, ymax = q95), fill = "steelblue", alpha = 0.2) +
    geom_ribbon(aes(ymin = q25, ymax = q75), fill = "steelblue", alpha = 0.3) +
    geom_line(data = bio_ex[slot == s], aes(y = data, group = iter),
      colour = "grey40", linewidth = 0.2) +
    geom_line(aes(y = q50), colour = "steelblue4") +
    geom_vline(xintercept = iy, linetype = 2) +
    facet_wrap(~age, scales = "free_y") +
    labs(x = "", y = s, title = paste0("OM ", s, " by age"),
      subtitle = paste0("Future from the last ", conditioning_ny,
        " years, '", conditioning_fun, "'. Median, 50% and 90% intervals ",
        "over iterations; grey: 5 iterations; dashed: iy")),
    paste0("om_biology_", s), width = 10, height = 7)

# Backcast of the input FLStock: SSB and Fbar ratios to the assessment
if (nrow(backcast) > 0)
  save_plot(ggplot(melt(as.data.table(backcast), id.vars = c("year",
    "target"), variable.name = "quantity"), aes(year, value,
    colour = target)) + geom_hline(yintercept = 1, linetype = 2) +
    geom_line() + facet_wrap(~quantity, ncol = 1, scales = "free_y") +
    labs(x = "", y = "Backcast / assessment", colour = "Projected with",
      title = "Backcast of the input FLStock",
      subtitle = paste("Its own recruitment and catch (or Fbar) should",
        "reproduce SSB and Fbar (1 = identical)")), "om_backcast")

# -- F GRID AND REFERENCE POINTS

save_plot(ggplot(fgrid_table, aes(F, PBlim)) + geom_point() + geom_line() +
  geom_hline(yintercept = 0.05, linetype = 2, colour = "grey50") +
  geom_vline(xintercept = Fp05, colour = "red") +
  annotate("text", x = Fp05, y = max(fgrid_table$PBlim), label = "Fp05",
    hjust = -0.1, colour = "red") +
  labs(x = "F target (constant F)", y = "mean P(SB < Blim)",
    title = "Risk by F over the performance years"), "fgrid_pblim")

# EqSim-style summaries: catch, SSB and realised F by F target, median and
# 5-95% interval over iterations and performance years
fgrid_long <- rbindlist(Map(function(v, lab) data.table(F = fgrid_table$F,
  panel = lab, lo = fgrid_table[[paste0(v, "_q05")]],
  mid = fgrid_table[[paste0(v, "_median")]],
  hi = fgrid_table[[paste0(v, "_q95")]]),
  c("catch", "ssb", "freal"), c("Catch", "SSB", "Realised F")))
fgrid_long[, panel := factor(panel, levels = c("Catch", "SSB", "Realised F"))]

# Fmsy as a wide pale line under a thin dashed Fp05, so both stay visible
# when Fmsy is capped at Fp05 and the two coincide
frefs <- list(geom_vline(xintercept = Fmsy, colour = "blue", linewidth = 2,
    alpha = 0.4),
  geom_vline(xintercept = Fp05, colour = "red", linetype = 2))
fsub <- paste0("Median and 5-95% interval over iterations and years ",
  min(pys), "-", max(pys), ".\nWide blue: Fmsy = ", round(Fmsy, 3),
  if (refpts_table$Fmsy_capped_by_Fp05) " (capped at Fp05)",
  "; red dashed: Fp05 = ", round(Fp05, 3))

plot_fgrid <- function(d, ylab, title, extra = NULL)
  ggplot(d, aes(F, mid)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey80") +
    geom_line() + geom_point(size = 1) + frefs + extra +
    labs(x = "F target (constant F)", y = ylab, title = title,
      subtitle = fsub)

save_plot(plot_fgrid(fgrid_long[panel == "Catch"], "Catch",
  "Long-term catch by F") +
  annotate("rect", xmin = refpts_table$Fmsy_lower,
    xmax = refpts_table$Fmsy_upper, ymin = -Inf, ymax = Inf, alpha = 0.1,
    fill = "blue") +
  labs(caption = paste0("Blue band: Fmsy range (>= 95% of max median catch, ",
    "capped at Fp05) = ", refpts_table$Fmsy_lower, "-",
    refpts_table$Fmsy_upper)), "fgrid_catch")
save_plot(plot_fgrid(fgrid_long[panel == "SSB"], "SSB",
  "Long-term SSB by F", list(geom_hline(yintercept = c(Blim, Btrigger),
    linetype = c(2, 3)))), "fgrid_ssb")
save_plot(plot_fgrid(fgrid_long[panel == "Realised F"], "Realised F",
  "Realised F by F target", list(geom_abline(linetype = 3))), "fgrid_freal")

# All three in one figure (EqSim eqsim_plot layout)
save_plot(plot_fgrid(fgrid_long, "", "Long-term performance by F target") +
  facet_wrap(~panel, ncol = 1, scales = "free_y") +
  theme(plot.subtitle = element_text(size = 8)), "fgrid_summary",
  height = 9)

# Stock-recruitment: observed pairs and bootstrapped fits by model, with the
# proportion of iterations selecting each model (EqSim eqsr_plot)
srobs <- data.frame(ssb = c(iterMedians(ssb(run)[, ac(sr_years)])),
  rec = c(iterMedians(rec(run)[, ac(sr_years)])), year = sr_years)
srpar <- data.frame(a = c(srpars["a", ]), b = c(srpars["b", ]),
  m = c(srpars["m", ]))
srfit <- sr_curves(srpar, seq(0, max(srobs$ssb) * 1.1, length = 100))
# model weights: proportion of iterations selecting each model
srw <- table(factor(srfit$model[!duplicated(srfit$iter)],
  levels = srmodels))
srfit$model <- factor(srfit$model, levels = names(srw),
  labels = paste0(names(srw), " (", round(100 * srw / sum(srw)), "%)"))
srmed <- aggregate(rec ~ ssb, data = srfit, FUN = median)

save_plot(ggplot(srfit, aes(ssb, rec)) +
  geom_line(aes(group = iter, colour = model), alpha = 0.3) +
  geom_line(data = srmed, linewidth = 1) +
  geom_point(data = srobs, shape = 21, fill = "white") +
  geom_vline(xintercept = Blim, linetype = 2) +
  annotate("text", x = Blim, y = max(srobs$rec), label = "Blim",
    hjust = -0.1) +
  labs(x = "SSB", y = "Recruitment", colour = "Model (weight)",
    title = paste0("Bootstrapped SR fits, ", it, " iterations, ",
      min(sr_years), "-", max(sr_years)),
    subtitle = "Black: median prediction; points: observed SR pairs") +
  guides(colour = guide_legend(override.aes = list(alpha = 1))) +
  theme(legend.position = "bottom"), "sr_bootstrap")

# Trajectories at Fp05
save_plot(plot(om, list(Fp05 = tune)), "tune_trajectories")

# Trade-offs at Fp05
save_plot(plotTOs(performance(tune), x = "C",
  y = c("IACC", "PBlim", "risk2", "PBtrigger")) +
  theme(legend.position = "none"), "tune_tradeoffs")

# -- SUMMARY: tables and main figures in one markdown file

md <- c(paste0("# Fsquared reference points: ", stkname), "",
  "## Reference points (ICES rounding)", "", md_table(refpts_ices), "",
  "## Reference points and diagnostics", "",
  md_table(data.frame(quantity = names(refpts_table),
    value = vapply(refpts_table, as.character, ""))), "",
  "## Simulation settings", "", md_table(settings), "",
  "## Projection checks", "", md_table(projection_checks), "",
  "## Figures", "",
  paste0("![](", c("fgrid_summary", "fgrid_pblim", "sr_bootstrap",
    "tune_trajectories", "om_f0_pblim", "ssb_fp05", "om_recruitment",
    if (nrow(backcast) > 0) "om_backcast", paste0("om_biology_",
      names(bio_slots))), ".png)"), "",
  "## Long-term performance by F target", "",
  md_table(fgrid_table))
writeLines(md, "report/report_fsquared.md")
