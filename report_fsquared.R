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
# After:  report/*.png

library(TAF)
mkdir("report")

source("utilities_software.R")
load_fsquared_packages(c("data.table", "ggplotFL", "mse", "msemodules",
  "mseviz"))

source("utilities_fsquared.R")

load("data/input.rda")
load("model/fsquared.rda")
load("output/fsquared_output.rda")

theme_set(theme_bw())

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

# -- F GRID AND REFERENCE POINTS

save_plot(ggplot(fgrid_table, aes(F, PBlim)) + geom_point() + geom_line() +
  geom_hline(yintercept = 0.05, linetype = 2, colour = "grey50") +
  geom_vline(xintercept = Fp05, colour = "red") +
  annotate("text", x = Fp05, y = max(fgrid_table$PBlim), label = "Fp05",
    hjust = -0.1, colour = "red") +
  labs(x = "F target (constant F)", y = "mean P(SB < Blim)",
    title = "Risk by F over the performance years"), "fgrid_pblim")

save_plot(ggplot(fgrid_table, aes(F, catch_median)) + geom_point() +
  geom_line() +
  geom_vline(xintercept = c(Fmsy, Fp05), colour = c("blue", "red"),
    linetype = c(1, 2)) +
  labs(x = "F target (constant F)", y = "median catch",
    title = "Long-term catch by F",
    subtitle = paste0("Blue: Fmsy = ", round(Fmsy, 3), "; red dashed: Fp05 = ",
      round(Fp05, 3))), "fgrid_catch")

# Trajectories at Fp05
save_plot(plot(om, list(Fp05 = tune)), "tune_trajectories")

# Trade-offs at Fp05
save_plot(plotTOs(performance(tune), x = "C",
  y = c("IACC", "PBlim", "risk2", "PBtrigger")) +
  theme(legend.position = "none"), "tune_tradeoffs")
