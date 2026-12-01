# data.R - Load the Fsquared inputs
# Fsquared_taf_template/data.R

# Distributed under the terms of the EUPL-1.2

# Before: boot/data/run.rda  ('run' FLStock, optionally 'refpts' FLPar)
#         config.R
# After:  data/input.rda             run + all settings, read by model.R
#         data/software.csv          installed vs pinned FLR packages

library(TAF)
mkdir("data")

source("utilities_software.R")

# CHECK software against boot/SOFTWARE.bib (stops if missing or too old)
software <- check_fsquared_software()
write.taf(software, dir = "data", quote = TRUE)

load_fsquared_packages(c("FLCore"))

# LOAD assessment output. If your file is named differently or contains a
# differently named FLStock, adapt boot/DATA.bib and these lines
refpts <- NULL
load(taf.data.path("run.rda"))

if (!exists("run"))
  stop("boot/data/run.rda must contain an FLStock called 'run'")

# LOAD settings
source("config.R")

# Settings passed to model.R
fsq_settings <- c("stkname", "Blim", "Btrigger", "iy", "dl", "ml", "af", "dy",
  "fy", "pys", "srmodels", "sr_years", "spryrs", "sr_rho", "conditioning_ny",
  "conditioning_fun", "bcv_sa", "fcv_sa", "fphi_sa", "recyrs_mp", "cores",
  "fg_mp", "it", "seed")

# SAVE inputs for model.R
save(list = c("run", "refpts", fsq_settings), file = "data/input.rda")
