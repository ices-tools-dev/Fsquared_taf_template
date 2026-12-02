# data.R - Load and validate the Fsquared inputs
# Fsquared_taf_template/data.R

# Distributed under the terms of the EUPL-1.2

# Before: boot/data/run.rda  ('run' FLStock, optionally 'refpts' FLPar)
#         config.R
# After:  data/input.rda             run + all settings, read by model.R
#         data/input_checks.csv      PASS/WARN/FAIL for every input check
#         data/software.csv          installed vs pinned FLR packages

library(TAF)
mkdir("data")

source("utilities_software.R")
source("utilities_checks.R")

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

# CHECK the FLStock before computing anything from it
input_checks <- check_run(run)

if (any(input_checks$status == "FAIL")) {
  write.taf(input_checks, dir = "data", quote = TRUE)
  report_checks(input_checks)
}

# LOAD settings
source("config.R")
settings <- mget(intersect(fsq_settings, ls()))

# CHECK settings and reference points
input_checks <- rbind(input_checks,
  check_settings(settings, run),
  check_refpts(Blim, Btrigger, run, refpts, it = it))

write.taf(input_checks, dir = "data", quote = TRUE)
report_checks(input_checks)

# SAVE inputs for model.R
save(list = c("run", "refpts", fsq_settings), file = "data/input.rda")
