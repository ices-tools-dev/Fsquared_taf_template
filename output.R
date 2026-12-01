# output.R - Reference points and output tables
# Fsquared_taf_template/output.R

# Before: data/input.rda, model/fsquared.rda
# After:  output/*.csv, output/fsquared_output.rda

library(TAF)

mkdir("output")

source("output_fsquared.R")
