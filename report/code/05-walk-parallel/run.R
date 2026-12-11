# Reproduce the comparison against the separately compiled serial solver.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)  # Rscript encodes spaces in --file.
here <- dirname(normalizePath(script))
source(file.path(here, "..", "walk_cost_common.R"))
run_walk_cost("parallel", "parallel", here)
