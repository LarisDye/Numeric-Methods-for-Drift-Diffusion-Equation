# Reproduce the time-grid and space-grid sweeps shown together in the slides.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)  # Rscript encodes spaces in --file.
here <- dirname(normalizePath(script))
source(file.path(here, "..", "walk_cost_common.R"))
run_walk_cost("grid", c("time_grid", "space_grid"), here)
