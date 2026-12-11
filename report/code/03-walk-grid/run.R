script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)  # Rscript encodes spaces in --file.
here <- dirname(normalizePath(script))
source(file.path(here, "..", "walk_accuracy_common.R"))
options_run <- read_options(here)
results <- run_sweep("grid", options_run)

if (is.null(options_run$output)) quit(save = "no")
pdf(file.path(options_run$output, "mc_grid.pdf"), width = 9, height = 4.2, bg = "white")
par(mfrow = c(1, 2), mar = c(4, 4.7, 2.5, 1), las = 1)
h <- 1 / results$N
for (metric in c("bias", "RMSE_true")) {
  label <- if (metric == "bias") "Absolute grid bias" else "Observed total RMSE"
  plot(h, abs(results[[metric]]), log = "xy", xlim = rev(range(h)), type = "b",
       col = if (metric == "bias") "#126185" else "#c04e32", pch = 16,
       xaxt = "n", xlab = "Grid spacing h", ylab = "", main = label)
  axis(1, at = h, labels = paste0("1/", results$N))
}
invisible(dev.off())
