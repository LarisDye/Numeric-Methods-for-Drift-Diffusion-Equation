script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)  # Rscript encodes spaces in --file.
here <- dirname(normalizePath(script))
source(file.path(here, "..", "walk_accuracy_common.R"))
options_run <- read_options(here)
results <- run_sweep("samples", options_run)

if (is.null(options_run$output)) quit(save = "no")
pdf(file.path(options_run$output, "mc_error.pdf"), width = 10, height = 4.7, bg = "white")
par(mfrow = c(1, 2), mar = c(5.5, 5.8, 2.5, 1), mgp = c(4, .8, 0), las = 1)
for (N in c(8, 16)) {
  g <- results[results$N == N, ]
  errors <- cbind(g$RMSE_discrete, g$RMSE_true, g$theory_se, abs(g$bias))
  colors <- c("#126185", "#c04e32", "#18756c", "gray40")
  matplot(g$M, errors, log = "xy", type = c("o", "o", "l", "l"), lty = c(1, 1, 2, 3), lwd = 1.4,
          col = colors, pch = c(16, 15, NA, NA), xaxt = "n",
          ylim = c(min(errors) * .85, max(errors) * 2), xlab = "Paths per batch (M)",
          ylab = "Error at x = 1/8", main = sprintf("N = %d, n = %d", N, g$n[1]))
  axis(1, at = g$M, labels = g$M)
  legend("topright", c("RMSE vs. discrete", "RMSE vs. exact", "Theoretical SE", "Absolute grid bias"),
         col = colors, lty = c(1, 1, 2, 3), pch = c(16, 15, NA, NA), cex = .68, bg = "white")
}
invisible(dev.off())
