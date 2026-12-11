script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)  # Rscript encodes spaces in --file.
experiment_dir <- dirname(normalizePath(script))
source(file.path(dirname(experiment_dir), "gaussian_common.R"))

kernel_table <- function(s, archive, mode) {
  s <- s[order(s$c), ]
  stopifnot(identical(s$c, c(1L, 2L, 3L, 4L, 6L, 8L)), all(s$N == 512L), all(s$p == 2L))
  error <- s$rmse_internal
  if (mode == "archive") {
    kernel <- read.csv(file.path(archive, "e3-summary.csv"))
    kernel <- kernel[order(kernel$c), ]
    stopifnot(identical(kernel$c, s$c), identical(kernel$K, s$K), identical(kernel$W, s$W),
              all(kernel$N == 512L))
    inside <- read.csv(file.path(archive, "e3-predictions.csv"))
    stopifnot(nrow(inside) == 6L * 511L)
    for (i in seq_len(nrow(kernel))) {
      values <- inside[inside$c == kernel$c[i], ]
      computed <- sqrt(mean((values$estimate - values$truth)^2))
      stopifnot(identical(sort(values$j), 1:511), all(values$actual_threads == 2L),
                abs(computed - kernel$RMSE[i]) < 2e-15,
                abs(computed - error[i]) < 2e-15)
    }
    # The slide takes RMSE from E3 and time from the later cost experiment.
    error <- kernel$RMSE
  }
  data.frame(c = s$c, K = s$K, W = s$W, rmse_internal = error,
             solve_ms = 1000 * s$t_solve_median, solve_q1_ms = 1000 * s$t_solve_Q1,
             solve_q3_ms = 1000 * s$t_solve_Q3, total_ms = 1000 * s$t_reused_new_input_median,
             total_q1_ms = 1000 * s$t_reused_new_input_Q1, total_q3_ms = 1000 * s$t_reused_new_input_Q3)
}

plot_kernel <- function(z) {
  par(mfrow = c(1, 2), mar = c(4.3, 4.6, 2.4, 1))
  plot(z$c, z$rmse_internal, type = "b", pch = 16, col = "#045073", log = "y",
       xlab = "Cutoff (standard deviations)", ylab = "Interior-node RMSE", main = "N = 512")
  plot(z$c, z$total_ms, ylim = range(0, z$total_q3_ms, z$solve_q3_ms), type = "b",
       pch = 15, col = "#b24b35", xlab = "Cutoff (standard deviations)",
       ylab = "Median time per curve (ms)", main = "513 nodes, 2 threads")
  segments(z$c, z$total_q1_ms, z$c, z$total_q3_ms, col = "#b24b35", lwd = 2)
  lines(z$c, z$solve_ms, type = "b", pch = 16, col = "#045073")
  segments(z$c, z$solve_q1_ms, z$c, z$solve_q3_ms, col = "#045073", lwd = 2)
  legend("topleft", c("Prepare + solve", "Prepared solve"), pch = c(15, 16),
         col = c("#b24b35", "#045073"), lty = 1, bty = "n")
}

run_gaussian_experiment("kernel", experiment_dir, kernel_table, plot_kernel)
