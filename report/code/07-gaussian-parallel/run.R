script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)  # Rscript encodes spaces in --file.
experiment_dir <- dirname(normalizePath(script))
source(file.path(dirname(experiment_dir), "gaussian_common.R"))

parallel_table <- function(s, archive, mode) {
  s <- s[order(s$N, s$p), ]
  stopifnot(identical(s$N, rep(c(512L, 8192L), each = 4)),
            identical(s$p, rep(c(1L, 2L, 4L, 8L), 2)), all(s$c == 6))
  baseline <- match(s$N, s$N)
  solve_speedup <- s$t_solve_median[baseline] / s$t_solve_median
  total_speedup <- s$t_reused_new_input_median[baseline] / s$t_reused_new_input_median
  stopifnot(isTRUE(all.equal(solve_speedup, s$speedup_solve, tolerance = 1e-10)),
            isTRUE(all.equal(total_speedup, s$speedup_total, tolerance = 1e-10)))
  data.frame(N = s$N, nodes = s$q, W = s$W, threads = s$p, solve_ms = s$t_solve_median * 1000,
             solve_q1_ms = s$t_solve_Q1 * 1000, solve_q3_ms = s$t_solve_Q3 * 1000,
             total_ms = s$t_reused_new_input_median * 1000, solve_speedup, total_speedup)
}

plot_parallel <- function(z) {
  large <- subset(z, N == 8192)
  small <- subset(z, N == 512)
  par(mfrow = c(1, 2), mar = c(4.3, 4.6, 2.4, 1))
  mids <- barplot(large$solve_ms, names.arg = large$threads, col = "#045073", border = NA,
                  xlab = "OpenMP threads", ylab = "Prepared solve (ms)", main = "N = 8192",
                  ylim = range(0, 1.10 * large$solve_q3_ms))
  segments(mids, large$solve_q1_ms, mids, large$solve_q3_ms, lwd = 2)
  plot(large$threads, large$solve_speedup, type = "b", pch = 16, col = "#045073",
       xlab = "OpenMP threads", ylab = "Speedup (one-thread baseline)", main = "c = 6",
       ylim = range(0, 8, z$solve_speedup), xaxt = "n")
  axis(1, at = large$threads)
  lines(small$threads, small$solve_speedup, type = "b", pch = 15, col = "#b24b35")
  abline(0, 1, lty = 2, col = "gray50")
  legend("topleft", c("N = 8192", "N = 512", "Ideal"), lty = c(1, 1, 2),
         col = c("#045073", "#b24b35", "gray50"), bty = "n")
}

run_gaussian_experiment("parallel", experiment_dir, parallel_table, plot_parallel)
