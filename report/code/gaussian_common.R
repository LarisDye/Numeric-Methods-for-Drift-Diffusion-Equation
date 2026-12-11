# Shared by experiments 06 and 07. The archive path uses only base R.
check_timings <- function(summary, raw) {
  phases <- c("t_input", "t_solve", "t_reused_new_input")
  for (i in seq_len(nrow(summary))) {
    row <- summary[i, ]
    for (phase in phases) {
      batch <- raw[raw$config_id == row$config_id & raw$phase == phase, ]
      stopifnot(identical(sort(batch$rep), 1:9), all(batch$batch_A > 0),
                all(batch$seconds > 0),
                isTRUE(all.equal(batch$batch_elapsed / batch$batch_A, batch$seconds)))
      observed <- quantile(batch$seconds, c(.25, .5, .75), names = FALSE)
      recorded <- unlist(row[paste0(phase, c("_Q1", "_median", "_Q3"))], use.names = FALSE)
      stopifnot(isTRUE(all.equal(observed, recorded, tolerance = 1e-10)))
    }
  }
}

run_gaussian_experiment <- function(experiment, experiment_dir, make_table, plot_table) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 2L || (length(args) && !args[1] %in% c("archive", "rerun")))
    stop("Usage: Rscript --vanilla run.R [archive|rerun] [output-directory]")
  mode <- if (length(args)) args[1] else "archive"
  out <- if (length(args) == 2L) path.expand(args[2]) else NULL
  if (!is.null(out) && file.exists(out)) stop("Choose a new output directory: ", out)
  archive <- file.path(experiment_dir, "archive")
  data_dir <- archive
  if (mode == "rerun") {
    if (is.null(out))
      out <- file.path(experiment_dir, "output", format(Sys.time(), "%Y%m%d-%H%M%S"))
    if (file.exists(out)) stop("Choose a new output directory: ", out)
    dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
    out <- file.path(normalizePath(dirname(out), mustWork = TRUE), basename(out))
    old_wd <- setwd(file.path(dirname(experiment_dir), "shared"))
    on.exit(setwd(old_wd), add = TRUE)
    status <- system2(file.path(R.home("bin"), "Rscript"),
                      c("--vanilla", "scripts/08_benchmark_gaussian_cost.R",
                        "--experiment", experiment, "--output", shQuote(out)))
    if (status != 0L) stop("Gaussian benchmark failed (status ", status, ")")
    data_dir <- out
    stopifnot(file.exists(file.path(data_dir, "COMPLETED")))
  }

  summary <- read.csv(file.path(data_dir, "summary", "summary.csv"))
  sweeps <- if (experiment == "kernel") "kernel_width" else c("parallel_small", "parallel_large")
  summary <- summary[summary$sweep %in% sweeps, ]
  stopifnot(!anyDuplicated(summary$config_id), all(summary$p == summary$actual_threads),
            all(summary$q == summary$N + 1L), all(summary$K == ceiling(summary$c * sqrt(.05) * summary$N)),
            all(summary$W == 2L * summary$K + 1L), all(summary$max_difference_baseline == 0),
            all(summary$boundary_before < 1e-12))
  check_timings(summary, read.csv(file.path(data_dir, "raw", "timings.csv")))

  table <- make_table(summary, archive, mode)
  print(table, row.names = FALSE, digits = 6)
  if (!is.null(out)) {
    if (mode == "archive" && !dir.create(out, recursive = TRUE, showWarnings = FALSE))
      stop("Cannot create new output directory: ", out)
    write.csv(table, file.path(out, "experiment.csv"), row.names = FALSE)
    grDevices::pdf(file.path(out, "figure.pdf"), width = 9, height = 3.6, bg = "white")
    tryCatch(plot_table(table), finally = grDevices::dev.off())
    message("Table and figure: ", normalizePath(out))
  }
  invisible(table)
}
