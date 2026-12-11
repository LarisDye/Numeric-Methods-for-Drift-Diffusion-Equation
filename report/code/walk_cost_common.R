# Summarize the nine calibrated batch means for each displayed configuration.
# Timing columns remain in seconds to allow direct comparison to the original CSV.
summarize_walk_cost <- function(raw, configs) {
  stopifnot(setequal(raw$config_id, configs$config_id),
            all(raw$actual_threads == raw$p), all(raw$query_x == .5), all(raw$q == 1),
            all(raw$batch_A >= 1L), all(is.finite(raw$t_solve)), all(raw$t_solve > 0),
            isTRUE(all.equal(raw$t_solve, raw$batch_elapsed / raw$batch_A, tolerance = 1e-12)))
  rows <- lapply(seq_len(nrow(configs)), function(i) {
    cfg <- configs[i, ]
    obs <- raw[raw$config_id == cfg$config_id, ]
    stopifnot(identical(sort(obs$rep), 1:9),
              all(vapply(names(cfg), function(k) all(obs[[k]] == cfg[[k]]), logical(1))))
    quartiles <- unname(quantile(obs$t_solve, c(.25, .5, .75)))
    data.frame(cfg, repetitions = nrow(obs), median = quartiles[2],
               Q1 = quartiles[1], Q3 = quartiles[3], mean_steps = mean(obs$mean_steps))
  })
  summary <- do.call(rbind, rows)
  if (all(configs$sweep == "parallel")) {
    # Different implementations replay identical paths within a round.
    for (obs in split(raw, raw$rep)) {
      stopifnot(nrow(unique(obs[c("estimate", "se", "alive", "sum_steps")])) == 1L)
    }
    serial <- summary$median[summary$backend == "serial"]
    stopifnot(length(serial) == 1L)
    summary$speedup <- serial / summary$median
    summary$efficiency <- summary$speedup / summary$p
  }
  summary
}

# Present the median and quartiles in milliseconds, as on the slides.
plot_walk_cost <- function(summary, experiment, path) {
  grDevices::pdf(path, width = 9, height = 4.1, bg = "white", useDingbats = FALSE)
  on.exit(dev.off())
  par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.5, 0.8), oma = c(1.4, 0, 0, 0),
      mgp = c(2.5, 0.7, 0), las = 1, bty = "l")
  blue <- "#045073"
  red <- "#B04638"
  quartile_bars <- function(x, data, color) {
    low <- 1000 * data$Q1
    high <- 1000 * data$Q3
    segments(x, low, x, high, col = color, lwd = 1.5)
    segments(x - .10, low, x + .10, low, col = color, lwd = 1.5)
    segments(x - .10, high, x + .10, high, col = color, lwd = 1.5)
  }
  if (experiment == "grid") {
    grid_panel <- function(sweep, variable, title, xlabel, color) {
      data <- summary[summary$sweep == sweep, ]
      data <- data[order(data[[variable]]), ]
      x <- seq_len(nrow(data))
      plot(x, 1000 * data$median, type = "n", xaxt = "n",
           xlim = c(.7, max(x) + .3), ylim = c(0, 1100 * max(data$Q3)),
           main = title, xlab = xlabel, ylab = "Solve time (ms)")
      axis(1, x, data[[variable]])
      lines(x, 1000 * data$median, col = color, lwd = 2)
      quartile_bars(x, data, color)
      points(x, 1000 * data$median, pch = 16, col = color)
    }
    grid_panel("time_grid", "n", "Fixed spatial grid (N = 64)", "Time steps (n)", blue)
    grid_panel("space_grid", "N", "Fixed time grid (n = 1024)", "Spatial intervals (N)", red)
  } else {
    data <- summary[order(summary$backend != "serial", summary$p), ]
    colors <- ifelse(data$backend == "serial", "#677580", blue)
    labels <- ifelse(data$backend == "serial", "Serial", paste0("p=", data$p))
    x <- barplot(1000 * data$median, names.arg = labels, col = colors, border = NA,
                 ylim = c(0, 1100 * max(data$Q3)), main = "Fixed task (N = 64, n = 512)",
                 ylab = "Solve time (ms)", xlab = "Implementation")
    quartile_bars(as.vector(x), data, "#263D48")
    omp <- data[data$backend == "openmp", ]
    plot(omp$p, omp$speedup, type = "n", xaxt = "n", ylim = c(0, max(omp$p, omp$speedup) * 1.1),
         main = "Speedup over serial", xlab = "OpenMP threads (p)", ylab = "Speedup")
    axis(1, omp$p, omp$p)
    lines(omp$p, omp$p, col = "#70847D", lty = 2, lwd = 2)
    lines(omp$p, omp$speedup, type = "b", pch = 16, lwd = 2, col = red)
    legend("topleft", c("Measured", "Ideal"), col = c(red, "#70847D"),
           lty = c(1, 2), pch = c(16, NA), lwd = 2, bty = "n", cex = .9)
  }
  mtext("Times are medians of nine batch means. Whiskers span the first and third quartiles.",
        side = 1, outer = TRUE, cex = .85, col = "#425664")
}

run_walk_cost <- function(experiment, sweeps, here) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 2L || (length(args) && !args[1] %in% c("archive", "rerun"))) {
    stop("Usage: Rscript run.R [archive|rerun] [new-output-directory]")
  }
  mode <- if (length(args)) args[1] else "archive"
  archive <- file.path(here, "archive")
  run_dir <- archive
  output <- NULL
  if (length(args) == 2L || mode == "rerun") {
    output <- if (length(args) == 2L) path.expand(args[2]) else
      file.path(here, paste0("rerun-", format(Sys.time(), "%Y%m%d-%H%M%S")))
    if (!nzchar(output) || file.exists(output)) stop("Choose a new output directory: ", output)
    parent <- dirname(output)
    if (!dir.exists(parent) && !dir.create(parent, recursive = TRUE)) stop("Cannot create ", parent)
    output <- file.path(normalizePath(parent), basename(output))
  }
  if (mode == "rerun") {
    # The driver resolves R/ and src/ relative to the shared project directory.
    old <- setwd(file.path(here, "..", "shared"))
    on.exit(setwd(old), add = TRUE)
    driver <- file.path("scripts", "06_benchmark_walk_cost.R")
    status <- system2(file.path(R.home("bin"), "Rscript"),
                      c("--vanilla", driver, "--experiment", experiment, "--output", shQuote(output)))
    if (status != 0L) stop("The benchmark did not complete.")
    run_dir <- output
  }
  raw <- read.csv(file.path(run_dir, "raw", "timings.csv"))
  configs <- read.csv(file.path(run_dir, "configurations.csv"))
  raw <- raw[raw$sweep %in% sweeps, ]
  configs <- configs[configs$sweep %in% sweeps, ]
  stopifnot(setequal(unique(configs$sweep), sweeps))
  summary <- summarize_walk_cost(raw, configs)
  if (mode == "archive") {
    reference <- read.csv(file.path(archive, "summary", "summary.csv"))
    reference <- reference[reference$sweep %in% sweeps, ]
    stopifnot(setequal(summary$config_id, reference$config_id))
    reference <- reference[match(summary$config_id, reference$config_id), names(summary)]
    stopifnot(isTRUE(all.equal(summary, reference, check.attributes = FALSE, tolerance = 1e-12)))
    cat("Verified", nrow(raw), "batch timings against the archived summary.\n")
  }
  if (!is.null(output)) {
    if (mode == "archive" && !dir.create(output)) stop("Cannot create ", output)
    directory <- file.path(output, "summary")
    if (!dir.exists(directory) && !dir.create(directory)) stop("Cannot create ", directory)
    write.csv(summary, file.path(directory, "summary.csv"), row.names = FALSE)
    plot_walk_cost(summary, experiment, file.path(output, "figure.pdf"))
    cat("Wrote", file.path(directory, "summary.csv"), "\n")
    cat("Wrote", file.path(output, "figure.pdf"), "\n")
  }
  view <- data.frame(summary[c("sweep","backend","N","n","M","p")],
                     median_ms = 1000 * summary$median, Q1_ms = 1000 * summary$Q1,
                     Q3_ms = 1000 * summary$Q3)
  if ("speedup" %in% names(summary)) {
    view$speedup <- summary$speedup
    view$efficiency <- summary$efficiency
  }
  print(view, row.names = FALSE, digits = 5)
  invisible(summary)
}
