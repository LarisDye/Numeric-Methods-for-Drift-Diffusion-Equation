# The two accuracy sweeps share the same batches where their (N, n, M) agree.
read_options <- function(experiment_dir) {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args)) args <- "archive"
  if (length(args) > 2L || !args[1] %in% c("archive", "rerun")) {
    stop("Usage: Rscript run.R [archive|rerun] [output_dir]")
  }
  output_dir <- NULL
  if (length(args) == 2L) {
    output_dir <- args[2]
  } else if (args[1] == "rerun") {
    output_dir <- file.path(experiment_dir, "output", format(Sys.time(), "%Y%m%d-%H%M%S"))
  }
  if (!is.null(output_dir)) {
    if (file.exists(output_dir)) stop("Choose a new output directory: ", output_dir)
    if (!dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)) stop("Cannot create ", output_dir)
    output_dir <- normalizePath(output_dir)
    cat("Output:", output_dir, "\n")
  }
  list(mode = args[1], output = output_dir,
       archive = file.path(experiment_dir, "archive"),
       shared = file.path(dirname(experiment_dir), "shared"))
}

load_walk_solver <- function(shared) {
  for (name in c("problem.R", "random_walk.R", "rng.R")) {
    source(file.path(shared, "R", name), local = .GlobalEnv)
  }
  Rcpp::sourceCpp(file.path(shared, "src", "random_walk.cpp"))
}

walk_configurations <- function() {
  # Preserve the original order because the seed manager allocates streams sequentially.
  data.frame(N = rep(c(8L, 16L, 32L), c(4, 4, 1)),
             n = rep(c(8L, 32L, 128L), c(4, 4, 1)),
             M = c(rep(c(256L, 1024L, 4096L, 16384L), 2L), 4096L))
}

simulate_batches <- function(all_configs, selected, shared) {
  load_walk_solver(shared)
  manager <- new_seed_manager(20261116L)
  batches <- list()
  for (i in seq_len(max(which(selected)))) {
    cfg <- all_configs[i, ]
    key <- sprintf("e12/N%d_n%d_M%d", cfg$N, cfg$n, cfg$M)
    # Reserve the warm-up streams and earlier configs even when this sweep does
    # not compute their predictions. This reproduces the joint E1/E2 stream layout.
    manager$get(paste0(key, "/warm"), 16L)
    if (selected[i]) {
      ctx <- make_problem(cfg$N, cfg$n)
      j <- as.integer(cfg$N / 8)
      ref <- discrete_reference(ctx)
    }
    for (r in seq_len(30L)) {
      seeds <- manager$get(paste0(key, "/accuracy/", r), 16L)
      if (selected[i]) {
        prediction <- solve_mc(ctx, j, cfg$M, seeds, threads = 2L)
        batches[[length(batches) + 1L]] <- data.frame(
          cfg, rep = r, estimate = prediction$value, truth = exact(1/8),
          u_discrete = ref$mean[j + 1L], variance = ref$variance[j + 1L])
      }
    }
  }
  do.call(rbind, batches)
}

run_sweep <- function(sweep, options) {
  configs <- walk_configurations()
  selected <- if (sweep == "samples") configs$N %in% c(8, 16) else configs$M == 4096
  if (options$mode == "archive") {
    batches <- read.csv(file.path(options$archive, "batches.csv"))
  } else {
    batches <- simulate_batches(configs, selected, options$shared)
  }
  stopifnot(nrow(batches) == 30L * sum(selected))
  batches <- batches[order(batches$N, batches$M, batches$rep), ]
  results <- lapply(which(selected), function(i) {
    cfg <- configs[i, ]
    b <- subset(batches, N == cfg$N & n == cfg$n & M == cfg$M)
    stopifnot(identical(b$rep, 1:30), length(unique(b$u_discrete)) == 1L,
              length(unique(b$truth)) == 1L)
    data.frame(cfg, R = nrow(b),
               RMSE_discrete = sqrt(mean((b$estimate - b$u_discrete)^2)),
               RMSE_true = sqrt(mean((b$estimate - b$truth)^2)),
               theory_se = sqrt(b$variance[1] / cfg$M),
               bias = b$u_discrete[1] - b$truth[1])
  })
  results <- do.call(rbind, results)

  # Compare both reconstructed summaries and fresh simulations with the saved metrics.
  reference <- read.csv(file.path(options$archive, "reference.csv"))
  reference <- reference[order(reference$N, reference$M), ]
  stopifnot(nrow(results) == nrow(reference), all(results$N == reference$N),
            all(results$n == reference$n), all(results$M == reference$M))
  for (field in c("R", "RMSE_discrete", "RMSE_true", "bias")) {
    stopifnot(max(abs(results[[field]] - reference[[field]])) < 1e-12)
  }
  if (!is.null(options$output)) {
    write.csv(batches, file.path(options$output, "batches.csv"), row.names = FALSE)
    write.csv(results, file.path(options$output, "summary.csv"), row.names = FALSE)
  }
  print(results, row.names = FALSE, digits = 6)
  results
}
