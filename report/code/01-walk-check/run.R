# Reproduce the two small-grid checks reported in the presentation.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)  # Rscript encodes spaces in --file.
here <- dirname(normalizePath(script))
source(file.path(here, "..", "walk_accuracy_common.R"))
options_run <- read_options(here)
recorded <- read.csv(file.path(options_run$archive, "checks.csv"))
tests <- c("R_Rcpp_same_stream", "MC_discrete_expectation")
checks <- recorded[match(tests, recorded$test), ]
stopifnot(all(checks$test == tests), all(checks$passed))
archived_z <- as.numeric(sub("^absolute_z ", "", checks$detail[2]))
stopifnot(is.finite(archived_z), archived_z < 4)

if (options_run$mode == "rerun") {
  load_walk_solver(options_run$shared)
  ctx <- make_problem(8L, 8L)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(20261116L)
  stream <- .Random.seed
  from_r <- walk_block_r(ctx$f, 1L, 8L, ctx$probs, 256L)
  assign(".Random.seed", stream, .GlobalEnv)
  from_cpp <- walk_block_cpp(ctx$f, 1L, 8L, ctx$probs, 256L)
  max_difference <- max(abs(from_r - from_cpp))

  manager <- new_seed_manager(20261116L)
  estimates <- vapply(1:10, function(r) {
    seeds <- manager$get(paste0("test/", r), 16L)
    solve_mc(ctx, 1L, 4096L, seeds, threads = 1L)$value
  }, numeric(1))
  ref <- discrete_reference(ctx)
  se <- sqrt(ref$variance[2] / (10 * 4096))
  z <- abs(mean(estimates) - ref$mean[2]) / se
  checks$passed <- c(max_difference < 1e-12, z < 4)
  checks$detail <- c(sprintf("max_abs_diff %.12g", max_difference), sprintf("absolute_z %.12g", z))
  stopifnot(all(checks$passed), abs(z - archived_z) < 5e-8)
  write.csv(data.frame(rep = 1:10, estimate = estimates, u_discrete = ref$mean[2],
                       variance = ref$variance[2]),
            file.path(options_run$output, "batches.csv"), row.names = FALSE)
}
if (!is.null(options_run$output)) {
  write.csv(checks, file.path(options_run$output, "checks.csv"), row.names = FALSE)
}
print(checks, row.names = FALSE)
