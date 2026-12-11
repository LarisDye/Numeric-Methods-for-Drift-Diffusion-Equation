script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
script <- normalizePath(gsub("~+~", " ", script, fixed = TRUE))
here <- dirname(script)
code <- dirname(here)
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "archive"
source(file.path(code, "09-dimension-budget/read_npz.R"))
Sys.setenv(OPENBLAS_NUM_THREADS = 1, OMP_NUM_THREADS = 1, MKL_NUM_THREADS = 1,
           VECLIB_MAXIMUM_THREADS = 1)

d <- 6L
Q <- 4096L
grids <- c(8L, 16L, 24L, 32L, 64L)
T_end <- 0.5
cutoff <- 6
peak_x <- atan(pi / 2) / pi
peak <- exp(-2 * peak_x) * sin(pi * peak_x)
test <- file.path(code, "09-dimension-budget/autodl/formal/test_d6.npz")
points <- matrix(read_array(test, "points", c(Q, d)), ncol = d, byrow = TRUE)
stopifnot(all(points >= 0 & points <= 1))

# 只采样一维初值，奇延拓、核权重和指数恢复因子均由第 4 节的实现生成。
solve_factor <- function(N) {
  x <- (0:N) / N
  f <- exp(-2 * x) * sin(pi * x)
  f[c(1L, N + 1L)] <- 0
  K <- ceiling(cutoff * sqrt(2 * (0.05 / d) * T_end) * N)
  prepared <- prepare_gaussian_cpp(f, 0.2 / d, 0.05 / d, T_end, K)
  factor <- gaussian_block_arma(prepared$padded, prepared$weights, prepared$scale, 0:N)
  stopifnot(max(abs(factor[c(1L, N + 1L)])) < 1e-12)
  factor[c(1L, N + 1L)] <- 0
  factor
}

# 对一维终态做线性插值。累乘每轴结果，总是只保留一列 4096 个乘积。
query_product <- function(factor, points) {
  N <- length(factor) - 1L
  value <- rep(peak, nrow(points))
  for (axis in seq_len(ncol(points))) {
    pos <- points[, axis] * N
    j <- pmin(as.integer(pos), N - 1L)
    frac <- pos - j
    interpolated <- (1 - frac) * factor[j + 1L] + frac * factor[j + 2L]
    value <- value * (interpolated / peak)
  }
  value
}

sources <- file.path(code, c("shared/src/gaussian_convolution.cpp",
                              "08-terminal-benchmark/process_metrics.cpp"))
load_kernels <- function(cache) {
  for (src in sources) Rcpp::sourceCpp(src, cacheDir = cache)
}

run_worker <- function(N, cache, out) {
  load_kernels(cache)
  factor <- solve_factor(N)
  predicted <- query_product(factor, points)
  rss <- peak_rss_mib()
  truth <- read_array(test, "reference", Q)
  error <- sqrt(sum((predicted - truth)^2) / sum(truth^2))
  # 计时包括每次重新构造一维网格、生成终态因子表和全部查询。
  batch_time <- function(count) {
    start <- clock_seconds()
    for (i in seq_len(count)) query_product(solve_factor(N), points)
    clock_seconds() - start
  }
  count <- 1L
  while (batch_time(count) < 0.025 && count < 1024L) count <- count * 2L
  times <- vapply(1:9, function(i) 1000 * batch_time(count) / count, numeric(1L))
  saveRDS(list(profile = data.frame(N, j = 0:N, value = factor),
               timing = data.frame(N, round = seq_along(times), count, ms = times),
               result = data.frame(N, relative_rmse = error, first_batch_ms = median(times),
                                   peak_rss_MiB = rss)), out)
}

summarize <- function(result, timing, profile) {
  stopifnot(identical(result$N, grids), all(result$peak_rss_MiB > 0),
            all(timing$ms > 0), all(timing$count >= 1))
  truth <- read_array(test, "reference", Q)
  for (N in grids) {
    knots <- profile[profile$N == N, ]
    records <- timing[timing$N == N, ]
    stopifnot(identical(knots$j, 0:N), identical(records$round, 1:9),
              max(abs(knots$value[c(1, N + 1L)])) < 1e-12)
    # 使用基础 R 的独立插值实现核验手写坐标与下标转换。
    value <- rep(peak, Q)
    for (axis in seq_len(d))
      value <- value * (approx(knots$j / N, knots$value, points[, axis])$y / peak)
    error <- sqrt(sum((value - truth)^2) / sum(truth^2))
    i <- match(N, result$N)
    stopifnot(abs(error - result$relative_rmse[i]) < 1e-12,
              abs(median(records$ms) - result$first_batch_ms[i]) < 1e-10)
  }
  do.call(rbind, lapply(c(0.01, 0.02), function(target) {
    passing <- result[result$relative_rmse <= target, ]
    if (!nrow(passing)) return(data.frame(target, N = NA_integer_, relative_rmse = NA_real_,
                                          first_batch_ms = NA_real_, peak_rss_MiB = NA_real_))
    data.frame(target, passing[which.min(passing$first_batch_ms), ], row.names = NULL)
  }))
}

if (mode == "worker") {
  run_worker(as.integer(args[2]), args[3], args[4])
} else if (mode == "archive") {
  directory <- if (length(args) == 1L || !length(args)) file.path(here, "archive") else args[2]
  result <- read.csv(file.path(directory, "configurations.csv"))
  selected <- summarize(result, read.csv(file.path(directory, "timings.csv")),
                        read.csv(file.path(directory, "profiles.csv")))
  print(result, row.names = FALSE)
  print(selected, row.names = FALSE)
} else if (mode == "rerun" && length(args) == 2L) {
  directory <- args[2]
  if (file.exists(directory)) stop("指定目录已存在：", directory)
  work <- tempfile("separable-")
  cache <- file.path(work, "cache")
  dir.create(cache, recursive = TRUE)
  load_kernels(cache)
  samples <- lapply(grids, function(N) {
    name <- file.path(work, paste0("N", N, ".rds"))
    status <- system2(file.path(R.home("bin"), "Rscript"),
                      c("--vanilla", shQuote(script), "worker", N, shQuote(cache), shQuote(name)))
    if (status != 0L) stop("测量未完成，N=", N)
    readRDS(name)
  })
  combine <- function(field) do.call(rbind, lapply(samples, "[[", field))
  result <- combine("result")
  timing <- combine("timing")
  profile <- combine("profile")
  selected <- summarize(result, timing, profile)
  if (!dir.create(directory, recursive = TRUE)) stop("无法创建目录：", directory)
  write.csv(result, file.path(directory, "configurations.csv"), row.names = FALSE)
  write.csv(timing, file.path(directory, "timings.csv"), row.names = FALSE)
  write.csv(profile, file.path(directory, "profiles.csv"), row.names = FALSE)
  writeLines(c(R.version.string, R.version$platform, Sys.info()[["release"]],
               paste("Rcpp", packageVersion("Rcpp")), paste("RcppArmadillo", packageVersion("RcppArmadillo"))),
             file.path(directory, "environment.txt"))
  print(selected, row.names = FALSE)
} else stop("使用 archive [记录目录] 或 rerun <新的输出目录>")
