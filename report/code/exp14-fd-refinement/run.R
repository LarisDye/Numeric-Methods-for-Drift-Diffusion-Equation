# 实验 14。只读核验归档，或在临时副本中重跑合作者的两个原始脚本。
args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
here <- dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE)))

if (identical(args, "archive")) {
  out <- file.path(here, "results")
} else if (length(args) == 2L && args[1] == "rerun") {
  out <- args[2]
  if (file.exists(out)) stop("请指定尚不存在的输出目录")
  if (!requireNamespace("Rcpp", quietly = TRUE)) stop("重跑需要 Rcpp")
  # check_large_steps.R 固定写入模块内的 results，故在临时副本中运行。
  work <- tempfile("fd14-")
  stopifnot(dir.create(work),
            all(file.copy(file.path(here, c("scripts", "src", "R")), work, recursive = TRUE)))
  for (name in c("run_experiments.R", "check_large_steps.R")) {
    cmd <- shQuote(file.path(work, "scripts", name))
    if (system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", cmd)) != 0L) stop(name)
  }
  stopifnot(dir.create(out, recursive = TRUE),
            all(file.copy(list.files(file.path(work, "results"), full.names = TRUE), out)))
} else {
  stop("用法：run.R archive 或 run.R rerun 新目录")
}

load_csv <- function(name) read.csv(file.path(out, name), stringsAsFactors = FALSE)
grid <- load_csv("grid_summary.csv")
p <- load_csv("terminal_profiles.csv")
tms <- load_csv("timings.csv")
time <- load_csv("time_refinement.csv")
large <- load_csv("large_step_check.csv")
rmse <- function(e) sqrt(mean(e^2))
check <- function(x, y) stopifnot(length(x) == length(y), max(abs(x - y)) < 1e-12)
theta <- c(explicit_euler = 0, implicit_euler = 1, crank_nicolson = 0.5)
stopifnot(nrow(grid) == 12, nrow(tms) == 108, nrow(p) == sum(grid$N + 1),
          setequal(grid$method, names(theta)), !anyDuplicated(grid[c("method", "N")]),
          all(grid$N %in% c(16, 32, 64, 128)), all(grid$n == grid$N^2 / 16))
exact <- function(x) exp(-2 * x - (0.05 * pi^2 + 0.2) * 0.5) * sinpi(x)
for (i in seq_len(nrow(grid))) {
  g <- grid[i, ]
  N <- g$N
  z <- p[p$method == g$method & p$N == N, ]
  t <- tms[tms$method == g$method & tms$N == N, ]
  check(z$x, (0:N) / N)
  check(z$exact, exact(z$x))
  check(z$error, z$prediction - z$exact)
  check(z$prediction[c(1, N + 1)], c(0, 0))
  check(g$rmse, rmse(z$error[2:N]))
  stopifnot(all(z$n == g$n), all(t$n == g$n), identical(sort(t$round_id), 1:9),
            all(t$batch > 0), all(t$per_solve_ms > 0))
  check(t$per_solve_ms, t$batch_ms / t$batch)
  check(g$median_ms, median(t$per_solve_ms))
}

# 固定 N=64。对空间算子作特征分解，独立计算矩阵指数与三种时间格式的放大因子。
N <- 64
x <- (1:(N-1)) / N
I <- diag(N-1)
shift <- col(I) - row(I)
L <- 0.05 * N^2 * ((abs(shift) == 1) - 2 * I) + 0.1 * N * ((shift == 1) - (shift == -1))
eig <- eigen(L)
coef <- solve(eig$vectors, exp(-2*x)*sinpi(x))
terminal <- function(factor) drop(eig$vectors %*% (coef * factor))
semi <- terminal(exp(0.5 * eig$values))
space <- semi - exact(x)
stopifnot(nrow(time) == 9, nrow(large) == 13, all(large$boundary_max_error == 0))
for (rows in list(time, large)) {
  for (i in seq_len(nrow(rows))) {
    r <- rows[i, ]
    stopifnot(r$N == N)
    w <- theta[[r$method]]
    z <- eig$values * (0.5 / r$n)
    u <- terminal(((1 + (1-w)*z) / (1-w*z))^r$n)
    check(r$rmse, rmse(u - exact(x)))
    check(r$max_abs_error, max(abs(u - exact(x))))
    if ("time_rmse" %in% names(rows)) {
      check(r$space_rmse, rmse(space))
      check(r$time_rmse, rmse(u - semi))
      stopifnot(r$opposite_sign_nodes == sum(space * (u - semi) < 0))
    }
  }
}
cat("实验 14 联合加密（耗时单位为微秒）\n")
print(with(grid, data.frame(method, N, n, rmse, median_us = 1000 * median_ms)), row.names = FALSE)
cat("固定 64 段，显式 Euler 误差分解\n")
print(subset(time, method == "explicit_euler", c(n, rmse, space_rmse, time_rmse, opposite_sign_nodes)),
      row.names = FALSE)
cat("固定 64 段，4 个时间步\n")
print(subset(large, n == 4, c(method, n, rmse)), row.names = FALSE)
