# 仅使用测试坐标和预测，独立核对十二维算例。无需构造十二维网格。
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) stop("用法：run.R [预测目录 [新的结果目录]]")
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
here <- dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE)))
source(file.path(here, "../09-dimension-budget/read_npz.R"))
archive <- normalizePath(if (length(args)) args[1] else file.path(here, "gpu"), mustWork = TRUE)
if (length(args) == 2L && file.exists(args[2])) stop("输出目录已存在：", args[2])

d <- 12L
lines <- 128L
samples <- 32L
Q <- lines * samples
target <- 0.02
seeds <- c(7L, 17L, 27L)
test <- file.path(archive, "test.npz")
backgrounds <- matrix(read_array(test, "backgrounds", c(lines, d - 1L)), nrow = lines, byrow = TRUE)
random_points <- matrix(read_array(test, "random_points", c(Q, d)), nrow = Q, byrow = TRUE)
stopifnot(all(backgrounds > 0 & backgrounds < 1), all(random_points > 0 & random_points < 1))

# g(s) cos(pi s) = exp(-2s) sin(2 pi s) / 2。每个交叉项恰有两个二阶模态。
terminal <- function(x) {
  T_end <- 0.5
  peak_x <- atan(pi / 2) / pi
  peak <- exp(-2 * peak_x) * sin(pi * peak_x)
  base <- exp(-2 * rowSums(x) - (0.05 * pi^2 + 0.2) * T_end) *
    apply(sin(pi * x), 1L, prod) / peak^(d - 1L)
  cosine <- cos(pi * x)
  cross <- numeric(nrow(x))
  for (i in seq_len(d - 1L)) {
    for (j in seq.int(i + 1L, d)) cross <- cross + cosine[, i] * cosine[, j]
  }
  base * (1 + 8 * cross / choose(d, 2L) * exp(-6 * 0.05 * pi^2 * T_end / d))
}

# 每列为一条线上的 32 个值。其余 11 个坐标固定，第一列循环移至第 r 轴。
midpoints <- (seq_len(samples) - 0.5) / samples
points <- cbind(rep(midpoints, lines), backgrounds[rep(seq_len(lines), each = samples), ])
reference <- lapply(seq_len(d), function(r) {
  order <- (seq_len(d) - r) %% d + 1L
  matrix(terminal(points[, order]), nrow = samples)
})
random_reference <- terminal(random_points)

relative_rmse <- function(error, truth) sqrt(sum(error^2) / sum(truth^2))
line_rmse <- function(error, truth) sqrt(mean(colSums(error^2) / colSums(truth^2)))

# 多线性插值在任一轴向直线上必为分段线性函数。放宽不同直线之间的
# 节点约束，各自拟合最佳零端点折线，得到任意全网格解的误差下界。
g <- exp(-2 * midpoints) * sin(pi * midpoints)
# 任意一条参考曲线均在以下两列的张成空间内。最小奇异值给出
# 在该空间中同时放宽背景坐标后的下界，避免结论依赖个别测试线。
basis <- qr.Q(qr(cbind(g, g * cos(pi * midpoints))))
bound_for_grid <- function(N) {
  knots <- seq_len(N - 1L)
  design <- outer(midpoints * N, knots, function(x, j) pmax(1 - abs(x - j), 0))
  fit <- qr(design)
  stopifnot(fit$rank == length(knots))
  residual <- lapply(reference, function(truth) qr.resid(fit, truth))
  universal <- min(svd(qr.resid(fit, basis), nu = 0, nv = 0)$d)
  full <- (N + 1)^d
  interior <- (N - 1)^d
  data.frame(axis = seq_len(d), N = N,
             lower_bound = mapply(relative_rmse, residual, reference),
             line_lower_bound = mapply(line_rmse, residual, reference),
             any_line_lower_bound = universal,
             full_nodes = full, interior_nodes = interior,
             full_one_GiB = 8 * full / 2^30, full_two_GiB = 16 * full / 2^30,
             interior_one_GiB = 8 * interior / 2^30, interior_two_GiB = 16 * interior / 2^30)
}
bounds <- do.call(rbind, lapply(2:8, bound_for_grid))
stopifnot(all(bounds$lower_bound >= bounds$any_line_lower_bound - 1e-13))

score_seed <- function(seed) {
  file <- file.path(archive, sprintf("seed%d.npz", seed))
  values <- read_array(file, "prediction", (d + 1L) * Q)
  blocks <- matrix(values, nrow = Q)
  residual <- lapply(seq_len(d), function(r) matrix(blocks[, r], nrow = samples) - reference[[r]])
  random_error <- blocks[, d + 1L] - random_reference
  relative <- c(mapply(relative_rmse, residual, reference),
                relative_rmse(random_error, random_reference))
  data.frame(seed = seed, set = c(rep("axis", d), "random"), axis = c(seq_len(d), NA_integer_),
             relative_rmse = relative,
             line_normalized_rmse = c(mapply(line_rmse, residual, reference), NA_real_),
             qualified = relative <= target)
}
errors <- do.call(rbind, lapply(seeds, score_seed))
cat("每档网格取十二个轴中最小的相对误差下界。内存列以 GiB 为单位。\n")
indices <- vapply(split(seq_len(nrow(bounds)), bounds$N),
                  function(i) i[which.min(bounds$lower_bound[i])], integer(1))
print(bounds[indices, c("N", "lower_bound", "line_lower_bound", "any_line_lower_bound",
                         "full_one_GiB", "full_two_GiB",
                         "interior_one_GiB", "interior_two_GiB")], row.names = FALSE, digits = 7)
cat("每个种子须在十二个轴和均匀散点上分别达到 2%。逐线等权误差另列。\n")
print(errors, row.names = FALSE, digits = 7)
cat("三个种子全部达标：", all(errors$qualified), "\n")
if (length(args) == 2L) {
  if (!dir.create(args[2], recursive = TRUE)) stop("无法创建目录：", args[2])
  write.csv(bounds, file.path(args[2], "bounds.csv"), row.names = FALSE)
  write.csv(errors, file.path(args[2], "errors.csv"), row.names = FALSE, na = "")
}
