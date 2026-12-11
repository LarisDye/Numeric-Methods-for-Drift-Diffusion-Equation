# 在同一批测试点上重算相对 RMSE，然后从达到阈值的档位中选首批耗时最短者。
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) stop("用法：run.R [GPU 正式记录目录 [新的输出目录]]")
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
here <- dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE)))
archive <- if (length(args)) args[1] else file.path(here, "autodl/formal")
archive <- normalizePath(archive, mustWork = TRUE)
if (length(args) == 2L && file.exists(args[2])) stop("输出目录已存在：", args[2])

# 先用网格尺寸估算六维资源。此处只计算标量，避免为预算外配置分配网格。
N <- c(8, 16, 32, 64)
budget <- data.frame(N, steps = N^2 / 16, two_grid_GiB = 16 * (N + 1)^6 / 2^30,
                     interior_updates = (N^2 / 16) * (N - 1)^6,
                     measured = N %in% c(8, 16))
cat("六维显式 Euler 的两层网格下界及内部节点更新数\n")
print(budget, row.names = FALSE)

source(file.path(here, "read_npz.R"))

Q <- 4096L
dims <- c(1L, 2L, 4L, 6L)
seeds <- c(7L, 17L, 27L)
grids <- list(c(8, 16, 32, 64), c(8, 16, 32), c(8, 16, 32), c(8, 16))
rows <- read.csv(file.path(archive, "summary.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(rows) == 36L, all(rows$d %in% dims),
          all(rows$method %in% c("fd", "pinn")),
          all(rows$total_seconds >= rows$query_seconds & rows$query_seconds > 0),
          all(is.finite(rows$peak_bytes) & rows$peak_bytes > 0))

for (i in seq_along(dims)) {
  d <- dims[i]
  batch <- rows[rows$d == d, ]
  fd <- batch[batch$method == "fd", ]
  stopifnot(identical(sort(fd$N), as.integer(grids[[i]])), all(fd$stage == "solve"),
            all(fd$n_steps == fd$N^2 / 16), all(fd$repeats == 5))
  nn <- batch[batch$method == "pinn", ]
  for (stage in c("adam", "lbfgs")) stopifnot(identical(sort(nn$seed[nn$stage == stage]), seeds))

  test <- file.path(archive, sprintf("test_d%d.npz", d))
  points <- matrix(read_array(test, "points", c(Q, d)), ncol = d, byrow = TRUE)
  truth <- read_array(test, "reference", Q)
  peak_x <- atan(pi / 2) / pi
  peak <- exp(-2 * peak_x) * sin(pi * peak_x)
  exact <- apply(exp(-2 * points) * sin(pi * points), 1, prod) *
    exp(-0.5 * (0.05 * pi^2 + 0.2)) / peak^(d - 1L)
  stopifnot(all(points >= 0 & points <= 1), max(abs(truth - exact)) < 1e-13)
  for (j in which(rows$d == d)) {
    r <- rows[j, ]
    id <- if (r$method == "fd") r$N else r$seed
    bundle <- file.path(archive, "runs", sprintf("%s_d%d_%d.npz", r$method, d, id))
    values <- read_array(bundle, r$stage, Q)
    rmse <- sqrt(mean((values - truth)^2))
    relative <- rmse / sqrt(mean(truth^2))
    stopifnot(abs(r$rmse - rmse) < 1e-13, abs(r$relative_rmse - relative) < 1e-12)
    rows$relative_rmse[j] <- relative
  }
}

rows$config <- ifelse(rows$method == "fd", paste0("N=", rows$N), rows$stage)
groups <- split(rows, list(rows$d, rows$method, rows$config), drop = TRUE)
candidates <- do.call(rbind, lapply(groups, function(g) {
  data.frame(d = g$d[1], method = g$method[1], config = g$config[1], runs = nrow(g),
             median_relative_rmse = median(g$relative_rmse),
             max_relative_rmse = max(g$relative_rmse),
             first_batch_seconds = median(g$total_seconds),
             query_seconds = median(g$query_seconds), peak_MiB = median(g$peak_bytes) / 2^20)
}))
candidates <- candidates[order(candidates$d, candidates$method, candidates$first_batch_seconds), ]

targets <- data.frame(d = c(dims, 6L), target = c(rep(0.01, length(dims)), 0.02))
winners <- list()
for (i in seq_len(nrow(targets))) {
  for (method in c("fd", "pinn")) {
    group <- candidates[candidates$d == targets$d[i] & candidates$method == method, ]
    passing <- group[group$max_relative_rmse <= targets$target[i], ]
    # candidates 已按首批耗时升序排列。无达标配置时，保留 NA。
    best <- passing[1L, ]
    best$d <- targets$d[i]
    best$method <- method
    best$target <- targets$target[i]
    best$qualified <- nrow(passing) > 0
    winners[[length(winners) + 1L]] <- best
  }
}
selected <- do.call(rbind, winners)[, c("d", "target", "method", "qualified", "config",
  "median_relative_rmse", "max_relative_rmse", "first_batch_seconds", "query_seconds", "peak_MiB")]
cat("\n满足目标的已测配置中，首批查询总时间最短者\n")
print(selected, row.names = FALSE, digits = 5)
if (length(args) == 2L) {
  out <- args[2]
  if (!dir.create(out, recursive = TRUE)) stop("无法创建目录：", out)
  write.csv(candidates, file.path(out, "candidates.csv"), row.names = FALSE)
  write.csv(selected, file.path(out, "selected.csv"), row.names = FALSE, na = "")
}
