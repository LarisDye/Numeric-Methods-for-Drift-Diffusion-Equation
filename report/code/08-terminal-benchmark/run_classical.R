# 在 report/ 下运行 Rscript --vanilla code/08-terminal-benchmark/run_classical.R archive
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
script <- normalizePath(script)
here <- dirname(script)
code <- dirname(here)
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "archive"
queries <- (1:7) / 8
limits <- c(1e-2, 1e-4, 1e-6, 1e-8)
seeds <- c(7L, 17L, 27L)
Sys.setenv(OPENBLAS_NUM_THREADS = 1, OMP_NUM_THREADS = 1,
           MKL_NUM_THREADS = 1, VECLIB_MAXIMUM_THREADS = 1)
source(file.path(code, "shared/R/problem.R"))

candidate <- function(method, N, n = NA_integer_, M = NA_integer_, c = NA_real_) {
  data.frame(method, N, n, M, c, stringsAsFactors = FALSE)
}
# 保留首轮 21 档的编号，方便复核旧数据和比较同一配置的两次计时。
original_configs <- rbind(
  candidate("explicit_euler", c(8,16,32,64), c(4,16,64,256)),
  candidate("implicit_euler", c(8,16,32,64), c(8,16,64,256)),
  candidate("crank_nicolson", c(8,16,32,64), c(4,8,16,32)),
  candidate("gaussian", c(8,8,8,16,32), c = c(2,3,4,4,4)),
  candidate("random_walk", c(8,8,8,16), c(8,8,8,32),
            M = c(256,1024,4096,16384))
)
grids <- c(8, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512)
kernel_grid <- expand.grid(N = c(8, 16, 32), c = c(2, 3, 4, 5, 6, 8))
configs <- unique(rbind(
  original_configs,
  candidate("explicit_euler", grids, ceiling(grids^2 / 20)),
  candidate("explicit_euler", grids, grids^2 / 16),
  candidate("implicit_euler", grids, grids^2 / 32),
  candidate("implicit_euler", grids, grids^2 / 16),
  candidate("implicit_euler", grids, grids^2 / 4),
  candidate("crank_nicolson", grids, grids / 8),
  candidate("crank_nicolson", grids, grids / 4),
  candidate("crank_nicolson", grids, grids / 2),
  candidate("gaussian", kernel_grid$N, c = kernel_grid$c),
  candidate("random_walk", 8, 4, M = c(256, 1024, 4096, 16384)),
  candidate("random_walk", 8, 8, M = 16384),
  candidate("random_walk", 16, 16, M = c(1024, 4096, 16384))
))
rownames(configs) <- NULL
configs$id <- seq_len(nrow(configs))

# 在启动独立进程前检查步长、查询节点和每次求解的规模。
explicit <- subset(configs, method %in% c("explicit_euler", "random_walk"))
walk <- subset(configs, method == "random_walk")
fd <- subset(configs, !is.na(n) & is.na(M))
stopifnot(all(configs$N %% 8 == 0), all(explicit$N >= 2),
          all(.05 * .5 * explicit$N^2 / explicit$n <= .5 + 1e-14),
          all((fd$N - 1) * fd$n <= 33554432),
          all(length(queries) * walk$n * walk$M <= 3670016))

kernel_path <- function(method) {
  if (method == "random_walk") return(file.path(code,"shared/src/random_walk.cpp"))
  if (method == "gaussian") return(file.path(code,"shared/src/gaussian_convolution.cpp"))
  file.path(code, "baselines/finite-difference/solver.cpp")
}

# 每次调用都从初值函数生成该配置需要的输入，并返回相同七点的解。
solve_queries <- function(cfg, seed) {
  N <- cfg$N
  nodes <- as.integer(N * queries)
  x <- seq(0, 1, length.out = N + 1L)
  f <- initial(x)
  f[c(1,N + 1L)] <- 0
  if (cfg$method == "gaussian") {
    K <- ceiling(cfg$c * sqrt(2 * .05 * .5) * N)
    v <- prepare_gaussian_cpp(f, .2, .05, .5, K)
    return(as.numeric(gaussian_block_arma(v$padded, v$weights, v$scale, nodes)))
  }
  if (cfg$method == "random_walk") {
    set.seed(seed, kind = "L'Ecuyer-CMRG")
    dt <- .5 / cfg$n
    r <- .05 * dt * N^2
    b <- .2 * dt * N / 2
    probs <- c(r-b, 1-2*r, r+b)
    return(vapply(nodes, function(j) {
      walk_block_cpp(f, j, cfg$n, probs, cfg$M)[["sum_y"]] / cfg$M
    }, numeric(1)))
  }
  fd_solve_cpp(cfg$method, f, .2, .05, .5, cfg$n)[nodes + 1L]
}

run_worker <- function(cfg, cache, output) {
  # 预编译缓存由父进程建立。当前进程只加载本方法的已编译库。
  Rcpp::sourceCpp(file.path(here,"process_metrics.cpp"), cacheDir = cache)
  Rcpp::sourceCpp(kernel_path(cfg$method), cacheDir = cache)
  these_seeds <- if (cfg$method == "random_walk") seeds else NA_integer_
  prediction <- lapply(these_seeds, function(s) solve_queries(cfg, s))
  peak <- peak_rss_mib()
  truth <- exact(queries, .5)
  predictions <- do.call(rbind, lapply(seq_along(prediction), function(j) {
    data.frame(id=cfg$id, seed=these_seeds[j], x=queries, value=prediction[[j]])
  }))
  errors <- vapply(prediction, function(z) sqrt(mean((z - truth)^2)), numeric(1))

  time_batch <- function(batch, seed) {
    start <- clock_seconds()
    for (i in seq_len(batch)) solve_queries(cfg, seed)
    clock_seconds() - start
  }
  batch <- 1L
  while (time_batch(batch, these_seeds[1]) < .012 && batch < 1024L) batch <- 2L * batch
  elapsed <- vapply(seq_len(7L), function(j) {
    time_batch(batch, these_seeds[(j-1L) %% length(these_seeds) + 1L]) * 1000 / batch
  }, numeric(1))
  saveRDS(list(predictions=predictions,
               timings=data.frame(id=cfg$id, round=seq_along(elapsed), batch=batch, ms=elapsed),
               result=data.frame(cfg, rmse_median=median(errors), rmse_max=max(errors),
                                 ms=median(elapsed), rss_mib=peak)), output)
}

evaluate <- function(results, predictions, timings) {
  if (nrow(results) == nrow(original_configs))
    configs <- configs[seq_len(nrow(original_configs)), ]
  required <- c(names(configs),"rmse_median","rmse_max","ms","rss_mib")
  stopifnot(all(required %in% names(results)), nrow(results) == nrow(configs),
            isTRUE(all.equal(results[names(configs)],configs,check.attributes=FALSE)),
            all(predictions$id %in% configs$id), all(timings$id %in% configs$id),
            all(is.finite(results$ms) & results$ms>0),
            all(is.finite(results$rss_mib) & results$rss_mib>0))
  for (j in results$id) {
    blocks <- subset(predictions, id==j)
    rounds <- subset(timings, id==j)
    expected_seeds <- if (configs$method[j]=="random_walk") seeds else NA_integer_
    stopifnot(identical(unique(blocks$seed),expected_seeds),
              identical(rounds$round, 1:7), all(rounds$batch>=1))
    errors <- vapply(expected_seeds, function(s) {
      z <- blocks[if (is.na(s)) is.na(blocks$seed) else blocks$seed==s,]
      stopifnot(identical(as.numeric(z$x),queries),all(is.finite(z$value)))
      sqrt(mean((z$value-exact(z$x,.5))^2))
    }, numeric(1))
    stopifnot(abs(median(errors)-results$rmse_median[j])<1e-13,
              abs(max(errors)-results$rmse_max[j])<1e-13,
              abs(median(rounds$ms)-results$ms[j])<1e-9)
  }
  # 保留每种方法的达标参数和七轮范围，以便核对耗时差异是否超过计时波动。
  results$min_ms <- as.numeric(tapply(timings$ms, timings$id, min))
  results$max_ms <- as.numeric(tapply(timings$ms, timings$id, max))
  fields <- c("id", "N", "n", "M", "c", "rmse_max", "ms", "min_ms", "max_ms", "rss_mib")
  do.call(rbind, lapply(limits, function(target) {
    do.call(rbind, lapply(unique(configs$method), function(m) {
      matches <- results[results$method == m & results$rmse_max <= target, ]
      best <- if (nrow(matches)) which.min(matches$ms) else NA_integer_
      data.frame(target, method = m, matches[best, fields], row.names = NULL)
    }))
  }))
}

if (mode=="worker") {
  run_worker(configs[as.integer(args[2]),], args[3], args[4])
} else if (mode=="archive") {
  directory <- if (length(args)>1L) args[2] else file.path(here,"archive")
  load_table <- function(name) read.csv(file.path(directory,paste0("classical-",name,".csv")))
  print(evaluate(load_table("results"), load_table("predictions"), load_table("timings")),row.names=FALSE)
} else if (mode=="rerun" && length(args)==2L) {
  directory <- args[2]
  if (dir.exists(directory) || file.exists(directory)) stop("Choose a new output directory")
  if (!requireNamespace("Rcpp",quietly=TRUE) || !requireNamespace("RcppArmadillo",quietly=TRUE))
    stop("Install Rcpp and RcppArmadillo before rerunning")
  work <- tempfile("s6-classical-")
  cache <- file.path(work,"compile")
  dir.create(cache, recursive=TRUE)
  for (file in unique(c(file.path(here,"process_metrics.cpp"),
                        vapply(configs$method,kernel_path,character(1)))))
    Rcpp::sourceCpp(file, cacheDir=cache)
  samples <- vector("list",nrow(configs))
  for (j in configs$id) {
    path <- file.path(work,paste0("worker-",j,".rds"))
    status <- system2(file.path(R.home("bin"),"Rscript"),
                      c("--vanilla",shQuote(script),"worker",j,shQuote(cache),shQuote(path)))
    if (status!=0L) stop("Measurement process failed for ",j)
    samples[[j]] <- readRDS(path)
    message("Measured ",j,"/",nrow(configs)," ",configs$method[j])
  }
  bind <- function(name) do.call(rbind,lapply(samples,"[[",name))
  results <- bind("result"); predictions <- bind("predictions"); timings <- bind("timings")
  best <- evaluate(results,predictions,timings)
  if (!dir.create(directory,recursive=TRUE)) stop("Cannot create output directory")
  write.csv(results,file.path(directory,"classical-results.csv"),row.names=FALSE)
  write.csv(predictions,file.path(directory,"classical-predictions.csv"),row.names=FALSE)
  write.csv(timings,file.path(directory,"classical-timings.csv"),row.names=FALSE)
  writeLines(c(R.version.string,R.version$platform,Sys.info()[["release"]],
               paste("Rcpp",packageVersion("Rcpp")),paste("RcppArmadillo",packageVersion("RcppArmadillo"))),
             file.path(directory,"classical-environment.txt"))
  print(best,row.names=FALSE)
} else stop("Use archive [directory] or rerun <new-directory>")
