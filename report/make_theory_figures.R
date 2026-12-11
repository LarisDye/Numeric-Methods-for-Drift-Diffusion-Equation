# 从任意工作目录运行 Rscript --vanilla /path/to/report/make_theory_figures.R。
# 仅用基础 R。其他系统可通过 THEORY_FIGURE_FONT 指定支持中文的字体。
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
out <- file.path(dirname(normalizePath(script)), "figures")
font <- Sys.getenv("THEORY_FIGURE_FONT", if (Sys.info()[["sysname"]] == "Darwin") "Hiragino Sans GB" else "sans")
ink <- "#243846"
teal <- "#006D72"
orange <- "#A44E19"
grid <- "#D7E1E2"
gray <- "#62747B"
dpi <- 240

start_plot <- function(name, width, height) {
  png(file.path(out, name), width = width, height = height, units = "in", res = dpi,
      pointsize = 12, bg = "white")
  par(mar = rep(0, 4), family = font, col = ink, xaxs = "i", yaxs = "i")
}

draw_spacetime_grid <- function() {
  N <- 6
  n <- 4
  i <- 3
  k <- 2
  plot.new()
  plot.window(xlim = c(-1.70, 7.35), ylim = c(-1.24, 4.98))

  # 以整格为绘图单位，轴上的坐标仍为 x_i = ih、t_k = kτ。
  rect(i, k, i + 1, k + 1, col = "#DDEFEA", border = NA)
  segments(0:N, 0, 0:N, n, col = grid)
  segments(0, 0:n, N, 0:n, col = grid)
  nodes <- expand.grid(x = 0:N, t = 0:n)
  points(nodes$x, nodes$t, pch = 16, cex = 0.47, col = gray)
  rect(i, k, i + 1, k + 1, border = teal, lwd = 1.6)
  points(i, k, pch = 21, col = teal, bg = teal, cex = 1.02)
  text(i - 0.12, k + 0.19, expression(U[i]^k), adj = 1, col = teal)

  arrows(0, 0, N + 0.67, 0, col = ink, length = 0.10, lwd = 1.45)
  arrows(0, 0, 0, n + 0.56, col = ink, length = 0.10, lwd = 1.45)
  text(0, n + 0.78, expression("时间轴"~italic(t)))
  text(N + 0.72, -0.27, expression("空间轴"~italic(x)))
  text(c(0, i, i + 1, N), -0.25,
       expression(x[0] == 0, x[i], x[i+1], x[N] == 1), cex = 0.89)
  text(-0.14, c(0, k, k + 1, n),
       expression(t[0] == 0, t[k], t[k+1], t[n] == T), adj = 1, cex = 0.89)

  # 单格的宽、高与浅色单元对齐。外侧的尺寸线分别跨越整个区间。
  arrows(i, n + 0.22, i + 1, n + 0.22, code = 3, angle = 24,
         length = 0.08, col = teal, lwd = 1.5)
  text(i + 0.5, n + 0.49, expression(h == 1/N), col = teal)
  arrows(N + 0.22, k, N + 0.22, k + 1, code = 3, angle = 24,
         length = 0.08, col = teal, lwd = 1.5)
  text(N + 0.36, k + 0.5, expression(tau == T/n), adj = 0, col = teal)

  segments(0, -0.67, N, -0.67, col = gray)
  segments(c(0, N), -0.60, c(0, N), -0.74, col = gray)
  text(N / 2, -0.97, expression(N~"个空间小区间"), cex = 0.94)
  segments(-1.08, 0, -1.08, n, col = gray)
  segments(-1.15, c(0, n), -1.01, c(0, n), col = gray)
  text(-1.39, n / 2, expression(n~"个时间步"), srt = 90, cex = 0.94)
}

draw_stencil <- function(backward) {
  plot.new()
  plot.window(xlim = c(-1.64, 1.33), ylim = c(-0.57, 1.75))
  title <- if (backward) "（b）单条路径回溯一步" else "（a）三点差分推进一层"
  subtitle <- if (backward) "从同一节点按概率选择一个去向" else "三个旧值同时参与加权"
  edge <- if (backward) orange else teal
  text(-1.50, 1.55, title, adj = c(0, 0.5), cex = 1.06, font = 2)
  text(-1.43, 1.28, subtitle, adj = c(0, 0.5), cex = 0.81, col = gray)

  for (time in 0:1) segments(-1.16, time, 1.16, time, col = grid)
  segments(-1:1, 0, -1:1, 1, col = grid, lty = "dotted")
  text(-1.26, 1, expression(t[k+1]), adj = 1, cex = 0.96)
  text(-1.26, 0, expression(t[k]), adj = 1, cex = 0.96)
  points(c(-1, 1), c(1, 1), pch = 16, cex = 0.49, col = grid)

  for (offset in -1:1) {
    bottom <- c(offset, 0)
    top <- c(0, 1)
    from <- if (backward) top else bottom
    to <- if (backward) bottom else top
    step <- to - from
    start <- from + 0.055 * step
    end <- to - 0.068 * step
    arrows(start[1], start[2], end[1], end[2], length = 0.095, angle = 22,
           lwd = 2.0, col = edge)
  }
  points(-1:1, rep(0, 3), pch = 21, bg = "white", col = edge, lwd = 1.8, cex = 1.21)
  points(0, 1, pch = 21, bg = ink, col = ink, cex = 1.24)
  text(c(-0.73, 0.20, 0.73), 0.54, expression(p["-"], p[0], p["+"]),
       col = edge, cex = 1.03)
  if (backward) {
    text(0.13, 1.04, expression(x[i]), adj = 0, cex = 1.05)
    text(-1:1, -0.17, expression(x[i-1], x[i], x[i+1]), cex = 1.04)
    text(-1:1, -0.39, c("左移", "停留", "右移"), cex = 0.82, col = gray)
  } else {
    text(0.13, 1.02, expression(U[i]^{k+1}), adj = 0, cex = 1.05)
    text(-1:1, -0.17, expression(U[i-1]^k, U[i]^k, U[i+1]^k), cex = 1.04)
    text(-1:1, -0.39, expression(x[i-1], x[i], x[i+1]), col = gray, cex = 0.89)
  }
}

draw_extension <- function() {
  plot.new()
  plot.window(xlim = c(-1.16, 2.16), ylim = c(-2.24, 1.61))
  rect(0, -1.12, 1, 1.11, border = NA, col = "#EDF6F4")
  for (edge in 0:1) segments(edge, -1.12, edge, 1.11, col = gray, lty = 3)
  segments(-1.05, 0, 2.05, 0, col = gray, lwd = 1.05)
  x <- seq(0, 1, length.out = 250)
  g <- sin(pi * x)
  # 保留关于两端反射的写法，使几何关系与文中的奇延拓公式一致。
  lines(x, g, col = teal, lwd = 2.8)
  lines(-x, -g, col = orange, lwd = 2.2, lty = 2)
  lines(2 - x, -g, col = orange, lwd = 2.2, lty = 2)
  text(c(-0.50, 0.50, 1.50), 1.39, c("左端奇反射", "原区间", "右端奇反射"),
       cex = 0.98, col = c(orange, teal, orange))
  text(c(-0.50, 0.50, 1.50), c(-1.21, 0.55, -1.21),
       expression(-g(-x), g(x), -g(2-x)), cex = 1.02,
       col = c(orange, teal, orange))
  # 每个边界上相距 s 的一对等权点用同一形状，点之间的虚线通过边界。
  s <- 0.24
  height <- sin(pi * s)
  for (boundary in 0:1) {
    pair_x <- boundary + c(-s, s)
    pair_y <- if (boundary == 0) c(-height, height) else c(height, -height)
    segments(pair_x[1], pair_y[1], pair_x[2], pair_y[2], lty = 3, col = gray)
    points(pair_x, pair_y, pch = c(21, 23)[boundary + 1], bg = "white",
           col = ink, cex = 1.20, lwd = 1.7)
  }
  points(0:1, c(0, 0), pch = 16, col = ink, cex = 0.82)
  text(-1:2, -0.16, expression(-1, 0, 1, 2), cex = 0.93)
  text(2.08, 0.04, expression(x), adj = 0, cex = 0.98)

  arrows(-0.50, -1.51, 1.50, -1.51, code = 3, angle = 23, length = 0.08,
         lwd = 1.05, col = gray)
  text(0.50, -1.74, expression(tilde(g)(x+2) == tilde(g)(x)), cex = 0.94)
  text(0.50, -2.05, "同形状的空心点到相应边界等距，热核权重相同，函数值相反。",
       cex = 0.81, col = gray)
}

start_plot("spacetime-grid.png", 7.55, 4.06)
draw_spacetime_grid()
invisible(dev.off())

start_plot("stencil-and-backward-walk.png", 8.15, 2.92)
par(mfrow = c(1, 2))
draw_stencil(FALSE)
draw_stencil(TRUE)
invisible(dev.off())

start_plot("odd-extension-boundary.png", 7.70, 3.32)
draw_extension()
invisible(dev.off())
