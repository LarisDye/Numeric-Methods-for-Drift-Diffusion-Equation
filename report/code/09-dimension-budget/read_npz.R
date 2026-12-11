# 原始 NPZ 是 ZIP 文件，内部的 NPY 1.0 数组为小端、按行排列的 float64。
# 每次只读取一个已知大小的数组，直接从 ZIP 中解压到 R 向量。
read_array <- function(bundle, name, shape) {
  con <- unz(bundle, paste0(name, ".npy"), open = "rb")
  on.exit(close(con))
  magic <- readBin(con, "raw", 8L)
  stopifnot(identical(magic, c(as.raw(0x93), charToRaw("NUMPY"), as.raw(c(1, 0)))))
  size <- readBin(con, "integer", 1L, size = 2L, signed = FALSE, endian = "little")
  header <- rawToChar(readBin(con, "raw", size))
  dimensions <- paste(shape, collapse = ", ")
  if (length(shape) == 1L) dimensions <- paste0(dimensions, ",")
  stopifnot(grepl("'<f8'", header, fixed = TRUE),
            grepl("'fortran_order': False", header, fixed = TRUE),
            grepl(paste0("'shape': (", dimensions, ")"), header, fixed = TRUE))
  values <- readBin(con, "double", prod(shape) + 1L, size = 8L, endian = "little")
  stopifnot(length(values) == prod(shape), all(is.finite(values)))
  values
}
