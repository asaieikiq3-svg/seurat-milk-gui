# Build a small synthetic 10x dataset (gzipped, Cell Ranger v3 layout).
make_fake_10x <- function(dir, prefix = "", n_cells = 60, n_genes = 300, seed = 1) {
  set.seed(seed)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  genes <- c(paste0("MT-G", 1:5), paste0("GENE", seq_len(n_genes - 6)), "ADT_CD3")
  lambda <- matrix(stats::rgamma(n_genes * n_cells, shape = 0.6, rate = 0.5), n_genes)
  m <- Matrix::Matrix(stats::rpois(length(lambda), lambda), n_genes, sparse = TRUE)
  type <- c(rep("Gene Expression", n_genes - 1), "Antibody Capture")
  bc <- sprintf("CELL%03d-1", seq_len(n_cells))
  p <- function(x) file.path(dir, paste0(prefix, x))
  tmp <- tempfile(fileext = ".mtx")
  Matrix::writeMM(m, tmp)
  con <- gzfile(p("matrix.mtx.gz"), "w"); writeLines(readLines(tmp), con); close(con)
  con <- gzfile(p("features.tsv.gz"), "w")
  utils::write.table(data.frame(paste0("ENSG", seq_len(n_genes)), genes, type), con,
                     sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  close(con)
  con <- gzfile(p("barcodes.tsv.gz"), "w"); writeLines(bc, con); close(con)
  invisible(list(genes = genes, barcodes = bc, counts = m))
}

# A tiny hand-made MILK tree:
#   iteration 1: I1 = {a, b}, I2 = {c}, I3 = {d, e}
#   iteration 2: I4 = {I1, I2}, I5 = {I3}
#   iteration 3: I6 = {I4, I5} (root)
write_fake_milk <- function(dir) {
  out <- file.path(dir, "output")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  v <- data.frame(
    node_id = c(letters[1:5], paste0("I", 1:6)),
    representative_id = c(letters[1:5], "a", "c", "d", "a", "d", "a"),
    direct_group_size = c(rep(1, 5), 2, 1, 2, 2, 1, 2),
    total_group_size = c(rep(1, 5), 2, 1, 2, 3, 2, 5),
    iteration = c(rep(0, 5), 1, 1, 1, 2, 2, 3),
    threshold = c(rep(0, 5), 1, 1, 1, 2, 2, 3)
  )
  e <- data.frame(source = c("I1", "I1", "I2", "I3", "I3", "I4", "I4", "I5", "I6", "I6"),
                  target = c("a", "b", "c", "d", "e", "I1", "I2", "I3", "I4", "I5"))
  con <- gzfile(file.path(out, "vertices.csv.gz"), "w"); utils::write.csv(v, con, row.names = FALSE); close(con)
  con <- gzfile(file.path(out, "edges.csv.gz"), "w"); utils::write.csv(e, con, row.names = FALSE); close(con)
  dir
}
