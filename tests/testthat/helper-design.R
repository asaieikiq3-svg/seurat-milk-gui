make_design_obj <- function(n_per = 3, effect = 8, seed = 1) {
  set.seed(seed)
  genes <- paste0("G", 1:400)
  samples <- c(paste0("WT", 1:n_per), paste0("KO", 1:n_per))
  cells <- list(); meta <- list()
  base <- stats::rgamma(400, 2, 0.5)
  for (s in samples) for (ct in c("A", "B")) {
    n <- 40
    mu <- base * stats::rlnorm(400, 0, 0.15)            # sample-level noise
    if (startsWith(s, "KO") && ct == "A") mu[1:20] <- mu[1:20] * effect
    m <- matrix(stats::rpois(400 * n, mu), 400, dimnames = list(genes, paste(s, ct, 1:n, sep = "_")))
    cells[[length(cells) + 1]] <- m
    meta[[length(meta) + 1]] <- data.frame(sample = rep(s, n), condition = sub("[0-9]+$", "", s), cell_type = ct)
  }
  m <- do.call(cbind, cells); md <- do.call(rbind, meta); rownames(md) <- colnames(m)
  o <- Seurat::CreateSeuratObject(methods::as(m, "CsparseMatrix"), meta.data = md)
  Seurat::NormalizeData(o, verbose = FALSE)
}

