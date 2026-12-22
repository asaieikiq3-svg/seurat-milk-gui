# Parameter search for clustering.
#
# Every combination of (number of PCs, k neighbours, resolution) is clustered
# and scored with several metrics that do not need ground truth. Graphs are
# built once per (PCs, k) and all resolutions are clustered on the same graph,
# which keeps the search fast. Metrics are reported side by side; the combined
# score only ranks candidates, the user makes the final choice.

#' Adjusted Rand index between two labelings.
ari <- function(a, b) {
  tab <- table(a, b)
  comb2 <- function(x) sum(x * (x - 1) / 2)
  n <- sum(tab)
  s_ij <- comb2(tab)
  s_a <- comb2(rowSums(tab))
  s_b <- comb2(colSums(tab))
  expected <- s_a * s_b / (n * (n - 1) / 2)
  maxi <- (s_a + s_b) / 2
  if (maxi == expected) return(1)
  (s_ij - expected) / (maxi - expected)
}

# Mean over clusters of how specific their best marker genes are:
# for each cluster, (fraction expressing in the cluster) - (highest fraction in
# any other cluster), averaged over its top `n_top` genes.
marker_specificity <- function(detect, clusters, n_top = 5) {
  cl <- factor(clusters)
  if (nlevels(cl) < 2) return(NA_real_)
  ind <- Matrix::sparseMatrix(i = seq_along(cl), j = as.integer(cl), x = 1,
                              dims = c(length(cl), nlevels(cl)))
  pct <- as.matrix(detect %*% ind) / matrix(as.vector(table(cl)), nrow(detect), nlevels(cl), byrow = TRUE)
  per_cluster <- vapply(seq_len(ncol(pct)), function(j) {
    other <- apply(pct[, -j, drop = FALSE], 1, max)
    d <- pct[, j] - other
    mean(utils::head(sort(d, decreasing = TRUE), n_top))
  }, numeric(1))
  mean(per_cluster)
}

# Agreement between clusters and reference cell labels (ARI on assigned cells).
# Purity was tried first but rewards over-splitting; on Tabula Muris lung it
# correlated negatively with agreement to expert labels, ARI positively.
label_agreement <- function(clusters, labels) {
  ok <- !is.na(labels) & labels != "Unassigned"
  if (sum(ok) < 10) return(NA_real_)
  ari(clusters[ok], labels[ok])
}

mean_silhouette <- function(clusters, dist_obj) {
  cl <- as.integer(factor(clusters))
  if (length(unique(cl)) < 2) return(NA_real_)
  s <- cluster::silhouette(cl, dist_obj)
  mean(s[, "sil_width"])
}

pct_rank <- function(x) {
  r <- rank(x, na.last = "keep", ties.method = "average")
  n <- sum(!is.na(x))
  if (n <= 1) return(ifelse(is.na(x), NA, 1))
  (r - 1) / (n - 1)
}

#' Grid search over clustering parameters.
#'
#' @param obj Seurat object with a PCA (run the pipeline first).
#' @param dims_grid,k_grid,res_grid Values to try.
#' @param ref_labels Optional named character (per cell): predicted cell types
#'   used for the agreement metric.
#' @param weights Named numeric weights for silhouette, specificity, agreement.
#' @param n_eval_cells Cells used for silhouette (subsampled for speed).
#' @param max_cells Cells used for the whole search (subsampled above this).
#' @return data.frame with one row per parameter combination, best first.
param_search <- function(obj, dims_grid = c(10, 20, 30, 40), k_grid = c(10, 20, 30),
                         res_grid = seq(0.2, 1.6, by = 0.2), ref_labels = NULL,
                         weights = c(silhouette = 1, specificity = 1, agreement = 1),
                         n_eval_cells = 2000, max_cells = 20000, seed = 42, progress = NULL) {
  if (!"pca" %in% names(obj@reductions)) stop("PCA がありません。先に「3. 解析」を実行してください。")
  set.seed(seed)
  if (ncol(obj) > max_cells) obj <- obj[, sample(colnames(obj), max_cells)]
  pca <- SeuratObject::Embeddings(obj, analysis_reduction(obj))
  dims_grid <- sort(unique(pmin(dims_grid, ncol(pca))))
  cells <- colnames(obj)

  eval_cells <- if (length(cells) > n_eval_cells) sample(cells, n_eval_cells) else cells
  d_eval <- stats::dist(pca[eval_cells, seq_len(min(50, ncol(pca))), drop = FALSE])

  genes <- SeuratObject::VariableFeatures(obj)
  if (length(genes) == 0) genes <- rownames(obj)
  data <- get_norm_data(obj)[genes, , drop = FALSE]
  detect <- methods::as(data > 0, "CsparseMatrix") * 1

  if (!is.null(ref_labels)) ref_labels <- ref_labels[cells]
  total <- length(dims_grid) * length(k_grid)
  out <- list()
  step <- 0
  for (dims in dims_grid) for (k in k_grid) {
    step <- step + 1
    if (is.function(progress)) progress(sprintf("主成分 %d, 近傍 %d (%d/%d)", dims, k, step, total), 1 / total)
    g <- Seurat::FindNeighbors(pca[, seq_len(dims), drop = FALSE], k.param = k,
                               compute.SNN = TRUE, verbose = FALSE)$snn
    for (res in res_grid) {
      cl <- Seurat::FindClusters(g, resolution = res, random.seed = seed, verbose = FALSE)[[1]]
      names(cl) <- cells
      n_cl <- nlevels(droplevels(cl))
      out[[length(out) + 1]] <- data.frame(
        dims = dims, k = k, resolution = res, n_clusters = n_cl,
        silhouette = mean_silhouette(cl[eval_cells], d_eval),
        specificity = marker_specificity(detect, cl),
        agreement = if (is.null(ref_labels)) NA_real_ else label_agreement(cl, ref_labels),
        min_cluster = min(table(cl))
      )
    }
  }
  tab <- do.call(rbind, out)
  w <- weights[c("silhouette", "specificity", "agreement")]
  w[is.na(w)] <- 0
  if (all(is.na(tab$agreement))) w["agreement"] <- 0
  ranks <- cbind(pct_rank(tab$silhouette), pct_rank(tab$specificity), pct_rank(tab$agreement))
  ranks[is.na(ranks)] <- 0
  tab$score <- as.vector(ranks %*% w) / sum(w)
  tab <- tab[order(-tab$score), , drop = FALSE]
  rownames(tab) <- NULL
  attr(tab, "cells") <- cells
  tab
}

#' Stability of selected parameter sets: re-cluster random 80% subsets and
#' compare with the full clustering (adjusted Rand index; 1 = identical).
cluster_stability <- function(obj, candidates, n_boot = 5, frac = 0.8, seed = 42, progress = NULL) {
  pca <- SeuratObject::Embeddings(obj, analysis_reduction(obj))
  cells <- attr(candidates, "cells")
  if (is.null(cells)) cells <- colnames(obj)
  pca <- pca[cells, , drop = FALSE]
  set.seed(seed)
  boots <- lapply(seq_len(n_boot), function(i) sample(cells, round(frac * length(cells))))
  vapply(seq_len(nrow(candidates)), function(i) {
    p <- candidates[i, ]
    if (is.function(progress)) progress(sprintf("安定性 %d/%d", i, nrow(candidates)), 1 / nrow(candidates))
    full <- Seurat::FindClusters(
      Seurat::FindNeighbors(pca[, seq_len(p$dims), drop = FALSE], k.param = p$k, verbose = FALSE)$snn,
      resolution = p$resolution, random.seed = seed, verbose = FALSE)[[1]]
    names(full) <- cells
    mean(vapply(boots, function(b) {
      sub <- Seurat::FindClusters(
        Seurat::FindNeighbors(pca[b, seq_len(p$dims), drop = FALSE], k.param = p$k, verbose = FALSE)$snn,
        resolution = p$resolution, random.seed = seed, verbose = FALSE)[[1]]
      ari(full[b], sub)
    }, numeric(1)))
  }, numeric(1))
}

#' Cluster tree across resolutions (clustree-style) for fixed dims / k.
resolution_tree <- function(obj, dims, k, res_grid, seed = 42, min_prop = 0.1) {
  pca <- SeuratObject::Embeddings(obj, analysis_reduction(obj))[, seq_len(dims), drop = FALSE]
  g <- Seurat::FindNeighbors(pca, k.param = k, verbose = FALSE)$snn
  cl <- Seurat::FindClusters(g, resolution = res_grid, random.seed = seed, verbose = FALSE)
  res_grid <- sort(res_grid)
  nodes <- list()
  xpos <- list()
  for (i in seq_along(res_grid)) {
    lab <- as.character(cl[[i]])
    sizes <- table(lab)
    ids <- names(sizes)
    if (i == 1) {
      x <- stats::setNames(seq_along(ids), ids)
    } else {
      prev <- as.character(cl[[i - 1]])
      tab <- table(lab, prev)
      prop <- tab / rowSums(tab)
      px <- xpos[[i - 1]]
      x <- vapply(ids, function(id) sum(prop[id, ] * px[colnames(prop)]), numeric(1))
      x <- stats::setNames(rank(x, ties.method = "first"), ids)
    }
    x <- (x - 0.5) / length(x)  # spread every level over the same width
    xpos[[i]] <- x
    nodes[[i]] <- data.frame(id = ids, x = x[ids], y = res_grid[i], size = as.integer(sizes[ids]))
  }
  edges <- list()
  for (i in seq_along(res_grid)[-1]) {
    lab <- as.character(cl[[i]]); prev <- as.character(cl[[i - 1]])
    tab <- table(lab, prev); prop <- tab / rowSums(tab)
    for (id in rownames(prop)) for (pid in colnames(prop)) {
      if (prop[id, pid] >= min_prop) {
        edges[[length(edges) + 1]] <- data.frame(x = xpos[[i - 1]][[pid]], y = res_grid[i - 1],
                                                 xend = xpos[[i]][[id]], yend = res_grid[i], prop = prop[id, pid])
      }
    }
  }
  n <- do.call(rbind, nodes)
  e <- if (length(edges)) do.call(rbind, edges) else data.frame(x = 0, y = 0, xend = 0, yend = 0, prop = 0)[0, ]
  ggplot2::ggplot() +
    ggplot2::geom_segment(data = e, ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend,
                                                 alpha = .data$prop), color = "grey40") +
    ggplot2::geom_point(data = n, ggplot2::aes(x = .data$x, y = .data$y, size = .data$size), color = "#4C72B0") +
    ggplot2::scale_y_reverse(breaks = res_grid) +
    ggplot2::scale_alpha_continuous(range = c(0.15, 1), name = "Fraction from parent") +
    ggplot2::scale_size_continuous(range = c(1, 8), name = "Cells") +
    ggplot2::labs(x = NULL, y = "Resolution", title = sprintf("Clusters across resolutions (PCs %d, k %d)", dims, k)) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), panel.grid.major.x = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank())
}
