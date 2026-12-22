# Plots built from a marker table (FindAllMarkers / FindMarkers output).

#' Top `n` marker genes per group (order: group, then fold change).
top_markers <- function(markers, n = 5) {
  fc <- intersect(c("avg_log2FC", "avg_logFC"), colnames(markers))[1]
  m <- markers[order(markers$cluster, -markers[[fc]]), , drop = FALSE]
  m <- do.call(rbind, lapply(split(m, m$cluster), utils::head, n = n))
  unique(m$gene)
}

# Mean log-normalised expression of `genes` per group (genes x groups).
group_means <- function(obj, genes, group_by) {
  g <- droplevels(factor(obj[[group_by, drop = TRUE]]))
  data <- get_norm_data(obj)[genes, , drop = FALSE]
  ind <- Matrix::sparseMatrix(i = seq_along(g), j = as.integer(g), x = 1, dims = c(length(g), nlevels(g)))
  m <- as.matrix(data %*% ind) / matrix(as.vector(table(g)), nrow(data), nlevels(g), byrow = TRUE)
  dimnames(m) <- list(genes, levels(g))
  m
}

#' Heatmap of group-averaged expression, scaled per gene (z-score).
#' Readable for any number of cells, unlike a per-cell heatmap.
avg_heatmap <- function(obj, genes, group_by, cluster_rows = FALSE, base_size = 11) {
  m <- group_means(obj, genes, group_by)
  z <- t(scale(t(m)))
  z[is.na(z)] <- 0
  z <- pmax(pmin(z, 2.5), -2.5)
  rows <- if (cluster_rows && nrow(z) > 2) rownames(z)[stats::hclust(stats::dist(z))$order] else rownames(z)
  df <- data.frame(gene = factor(rep(rownames(z), ncol(z)), levels = rev(rows)),
                   group = factor(rep(colnames(z), each = nrow(z)), levels = colnames(z)),
                   z = as.vector(z))
  ggplot2::ggplot(df, ggplot2::aes(x = .data$group, y = .data$gene, fill = .data$z)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient2(low = "#2C7FB8", mid = "white", high = "#D7301F", name = "z-score") +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_text(face = "italic"),
                   axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

#' Per-cell heatmap (Seurat::DoHeatmap); cells are subsampled per group.
cell_heatmap <- function(obj, genes, group_by, max_cells_per_group = 100, seed = 1) {
  set.seed(seed)
  g <- as.character(obj[[group_by, drop = TRUE]])
  cells <- unlist(lapply(split(colnames(obj), g), function(x) if (length(x) > max_cells_per_group) sample(x, max_cells_per_group) else x))
  sub <- obj[, cells]
  sub <- Seurat::ScaleData(sub, features = genes, verbose = FALSE)
  Seurat::DoHeatmap(sub, features = genes, group.by = group_by, raster = TRUE, size = 3) +
    ggplot2::theme(axis.text.y = ggplot2::element_text(face = "italic", size = 8))
}

#' Stacked violin plot: one row per gene, groups on the x axis.
stacked_violin <- function(obj, genes, group_by, base_size = 10) {
  df <- Seurat::FetchData(obj, vars = c(genes, group_by))
  long <- data.frame(group = factor(rep(df[[group_by]], length(genes))),
                     gene = factor(rep(genes, each = nrow(df)), levels = genes),
                     value = unlist(df[genes], use.names = FALSE))
  ggplot2::ggplot(long, ggplot2::aes(x = .data$group, y = .data$value, fill = .data$group)) +
    ggplot2::geom_violin(scale = "width", linewidth = 0.2, adjust = 1.2) +
    ggplot2::facet_grid(gene ~ ., scales = "free_y", switch = "y") +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(legend.position = "none", panel.grid = ggplot2::element_blank(),
                   strip.text.y.left = ggplot2::element_text(angle = 0, face = "italic", hjust = 1),
                   strip.placement = "outside", axis.text.y = ggplot2::element_blank(),
                   panel.spacing = ggplot2::unit(0.05, "lines"),
                   axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

#' Volcano plot for one group versus the rest (or two groups).
volcano_plot <- function(res, label_n = 15, fc_cut = 0.5, p_cut = 0.05, title = NULL) {
  fc <- intersect(c("avg_log2FC", "avg_logFC"), colnames(res))[1]
  res$gene <- if ("gene" %in% names(res)) res$gene else rownames(res)
  p <- pmax(res$p_val_adj, .Machine$double.xmin)
  res$nlp <- -log10(p)
  res$dir <- ifelse(res$p_val_adj < p_cut & res[[fc]] > fc_cut, "up",
                    ifelse(res$p_val_adj < p_cut & res[[fc]] < -fc_cut, "down", "ns"))
  sig <- res[res$dir != "ns", , drop = FALSE]
  lab <- utils::head(sig[order(-abs(sig[[fc]]) * sig$nlp), , drop = FALSE], label_n)
  pl <- ggplot2::ggplot(res, ggplot2::aes(x = .data[[fc]], y = .data$nlp, color = .data$dir)) +
    ggplot2::geom_point(size = 0.8, alpha = 0.7) +
    ggplot2::scale_color_manual(values = c(up = "#D7301F", down = "#2C7FB8", ns = "grey75"), guide = "none") +
    ggplot2::geom_vline(xintercept = c(-fc_cut, fc_cut), linetype = "dashed", color = "grey50") +
    ggplot2::geom_hline(yintercept = -log10(p_cut), linetype = "dashed", color = "grey50") +
    ggplot2::labs(x = "log2 fold change", y = "-log10 adjusted p", title = title) +
    ggplot2::theme_bw(base_size = 11)
  if (nrow(lab)) {
    pl <- pl + ggrepel::geom_text_repel(data = lab, ggplot2::aes(label = .data$gene), size = 3,
                                        fontface = "italic", max.overlaps = 50, show.legend = FALSE)
  }
  pl
}

#' Fraction of cells of each group (cell type / cluster) per sample or condition.
composition_plot <- function(obj, group_by, split_by, position = c("fill", "stack")) {
  position <- match.arg(position)
  df <- as.data.frame(table(split = obj[[split_by, drop = TRUE]], group = obj[[group_by, drop = TRUE]]))
  ggplot2::ggplot(df, ggplot2::aes(x = .data$split, y = .data$Freq, fill = .data$group)) +
    ggplot2::geom_col(position = position, width = 0.8) +
    ggplot2::labs(x = NULL, y = if (position == "fill") "Fraction of cells" else "Cells", fill = NULL) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), panel.grid.major.x = ggplot2::element_blank())
}

#' Cross-tab of cluster label vs per-cell label: finds minority cell types
#' hidden inside clusters (e.g. a few FDC inside a reticular cell cluster).
minority_labels <- function(groups, cell_labels, min_frac = 0.1, min_cells = 5) {
  tab <- table(group = groups, label = cell_labels)
  out <- list()
  for (g in rownames(tab)) {
    x <- sort(tab[g, ], decreasing = TRUE)
    x <- x[x > 0]
    if (length(x) < 2) next
    rest <- x[-1]
    frac <- rest / sum(x)
    keep <- frac >= min_frac & rest >= min_cells
    if (any(keep)) {
      out[[g]] <- data.frame(group = g, majority = names(x)[1], minority = names(rest)[keep],
                             cells = as.integer(rest[keep]), percent = round(100 * as.numeric(frac[keep]), 1),
                             stringsAsFactors = FALSE)
    }
  }
  if (length(out)) do.call(rbind, out) else
    data.frame(group = character(0), majority = character(0), minority = character(0), cells = integer(0), percent = numeric(0))
}
