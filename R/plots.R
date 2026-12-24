# Plot helpers used by the app. All return ggplot / patchwork objects so the
# same plot can be shown on screen and exported.

clean_theme <- function(base_size = 12) {
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold.italic", size = base_size + 2, hjust = 0.5),
    axis.text = ggplot2::element_blank(),
    axis.ticks = ggplot2::element_blank(),
    axis.title = ggplot2::element_text(size = base_size - 2)
  )
}

color_schemes <- list(
  "グレー→赤" = c("grey88", "#D7301F"),
  "グレー→青" = c("grey88", "#2C7FB8"),
  "グレー→紫" = c("grey88", "#54278F"),
  "viridis" = c("#440154", "#21908C", "#FDE725")
)

#' One panel per gene (and per split group, if given), laid out in a grid.
#'
#' @param combine If FALSE, return the list of individual ggplots.
feature_plot_grid <- function(obj, genes, reduction = "umap", ncol = 3, split_by = NULL,
                              pt_size = NULL, order = TRUE, max_cutoff = NA,
                              colors = color_schemes[[1]], base_size = 12, combine = TRUE) {
  if (length(genes) == 0) stop("遺伝子を1つ以上指定してください。")
  if (!reduction %in% names(obj@reductions)) stop(sprintf("次元削減 '%s' がありません。", reduction))
  if (!is.null(split_by) && !nzchar(split_by)) split_by <- NULL
  mc <- if (is.na(max_cutoff)) NA else paste0("q", round(max_cutoff))
  plots <- Seurat::FeaturePlot(
    obj, features = genes, reduction = reduction, split.by = split_by,
    pt.size = pt_size, order = order, max.cutoff = mc, cols = colors,
    combine = FALSE, raster = ncol(obj) > 1e5
  )
  plots <- lapply(plots, function(p) p + clean_theme(base_size))
  if (!combine) return(plots)
  if (!is.null(split_by)) {
    nsplit <- length(unique(obj[[split_by, drop = TRUE]]))
    return(patchwork::wrap_plots(plots, ncol = nsplit))
  }
  patchwork::wrap_plots(plots, ncol = min(ncol, length(plots)))
}

violin_grid <- function(obj, genes, group_by = "seurat_clusters", split_by = NULL,
                        ncol = 3, pt_size = 0, base_size = 12) {
  if (!is.null(split_by) && !nzchar(split_by)) split_by <- NULL
  plots <- Seurat::VlnPlot(obj, features = genes, group.by = group_by, split.by = split_by,
                           pt.size = pt_size, combine = FALSE)
  plots <- lapply(plots, function(p) p + ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold.italic", size = base_size + 2),
    axis.title.x = ggplot2::element_blank()))
  patchwork::wrap_plots(plots, ncol = min(ncol, length(plots)))
}

dot_plot <- function(obj, genes, group_by = "seurat_clusters", base_size = 12) {
  Seurat::DotPlot(obj, features = genes, group.by = group_by) +
    Seurat::RotatedAxis() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(face = "italic", size = base_size - 1))
}

cluster_plot <- function(obj, group_by = "seurat_clusters", reduction = "umap",
                         label = TRUE, pt_size = NULL, split_by = NULL) {
  if (!is.null(split_by) && !nzchar(split_by)) split_by <- NULL
  # empty or missing labels break Seurat's cluster labelling
  title <- group_by
  g <- as.character(obj[[group_by, drop = TRUE]])
  if (anyNA(g) || any(!nzchar(g))) {
    g[is.na(g) | !nzchar(g)] <- "Unlabeled"
    obj$.group_plot <- g
    group_by <- ".group_plot"
  }
  Seurat::DimPlot(obj, reduction = reduction, group.by = group_by, label = label,
                  repel = TRUE, pt.size = pt_size, split.by = split_by,
                  raster = ncol(obj) > 1e5) +
    ggplot2::labs(title = title) + clean_theme()
}

# QC histogram with threshold lines. `metric` is a column of `meta`.
qc_histogram <- function(meta, metric, lo, hi, title = NULL) {
  ggplot2::ggplot(meta, ggplot2::aes(x = .data[[metric]])) +
    ggplot2::geom_histogram(bins = 80, fill = "#4C72B0", color = NA) +
    ggplot2::annotate("rect", xmin = -Inf, xmax = lo, ymin = -Inf, ymax = Inf, fill = "#C44E52", alpha = 0.12) +
    ggplot2::annotate("rect", xmin = hi, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "#C44E52", alpha = 0.12) +
    ggplot2::geom_vline(xintercept = c(lo, hi), color = "#C44E52", linewidth = 0.8, linetype = "dashed") +
    ggplot2::labs(x = qc_labels[[metric]], y = "Cells", title = title) +
    ggplot2::theme_bw(base_size = 12)
}

qc_scatter <- function(meta, pass) {
  meta$status <- factor(ifelse(pass, "kept", "removed"), levels = c("kept", "removed"))
  ggplot2::ggplot(meta, ggplot2::aes(x = .data$nCount_RNA, y = .data$nFeature_RNA, color = .data$status)) +
    ggplot2::geom_point(size = 0.5, alpha = 0.6) +
    ggplot2::scale_x_log10() + ggplot2::scale_y_log10() +
    ggplot2::scale_color_manual(values = c(kept = "#4C72B0", removed = "#C44E52"), drop = FALSE) +
    ggplot2::labs(x = qc_labels[["nCount_RNA"]], y = qc_labels[["nFeature_RNA"]], color = NULL) +
    ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(size = 3))) +
    ggplot2::theme_bw(base_size = 12)
}

#' Save a plot (or a list of plots, one per page for PDF) to a file.
save_plot_file <- function(plot, file, format = c("png", "pdf", "svg"),
                           width = 10, height = 8, dpi = 300) {
  format <- match.arg(format)
  if (is.list(plot) && !inherits(plot, "ggplot")) {
    if (format != "pdf") stop("複数ページの保存はPDFのみ対応しています。")
    grDevices::pdf(file, width = width, height = height, onefile = TRUE)
    on.exit(grDevices::dev.off())
    for (p in plot) print(p)
    return(invisible(file))
  }
  if (format == "svg") {
    grDevices::svg(file, width = width, height = height)
    on.exit(grDevices::dev.off())
    print(plot)
    return(invisible(file))
  }
  ggplot2::ggsave(file, plot, device = format, width = width, height = height,
                  dpi = dpi, units = "in", limitsize = FALSE)
  invisible(file)
}

# Open a graphics device for base-graphics / ComplexHeatmap figures.
open_device <- function(file, format = c("pdf", "png", "svg"), width = 10, height = 8, dpi = 300) {
  format <- match.arg(format)
  switch(format,
    pdf = grDevices::pdf(file, width = width, height = height),
    svg = grDevices::svg(file, width = width, height = height),
    png = grDevices::png(file, width = width, height = height, units = "in", res = dpi))
}
