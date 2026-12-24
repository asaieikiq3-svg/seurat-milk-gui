# Figure board: collect plots from any tab and lay them out as one
# multi-panel figure with panel labels (A, B, C, ...).

#' Turn any figure into a ggplot panel.
#'
#' @param x A ggplot / patchwork object, or a function that draws.
#' @param kind For functions: "base" (base graphics, e.g. CellChat circle
#'   plots) or "grid" (grid graphics, e.g. ComplexHeatmap or printed ggplots).
as_panel <- function(x, kind = c("grid", "base", "raster"), width = 8, height = 7, dpi = 300) {
  if (inherits(x, "ggplot") || inherits(x, "patchwork")) return(x)
  if (!is.function(x)) stop("図を取り込めません。")
  kind <- match.arg(kind)
  if (kind == "raster") {
    # Figures with absolute-size parts (ComplexHeatmap) are clipped when shrunk
    # into a panel; draw them at full size and embed as a high-resolution image.
    f <- tempfile(fileext = ".png")
    grDevices::png(f, width = width, height = height, units = "in", res = dpi)
    tryCatch(x(), finally = grDevices::dev.off())
    img <- png::readPNG(f)
    unlink(f)
    return(ggplot2::ggplot() + ggplot2::annotation_custom(grid::rasterGrob(img, interpolate = TRUE)) +
             ggplot2::theme_void())
  }
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  if (kind == "base") {
    ggplotify::as.ggplot(function() x())
  } else {
    ggplotify::as.ggplot(grid::grid.grabExpr(x(), wrap.grobs = TRUE))
  }
}

tag_styles <- c("A, B, C" = "A", "a, b, c" = "a", "1, 2, 3" = "1", "なし" = "")

#' Combine panels into one figure.
#'
#' @param panels List of ggplot panels.
#' @param layout Optional patchwork design string (e.g. "AAB\nCDD"), which
#'   overrides `ncol`.
compose_figure <- function(panels, ncol = 2, tags = "A", tag_size = 16, widths = NULL,
                           layout = NULL, title = NULL) {
  if (!length(panels)) stop("図版に図がありません。")
  design <- if (!is.null(layout) && nzchar(trimws(layout))) trimws(layout) else NULL
  p <- if (!is.null(design)) {
    patchwork::wrap_plots(panels, design = design)
  } else {
    patchwork::wrap_plots(panels, ncol = min(ncol, length(panels)), widths = widths)
  }
  p + patchwork::plot_annotation(
    title = if (!is.null(title) && nzchar(title)) title else NULL,
    tag_levels = if (nzchar(tags)) tags else NULL,
    theme = ggplot2::theme(plot.title = ggplot2::element_text(size = tag_size, face = "bold"))
  ) & ggplot2::theme(plot.tag = ggplot2::element_text(size = tag_size, face = "bold"))
}

#' Check a patchwork design string against the number of panels.
check_layout <- function(layout, n) {
  if (is.null(layout) || !nzchar(trimws(layout))) return(character(0))
  rows <- strsplit(trimws(layout), "\n")[[1]]
  rows <- trimws(rows)
  if (length(unique(nchar(rows))) > 1) return("各行の文字数を揃えてください。")
  letters_used <- setdiff(unique(strsplit(paste(rows, collapse = ""), "")[[1]]), "#")
  if (length(letters_used) != n) {
    return(sprintf("レイアウトの文字の種類 (%d) と図の数 (%d) が合いません。", length(letters_used), n))
  }
  character(0)
}
