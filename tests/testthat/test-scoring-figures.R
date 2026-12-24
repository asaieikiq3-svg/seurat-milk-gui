test_that("gene set scores are added and per-sample comparison finds the effect", {
  o <- make_design_obj(effect = 8)
  sets <- list(Up = paste0("G", 1:20), Rand = paste0("G", 200:230), Tiny = c("G1", "nope"))
  for (m in c("UCell", "Seurat")) {
    if (m == "UCell") skip_if_not_installed("UCell")
    r <- score_gene_sets(o, sets, method = m)
    expect_true(all(c("score_Up", "score_Rand") %in% colnames(r$obj[[]])))
    expect_false("score_Tiny" %in% colnames(r$obj[[]]))
    expect_match(r$used$status[3], "省略")
    sc <- score_compare(r$obj, "score_Up", "cell_type", "WT", "KO")
    expect_lt(sc$stats$p_t[sc$stats$group == "A"], 0.05)
    expect_gt(sc$stats$p_t[sc$stats$group == "B"], 0.05)
    for (p in list(score_violin(r$obj, "score_Up", "cell_type", "condition"),
                   score_heatmap(r$obj, c("score_Up", "score_Rand"), "cell_type"),
                   score_compare_plot(sc)))
      expect_silent(ggplot2::ggplot_build(p))
  }
})

test_that("figure board combines ggplot, base and grid figures with tags", {
  g <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(.data$x, .data$y)) + ggplot2::geom_point()
  base <- as_panel(function() graphics::plot(1:10), kind = "base")
  grid_p <- as_panel(function() grid::grid.rect(), kind = "grid")
  expect_s3_class(base, "ggplot")
  expect_s3_class(grid_p, "ggplot")
  f <- compose_figure(list(g, base, grid_p), ncol = 2, tags = "A")
  expect_s3_class(f, "patchwork")
  tmp <- tempfile(fileext = ".pdf")
  save_plot_file(f, tmp, "pdf", 8, 6)
  expect_gt(file.size(tmp), 1000)
  expect_s3_class(compose_figure(list(g, g, g), layout = "AAB\nCC#"), "patchwork")
  expect_length(check_layout("AAB\nCC#", 3), 0)
  expect_match(check_layout("AB\nCDE", 5), "文字数")
  expect_match(check_layout("AB", 3), "合いません")
  expect_error(compose_figure(list()), "図がありません")
})

test_that("cluster plot tolerates empty labels", {
  o <- suppressWarnings(run_pipeline(make_design_obj(n_per = 2), nfeatures = 200, dims = 5, k = 10))
  o$cell_type[1:10] <- ""
  expect_silent(ggplot2::ggplot_build(cluster_plot(o, "cell_type")))
})

test_that("raster panels keep absolute-size figures intact", {
  r <- as_panel(function() { grid::grid.newpage(); grid::grid.rect(gp = grid::gpar(fill = "red")) }, kind = "raster", width = 2, height = 2, dpi = 50)
  expect_s3_class(r, "ggplot")
  expect_silent(ggplot2::ggplot_build(r))
})
