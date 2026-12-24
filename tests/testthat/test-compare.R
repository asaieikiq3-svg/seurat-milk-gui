test_that("design checks catch missing replicates and mixed labels", {
  o <- make_design_obj(n_per = 1)
  d <- design_table(o)
  expect_equal(nrow(d), 2)
  expect_match(paste(check_design(d, "WT", "KO"), collapse = " "), "2 個以上")
  o$condition[1] <- "KO"
  expect_error(design_table(o), "複数の条件")
})

test_that("pseudo-bulk DE finds the spiked genes in the right cell type", {
  o <- make_design_obj()
  for (m in c("edgeR", "limma", "DESeq2")) {
    skip_if_not(de_available(m), m)
    de <- suppressMessages(pseudobulk_de(o, "cell_type", ref = "WT", test = "KO", method = m, min_cells = 10))
    a <- de$results[de$results$group == "A" & de$results$padj < 0.05, ]
    b <- de$results[de$results$group == "B" & de$results$padj < 0.05, ]
    expect_gte(sum(a$gene %in% paste0("G", 1:20)), 15, label = m)
    expect_true(all(a$log2FC[a$gene %in% paste0("G", 1:20)] > 0), label = m)
    expect_lte(nrow(b), 3, label = m)
    expect_equal(de$summary$status, c("OK", "OK"))
    for (p in list(de_volcano(de, "A"), de_summary_plot(de), de_heatmap(de, "A"), de_gene_plot(de, "A", "G1")))
      expect_silent(ggplot2::ggplot_build(p))
  }
})

test_that("groups without enough replicate samples are skipped with a reason", {
  skip_if_not(de_available("edgeR"))
  o <- make_design_obj()
  de <- pseudobulk_de(o, "cell_type", ref = "WT", test = "KO", method = "edgeR", min_cells = 50)
  expect_true(all(grepl("省略", de$summary$status)))
  expect_equal(nrow(de$results), 0)
})

test_that("composition test detects a depleted cell type", {
  skip_if_not_installed("speckle")
  o <- make_design_obj()
  drop <- colnames(o)[o$condition == "KO" & o$cell_type == "B"][c(TRUE, TRUE, TRUE, FALSE)]
  o <- o[, setdiff(colnames(o), drop)]
  ct <- composition_test(o, "cell_type")
  expect_lt(ct$table["B", "FDR"], 0.05)
  expect_silent(ggplot2::ggplot_build(composition_test_plot(ct)))
})

test_that("GSEA ranks the spiked set first", {
  skip_if_not_installed("fgsea")
  skip_if_not(de_available("edgeR"))
  o <- make_design_obj()
  de <- pseudobulk_de(o, "cell_type", ref = "WT", test = "KO", method = "edgeR")
  gmt <- tempfile(fileext = ".gmt")
  writeLines(c(paste(c("SPIKE", "x", paste0("g", 1:20)), collapse = "\t"),
               paste(c("OTHER", "x", paste0("G", 200:240)), collapse = "\t")), gmt)
  sets <- read_gmt(gmt)
  gs <- de_gsea(de, "A", sets, min_size = 5)       # lower-case symbols matched case-insensitively
  expect_equal(gs$pathway[1], "SPIKE")
  expect_gt(gs$NES[1], 0)
  expect_lt(gs$padj[1], 0.05)
})

test_that("composition keeps the reference condition first and drops empty labels", {
  skip_if_not_installed("speckle")
  o <- make_design_obj()
  o$cell_type[1:5] <- ""
  ct <- composition_test(o, "cell_type", conditions = c("WT", "KO"))
  expect_equal(levels(ct$proportions$condition), c("WT", "KO"))
  expect_false("" %in% ct$table$group)
})
