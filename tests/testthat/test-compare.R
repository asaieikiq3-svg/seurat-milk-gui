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

test_that("design helpers: sample column candidates, guesses and setting conditions", {
  o <- make_design_obj()
  o$predicted_type <- o$cell_type
  cand <- sample_column_candidates(o)
  expect_equal(cand[1], "sample")
  expect_false(any(c("cell_type", "predicted_type") %in% cand))
  g <- sample_condition_guess(o, "sample", "condition")
  expect_equal(g$condition, c("KO", "KO", "KO", "WT", "WT", "WT"))
  bad <- sample_condition_guess(o, "sample", "cell_type")     # not one value per sample
  expect_true(all(bad$n_values == 2) && all(bad$condition == ""))
  o2 <- set_conditions(o, "sample", c(KO1 = "A", KO2 = "A", KO3 = "A", WT1 = "B", WT2 = "B", WT3 = "B"))
  expect_equal(nrow(design_table(o2)), 6)
  expect_error(set_conditions(o, "sample", c(KO1 = "A")), "入力されていない")
  expect_error(set_conditions(o, "sample", c(KO1 = "", KO2 = "A", KO3 = "A", WT1 = "B", WT2 = "B", WT3 = "B")), "空")
})

test_that("control-like conditions come first", {
  expect_equal(order_conditions(c("KO", "WT", "KO")), c("WT", "KO"))
  expect_equal(order_conditions(c("LPS", "PBS")), c("PBS", "LPS"))
  expect_equal(order_conditions(c("B", "A")), c("A", "B"))
})

test_that("DESeq2 falls back to gene-wise dispersions when the trend cannot be fitted", {
  skip_if_not(de_available("DESeq2"))
  o <- make_design_obj()
  set.seed(3)
  base <- stats::rpois(400, 30) + 1
  m <- matrix(base, 400, ncol(o), dimnames = list(rownames(o), colnames(o)))
  ko <- o$condition == "KO" & o$cell_type == "A"
  m[1:20, ko] <- m[1:20, ko] * 3
  m <- m + matrix(stats::rbinom(length(m), 1, 0.02), nrow(m))       # almost no between-sample variation
  o2 <- Seurat::CreateSeuratObject(methods::as(m, "CsparseMatrix"), meta.data = o[[]][, c("sample", "condition", "cell_type")])
  de <- suppressMessages(pseudobulk_de(o2, "cell_type", ref = "WT", test = "KO", method = "DESeq2"))
  expect_true(all(startsWith(de$summary$status, "OK (遺伝子ごと")))
  a <- de$results[de$results$group == "A" & de$results$padj < 0.05, ]
  expect_true(all(paste0("G", 1:20) %in% a$gene))
  expect_silent(ggplot2::ggplot_build(de_summary_plot(de)))
})
