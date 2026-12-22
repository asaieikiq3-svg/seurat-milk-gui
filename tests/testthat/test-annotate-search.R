test_that("bundled mouse marker table is well formed", {
  db <- load_marker_db()
  expect_true(all(c("compartment", "type", "subtype") %in% db$level))
  # every type / subtype points at an existing parent
  parents <- db$parent[db$level != "compartment"]
  expect_true(all(parents %in% db$label[db$level %in% c("compartment", "type")]))
  expect_false(anyDuplicated(db$label) > 0)
  expect_true(all(lengths(db$gene_list) >= 2))
  # requested coverage: fibroblast subtypes and the five tissues
  expect_gte(sum(db$level == "subtype" & db$parent == "Fibroblast"), 5)
  for (t in c("spleen", "LN", "Peyer", "lung", "mammary")) {
    expect_true(any(grepl(t, db$tissues, ignore.case = TRUE)), info = t)
  }
})

test_that("tissue filter keeps general sets and drops other tissues", {
  db <- load_marker_db()
  lung <- filter_marker_db(db, "lung")
  expect_true("Lung AT2" %in% lung$label)
  expect_true("B cell" %in% lung$label)
  expect_false("Mammary luminal HS" %in% lung$label)
  expect_equal(nrow(filter_marker_db(db, NULL)), nrow(db))
})

test_that("hierarchical labels follow compartment -> type -> subtype", {
  db <- data.frame(level = c("compartment", "compartment", "type", "type", "type", "subtype", "subtype"),
                   parent = c("", "", "Immune", "Mesenchymal", "Immune", "Fibroblast", "Fibroblast"),
                   label = c("Immune", "Mesenchymal", "B cell", "Fibroblast", "T cell", "Pi16", "Col15a1"),
                   stringsAsFactors = FALSE)
  sc <- rbind(
    matrix(c(1, 0, 0.9, 0.5, 0.1, 0, 0), 3, 7, byrow = TRUE),   # B cells (Fibroblast high but wrong compartment)
    matrix(c(0, 1, 0, 0.8, 0, 0.6, 0.1), 3, 7, byrow = TRUE)    # Pi16 fibroblasts
  )
  colnames(sc) <- db$label
  rownames(sc) <- paste0("c", 1:6)
  scored <- list(scores = sc, db = db)
  tab <- label_groups(scored, rep(c("0", "1"), each = 3))
  expect_equal(tab$label, c("B cell", "Pi16"))
  expect_equal(tab$compartment, c("Immune", "Mesenchymal"))
  expect_equal(unname(label_cells(scored)), rep(c("B cell", "Pi16"), each = 3))  # per-cell labels reach subtypes
})

test_that("ARI and marker specificity behave as expected", {
  a <- rep(1:3, each = 10)
  expect_equal(ari(a, a), 1)
  expect_equal(ari(a, rev(a)), 1)
  expect_lt(abs(ari(a, rep(1:3, 10))), 0.1)
  # two clean marker blocks: correct split is more specific than an arbitrary one
  detect <- Matrix::Matrix(0, 20, 40, sparse = TRUE)
  detect[1:10, 1:20] <- 1
  detect[11:20, 21:40] <- 1
  good <- rep(1:2, each = 20)
  bad <- rep(1:4, each = 10)
  expect_gt(marker_specificity(detect, good), marker_specificity(detect, bad))
  expect_equal(label_agreement(c(1, 1, 2, 2), c("a", "a", "b", "Unassigned")), NA_real_)
})

test_that("number lists are parsed from free text", {
  expect_equal(parse_number_list("10, 20 30;40, x"), c(10, 20, 30, 40))
})

test_that("parameter search ranks configurations on a small dataset", {
  d <- file.path(tempdir(), "ps")
  make_fake_10x(d, n_cells = 200, n_genes = 500)
  obj <- load_samples(scan_10x_dir(d), min_cells = 0, min_features = 0)
  obj <- suppressWarnings(run_pipeline(obj, nfeatures = 200, dims = 10, resolution = 0.5, k = 15))
  tab <- param_search(obj, dims_grid = c(5, 10), k_grid = c(10, 20), res_grid = c(0.4, 0.8),
                      ref_labels = stats::setNames(sample(c("A", "B"), ncol(obj), TRUE), colnames(obj)))
  expect_equal(nrow(tab), 8)
  expect_true(all(diff(tab$score) <= 0))
  expect_true(all(c("silhouette", "specificity", "agreement", "n_clusters") %in% names(tab)))
  st <- cluster_stability(obj, structure(tab[1:2, ], cells = attr(tab, "cells")), n_boot = 2)
  expect_length(st, 2)
  expect_true(all(st <= 1))
  expect_s3_class(resolution_tree(obj, 10, 15, c(0.4, 0.8, 1.2)), "ggplot")
})

test_that("known lineages skip the compartment step and erythroid sets", {
  db <- data.frame(level = c("compartment", "compartment", "compartment", "type", "type", "subtype", "subtype", "type"),
                   parent = c("", "", "", "Mesenchymal", "Mesenchymal", "Fibroblast", "Fibroblast", "Immune"),
                   label = c("Mesenchymal", "Erythroid", "Immune", "Fibroblast", "Pericyte", "TRC", "FDC", "B cell"),
                   stringsAsFactors = FALSE)
  # every cell is stromal, so the Mesenchymal score is ~0 and Erythroid wins by noise
  sc <- rbind(matrix(c(0, 0.3, -0.2, 0.5, 0.1, 0.9, 0.2, 0), 3, 8, byrow = TRUE),
              matrix(c(0, 0.3, -0.2, 0.5, 0.1, 0.2, 0.8, 0), 3, 8, byrow = TRUE))
  colnames(sc) <- db$label; rownames(sc) <- paste0("c", 1:6)
  scored <- list(scores = sc, db = db)
  g <- rep(c("0", "1"), each = 3)
  expect_equal(label_groups(scored, g)$compartment, c("Erythroid", "Erythroid"))
  flat <- label_groups(scored, g, lineages = "Mesenchymal")
  expect_equal(flat$label, c("TRC", "FDC"))
  expect_equal(flat$type, c("Fibroblast", "Fibroblast"))
  expect_equal(flat$compartment, c("Mesenchymal", "Mesenchymal"))
})

test_that("Red pulp macrophage set no longer uses Vcam1", {
  db <- load_marker_db()
  expect_false("Vcam1" %in% db$gene_list[[which(db$label == "Red pulp macrophage")]])
})

test_that("an annotated Seurat object becomes a SingleR reference", {
  skip_if_not_installed("SummarizedExperiment")
  d <- file.path(tempdir(), "customref")
  make_fake_10x(d, n_cells = 120, n_genes = 600, seed = 9)
  o <- Seurat::NormalizeData(load_samples(scan_10x_dir(d), min_cells = 0, min_features = 0), verbose = FALSE)
  o$subset_label <- rep(c("TRC", "FDC", "rare"), c(60, 55, 5))
  ref <- seurat_to_reference(o, "subset_label", min_cells = 10)
  expect_setequal(unique(ref$label), c("TRC", "FDC"))           # "rare" dropped
  expect_equal(reference_label_columns(o)[1], "subset_label")
  expect_error(seurat_to_reference(o, "nope"), "nope")
})

test_that("per-cell labels reach subtypes and cross-lineage candidates are flagged", {
  db <- data.frame(level = c("compartment", "compartment", "type", "type", "subtype", "subtype"),
                   parent = c("", "", "Immune", "Mesenchymal", "Fibroblast", "Fibroblast"),
                   label = c("Immune", "Mesenchymal", "Migratory DC", "Fibroblast", "TRC", "FDC"),
                   stringsAsFactors = FALSE)
  # cluster "0": compartment leans Immune, but FDC is the strongest set overall
  sc <- rbind(matrix(c(0.3, 0.1, 0.2, 0.3, 0.1, 2.0), 3, 6, byrow = TRUE),
              matrix(c(0, 1, 0, 1.2, 0.9, 0.0), 3, 6, byrow = TRUE))
  colnames(sc) <- db$label; rownames(sc) <- paste0("c", 1:6)
  scored <- list(scores = sc, db = db)
  tab <- label_groups(scored, rep(c("0", "1"), each = 3))
  expect_equal(tab$label[1], "Migratory DC")
  expect_equal(tab$other_lineage[1], "FDC")
  expect_equal(tab$confidence[1], "低")
  expect_equal(unname(label_cells(scored)[4:6]), rep("TRC", 3))
  m <- minority_labels(c(rep("A", 20), rep("B", 10)), c(rep("TRC", 16), rep("FDC", 4), rep("x", 10)), min_cells = 3)
  expect_equal(m$minority, "FDC")
  expect_equal(m$percent, 20)
})

test_that("marker plots build", {
  d <- file.path(tempdir(), "mkplots")
  make_fake_10x(d, n_cells = 150, n_genes = 600, seed = 12)
  o <- suppressWarnings(run_pipeline(load_samples(scan_10x_dir(d), min_cells = 0, min_features = 0),
                                     nfeatures = 200, dims = 6, resolution = 0.8, k = 10))
  mk <- data.frame(cluster = rep(levels(o$seurat_clusters), each = 3),
                   gene = sample(rownames(o), 3 * nlevels(o$seurat_clusters)),
                   avg_log2FC = 1, p_val_adj = 1e-5, pct.1 = 0.5, pct.2 = 0.1)
  g <- top_markers(mk, 2)
  for (p in list(avg_heatmap(o, g, "seurat_clusters", TRUE), stacked_violin(o, g, "seurat_clusters"),
                 composition_plot(o, "seurat_clusters", "sample"),
                 volcano_plot(transform(mk, avg_log2FC = stats::rnorm(nrow(mk)), gene = gene)))) {
    expect_s3_class(p, "ggplot")
    expect_silent(ggplot2::ggplot_build(p))
  }
  expect_s3_class(cell_heatmap(o, g, "seurat_clusters"), "ggplot")
})

test_that("CellChat figures draw (skipped without CellChat)", {
  skip_if_not_installed("CellChat")
  f <- "/projects/sandbox/.devenv/scratch/cc.rds"
  skip_if_not(file.exists(f))
  cc <- readRDS(f)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  for (ty in setdiff(cellchat_plot_types, "contribution")) {
    expect_no_error(cc <- cellchat_draw(cc, ty, sources = levels(cc@idents)[1:2], top_pathways = 20))
  }
  expect_error(cellchat_draw(cc, "contribution"), "パスウェイ")
  expect_no_error(cellchat_draw(cc, "contribution", pathway = "COLLAGEN"))
})

test_that("CellChat comparison figures draw (skipped without CellChat)", {
  skip_if_not_installed("CellChat")
  f <- "/projects/sandbox/.devenv/scratch/ccm.rds"
  skip_if_not(file.exists(f))
  cm <- readRDS(f)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  for (ty in c("bar", "diff_circle", "diff_heatmap", "rank")) expect_no_error(cellchat_compare_draw(cm, ty))
  expect_error(cellchat_compare_draw(cm, "bubble"), "送り手")
  expect_no_error(cellchat_compare_draw(cm, "bubble", sources = "stromal cell"))
  expect_no_error(cellchat_compare_draw(cm, "role_change", sources = "stromal cell"))
})
