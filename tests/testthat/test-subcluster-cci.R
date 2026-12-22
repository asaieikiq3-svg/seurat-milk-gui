lung_like <- function() {
  d <- file.path(tempdir(), "subc")
  if (!dir.exists(d)) make_fake_10x(d, n_cells = 300, n_genes = 800, seed = 7)
  obj <- load_samples(scan_10x_dir(d), min_cells = 0, min_features = 0)
  suppressWarnings(run_pipeline(obj, nfeatures = 300, dims = 10, resolution = 0.8, k = 15))
}

test_that("subclustering recomputes variable genes and PCA on the subset", {
  obj <- lung_like()
  cl <- levels(obj$seurat_clusters)
  cells <- select_cells(obj, "seurat_clusters", cl[1:2])
  sub <- suppressWarnings(subcluster(obj, cells, parent_label = "test", nfeatures = 200, dims = 8, resolution = 0.5, k = 10))
  expect_equal(sort(colnames(sub)), sort(cells))
  expect_true(all(c("pca", "umap") %in% names(sub@reductions)))
  expect_false(identical(SeuratObject::Embeddings(sub, "pca")[cells, 1],
                         SeuratObject::Embeddings(obj, "pca")[cells, 1]))
  expect_equal(sort(unique(sub$parent_cluster)), sort(cl[1:2]))
  expect_error(select_cells(obj, "seurat_clusters", "no_such"), "細胞がありません")
  expect_error(subcluster(obj, cells[1:10]), "30細胞")
})

test_that("subcluster labels are written back with a prefix", {
  obj <- lung_like()
  cells <- select_cells(obj, "seurat_clusters", levels(obj$seurat_clusters)[1])
  sub <- suppressWarnings(subcluster(obj, cells, nfeatures = 200, dims = 8, resolution = 0.5, k = 10))
  sub$cell_type <- "Fine A"
  merged <- merge_subclusters(obj, sub, "Fib")
  inside <- colnames(obj) %in% cells
  expect_true(all(startsWith(merged$subcluster[inside], "Fib_")))
  expect_equal(unname(merged$subcluster[!inside]), unname(as.character(obj$seurat_clusters[!inside])))
  expect_true(all(merged$cell_type_fine[inside] == "Fine A"))
  # a second round keeps the first round's labels outside the new subset
  merged2 <- merge_subclusters(merged, sub[, colnames(sub)[1:5]], "Again")
  expect_equal(sum(startsWith(merged2$subcluster, "Again_")), 5)
  expect_equal(sum(startsWith(merged2$subcluster, "Fib_")), length(cells) - 5)
})

test_that("module scores of a subset can use the full data as background", {
  d <- file.path(tempdir(), "bgscore")
  make_fake_10x(d, n_cells = 120, n_genes = 3000, seed = 3)
  obj <- Seurat::NormalizeData(load_samples(scan_10x_dir(d), min_cells = 0, min_features = 0), verbose = FALSE)
  db <- data.frame(level = c("compartment", "compartment"), parent = "", label = c("A", "B"),
                   genes = c("GENE1 GENE2 GENE3 GENE4", "GENE10 GENE11 GENE12 GENE13"),
                   tissues = "all", source = "", stringsAsFactors = FALSE)
  db$gene_list <- strsplit(db$genes, " ")
  cells <- colnames(obj)[1:80]
  s_bg <- score_marker_sets(obj[, cells], db, background = obj)
  s_all <- score_marker_sets(obj, db)
  expect_equal(rownames(s_bg$scores), cells)
  expect_equal(s_bg$scores, s_all$scores[cells, colnames(s_bg$scores)], tolerance = 1e-8)
})

test_that("label summary reports majority and unassigned share", {
  s <- summarise_labels(c("a", "a", "a", "b", "b"), c("T", "T", NA, NA, NA))
  expect_equal(s$singler, c("T", "(判定保留)"))
  expect_equal(s$singler_pct, c(100, 0))
  expect_equal(s$singler_unassigned_pct, c(33, 100))
})

test_that("numeric group names get a prefix for CellChat", {
  expect_equal(levels(cellchat_group_labels(factor(c("0", "1", "10")))), c("C0", "C1", "C10"))
  expect_equal(levels(cellchat_group_labels(c("B cell", "T cell"))), c("B cell", "T cell"))
})

test_that("SingleR wrapper works with a custom reference (skipped without SingleR)", {
  skip_if_not_installed("SingleR")
  skip_if_not_installed("SummarizedExperiment")
  obj <- lung_like()
  ref_cells <- colnames(obj)[1:150]
  ref <- SummarizedExperiment::SummarizedExperiment(
    list(logcounts = get_norm_data(obj)[, ref_cells]),
    colData = S4Vectors::DataFrame(label.fine = paste0("T", obj$seurat_clusters[ref_cells])))
  expect_error(run_singler(obj, obj$seurat_clusters, ref = ref, label_col = "nope"), "nope")
  res <- run_singler(obj, obj$seurat_clusters, ref = ref)
  expect_equal(nrow(res$cells), ncol(obj))
  expect_true(all(c("singler", "singler_pct", "singler_top") %in% names(res$clusters)))
  expect_error(run_singler(obj[1:100, ], obj$seurat_clusters, ref = ref), "共通の遺伝子")
})

test_that("missing optional packages give install instructions", {
  expect_match(choir_install_hint(), "corceslab/CHOIR")
  expect_match(singler_install_hint(), "celldex")
  expect_match(cellchat_install_hint(), "jinworks/CellChat")
})
