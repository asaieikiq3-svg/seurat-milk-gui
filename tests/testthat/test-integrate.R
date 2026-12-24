fake_rds <- function(dir, name, seed, inner = NULL, n_cells = 150) {
  d <- file.path(dir, paste0("tenx_", name))
  make_fake_10x(d, n_cells = n_cells, n_genes = 600, seed = seed)
  o <- load_samples(scan_10x_dir(d), min_cells = 0, min_features = 0)
  if (!is.null(inner)) o$orig.ident <- rep(inner, length.out = ncol(o))
  o$sample <- NULL
  o$cell_type <- "x"
  o <- suppressWarnings(run_pipeline(o, nfeatures = 200, dims = 5, resolution = 0.5, k = 10))
  p <- file.path(dir, paste0(name, ".rds"))
  saveRDS(o, p)
  p
}

test_that("several .rds files are combined from raw counts with sample names", {
  d <- file.path(tempdir(), "integ1")
  dir.create(d, showWarnings = FALSE)
  a <- fake_rds(d, "WT", 1)
  b <- fake_rds(d, "KO", 2, inner = c("r1", "r2"))
  obj <- combine_inputs(rds = c(WT = a, KO = b), min_cells = 0, min_features = 0)
  expect_equal(ncol(obj), 300)
  expect_setequal(unique(obj$sample), c("WT", "KO_r1", "KO_r2"))
  expect_equal(length(obj@reductions), 0)               # processed results are not carried over
  expect_false("seurat_clusters" %in% colnames(obj[[]]))
  expect_true("orig_cell_type" %in% colnames(obj[[]]))   # user annotations are kept with a prefix
  expect_true(all(obj$batch == obj$sample))
  expect_error(combine_inputs(rds = c(a = a, a = b)), "重複")
})

test_that("10x samples and .rds files can be mixed", {
  d <- file.path(tempdir(), "integ2")
  dir.create(d, showWarnings = FALSE)
  r <- fake_rds(d, "old", 3)
  t <- file.path(d, "new10x")
  make_fake_10x(t, prefix = "S9_", n_cells = 80, n_genes = 600, seed = 4)
  obj <- combine_inputs(tenx = scan_10x_dir(t), rds = c(old = r), min_cells = 0, min_features = 0)
  expect_setequal(unique(obj$sample), c("S9", "old"))
  expect_equal(ncol(obj), 230)
})

test_that("Harmony correction is used for clustering when a batch column is given", {
  skip_if_not_installed("harmony")
  d <- file.path(tempdir(), "integ3")
  dir.create(d, showWarnings = FALSE)
  obj <- combine_inputs(rds = c(A = fake_rds(d, "A", 5), B = fake_rds(d, "B", 6)), min_cells = 0, min_features = 0)
  r <- suppressWarnings(run_pipeline(obj, nfeatures = 200, dims = 8, resolution = 0.5, k = 10, batch = "batch"))
  expect_true("harmony" %in% names(r@reductions))
  expect_equal(analysis_reduction(r), "harmony")
  expect_equal(r@misc$pipeline$batch, "batch")
  r2 <- suppressWarnings(run_pipeline(obj, nfeatures = 200, dims = 8, resolution = 0.5, k = 10, batch = ""))
  expect_equal(analysis_reduction(r2), "pca")
  # one batch only -> no correction
  expect_false(needs_integration(obj[, obj$batch == "A"], "batch"))
  # subclusters of an integrated object are corrected again
  cells <- select_cells(r, "seurat_clusters", levels(r$seurat_clusters)[1:2])
  sub <- suppressWarnings(subcluster(r, cells, nfeatures = 150, dims = 6, resolution = 0.5, k = 10))
  if (length(unique(sub$batch)) > 1) expect_equal(analysis_reduction(sub), "harmony")
})

test_that("CHOIR uses one core on Windows", {
  expect_equal(effective_cores(8, "windows"), 1L)
  expect_equal(effective_cores(8, "unix"), 8L)
  expect_equal(effective_cores(0, "unix"), 1L)
})

test_that("HarmonyMatrix calls are redirected to RunHarmony (harmony 2)", {
  skip_if_not_installed("harmony")
  skip_if("HarmonyMatrix" %in% getNamespaceExports("harmony"), "old harmony still has HarmonyMatrix")
  set.seed(1)
  X <- matrix(stats::rnorm(200 * 8), 200, dimnames = list(paste0("c", 1:200), NULL)); X[1:100, ] <- X[1:100, ] + 3
  md <- data.frame(b = rep(c("A", "B"), each = 100))
  # same call shape as CHOIR, including a legacy argument
  Z <- harmony_matrix_compat(data_mat = X, meta_data = md, vars_use = "b", verbose = FALSE, max.iter.harmony = 5, do_pca = FALSE)
  expect_equal(dim(Z), dim(X))
  expect_lt(abs(mean(Z[1:100, 1]) - mean(Z[101:200, 1])), abs(mean(X[1:100, 1]) - mean(X[101:200, 1])))
  # patching a locked environment, as for an installed package namespace
  ns <- new.env()
  assign("runDR", function(x, md) do.call(harmony::HarmonyMatrix, list(data_mat = x, meta_data = md, vars_use = "b", verbose = FALSE)), envir = ns)
  assign("other", function() 1, envir = ns)
  lockEnvironment(ns, bindings = TRUE)
  expect_equal(patch_harmony_calls(ns), "runDR")
  expect_equal(dim(get("runDR", ns)(X, md)), dim(X))
  expect_true(bindingIsLocked("runDR", ns))
})
