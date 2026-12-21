test_that("10x files are grouped by sample prefix", {
  names <- c("GSM1_A_barcodes.tsv.gz", "GSM1_A_features.tsv.gz", "GSM1_A_matrix.mtx.gz",
             "B-barcodes.tsv.gz", "B-genes.tsv.gz", "B-matrix.mtx.gz", "notes.txt")
  g <- group_10x_files(names)
  expect_setequal(names(g), c("GSM1_A", "B"))
  expect_equal(g$GSM1_A$features, "GSM1_A_features.tsv.gz")
  expect_equal(g$B$features, "B-genes.tsv.gz")
})

test_that("unprefixed files become sample1 and missing files are reported", {
  g <- group_10x_files(c("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"))
  expect_equal(names(g), "sample1")
  expect_error(group_10x_files(c("x_barcodes.tsv.gz", "x_matrix.mtx.gz")), "features")
})

test_that("gzipped 10x files are read with symbols and only gene expression", {
  d <- file.path(tempdir(), "io1")
  fake <- make_fake_10x(d)
  m <- read_10x_files(file.path(d, "matrix.mtx.gz"), file.path(d, "features.tsv.gz"),
                      file.path(d, "barcodes.tsv.gz"))
  expect_equal(ncol(m), 60)
  expect_equal(nrow(m), 299)
  expect_false("ADT_CD3" %in% rownames(m))
  expect_equal(colnames(m), fake$barcodes)
})

test_that("multiple samples load into one object with a sample column", {
  d <- file.path(tempdir(), "io2")
  make_fake_10x(d, prefix = "S1_", seed = 1)
  make_fake_10x(d, prefix = "S2_", seed = 2)
  g <- scan_10x_dir(d)
  obj <- load_samples(g, min_cells = 0, min_features = 0)
  expect_s4_class(obj, "Seurat")
  expect_equal(ncol(obj), 120)
  expect_setequal(unique(obj$sample), c("S1", "S2"))
})

test_that("Cell Ranger folder layout uses sub-folder names as samples", {
  d <- file.path(tempdir(), "io3")
  make_fake_10x(file.path(d, "ctrl", "outs", "filtered_feature_bc_matrix"))
  make_fake_10x(file.path(d, "treat", "outs", "filtered_feature_bc_matrix"))
  make_fake_10x(file.path(d, "treat", "outs", "raw_feature_bc_matrix"))
  g <- scan_10x_dir(d)
  expect_setequal(names(g), c("ctrl", "treat"))
})
