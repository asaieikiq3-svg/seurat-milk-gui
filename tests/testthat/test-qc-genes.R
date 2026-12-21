meta_fixture <- function() {
  set.seed(3)
  data.frame(
    sample = rep(c("A", "B"), each = 100),
    nFeature_RNA = c(round(stats::rlnorm(100, log(1000), 0.3)), round(stats::rlnorm(100, log(2000), 0.3))),
    nCount_RNA = c(round(stats::rlnorm(100, log(3000), 0.4)), round(stats::rlnorm(100, log(6000), 0.4))),
    percent.mt = c(stats::runif(100, 0, 8), stats::runif(100, 0, 15))
  )
}

test_that("full range thresholds keep every cell", {
  m <- meta_fixture()
  th <- full_range_thresholds(m)
  expect_true(all(qc_pass(m, th)))
  expect_equal(qc_summary(m, th)$after, c(100, 100))
})

test_that("MAD suggestions are per sample and filter outliers", {
  m <- meta_fixture()
  m$nFeature_RNA[1] <- 50
  th <- suggest_thresholds(m, n_mad = 3)
  expect_equal(th$sample, c("A", "B"))
  expect_gt(th$nFeature_RNA_min[2], th$nFeature_RNA_min[1])
  expect_false(qc_pass(m, th)[1])
})

test_that("generated QC code reproduces qc_pass", {
  m <- meta_fixture()
  th <- suggest_thresholds(m)
  code <- qc_code(th, "^MT-")
  code <- code[-1]                              # skip PercentageFeatureSet
  code <- sub("obj\\[\\[\\]\\]", "m", code)
  code <- sub("obj\\$sample", "m$sample", code)
  code <- sub("obj <- obj\\[, keep\\]", "", code)
  env <- new.env()
  env$m <- m
  eval(parse(text = code), envir = env)
  expect_equal(env$keep, qc_pass(m, th))
})

test_that("gene input parsing and case-insensitive matching", {
  expect_equal(parse_gene_input("CD3E, MS4A1\nlyz  cd3e;FOO"), c("CD3E", "MS4A1", "lyz", "cd3e", "FOO"))
  r <- match_genes(c("Cd3e", "LYZ", "FOO"), c("CD3E", "LYZ", "MS4A1"))
  expect_equal(r$found, c("CD3E", "LYZ"))
  expect_equal(r$missing, "FOO")
})

test_that("gene sets round-trip through JSON", {
  p <- file.path(tempdir(), "sets", "gene_sets.json")
  save_gene_sets(list(T = c("CD3E", "CD4"), B = "MS4A1"), p)
  s <- load_gene_sets(p)
  expect_equal(s$T, c("CD3E", "CD4"))
  expect_equal(s$B, "MS4A1")
})
