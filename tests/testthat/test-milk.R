test_that("MILK tree is cut into partitions at each iteration", {
  d <- write_fake_milk(file.path(tempdir(), "milk1"))
  milk <- milk_read(d)
  cells <- letters[1:5]
  expect_equal(unname(milk_assign(milk, cells, 1)), c("I1", "I1", "I2", "I3", "I3"))
  expect_equal(unname(milk_assign(milk, cells, 2)), c("I4", "I4", "I4", "I5", "I5"))
  expect_equal(unname(milk_assign(milk, cells, 3)), rep("I6", 5))
  expect_equal(unname(milk_assign(milk, c("a", "zzz"), 1)), c("I1", NA))
  tab <- milk_level_table(milk)
  expect_equal(tab$n_groups, c(3, 2, 1))
})

test_that("MILK tree plot builds with values and labels", {
  d <- write_fake_milk(file.path(tempdir(), "milk2"))
  milk <- milk_read(d)
  cells <- letters[1:5]
  expect_s3_class(milk_tree_plot(milk, cells, 1), "ggplot")
  expect_s3_class(milk_tree_plot(milk, cells, 1, values = stats::setNames(1:5, cells)), "ggplot")
  expect_s3_class(milk_tree_plot(milk, cells, 1, labels = stats::setNames(c("x", "x", "y", "y", "y"), cells)), "ggplot")
})

test_that("Julia command is built when a julia path is given", {
  j <- tempfile("julia")
  file.create(j)
  cmd <- milk_find_command(j, julia = TRUE)
  expect_equal(cmd$command, j)
  expect_true("--" %in% cmd$prefix_args)
})

test_that("end-to-end: pipeline + real MILK binary (skipped without MILK)", {
  cmd <- milk_find_command(check_julia = FALSE)
  skip_if(is.null(cmd), "MILK not installed")
  d <- file.path(tempdir(), "e2e")
  make_fake_10x(d, n_cells = 300, n_genes = 800)
  obj <- load_samples(scan_10x_dir(d), min_cells = 0, min_features = 0)
  obj <- add_qc_metrics(obj)
  obj <- suppressWarnings(run_pipeline(obj, nfeatures = 300, dims = 10, resolution = 0.5))
  expect_true(all(c("pca", "umap") %in% names(obj@reductions)))
  inp <- file.path(d, "in.csv")
  milk_write_input(obj, inp, dims = 10)
  out <- milk_run(cmd, inp, file.path(d, "milk.out"))
  milk <- milk_read(out)
  tab <- milk_level_table(milk)
  for (lvl in tab$iteration) {
    g <- milk_assign(milk, colnames(obj), lvl)
    expect_false(anyNA(g))
    expect_equal(length(unique(g)), tab$n_groups[tab$iteration == lvl])
  }
})
