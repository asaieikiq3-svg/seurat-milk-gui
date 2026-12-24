test_that("session files round-trip and describe their contents", {
  o <- make_design_obj(n_per = 2)
  vals <- list(obj = o, raw = o, script = c("a", "b"), de = list(x = 1), board = list(),
               focus_stack = list(), samples = data.frame(), unrelated = 1)
  f <- tempfile(fileext = ".rds")
  save_session(vals, f, include_raw = FALSE)
  s <- read_session(f)
  expect_s3_class(s, "seuratMilkGUI_session")
  expect_setequal(names(s$state), c("obj", "script", "de", "board", "focus_stack"))
  expect_equal(ncol(s$state$obj), ncol(o))
  txt <- session_contents(s)
  expect_match(txt, "発現差")
  expect_false(grepl("図版", txt))                  # empty board is not listed
  saveRDS(o, f2 <- tempfile(fileext = ".rds"))
  expect_error(read_session(f2), "Seurat オブジェクト")
})

test_that("CellChat change tables (skipped without CellChat)", {
  skip_if_not_installed("CellChat")
  f <- "/projects/sandbox/.devenv/scratch/ccm.rds"
  skip_if_not(file.exists(f))
  cm <- readRDS(f)
  pc <- cellchat_pathway_changes(cm)
  expect_true(all(c("pathway", "flow_ref", "flow_test", "pvalue", "log2FC", "change") %in% names(pc)))
  expect_true(any(grepl("のみ", pc$change)))
  lc <- cellchat_lr_changes(cm)
  expect_true(all(abs(lc$diff - (lc$prob_test - lc$prob_ref)) < 1e-12))
  expect_true(all(diff(abs(lc$diff)) <= 0))
  sm <- cellchat_change_summary(pc, lc)
  expect_match(sm$up, "パスウェイ")
  for (p in list(cellchat_pathway_change_plot(pc), cellchat_lr_change_plot(lc, sources = "stromal cell")))
    expect_silent(ggplot2::ggplot_build(p))
})

test_that("changes caused by groups excluded in one condition are flagged", {
  skip_if_not_installed("CellChat")
  f <- "/projects/sandbox/.devenv/scratch/ccm_app.rds"
  skip_if_not(file.exists(f))
  cm <- readRDS(f)
  ex <- cm@options$seuratMilkGUI$excluded
  skip_if(!length(unlist(ex)))
  lc <- cellchat_lr_changes(cm)
  hit <- lc$source %in% unlist(ex) | lc$target %in% unlist(ex)
  expect_true(all(lc$note[lc$note != ""] != "") && any(lc$note[hit] != ""))
  pc <- cellchat_pathway_changes(cm)
  sm <- cellchat_change_summary(pc, lc)
  flagged <- pc$pathway[pc$note != ""]
  expect_gt(length(flagged), 0)
  expect_false(any(vapply(flagged, function(p) grepl(paste0("\\b", p, "\\b"), sub(".*: ", "", sm$up)), logical(1))))
})
