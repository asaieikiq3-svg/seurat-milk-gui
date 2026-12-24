# Save and restore the whole working state of the app (objects and results
# of every tab), so that long computations do not have to be repeated.

# Reactive values that make up the working state.
session_fields <- c(
  "th", "raw", "obj", "script", "load_msg",
  "milk", "milk_params", "markers", "annot", "gene_sets",
  "celltype", "search", "focus_stack", "sub_preview",
  "cellchat", "cellchat_cmp", "cellchat_cache_store",
  "de", "comp", "gsea", "design_sample_col", "score_used", "score_cmp",
  "board", "board_id"
)

#' Collect the state from a reactiveValues-like list.
#' @param include_raw Keep the data before QC (needed to redo QC).
session_state <- function(values, include_raw = TRUE) {
  st <- values[intersect(session_fields, names(values))]
  if (!include_raw) st$raw <- NULL
  st <- st[!vapply(st, is.null, logical(1))]
  structure(list(state = st, saved = Sys.time(),
                 version = as.character(utils::packageVersion("seuratMilkGUI"))),
            class = "seuratMilkGUI_session")
}

#' Write a session file.
save_session <- function(values, file, include_raw = TRUE, compress = TRUE) {
  s <- session_state(values, include_raw)
  saveRDS(s, file, compress = compress)
  invisible(file)
}

#' Read a session file and check it.
read_session <- function(file) {
  s <- readRDS(file)
  if (!inherits(s, "seuratMilkGUI_session")) {
    if (methods::is(s, "Seurat")) stop("これは Seurat オブジェクトです。「1. 読み込み」から読み込んでください。")
    stop("作業状態のファイルではありません。")
  }
  s
}

#' Short description of what a session contains.
session_contents <- function(s) {
  st <- s$state
  items <- c(
    obj = "解析中のデータ", raw = "QC前のデータ", celltype = "細胞型の推定", search = "設定の探索",
    focus_stack = "サブセット (サブクラスタリング中)", sub_preview = "サブクラスタリングの結果 (未確定)",
    milk = "MILK", markers = "マーカー遺伝子", cellchat = "CellChat", cellchat_cmp = "CellChat (条件間の比較)",
    de = "発現差 (疑似バルク)", comp = "細胞組成の比較", gsea = "GSEA", score_used = "遺伝子セットのスコア",
    board = "図版")
  have <- names(items)[names(items) %in% names(st)]
  if ("focus_stack" %in% have && !length(st$focus_stack)) have <- setdiff(have, "focus_stack")
  if ("board" %in% have && !length(st$board)) have <- setdiff(have, "board")
  n <- if (!is.null(st$obj)) ncol(st$obj) else if (!is.null(st$raw)) ncol(st$raw) else NA
  sprintf("%s に保存 (v%s)。%s細胞。内容: %s", format(s$saved, "%Y-%m-%d %H:%M"), s$version,
          if (is.na(n)) "?" else format(n, big.mark = ","), paste(items[have], collapse = "、"))
}

default_session_dir <- function() {
  home <- path.expand("~")
  docs <- file.path(home, "Documents")
  file.path(if (dir.exists(docs)) docs else home, "seuratMilkGUI")
}
