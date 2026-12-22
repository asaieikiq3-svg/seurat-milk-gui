# Reference-based annotation with SingleR (Aran et al., Nat Immunol 2019).
# Mouse references come from celldex: ImmGen (sorted mouse immune and stromal
# populations, fine labels) and MouseRNAseqData (bulk tissues, broad labels).

singler_references <- c(
  "ImmGen (マウス免疫・間質、詳細)" = "ImmGen",
  "MouseRNAseq (マウス組織、大分類)" = "MouseRNAseq",
  "自分の参照データ (Seurat .rds)" = "custom"
)

singler_available <- function() {
  requireNamespace("SingleR", quietly = TRUE) && requireNamespace("celldex", quietly = TRUE)
}

singler_install_hint <- function() {
  paste0("SingleR / celldex がインストールされていません。Rで次を実行してから、Rを再起動してください:\n",
         'install.packages("BiocManager")\n',
         'BiocManager::install(c("SingleR", "celldex"))')
}

# Cache references in memory for the session (celldex also caches on disk).
.ref_cache <- new.env(parent = emptyenv())

#' Load a celldex reference ("ImmGen" or "MouseRNAseq").
load_singler_reference <- function(name = c("ImmGen", "MouseRNAseq")) {
  name <- match.arg(name)
  if (!singler_available()) stop(singler_install_hint())
  if (!is.null(.ref_cache[[name]])) return(.ref_cache[[name]])
  ref <- switch(name,
    ImmGen = celldex::ImmGenData(),
    MouseRNAseq = celldex::MouseRNAseqData())
  .ref_cache[[name]] <- ref
  ref
}

#' Run SingleR per cell and summarise per group.
#'
#' @param ref A reference (SummarizedExperiment with a "logcounts" assay and
#'   label columns) or the name of a celldex reference.
#' @param label_col Column of the reference to use ("label.main" or
#'   "label.fine").
#' @return list(cells = per-cell data.frame, clusters = per-group summary)
run_singler <- function(obj, groups, ref = "ImmGen", label_col = "label.fine") {
  # celldex is only needed for the built-in references
  if (!requireNamespace("SingleR", quietly = TRUE)) stop(singler_install_hint())
  if (is.character(ref)) ref <- load_singler_reference(ref)
  if (!label_col %in% colnames(SummarizedExperiment::colData(ref))) {
    stop(sprintf("参照データに列 '%s' がありません。", label_col))
  }
  data <- get_norm_data(obj)
  common <- intersect(rownames(data), rownames(ref))
  if (length(common) < 500) {
    stop(sprintf("参照データと共通の遺伝子が %d 個しかありません。生物種(マウス)を確認してください。", length(common)))
  }
  # Pseudo-bulk the reference per label for large single-cell references
  # (SingleR's aggr.ref), which keeps run time manageable.
  big <- ncol(ref) > 5000
  pred <- SingleR::SingleR(test = data[common, , drop = FALSE], ref = ref[common, ],
                           labels = SummarizedExperiment::colData(ref)[[label_col]],
                           # "wilcox" suits single-cell references but needs scran
                           de.method = if (ncol(ref) > 500 && requireNamespace("scran", quietly = TRUE)) "wilcox" else "classic",
                           aggr.ref = big)
  cells <- data.frame(
    cell = colnames(obj),
    label = pred$labels,
    pruned = pred$pruned.labels,
    delta = pred$delta.next,
    stringsAsFactors = FALSE
  )
  list(cells = cells, clusters = summarise_labels(groups, cells$pruned))
}

#' Majority label per group, with its share among confidently labelled cells.
summarise_labels <- function(groups, labels, top_n = 3) {
  groups <- droplevels(factor(groups))
  rows <- lapply(levels(groups), function(g) {
    lab <- labels[groups == g]
    n <- length(lab)
    lab <- lab[!is.na(lab)]
    if (length(lab) == 0) {
      return(data.frame(group = g, singler = "(判定保留)", singler_pct = 0,
                        singler_top = "", singler_unassigned_pct = 100, stringsAsFactors = FALSE))
    }
    tab <- sort(table(lab), decreasing = TRUE)
    pct <- round(100 * tab / sum(tab))
    data.frame(
      group = g,
      singler = names(tab)[1],
      singler_pct = as.numeric(pct[1]),
      singler_top = paste(sprintf("%s (%d%%)", names(utils::head(pct, top_n)), utils::head(pct, top_n)), collapse = "; "),
      singler_unassigned_pct = round(100 * (1 - length(lab) / n)),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

#' Build a SingleR reference from an annotated Seurat object (e.g. a published
#' stromal atlas).
#'
#' @param ref_obj Seurat object or path to an .rds file.
#' @param label_col Metadata column with the cell type labels.
#' @param min_cells Labels with fewer cells are dropped.
#' @return SummarizedExperiment with a "logcounts" assay and `label` column.
seurat_to_reference <- function(ref_obj, label_col, min_cells = 10) {
  if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) stop(singler_install_hint())
  if (is.character(ref_obj)) ref_obj <- readRDS(ref_obj)
  if (!methods::is(ref_obj, "Seurat")) stop("参照データが Seurat オブジェクトではありません。")
  if (!label_col %in% colnames(ref_obj[[]])) stop(sprintf("参照データに列 '%s' がありません。", label_col))
  if ("RNA" %in% SeuratObject::Assays(ref_obj)) SeuratObject::DefaultAssay(ref_obj) <- "RNA"
  ref_obj <- join_layers_if_needed(ref_obj)
  lab <- as.character(ref_obj[[label_col, drop = TRUE]])
  keep <- !is.na(lab) & nzchar(lab)
  tab <- table(lab[keep])
  keep <- keep & lab %in% names(tab)[tab >= min_cells]
  if (length(unique(lab[keep])) < 2) stop("細胞数が十分なラベルが2つ以上必要です。")
  data <- get_norm_data(ref_obj)
  if (max(data[, which(keep)[1:min(50, sum(keep))]]) > 50) {
    ref_obj <- Seurat::NormalizeData(ref_obj, verbose = FALSE)   # data slot held raw counts
    data <- get_norm_data(ref_obj)
  }
  SummarizedExperiment::SummarizedExperiment(
    list(logcounts = data[, keep, drop = FALSE]),
    colData = S4Vectors::DataFrame(label = lab[keep]))
}

#' Label columns of a Seurat object that look like cell type annotations.
reference_label_columns <- function(ref_obj) {
  m <- ref_obj[[]]
  cols <- names(m)[vapply(m, function(x) (is.character(x) || is.factor(x)) && length(unique(x)) >= 2 &&
                            length(unique(x)) <= 200, logical(1))]
  strong <- grepl("type|annot|label|subset", cols, ignore.case = TRUE)
  weak <- !strong & grepl("cluster|ident|res\\.", cols, ignore.case = TRUE)
  c(cols[strong], cols[!strong & !weak], cols[weak])
}
