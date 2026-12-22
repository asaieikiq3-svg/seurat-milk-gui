# Reference-based annotation with SingleR (Aran et al., Nat Immunol 2019).
# Mouse references come from celldex: ImmGen (sorted mouse immune and stromal
# populations, fine labels) and MouseRNAseqData (bulk tissues, broad labels).

singler_references <- c(
  "ImmGen (マウス免疫・間質、詳細)" = "ImmGen",
  "MouseRNAseq (マウス組織、大分類)" = "MouseRNAseq"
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
  pred <- SingleR::SingleR(test = data[common, , drop = FALSE], ref = ref[common, ],
                           labels = SummarizedExperiment::colData(ref)[[label_col]])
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
