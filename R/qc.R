# Quality control: metrics, threshold suggestions, filtering.
# Labels drawn inside plots are English so exported PDFs render on any system.

qc_metrics <- c("nFeature_RNA", "nCount_RNA", "percent.mt")

qc_labels <- c(
  nFeature_RNA = "Genes per cell (nFeature_RNA)",
  nCount_RNA = "UMIs per cell (nCount_RNA)",
  percent.mt = "Mitochondrial reads % (percent.mt)"
)

#' Detect the mitochondrial gene prefix ("MT-" for human, "mt-" for mouse).
detect_mt_pattern <- function(genes) {
  if (any(grepl("^MT-", genes))) return("^MT-")
  if (any(grepl("^mt-", genes))) return("^mt-")
  if (any(grepl("^Mt-", genes))) return("^Mt-")
  "^MT-"
}

#' Add percent.mt (and make sure nFeature/nCount exist).
add_qc_metrics <- function(obj, mt_pattern = NULL) {
  if (is.null(mt_pattern)) mt_pattern <- detect_mt_pattern(rownames(obj))
  obj[["percent.mt"]] <- Seurat::PercentageFeatureSet(obj, pattern = mt_pattern)
  obj@misc$mt_pattern <- mt_pattern
  obj
}

#' Suggest thresholds per sample using median +/- n MADs.
#'
#' nFeature and nCount are evaluated on log10 scale (their distributions are
#' right-skewed); percent.mt only gets an upper bound.
#' @return data.frame with one row per sample and min/max columns per metric.
suggest_thresholds <- function(meta, n_mad = 3, sample_col = "sample") {
  samples <- if (sample_col %in% colnames(meta)) as.character(meta[[sample_col]]) else rep("all", nrow(meta))
  rows <- lapply(split(seq_len(nrow(meta)), samples), function(i) {
    lf <- log10(pmax(meta$nFeature_RNA[i], 1))
    lc <- log10(pmax(meta$nCount_RNA[i], 1))
    mt <- meta$percent.mt[i]
    data.frame(
      nFeature_RNA_min = floor(10^(stats::median(lf) - n_mad * stats::mad(lf))),
      nFeature_RNA_max = ceiling(10^(stats::median(lf) + n_mad * stats::mad(lf))),
      nCount_RNA_min = floor(10^(stats::median(lc) - n_mad * stats::mad(lc))),
      nCount_RNA_max = ceiling(10^(stats::median(lc) + n_mad * stats::mad(lc))),
      percent.mt_min = 0,
      percent.mt_max = round(min(100, stats::median(mt) + n_mad * stats::mad(mt)), 1)
    )
  })
  out <- do.call(rbind, rows)
  out <- cbind(sample = names(rows), out)
  rownames(out) <- NULL
  out
}

#' Default thresholds that keep every cell (used as the initial UI state).
full_range_thresholds <- function(meta, sample_col = "sample") {
  samples <- if (sample_col %in% colnames(meta)) sort(unique(as.character(meta[[sample_col]]))) else "all"
  data.frame(
    sample = samples,
    nFeature_RNA_min = 0, nFeature_RNA_max = max(meta$nFeature_RNA),
    nCount_RNA_min = 0, nCount_RNA_max = max(meta$nCount_RNA),
    percent.mt_min = 0, percent.mt_max = 100
  )
}

#' Logical vector: which cells pass the per-sample thresholds.
qc_pass <- function(meta, thresholds, sample_col = "sample") {
  samples <- if (sample_col %in% colnames(meta)) as.character(meta[[sample_col]]) else rep("all", nrow(meta))
  th <- thresholds[match(samples, thresholds$sample), , drop = FALSE]
  if (anyNA(th$sample)) stop("閾値が設定されていないサンプルがあります。")
  pass <- rep(TRUE, nrow(meta))
  for (m in qc_metrics) {
    v <- meta[[m]]
    pass <- pass & v >= th[[paste0(m, "_min")]] & v <= th[[paste0(m, "_max")]]
  }
  pass
}

#' Per-sample counts of cells before/after QC.
qc_summary <- function(meta, thresholds, sample_col = "sample") {
  pass <- qc_pass(meta, thresholds, sample_col)
  samples <- if (sample_col %in% colnames(meta)) as.character(meta[[sample_col]]) else rep("all", nrow(meta))
  tab <- data.frame(
    sample = sort(unique(samples)),
    stringsAsFactors = FALSE
  )
  tab$before <- as.integer(table(samples)[tab$sample])
  tab$after <- as.integer(tapply(pass, samples, sum)[tab$sample])
  tab$removed_pct <- round(100 * (1 - tab$after / tab$before), 1)
  tab
}

#' Subset the object to cells that pass QC.
apply_qc <- function(obj, thresholds, sample_col = "sample") {
  pass <- qc_pass(obj[[]], thresholds, sample_col)
  if (!any(pass)) stop("QCを通過する細胞がありません。閾値を見直してください。")
  obj <- obj[, pass]
  obj@misc$qc_thresholds <- thresholds
  obj
}

# R code equivalent of the chosen thresholds, for the exported script.
qc_code <- function(thresholds, mt_pattern) {
  th <- thresholds
  lines <- c(
    sprintf('obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "%s")', mt_pattern),
    "qc <- data.frame(",
    sprintf("  sample = c(%s),", paste0('"', th$sample, '"', collapse = ", ")),
    unlist(lapply(qc_metrics, function(m) c(
      sprintf("  %s_min = c(%s),", m, paste(th[[paste0(m, "_min")]], collapse = ", ")),
      sprintf("  %s_max = c(%s),", m, paste(th[[paste0(m, "_max")]], collapse = ", "))
    ))),
    "  check.names = FALSE)",
    "th <- qc[match(obj$sample, qc$sample), ]",
    "keep <- with(obj[[]],",
    "  nFeature_RNA >= th$nFeature_RNA_min & nFeature_RNA <= th$nFeature_RNA_max &",
    "  nCount_RNA >= th$nCount_RNA_min & nCount_RNA <= th$nCount_RNA_max &",
    "  percent.mt >= th$percent.mt_min & percent.mt <= th$percent.mt_max)",
    "obj <- obj[, keep]"
  )
  lines
}
