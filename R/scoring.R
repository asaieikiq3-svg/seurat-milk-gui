# Gene set scoring per cell, and comparison of scores between conditions.

scoring_methods <- c(
  "UCell (Andreatta & Carmona 2021、順位に基づく)" = "UCell",
  "Seurat AddModuleScore (Tirosh et al. 2016)" = "Seurat"
)

# Column-safe name for a gene set score.
score_column <- function(name) paste0("score_", gsub("[^A-Za-z0-9]+", "_", name))

#' Score gene sets per cell.
#'
#' UCell scores are based on gene ranks within each cell (0-1) and do not
#' depend on the other cells in the data, so they are comparable between
#' subsets and datasets. AddModuleScore subtracts the mean of control genes
#' with similar expression and is relative to the cells in the object.
#' @param sets Named list of gene vectors (matched case-insensitively).
#' @return list(obj = object with score_* columns, used = data.frame of
#'   genes found per set)
score_gene_sets <- function(obj, sets, method = c("UCell", "Seurat"), min_genes = 3, seed = 1) {
  method <- match.arg(method)
  if (!length(sets)) stop("遺伝子セットを選んでください。")
  found <- lapply(sets, function(g) match_genes(g, rownames(obj))$found)
  used <- data.frame(set = names(sets), column = score_column(names(sets)),
                     genes_in_set = lengths(sets), genes_found = lengths(found),
                     stringsAsFactors = FALSE)
  ok <- lengths(found) >= min_genes
  if (!any(ok)) stop(sprintf("データ中に%d遺伝子以上見つかる遺伝子セットがありません。", min_genes))
  found <- found[ok]
  cols <- score_column(names(found))
  if (method == "UCell") {
    if (!requireNamespace("UCell", quietly = TRUE)) {
      stop('UCell がインストールされていません。Rで次を実行してから、Rを再起動してください:\nBiocManager::install("UCell")')
    }
    names(found) <- cols
    tmp <- suppressWarnings(UCell::AddModuleScore_UCell(obj, features = found, name = "", ncores = 1))
    sc <- tmp[[]][, cols, drop = FALSE]
  } else {
    # default: 100 control genes from each of 24 expression bins; fewer for
    # small gene panels, where the default cannot be sampled
    ctrl <- max(5, min(100, floor(nrow(obj) / 24 / 2)))
    tmp <- suppressWarnings(Seurat::AddModuleScore(obj, features = unname(found), name = "SMGset", seed = seed, ctrl = ctrl))
    sc <- tmp[[]][, paste0("SMGset", seq_along(found)), drop = FALSE]
    colnames(sc) <- cols
  }
  for (cl in cols) obj[[cl]] <- sc[[cl]]
  used$status <- ifelse(ok, "OK", sprintf("省略 (%d遺伝子未満)", min_genes))
  list(obj = obj, used = used, method = method)
}

#' Distribution of a score per group (violin + box), optionally split.
score_violin <- function(obj, column, group_by, split_by = NULL, title = NULL) {
  df <- data.frame(score = obj[[column, drop = TRUE]], group = as.character(obj[[group_by, drop = TRUE]]))
  keep <- !is.na(df$group) & nzchar(df$group)
  if (!is.null(split_by) && nzchar(split_by)) df$split <- factor(obj[[split_by, drop = TRUE]])
  df <- df[keep, , drop = FALSE]
  df$group <- factor(df$group)
  aes_fill <- if (!is.null(split_by) && nzchar(split_by)) {
    ggplot2::aes(x = .data$group, y = .data$score, fill = .data$split)
  } else ggplot2::aes(x = .data$group, y = .data$score, fill = .data$group)
  p <- ggplot2::ggplot(df, aes_fill) +
    ggplot2::geom_violin(scale = "width", linewidth = 0.2, position = ggplot2::position_dodge(0.9)) +
    ggplot2::geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", position = ggplot2::position_dodge(0.9)) +
    ggplot2::labs(x = NULL, y = "Score", title = title, fill = NULL) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  if (is.null(split_by) || !nzchar(split_by)) p <- p + ggplot2::theme(legend.position = "none")
  p
}

#' Mean score of several sets per group (z-scored per set).
score_heatmap <- function(obj, columns, group_by, labels = columns) {
  g <- droplevels(factor(obj[[group_by, drop = TRUE]]))
  m <- sapply(columns, function(cl) tapply(obj[[cl, drop = TRUE]], g, mean))
  m <- matrix(m, nrow = nlevels(g), dimnames = list(levels(g), labels))
  z <- scale(m); z[is.na(z)] <- 0
  df <- data.frame(group = factor(rep(rownames(z), ncol(z)), levels = rownames(z)),
                   set = factor(rep(colnames(z), each = nrow(z)), levels = rev(colnames(z))), z = as.vector(z))
  ggplot2::ggplot(df, ggplot2::aes(x = .data$group, y = .data$set, fill = .data$z)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient2(low = "#2C7FB8", mid = "white", high = "#D7301F", name = "z-score") +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

#' Compare a score between conditions with samples as replicates.
#'
#' The mean score per sample (within each group) is compared with a Welch
#' t-test and a Wilcoxon rank-sum test; FDR across groups (Benjamini-Hochberg).
score_compare <- function(obj, column, group_col, ref, test, sample_col = "sample",
                          condition_col = "condition", min_cells = 10) {
  design <- design_table(obj, sample_col, condition_col)
  probs <- check_design(design, ref, test)
  if (length(probs)) stop(paste(probs, collapse = "\n"))
  m <- obj[[]]
  m <- m[as.character(m[[sample_col]]) %in% design$sample[design$condition %in% c(ref, test)], , drop = FALSE]
  key <- paste(m[[group_col]], m[[sample_col]], sep = "\r")
  agg <- data.frame(key = names(tapply(m[[column]], key, mean)),
                    score = as.numeric(tapply(m[[column]], key, mean)),
                    cells = as.integer(table(key)[names(tapply(m[[column]], key, mean))]))
  parts <- do.call(rbind, strsplit(agg$key, "\r", fixed = TRUE))
  agg$group <- parts[, 1]; agg$sample <- parts[, 2]
  agg$condition <- factor(design$condition[match(agg$sample, design$sample)], levels = c(ref, test))
  agg <- agg[agg$cells >= min_cells & nzchar(agg$group), c("group", "sample", "condition", "cells", "score")]
  stats <- do.call(rbind, lapply(split(agg, agg$group), function(d) {
    a <- d$score[d$condition == ref]; b <- d$score[d$condition == test]
    ok <- length(a) >= 2 && length(b) >= 2
    data.frame(group = d$group[1], n_ref = length(a), n_test = length(b),
               mean_ref = mean(a), mean_test = mean(b), diff = mean(b) - mean(a),
               p_t = if (ok) tryCatch(stats::t.test(b, a)$p.value, error = function(e) NA) else NA,
               p_wilcox = if (ok) suppressWarnings(stats::wilcox.test(b, a)$p.value) else NA)
  }))
  stats$fdr_t <- stats::p.adjust(stats$p_t, "BH")
  rownames(stats) <- NULL
  list(per_sample = agg, stats = stats[order(stats$p_t), ], ref = ref, test = test, column = column)
}

#' Per-sample mean scores by condition, one panel per group.
score_compare_plot <- function(sc, title = NULL, testable_only = TRUE) {
  d <- sc$per_sample
  if (testable_only) {
    ok <- sc$stats$group[!is.na(sc$stats$p_t)]
    if (!length(ok)) stop("各条件2サンプル以上ある細胞型がありません。")
    d <- d[d$group %in% ok, , drop = FALSE]
    sc$stats <- sc$stats[sc$stats$group %in% ok, , drop = FALSE]
  }
  lab <- stats::setNames(sprintf("%s\nFDR = %s", sc$stats$group,
                                 ifelse(is.na(sc$stats$fdr_t), "NA", formatC(sc$stats$fdr_t, digits = 2, format = "g"))),
                         sc$stats$group)
  d$panel <- factor(lab[d$group], levels = lab)
  ggplot2::ggplot(d, ggplot2::aes(x = .data$condition, y = .data$score, color = .data$condition)) +
    ggplot2::geom_boxplot(outlier.shape = NA, color = "grey50", width = 0.6) +
    ggplot2::geom_point(size = 2.5, position = ggplot2::position_jitter(width = 0.1, height = 0, seed = 1)) +
    ggplot2::facet_wrap(~ panel, scales = "free_y") +
    ggplot2::labs(x = NULL, y = "Mean score per sample", title = title) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(legend.position = "none", strip.text = ggplot2::element_text(size = 8))
}
