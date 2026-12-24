# Comparisons between conditions (e.g. WT vs KO) that respect biological
# replicates: pseudo-bulk differential expression, cell-type composition and
# gene set enrichment.
#
# Cells from the same sample are not independent replicates. Testing cells
# directly inflates false positives (Squair et al., Nat Commun 2021), so counts
# are summed per sample and cell type ("pseudo-bulk") and tested with bulk
# RNA-seq methods.

#' Samples per condition (the design that comparisons rely on).
design_table <- function(obj, sample_col = "sample", condition_col = "condition") {
  m <- obj[[]]
  if (!all(c(sample_col, condition_col) %in% names(m))) stop("サンプルまたは条件の列がありません。")
  s <- unique(data.frame(sample = as.character(m[[sample_col]]), condition = as.character(m[[condition_col]])))
  dup <- s$sample[duplicated(s$sample)]
  if (length(dup)) stop(sprintf("1つのサンプルに複数の条件が付いています: %s", paste(unique(dup), collapse = ", ")))
  s$cells <- as.integer(table(m[[sample_col]])[s$sample])
  s[order(s$condition, s$sample), ]
}

#' Check that a two-condition comparison is possible.
#' @return character vector of problems (empty when fine).
check_design <- function(design, ref, test, min_samples = 2) {
  msg <- character(0)
  n <- table(design$condition)
  for (cnd in c(ref, test)) {
    k <- if (cnd %in% names(n)) n[[cnd]] else 0
    if (k < min_samples) msg <- c(msg, sprintf("条件「%s」のサンプルが %d 個です (%d 個以上必要)。", cnd, k, min_samples))
  }
  if (identical(ref, test)) msg <- c(msg, "比較する2つの条件が同じです。")
  msg
}

#' Sum raw counts per sample within each group.
#'
#' @return list(counts = list per group of genes x samples matrices,
#'   ncells = groups x samples table)
pseudobulk_counts <- function(obj, group_col, sample_col = "sample", groups = NULL) {
  cnt <- if (exists("LayerData", envir = asNamespace("SeuratObject"))) {
    SeuratObject::LayerData(obj, assay = if ("RNA" %in% SeuratObject::Assays(obj)) "RNA" else NULL, layer = "counts")
  } else SeuratObject::GetAssayData(obj, slot = "counts")
  g <- as.character(obj[[group_col, drop = TRUE]])
  s <- as.character(obj[[sample_col, drop = TRUE]])
  g[!is.na(g) & !nzchar(g)] <- NA          # empty labels cannot be indexed
  if (is.null(groups)) groups <- sort(unique(g[!is.na(g)]))
  out <- list()
  for (gr in groups) {
    idx <- which(g == gr)
    if (!length(idx)) next
    f <- factor(s[idx])
    ind <- Matrix::sparseMatrix(i = seq_along(idx), j = as.integer(f), x = 1, dims = c(length(idx), nlevels(f)))
    m <- as.matrix(cnt[, idx, drop = FALSE] %*% ind)
    colnames(m) <- levels(f)
    out[[gr]] <- m
  }
  ncells <- unclass(table(group = g, sample = s))
  list(counts = out, ncells = ncells)
}

de_methods <- c("edgeR quasi-likelihood (Chen et al. 2016)" = "edgeR",
                "limma-voom + sample weights (Law et al. 2014)" = "limma",
                "DESeq2 LRT (Love et al. 2014)" = "DESeq2")

de_available <- function(method) {
  switch(method, DESeq2 = requireNamespace("DESeq2", quietly = TRUE), edgeR = requireNamespace("edgeR", quietly = TRUE),
         limma = requireNamespace("limma", quietly = TRUE) && requireNamespace("edgeR", quietly = TRUE), FALSE)
}

de_install_hint <- function(method) {
  sprintf('%s がインストールされていません。Rで次を実行してから、Rを再起動してください:\ninstall.packages("BiocManager")\nBiocManager::install("%s")',
          method, method)
}

# One pseudo-bulk test. counts: genes x samples; cond: factor (ref first).
.de_one <- function(counts, cond, method) {
  if (method == "DESeq2") {
    cd <- data.frame(condition = cond, row.names = colnames(counts))
    dds <- DESeq2::DESeqDataSetFromMatrix(round(counts), cd, design = ~ condition)
    keep <- rowSums(DESeq2::counts(dds) >= 10) >= min(table(cond))
    dds <- dds[keep, ]
    # LRT, as in the pseudo-bulk benchmark of Squair et al. 2021
    note <- ""
    dds <- tryCatch(suppressMessages(DESeq2::DESeq(dds, test = "LRT", reduced = ~ 1, quiet = TRUE)),
      error = function(e) {
        if (!grepl("dispersion estimates are within 2 orders", conditionMessage(e))) stop(e)
        # Too little variation between samples to fit the dispersion trend:
        # use the gene-wise estimates, as recommended by DESeq2.
        note <<- "遺伝子ごとの分散推定値を使用 (DESeq2の推奨する代替法)"
        d <- suppressMessages(DESeq2::estimateSizeFactors(dds))
        d <- suppressMessages(DESeq2::estimateDispersionsGeneEst(d))
        DESeq2::dispersions(d) <- S4Vectors::mcols(d)$dispGeneEst
        suppressMessages(DESeq2::nbinomLRT(d, reduced = ~ 1, quiet = TRUE))
      })
    r <- as.data.frame(DESeq2::results(dds, contrast = c("condition", levels(cond)[2], levels(cond)[1])))
    out <- data.frame(gene = rownames(r), log2FC = r$log2FoldChange, mean_expr = log2(r$baseMean + 1),
                      stat = sign(r$log2FoldChange) * sqrt(pmax(r$stat, 0)), pvalue = r$pvalue, padj = r$padj,
                      stringsAsFactors = FALSE)
    attr(out, "note") <- note
    out
  } else if (method == "limma") {
    y <- edgeR::DGEList(counts, group = cond)
    keep <- edgeR::filterByExpr(y, group = cond)
    y <- edgeR::calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
    design <- stats::model.matrix(~ cond)
    # sample quality weights down-weight outlier samples
    v <- limma::voomWithQualityWeights(y, design)
    fit <- limma::eBayes(limma::lmFit(v, design), robust = TRUE)
    t <- limma::topTable(fit, coef = 2, number = Inf, sort.by = "none")
    data.frame(gene = rownames(t), log2FC = t$logFC, mean_expr = t$AveExpr,
               stat = t$t, pvalue = t$P.Value, padj = t$adj.P.Val, stringsAsFactors = FALSE)
  } else {
    y <- edgeR::DGEList(counts, group = cond)
    keep <- edgeR::filterByExpr(y, group = cond)
    y <- edgeR::calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
    design <- stats::model.matrix(~ cond)
    y <- edgeR::estimateDisp(y, design)
    fit <- edgeR::glmQLFit(y, design)
    t <- edgeR::topTags(edgeR::glmQLFTest(fit, coef = 2), n = Inf, sort.by = "none")$table
    data.frame(gene = rownames(t), log2FC = t$logFC, mean_expr = t$logCPM,
               stat = sign(t$logFC) * sqrt(t$F), pvalue = t$PValue, padj = t$FDR, stringsAsFactors = FALSE)
  }
}

#' Pseudo-bulk differential expression between two conditions, per group.
#'
#' @param group_col Cell type / cluster column; each group is tested separately.
#' @param ref,test Condition values; log2FC is test vs ref.
#' @param min_cells A sample contributes to a group only with this many cells.
#' @return list(results = long data.frame, summary = per-group data.frame,
#'   logcpm = list per group of log-CPM matrices for plotting, design)
pseudobulk_de <- function(obj, group_col, ref, test, sample_col = "sample", condition_col = "condition",
                          groups = NULL, method = c("edgeR", "limma", "DESeq2"), min_cells = 10, min_samples = 2,
                          progress = NULL) {
  method <- match.arg(method)
  if (!de_available(method)) stop(de_install_hint(method))
  design <- design_table(obj, sample_col, condition_col)
  probs <- check_design(design, ref, test, min_samples)
  if (length(probs)) stop(paste(probs, collapse = "\n"))
  design <- design[design$condition %in% c(ref, test), ]
  obj <- obj[, as.character(obj[[sample_col, drop = TRUE]]) %in% design$sample]
  pb <- pseudobulk_counts(obj, group_col, sample_col, groups)
  res <- list(); summ <- list(); lcpm <- list()
  for (gr in names(pb$counts)) {
    if (is.function(progress)) progress(gr, 1 / length(pb$counts))
    m <- pb$counts[[gr]]
    nc <- pb$ncells[gr, colnames(m)]
    m <- m[, nc >= min_cells, drop = FALSE]
    cond <- factor(design$condition[match(colnames(m), design$sample)], levels = c(ref, test))
    n_ref <- sum(cond == ref); n_test <- sum(cond == test)
    row <- data.frame(group = gr, samples_ref = n_ref, samples_test = n_test,
                      cells = sum(nc[nc >= min_cells]), n_up = NA_integer_, n_down = NA_integer_,
                      status = "", stringsAsFactors = FALSE)
    if (n_ref < min_samples || n_test < min_samples) {
      row$status <- sprintf("省略: %d細胞以上のサンプルが不足 (%s %d / %s %d)", min_cells, ref, n_ref, test, n_test)
    } else {
      r <- tryCatch(.de_one(m, cond, method), error = function(e) e)
      if (inherits(r, "error")) {
        row$status <- paste("エラー:", conditionMessage(r))
      } else {
        r$group <- gr
        res[[gr]] <- r
        row$n_up <- sum(r$padj < 0.05 & r$log2FC > 0, na.rm = TRUE)
        row$n_down <- sum(r$padj < 0.05 & r$log2FC < 0, na.rm = TRUE)
        nt <- attr(r, "note")
        row$status <- if (is.null(nt) || !nzchar(nt)) "OK" else paste0("OK (", nt, ")")
        lib <- colSums(m)
        lcpm[[gr]] <- log2(t(t(m) / lib) * 1e6 + 1)
      }
    }
    summ[[gr]] <- row
  }
  results <- if (length(res)) do.call(rbind, res) else data.frame()
  rownames(results) <- NULL
  if (nrow(results)) results <- results[order(results$group, results$padj, -abs(results$log2FC)), ]
  summary <- do.call(rbind, summ); rownames(summary) <- NULL
  list(results = results, summary = summary, logcpm = lcpm, design = design,
       ref = ref, test = test, method = method, group_col = group_col)
}

#' Volcano plot for one group of a pseudo-bulk result.
de_volcano <- function(de, group, fc_cut = 0.5, p_cut = 0.05, label_n = 15) {
  r <- de$results[de$results$group == group, , drop = FALSE]
  if (!nrow(r)) stop("このグループの結果がありません。")
  r <- r[!is.na(r$padj), ]
  volcano_plot(data.frame(gene = r$gene, avg_log2FC = r$log2FC, p_val_adj = r$padj),
               label_n = label_n, fc_cut = fc_cut, p_cut = p_cut,
               title = sprintf("%s: %s vs %s (pseudo-bulk %s)", group, de$test, de$ref, de$method))
}

#' Number of DE genes per group.
de_summary_plot <- function(de) {
  s <- de$summary[startsWith(de$summary$status, "OK"), , drop = FALSE]
  if (!nrow(s)) stop("検定できたグループがありません。")
  df <- rbind(data.frame(group = s$group, dir = "up", n = s$n_up),
              data.frame(group = s$group, dir = "down", n = -s$n_down))
  ord <- s$group[order(s$n_up + s$n_down)]
  ggplot2::ggplot(df, ggplot2::aes(x = factor(.data$group, levels = ord), y = .data$n, fill = .data$dir)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_hline(yintercept = 0, color = "grey40") +
    ggplot2::scale_fill_manual(values = c(up = "#D7301F", down = "#2C7FB8"),
                               labels = c(up = paste("Up in", de$test), down = paste("Down in", de$test)), name = NULL) +
    ggplot2::scale_y_continuous(labels = abs) +
    ggplot2::coord_flip() +
    ggplot2::labs(x = NULL, y = "DE genes (adjusted p < 0.05)") +
    ggplot2::theme_minimal(base_size = 11)
}

#' Heatmap of the top DE genes of one group across its pseudo-bulk samples.
de_heatmap <- function(de, group, n = 30) {
  r <- de$results[de$results$group == group & !is.na(de$results$padj), , drop = FALSE]
  r <- utils::head(r[order(r$padj), ], n)
  if (!nrow(r)) stop("このグループに有意な遺伝子がありません。")
  m <- de$logcpm[[group]][r$gene, , drop = FALSE]
  cond <- de$design$condition[match(colnames(m), de$design$sample)]
  m <- m[, order(factor(cond, levels = c(de$ref, de$test))), drop = FALSE]
  z <- t(scale(t(m))); z[is.na(z)] <- 0
  df <- data.frame(gene = factor(rep(rownames(z), ncol(z)), levels = rev(rownames(z))),
                   sample = factor(rep(colnames(z), each = nrow(z)), levels = colnames(z)), z = as.vector(z))
  cond_df <- data.frame(sample = factor(colnames(z), levels = colnames(z)),
                        condition = de$design$condition[match(colnames(z), de$design$sample)])
  ggplot2::ggplot(df, ggplot2::aes(x = .data$sample, y = .data$gene, fill = .data$z)) +
    ggplot2::geom_tile() +
    ggplot2::geom_tile(data = cond_df, ggplot2::aes(x = .data$sample, y = nrow(z) + 1, fill = NULL, color = .data$condition),
                       inherit.aes = FALSE, height = 0.6, linewidth = 2) +
    ggplot2::scale_fill_gradient2(low = "#2C7FB8", mid = "white", high = "#D7301F", name = "z-score (log CPM)") +
    ggplot2::labs(x = NULL, y = NULL, color = "Condition", title = sprintf("%s: top %d DE genes", group, nrow(r))) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.text.y = ggplot2::element_text(face = "italic"),
                   axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

#' Expression of one gene per pseudo-bulk sample, by condition.
de_gene_plot <- function(de, group, gene) {
  m <- de$logcpm[[group]]
  if (is.null(m) || !gene %in% rownames(m)) stop("このグループでは、この遺伝子の値がありません。")
  df <- data.frame(sample = colnames(m), value = m[gene, ],
                   condition = factor(de$design$condition[match(colnames(m), de$design$sample)], levels = c(de$ref, de$test)))
  r <- de$results[de$results$group == group & de$results$gene == gene, ]
  ggplot2::ggplot(df, ggplot2::aes(x = .data$condition, y = .data$value, color = .data$condition)) +
    ggplot2::geom_boxplot(outlier.shape = NA, width = 0.5, color = "grey40") +
    ggplot2::geom_point(size = 3, position = ggplot2::position_jitter(width = 0.1, height = 0, seed = 1)) +
    ggplot2::labs(x = NULL, y = "log2 CPM (pseudo-bulk)",
                  title = sprintf("%s in %s", gene, group),
                  subtitle = if (nrow(r)) sprintf("log2FC %.2f, adjusted p %.2g", r$log2FC[1], r$padj[1]) else NULL) +
    ggplot2::theme_bw(base_size = 11) + ggplot2::theme(legend.position = "none",
                                                       plot.title = ggplot2::element_text(face = "italic"))
}

# ---------------------------------------------------------------------------
# Cell-type composition

#' Differences in cell-type proportions between conditions with propeller
#' (Phipson et al., Bioinformatics 2022): proportions per sample are
#' transformed (arcsin square root or logit) and tested with limma; samples
#' are the replicates.
composition_test <- function(obj, group_col, sample_col = "sample", condition_col = "condition",
                             conditions = NULL, transform = c("asin", "logit")) {
  transform <- match.arg(transform)
  if (!requireNamespace("speckle", quietly = TRUE) || !requireNamespace("limma", quietly = TRUE)) {
    stop('speckle がインストールされていません。Rで次を実行してから、Rを再起動してください:\ninstall.packages("BiocManager")\nBiocManager::install(c("speckle", "limma"))')
  }
  design <- design_table(obj, sample_col, condition_col)
  if (!is.null(conditions)) design <- design[design$condition %in% conditions, ]
  n <- table(design$condition)
  if (length(n) < 2) stop("条件が2つ以上必要です。")
  if (any(n < 2)) stop(sprintf("各条件に2サンプル以上必要です (%s)。", paste(names(n), n, sep = ": ", collapse = ", ")))
  lab <- as.character(obj[[group_col, drop = TRUE]])
  keep <- as.character(obj[[sample_col, drop = TRUE]]) %in% design$sample & !is.na(lab) & nzchar(lab)
  cl <- as.character(obj[[group_col, drop = TRUE]])[keep]
  smp <- as.character(obj[[sample_col, drop = TRUE]])[keep]
  grp <- design$condition[match(smp, design$sample)]
  res <- suppressMessages(speckle::propeller(clusters = cl, sample = smp, group = grp, transform = transform))
  res <- as.data.frame(res)
  res$group <- rownames(res)
  props <- as.data.frame(table(sample = smp, group = cl))
  tot <- tapply(props$Freq, props$sample, sum)
  props$prop <- props$Freq / as.numeric(tot[as.character(props$sample)])
  lv <- if (!is.null(conditions)) conditions else sort(unique(design$condition))
  props$condition <- factor(design$condition[match(props$sample, design$sample)], levels = lv)
  list(table = res, proportions = props, design = design, test = if (length(n) == 2) "t-test (limma)" else "ANOVA (limma)")
}

#' Proportion of each group per sample, by condition, with propeller FDR.
composition_test_plot <- function(ct, top = 20) {
  tab <- ct$table[order(ct$table$FDR), , drop = FALSE]
  show <- utils::head(tab$group, top)
  p <- ct$proportions[ct$proportions$group %in% show, ]
  lab <- stats::setNames(sprintf("%s\nFDR = %.2g", tab$group, tab$FDR), tab$group)
  p$panel <- factor(lab[as.character(p$group)], levels = lab[show])
  ggplot2::ggplot(p, ggplot2::aes(x = .data$condition, y = .data$prop, color = .data$condition)) +
    ggplot2::geom_boxplot(outlier.shape = NA, color = "grey50", width = 0.6) +
    ggplot2::geom_point(size = 2, position = ggplot2::position_jitter(width = 0.1, height = 0, seed = 1)) +
    ggplot2::facet_wrap(~ panel, scales = "free_y") +
    ggplot2::scale_y_continuous(labels = function(x) paste0(round(100 * x, 1), "%")) +
    ggplot2::labs(x = NULL, y = "Fraction of cells per sample") +
    ggplot2::theme_bw(base_size = 10) + ggplot2::theme(legend.position = "none", strip.text = ggplot2::element_text(size = 8))
}

# ---------------------------------------------------------------------------
# Gene set enrichment on pseudo-bulk statistics

#' Read gene sets from a GMT file (MSigDB format).
read_gmt <- function(path) {
  lines <- readLines(path, warn = FALSE)
  parts <- strsplit(lines, "\t")
  sets <- lapply(parts, function(x) unique(x[-(1:2)][nzchar(x[-(1:2)])]))
  names(sets) <- vapply(parts, `[`, character(1), 1)
  sets[lengths(sets) > 0]
}

#' GSEA (fgsea; Korotkevich et al. 2021) for one group, genes ranked by the DE
#' test statistic.
de_gsea <- function(de, group, sets, min_size = 10, max_size = 500) {
  if (!requireNamespace("fgsea", quietly = TRUE)) {
    stop('fgsea がインストールされていません。Rで次を実行してから、Rを再起動してください:\nBiocManager::install("fgsea")')
  }
  r <- de$results[de$results$group == group & !is.na(de$results$stat), , drop = FALSE]
  if (nrow(r) < 100) stop("検定された遺伝子が少なすぎます。")
  stats <- stats::setNames(r$stat, r$gene)
  stats <- stats[!duplicated(names(stats))]
  # match set genes case-insensitively (human symbols in some GMT files)
  lookup <- stats::setNames(names(stats), toupper(names(stats)))
  sets <- lapply(sets, function(g) unique(stats::na.omit(lookup[toupper(g)])))
  set.seed(42)
  res <- suppressWarnings(fgsea::fgsea(sets, stats, minSize = min_size, maxSize = max_size))
  res <- as.data.frame(res[order(res$padj, -abs(res$NES)), ])
  res$leadingEdge <- vapply(res$leadingEdge, function(x) paste(utils::head(x, 10), collapse = ", "), character(1))
  res
}

#' NES of the top enriched sets.
gsea_plot <- function(gs, top = 20, title = NULL) {
  g <- utils::head(gs[!is.na(gs$padj), ], top)
  if (!nrow(g)) stop("結果がありません。")
  g$pathway <- factor(g$pathway, levels = rev(g$pathway[order(g$NES)]))
  ggplot2::ggplot(g, ggplot2::aes(x = .data$NES, y = .data$pathway, size = .data$size, color = -log10(.data$padj))) +
    ggplot2::geom_vline(xintercept = 0, color = "grey60") +
    ggplot2::geom_point() +
    ggplot2::scale_color_viridis_c(name = "-log10 FDR") +
    ggplot2::scale_size_continuous(range = c(2, 7), name = "Genes") +
    ggplot2::labs(x = "Normalized enrichment score", y = NULL, title = title) +
    ggplot2::theme_bw(base_size = 10)
}

compare_code <- function(group_col, ref, test, method, min_cells) {
  c(sprintf('de <- seuratMilkGUI::pseudobulk_de(obj, group_col = "%s", ref = "%s", test = "%s", method = "%s", min_cells = %d)',
            group_col, ref, test, method, as.integer(min_cells)),
    "de$summary",
    "head(de$results)")
}

# ---------------------------------------------------------------------------
# Design editing helpers

# Columns that hold cell labels rather than samples.
.cell_label_cols <- function(cols) {
  grepl("type|cluster|annot|predicted|subcluster|milk|singler|score_|_res\\.|ident$|^seurat|phase|label", cols, ignore.case = TRUE) &
    !cols %in% c("orig.ident")
}

#' Metadata columns that can identify samples (2-200 values, not cell labels),
#' best candidates first.
sample_column_candidates <- function(obj) {
  m <- obj[[]]
  cols <- names(m)[vapply(m, function(x) {
    (is.character(x) || is.factor(x)) && length(unique(x)) >= 2 && length(unique(x)) <= 200
  }, logical(1))]
  cols <- cols[!.cell_label_cols(cols)]
  pref <- c("sample", "orig.ident", "batch", "input_file")
  c(intersect(pref, cols), setdiff(cols, pref))
}

#' One row per sample with its cell count and the condition taken from
#' `condition_col` when that column has a single value per sample.
sample_condition_guess <- function(obj, sample_col, condition_col = NULL) {
  s <- as.character(obj[[sample_col, drop = TRUE]])
  out <- data.frame(sample = sort(unique(s)), stringsAsFactors = FALSE)
  out$cells <- as.integer(table(s)[out$sample])
  out$condition <- ""
  out$n_values <- 1L
  if (!is.null(condition_col) && nzchar(condition_col) && condition_col %in% colnames(obj[[]])) {
    cnd <- as.character(obj[[condition_col, drop = TRUE]])
    per <- tapply(cnd, s, function(x) unique(x[!is.na(x)]))
    out$n_values <- vapply(per[out$sample], length, integer(1))
    out$condition <- vapply(per[out$sample], function(x) if (length(x) == 1) x else "", character(1))
  }
  out
}

#' Set `condition` per sample (named character: sample -> condition).
set_conditions <- function(obj, sample_col, conditions, column = "condition") {
  s <- as.character(obj[[sample_col, drop = TRUE]])
  miss <- setdiff(unique(s), names(conditions))
  if (length(miss)) stop(sprintf("条件が入力されていないサンプルがあります: %s", paste(miss, collapse = ", ")))
  empty <- names(conditions)[!nzchar(trimws(conditions))]
  if (length(empty)) stop(sprintf("条件が空のサンプルがあります: %s", paste(empty, collapse = ", ")))
  obj[[column]] <- unname(trimws(conditions)[s])
  obj
}

#' Order condition levels with control-like names (WT, control, PBS, ...) first.
order_conditions <- function(x) {
  x <- sort(unique(x))
  ctrl <- grepl("^(wt|wild.?type|ctrl|control|cont|con|pbs|vehicle|veh|naive|mock|sham|untreated|baseline|day.?0|d0)$",
                x, ignore.case = TRUE)
  c(x[ctrl], x[!ctrl])
}
