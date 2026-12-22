# Marker-based cell type prediction (mouse).
#
# Each marker set is scored per cell with Seurat::AddModuleScore. Clusters are
# then labelled hierarchically: compartment (Immune / Endothelial / ...) ->
# type within that compartment -> fibroblast subtype. Labels are suggestions
# for the user to confirm, together with a confidence margin.

tissue_keywords <- c(
  "脾臓 (spleen)" = "spleen",
  "リンパ節 (LN)" = "LN",
  "パイエル板 (Peyer's patch)" = "Peyer",
  "肺 (lung)" = "lung",
  "乳腺 (mammary)" = "mammary"
)

#' Load a marker database (CSV with columns level, parent, label, genes,
#' tissues, source). Defaults to the bundled mouse table.
load_marker_db <- function(path = NULL) {
  if (is.null(path)) path <- system.file("extdata", "mouse_markers.csv", package = "seuratMilkGUI")
  db <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, encoding = "UTF-8")
  need <- c("level", "parent", "label", "genes")
  miss <- setdiff(need, names(db))
  if (length(miss) > 0) stop(sprintf("マーカー表に必要な列がありません: %s", paste(miss, collapse = ", ")))
  if (!"tissues" %in% names(db)) db$tissues <- "all"
  if (!"source" %in% names(db)) db$source <- ""
  db$parent[is.na(db$parent)] <- ""
  if (!all(db$level %in% c("compartment", "type", "subtype"))) {
    stop("level 列は compartment / type / subtype のいずれかにしてください。")
  }
  db$gene_list <- lapply(strsplit(trimws(db$genes), "[,;\\s]+", perl = TRUE), function(g) g[nzchar(g)])
  db
}

#' Keep marker sets relevant to the chosen tissues ("all" and injury sets are
#' always kept).
filter_marker_db <- function(db, tissues = NULL) {
  if (length(tissues) == 0) return(db)
  keep <- grepl("^all|injury", db$tissues, ignore.case = TRUE)
  for (t in tissues) keep <- keep | grepl(t, db$tissues, ignore.case = TRUE)
  db[keep, , drop = FALSE]
}

#' Score every marker set per cell.
#'
#' @return list(scores = cells x sets matrix, db = sets actually scored,
#'   dropped = labels skipped because fewer than `min_genes` genes were found)
score_marker_sets <- function(obj, db, min_genes = 2, seed = 1, background = NULL) {
  # Module scores are relative to the other cells in the object. For a subset
  # (e.g. only fibroblasts) score against the full data so that compartment
  # scores stay meaningful, then keep the subset's cells.
  cells <- colnames(obj)
  if (!is.null(background)) {
    if (!all(cells %in% colnames(background))) stop("サブセットの細胞が元のデータに含まれていません。")
    obj <- background
  }
  genes <- rownames(obj)
  found <- lapply(db$gene_list, function(g) match_genes(g, genes)$found)
  ok <- lengths(found) >= min_genes
  dropped <- db$label[!ok]
  db <- db[ok, , drop = FALSE]
  found <- found[ok]
  if (nrow(db) == 0) stop("データ中に見つかるマーカー遺伝子がほとんどありません。生物種(マウス)を確認してください。")
  tmp <- suppressWarnings(Seurat::AddModuleScore(obj, features = found, name = "SMGscore",
                                                 seed = seed, search = FALSE))
  cols <- paste0("SMGscore", seq_along(found))
  sc <- as.matrix(tmp[[]][cells, cols, drop = FALSE])
  colnames(sc) <- db$label
  db$genes_used <- vapply(found, paste, character(1), collapse = " ")
  list(scores = sc, db = db, dropped = dropped)
}

.best_two <- function(x) {
  o <- order(x, decreasing = TRUE)
  list(best = names(x)[o[1]], score = x[o[1]],
       margin = if (length(x) > 1) x[o[1]] - x[o[2]] else x[o[1]],
       second = if (length(x) > 1) names(x)[o[2]] else NA_character_)
}

#' Hierarchical labels for each group (cluster) from per-cell scores.
#'
#' @param groups Factor/character of length ncol(obj): cluster of each cell.
#' @param min_margin Margin below which a call is marked low confidence.
#' @param subtype_min Minimum mean score for a fibroblast subtype call.
#' @return data.frame, one row per group.
label_groups <- function(scored, groups, min_margin = 0.05, subtype_min = 0.1, lineages = NULL) {
  sc <- scored$scores
  db <- scored$db
  groups <- droplevels(factor(groups))
  means <- rowsum(sc, groups) / as.vector(table(groups))
  comp_sets <- db$label[db$level == "compartment"]
  if (length(lineages)) return(label_groups_flat(means, db, groups, lineages, min_margin))
  rows <- lapply(rownames(means), function(g) {
    m <- means[g, ]
    comp <- .best_two(m[comp_sets])
    types <- db$label[db$level == "type" & db$parent == comp$best]
    ty <- if (length(types) > 0) .best_two(m[types]) else list(best = comp$best, score = comp$score, margin = comp$margin, second = NA)
    subs <- db$label[db$level == "subtype" & db$parent == ty$best]
    st <- if (length(subs) > 0) .best_two(m[subs]) else NULL
    subtype <- if (!is.null(st) && st$score >= subtype_min) st$best else ""
    final <- if (nzchar(subtype)) subtype else ty$best
    margin <- min(comp$margin, ty$margin)
    top3 <- utils::head(sort(m[setdiff(names(m), comp_sets)], decreasing = TRUE), 3)
    # The strongest set overall may belong to another lineage (e.g. FDC markers
    # Cr2/Fcamr are shared with B cells, so the compartment step picks Immune).
    best_any <- names(top3)[1]
    alt <- ""
    if (!is.na(best_any) && !best_any %in% c(final, ty$best) && m[best_any] - m[final] > min_margin) {
      alt <- best_any
      margin <- min(margin, 0)
    }
    data.frame(
      group = g, n_cells = sum(groups == g),
      compartment = comp$best, type = ty$best, subtype = subtype, label = final,
      confidence = if (margin >= min_margin) "高" else "低",
      margin = round(margin, 3),
      other_lineage = alt,
      candidates = paste(sprintf("%s (%.2f)", names(top3), top3), collapse = "; "),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

# When the lineage is known (e.g. sorted CD45- stroma), the compartment step is
# skipped: module scores are relative to the genes of the same expression
# level in this data, so "Mesenchymal" scores ~0 when every cell is stromal and
# small differences (e.g. ambient hemoglobin) decide the compartment instead.
# All types and subtypes of the chosen lineages then compete directly.
label_groups_flat <- function(means, db, groups, lineages, min_margin) {
  cand <- db$label[db$level != "compartment" & (db$parent %in% lineages |
                   (db$level == "subtype" & db$parent %in% db$label[db$level == "type" & db$parent %in% lineages]))]
  if (length(cand) < 2) stop("選んだ系統に使えるマーカーセットが2つ未満です。")
  rows <- lapply(rownames(means), function(g) {
    m <- means[g, cand]
    b <- .best_two(m)
    row <- db[db$label == b$best, ][1, ]
    type <- if (row$level == "subtype") row$parent else b$best
    comp <- if (row$level == "subtype") db$parent[db$label == row$parent][1] else row$parent
    top3 <- utils::head(sort(m, decreasing = TRUE), 3)
    data.frame(group = g, n_cells = sum(groups == g), compartment = comp, type = type,
               subtype = if (row$level == "subtype") b$best else "", label = b$best,
               confidence = if (b$margin >= min_margin) "高" else "低", margin = round(b$margin, 3),
               other_lineage = "",
               candidates = paste(sprintf("%s (%.2f)", names(top3), top3), collapse = "; "),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Percentage of counts from hemoglobin genes, per group (a sign of ambient
#' RNA from red blood cells, common in spleen preparations).
hemoglobin_pct <- function(obj, groups) {
  hb <- grep("^(Hba-|Hbb-|HBA[12]$|HBB$)", rownames(obj), value = TRUE)
  cnt <- if (exists("LayerData", envir = asNamespace("SeuratObject"))) SeuratObject::LayerData(obj, layer = "counts") else
    SeuratObject::GetAssayData(obj, slot = "counts")
  pct <- if (length(hb)) 100 * Matrix::colSums(cnt[hb, , drop = FALSE]) / pmax(Matrix::colSums(cnt), 1) else rep(0, ncol(obj))
  round(tapply(pct, droplevels(factor(groups)), mean), 2)
}

#' Per-cell type label (compartment first, then type within it). Used as an
#' independent reference for the parameter search; noisier than cluster calls.
label_cells <- function(scored, min_score = 0.1, lineages = NULL) {
  refine_subtypes(label_cells_type(scored, min_score, lineages), scored, min_score)
}

# Replace a type label by its best subtype when that subtype scores >= min_score.
refine_subtypes <- function(labels, scored, min_score = 0.1) {
  sc <- scored$scores
  db <- scored$db
  out <- labels
  for (ty in intersect(unique(labels), db$parent[db$level == "subtype"])) {
    subs <- intersect(db$label[db$level == "subtype" & db$parent == ty], colnames(sc))
    if (!length(subs)) next
    idx <- which(labels == ty)
    m <- sc[idx, subs, drop = FALSE]
    best <- subs[max.col(m, ties.method = "first")]
    ok <- apply(m, 1, max) >= min_score
    out[idx[ok]] <- best[ok]
  }
  out
}

label_cells_type <- function(scored, min_score = 0.1, lineages = NULL) {
  sc <- scored$scores
  db <- scored$db
  if (length(lineages)) {
    cand <- db$label[db$level == "type" & db$parent %in% lineages]
    cand <- intersect(cand, colnames(sc))
    return(stats::setNames(cand[max.col(sc[, cand, drop = FALSE], ties.method = "first")], rownames(sc)))
  }
  comp_sets <- db$label[db$level == "compartment"]
  csc <- sc[, comp_sets, drop = FALSE]
  comp <- comp_sets[max.col(csc, ties.method = "first")]
  # Cells whose best compartment score is weak (e.g. only ambient hemoglobin)
  # stay unassigned instead of being forced into a class.
  comp[apply(csc, 1, max) < min_score] <- "Unassigned"
  out <- comp
  for (cp in setdiff(unique(comp), "Unassigned")) {
    types <- db$label[db$level == "type" & db$parent == cp]
    if (length(types) == 0) next
    idx <- which(comp == cp)
    out[idx] <- types[max.col(sc[idx, types, drop = FALSE], ties.method = "first")]
  }
  stats::setNames(out, rownames(sc))
}

#' Convenience wrapper used by the app.
#' @param lineages Compartments known to be present (e.g. c("Mesenchymal",
#'   "Endothelial") for sorted stroma). NULL = decide the compartment from the
#'   data.
#' @param exclude_erythroid Drop the erythroid sets (useful when hemoglobin RNA
#'   from lysed red blood cells contaminates every cell).
predict_cell_types <- function(obj, groups, tissues = NULL, db = NULL, min_margin = 0.05, background = NULL,
                               lineages = NULL, exclude_erythroid = FALSE) {
  if (is.null(db)) db <- load_marker_db()
  db <- filter_marker_db(db, tissues)
  if (exclude_erythroid || length(lineages)) {
    db <- db[!(db$label == "Erythroid" | db$parent == "Erythroid"), , drop = FALSE]
  }
  if (length(lineages)) {
    keep <- db$level == "compartment" & db$label %in% lineages |
      db$level == "type" & db$parent %in% lineages |
      db$level == "subtype" & db$parent %in% db$label[db$level == "type" & db$parent %in% lineages]
    db <- db[keep, , drop = FALSE]
  }
  scored <- score_marker_sets(obj, db, background = background)
  clusters <- label_groups(scored, groups, min_margin = min_margin, lineages = lineages)
  hb <- hemoglobin_pct(obj, groups)
  clusters$hb_pct <- as.numeric(hb[clusters$group])
  list(
    clusters = clusters,
    cells = label_cells(scored, lineages = lineages),
    scored = scored
  )
}

#' Heatmap of mean marker-set scores per group (sets used in the final calls
#' are highlighted by ordering).
marker_score_heatmap <- function(scored, groups, labels_tab = NULL, max_sets = 40) {
  sc <- scored$scores
  db <- scored$db
  groups <- droplevels(factor(groups))
  means <- rowsum(sc, groups) / as.vector(table(groups))
  sets <- db$label[db$level != "compartment"]
  if (!is.null(labels_tab)) {
    used <- unique(c(labels_tab$type, labels_tab$subtype[nzchar(labels_tab$subtype)]))
    rest <- setdiff(sets, used)
    best_rest <- rest[order(apply(means[, rest, drop = FALSE], 2, max), decreasing = TRUE)]
    sets <- c(used, utils::head(best_rest, max(0, max_sets - length(used))))
  } else {
    sets <- utils::head(sets[order(apply(means[, sets, drop = FALSE], 2, max), decreasing = TRUE)], max_sets)
  }
  m <- means[, sets, drop = FALSE]
  df <- data.frame(group = factor(rep(rownames(m), ncol(m)), levels = rownames(m)),
                   set = factor(rep(colnames(m), each = nrow(m)), levels = rev(colnames(m))),
                   score = as.vector(m))
  ggplot2::ggplot(df, ggplot2::aes(x = .data$group, y = .data$set, fill = .data$score)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient2(low = "#2C7FB8", mid = "white", high = "#D7301F", midpoint = 0, name = "Score") +
    ggplot2::labs(x = "Cluster", y = NULL) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid = ggplot2::element_blank())
}
