# Cell-cell communication with CellChat v2 (Jin et al., Nat Commun 2021;
# Nat Protoc 2024). Follows the standard workflow of the CellChat protocol.

cellchat_available <- function() requireNamespace("CellChat", quietly = TRUE)

cellchat_install_hint <- function() {
  paste0("CellChat がインストールされていません。Rで次を実行してから、Rを再起動してください:\n",
         'install.packages(c("remotes", "BiocManager", "NMF", "circlize", "ggalluvial", "svglite"))\n',
         'BiocManager::install(c("BiocGenerics", "Biobase", "BiocNeighbors", "ComplexHeatmap"))\n',
         'remotes::install_github("jinworks/CellChat")')
}

cellchat_db_categories <- c(
  "分泌シグナル (Secreted Signaling)" = "Secreted Signaling",
  "細胞外マトリックス-受容体 (ECM-Receptor)" = "ECM-Receptor",
  "細胞接着 (Cell-Cell Contact)" = "Cell-Cell Contact",
  "非タンパク質 (Non-protein Signaling)" = "Non-protein Signaling"
)

# CellChat uses group names as identifiers in plots and tables; purely numeric
# names ("0", "1", ...) are prefixed so they stay readable and unambiguous.
cellchat_group_labels <- function(groups) {
  g <- as.character(groups)
  if (all(grepl("^[0-9]+$", g[!is.na(g)]))) g <- paste0("C", g)
  lv <- if (is.factor(groups)) {
    l <- levels(droplevels(groups))
    if (all(grepl("^[0-9]+$", l))) paste0("C", l) else l
  } else sort(unique(g))
  factor(g, levels = lv)
}

#' Run the standard CellChat workflow.
#'
#' @param groups Group (cell type / cluster) of every cell.
#' @param categories CellChatDB annotation categories to use.
#' @param min_cells Groups with fewer cells are excluded from communication.
#' @param trim Fraction for the truncated mean ("triMean" = 0.25 in CellChat).
#' @return A CellChat object.
run_cellchat <- function(obj, groups, species = "mouse",
                         categories = c("Secreted Signaling", "ECM-Receptor", "Cell-Cell Contact"),
                         min_cells = 10, type = "triMean", progress = NULL) {
  if (!cellchat_available()) stop(cellchat_install_hint())
  step <- function(label) if (is.function(progress)) progress(label)
  labels <- cellchat_group_labels(groups)
  keep <- !is.na(labels)
  sizes <- table(labels[keep])
  small <- names(sizes)[sizes < min_cells]
  keep <- keep & !(as.character(labels) %in% small)
  if (length(unique(labels[keep])) < 2) stop("細胞数が十分なグループが2つ以上必要です。")
  data <- get_norm_data(obj)[, keep, drop = FALSE]
  meta <- data.frame(labels = droplevels(labels[keep]), row.names = colnames(data))

  step("CellChatオブジェクトの作成")
  cc <- CellChat::createCellChat(object = data, meta = meta, group.by = "labels")
  db <- switch(species, mouse = CellChat::CellChatDB.mouse, human = CellChat::CellChatDB.human)
  cc@DB <- CellChat::subsetDB(db, search = categories, key = "annotation")
  cc <- CellChat::subsetData(cc)
  step("過剰発現遺伝子の同定")
  # presto gives a fast Wilcoxon test; without it use the standard test.
  cc <- CellChat::identifyOverExpressedGenes(cc, do.fast = requireNamespace("presto", quietly = TRUE))
  cc <- CellChat::identifyOverExpressedInteractions(cc)
  step("通信確率の計算 (時間がかかります)")
  cc <- CellChat::computeCommunProb(cc, type = type)
  cc <- CellChat::filterCommunication(cc, min.cells = min_cells)
  step("パスウェイの集計")
  cc <- CellChat::computeCommunProbPathway(cc)
  cc <- CellChat::aggregateNet(cc)
  cc <- CellChat::netAnalysis_computeCentrality(cc, slot.name = "netP")
  cc@options$seuratMilkGUI <- list(excluded_groups = small, categories = categories, min_cells = min_cells)
  cc
}

#' Table of inferred ligand-receptor pairs.
cellchat_table <- function(cc, sources = NULL, targets = NULL, pathways = NULL) {
  df <- CellChat::subsetCommunication(cc)
  if (length(sources)) df <- df[df$source %in% sources, , drop = FALSE]
  if (length(targets)) df <- df[df$target %in% targets, , drop = FALSE]
  if (length(pathways)) df <- df[df$pathway_name %in% pathways, , drop = FALSE]
  df[order(-df$prob), , drop = FALSE]
}

#' Significant pathways, strongest first.
cellchat_pathways <- function(cc) {
  p <- cc@netP$pathways
  if (length(p) == 0) return(character(0))
  strength <- vapply(p, function(x) sum(cc@netP$prob[, , x]), numeric(1))
  p[order(-strength)]
}

# Draw the aggregated network as a circle plot (base graphics).
cellchat_circle <- function(cc, measure = c("count", "weight"), pathway = NULL) {
  measure <- match.arg(measure)
  group_size <- as.numeric(table(cc@idents))
  if (!is.null(pathway) && nzchar(pathway)) {
    CellChat::netVisual_aggregate(cc, signaling = pathway, layout = "circle")
  } else {
    mat <- cc@net[[measure]]
    CellChat::netVisual_circle(mat, vertex.weight = group_size, weight.scale = TRUE, label.edge = FALSE,
                               title.name = if (measure == "count") "Number of interactions" else "Interaction strength")
  }
}

#' Bubble plot of the strongest ligand-receptor pairs between chosen groups.
cellchat_bubble <- function(cc, sources = NULL, targets = NULL, pathway = NULL, top_n = 30) {
  lv <- levels(cc@idents)
  src <- if (length(sources)) sources else lv
  tgt <- if (length(targets)) targets else lv
  df <- cellchat_table(cc, src, tgt, pathway)
  if (nrow(df) == 0) stop("この組み合わせでは有意な相互作用がありません。")
  agg <- tapply(df$prob, df$interaction_name, max)
  top <- names(utils::head(sort(agg, decreasing = TRUE), top_n))
  CellChat::netVisual_bubble(cc, sources.use = src, targets.use = tgt,
                             pairLR.use = data.frame(interaction_name = top),
                             remove.isolate = TRUE, angle.x = 45) +
    ggplot2::labs(title = sprintf("Top %d ligand-receptor pairs", length(top)))
}

cellchat_code <- function(group_col, categories, min_cells) {
  c("library(CellChat)",
    sprintf('cc <- createCellChat(object = GetAssayData(obj, layer = "data"), meta = obj[[]], group.by = "%s")', group_col),
    sprintf('cc@DB <- subsetDB(CellChatDB.mouse, search = c(%s), key = "annotation")',
            paste0('"', categories, '"', collapse = ", ")),
    "cc <- subsetData(cc)",
    'cc <- identifyOverExpressedGenes(cc, do.fast = requireNamespace("presto", quietly = TRUE))',
    "cc <- identifyOverExpressedInteractions(cc)",
    'cc <- computeCommunProb(cc, type = "triMean")',
    sprintf("cc <- filterCommunication(cc, min.cells = %d)", as.integer(min_cells)),
    "cc <- computeCommunProbPathway(cc)",
    "cc <- aggregateNet(cc)",
    'cc <- netAnalysis_computeCentrality(cc, slot.name = "netP")',
    "lr <- subsetCommunication(cc)")
}
