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

cellchat_plot_types <- c(
  "全体のネットワーク (円)" = "circle",
  "グループ間のヒートマップ" = "heatmap",
  "リガンド-受容体のバブル図" = "bubble",
  "コード図 (リガンド-受容体)" = "chord",
  "パスウェイ内の寄与" = "contribution",
  "送り手・受け手の役割 (ヒートマップ)" = "role_heatmap",
  "送り手・受け手の役割 (散布図)" = "role_scatter",
  "パスウェイの機能的な類似性" = "functional",
  "通信パターン (river)" = "river",
  "通信パターン (ドット)" = "pattern_dot"
)

# Steps that are computed once per CellChat object and cached in it.
cellchat_add_functional <- function(cc) {
  if (!is.null(cc@netP$similarity$functional$dr)) return(cc)
  if (length(cc@netP$pathways) < 4) stop("機能的な類似性の解析には、有意なパスウェイが4つ以上必要です。")
  cc <- CellChat::computeNetSimilarity(cc, type = "functional")
  cc <- CellChat::netEmbedding(cc, type = "functional", umap.method = "uwot")
  CellChat::netClustering(cc, type = "functional", do.parallel = FALSE)
}

cellchat_add_patterns <- function(cc, pattern = c("outgoing", "incoming"), k = 3) {
  pattern <- match.arg(pattern)
  key <- paste0(pattern, "_k", k)
  if (identical(cc@options$seuratMilkGUI[[paste0("pattern_", pattern)]], key)) return(cc)
  # NMF dispatches on generics looked up in the search path, so it must be attached
  suppressPackageStartupMessages(require("NMF", character.only = TRUE, quietly = TRUE))
  grDevices::pdf(NULL)                      # identifyCommunicationPatterns draws a heatmap
  on.exit(grDevices::dev.off())
  cc <- CellChat::identifyCommunicationPatterns(cc, pattern = pattern, k = k)
  cc@options$seuratMilkGUI[[paste0("pattern_", pattern)]] <- key
  cc
}

#' Draw one CellChat figure on the current device.
#'
#' @param type One of `cellchat_plot_types`.
#' @param top_pathways Number of strongest pathways in the role heatmaps.
#' @return Invisibly, the (possibly updated) CellChat object, because
#'   "functional" and pattern plots cache their computations in it.
cellchat_draw <- function(cc, type, pathway = NULL, sources = NULL, targets = NULL,
                          measure = "weight", top_pathways = 30, pattern = "outgoing", k = 3) {
  if (!is.null(pathway) && !nzchar(pathway)) pathway <- NULL
  lv <- levels(cc@idents)
  idx <- function(x) if (length(x)) match(x, lv) else seq_along(lv)
  need_pathway <- function() if (is.null(pathway)) stop("左の「パスウェイ」で1つ選んでください。")
  show <- function(p) { print(p); invisible(cc) }
  switch(type,
    circle = { cellchat_circle(cc, measure = measure, pathway = pathway); invisible(cc) },
    heatmap = {
      ht <- CellChat::netVisual_heatmap(cc, measure = if (measure == "count") "count" else "weight",
                                        signaling = pathway)
      ComplexHeatmap::draw(ht); invisible(cc)
    },
    bubble = show(cellchat_bubble(cc, sources, targets, pathway, top_n = 30)),
    chord = {
      # all pairs do not fit on one circle; default to the strongest pathways
      sig <- if (is.null(pathway)) utils::head(cellchat_pathways(cc), 3) else pathway
      tryCatch(
        CellChat::netVisual_chord_gene(cc, sources.use = idx(sources), targets.use = idx(targets),
                                       signaling = sig, lab.cex = 0.6, legend.pos.x = 10,
                                       title.name = paste(sig, collapse = ", ")),
        error = function(e) stop("組み合わせが多すぎて描けません。パスウェイを1つ選ぶか、送り手・受け手を絞ってください。"))
      invisible(cc)
    },
    contribution = { need_pathway(); show(CellChat::netAnalysis_contribution(cc, signaling = pathway)) },
    role_heatmap = {
      top <- utils::head(cellchat_pathways(cc), top_pathways)
      h <- max(6, length(top) * 0.35)
      ht1 <- CellChat::netAnalysis_signalingRole_heatmap(cc, pattern = "outgoing", signaling = top, height = h, width = 8, font.size = 7)
      ht2 <- CellChat::netAnalysis_signalingRole_heatmap(cc, pattern = "incoming", signaling = top, height = h, width = 8, font.size = 7)
      ComplexHeatmap::draw(ht1 + ht2); invisible(cc)
    },
    role_scatter = show(CellChat::netAnalysis_signalingRole_scatter(cc, signaling = pathway)),
    functional = {
      cc <- cellchat_add_functional(cc)
      print(CellChat::netVisual_embedding(cc, type = "functional", label.size = 3)); invisible(cc)
    },
    river = {
      if (!requireNamespace("ggalluvial", quietly = TRUE)) stop("ggalluvial が必要です: install.packages(\"ggalluvial\")")
      suppressPackageStartupMessages(require("ggalluvial", character.only = TRUE))
      cc <- cellchat_add_patterns(cc, pattern, k)
      print(CellChat::netAnalysis_river(cc, pattern = pattern)); invisible(cc)
    },
    pattern_dot = {
      cc <- cellchat_add_patterns(cc, pattern, k)
      print(CellChat::netAnalysis_dot(cc, pattern = pattern)); invisible(cc)
    },
    stop("未知の図の種類です: ", type))
}

cellchat_plot_help <- c(
  circle = "グループ間の相互作用の数または強さ。線が太いほど強い。パスウェイを選ぶと、そのパスウェイだけを表示します。",
  heatmap = "送り手 (行) から受け手 (列) への相互作用の強さ。",
  bubble = "選んだ送り手・受け手の組み合わせで、相互作用の強い上位30組のリガンド-受容体。",
  chord = "送り手から受け手へのリガンド-受容体のつながり。パスウェイ未選択時は上位3パスウェイを表示します。送り手・受け手を絞ると読みやすくなります。",
  contribution = "選んだパスウェイの中で、各リガンド-受容体の組がどれだけ寄与しているか。",
  role_heatmap = "各グループが、どのパスウェイでシグナルを送る (左) / 受ける (右) 役割が強いか。上位のパスウェイのみ表示。",
  role_scatter = "各グループの送信の強さ (横軸) と受信の強さ (縦軸)。主な送り手・受け手が分かります。",
  functional = "送り手と受け手の組み合わせが似ているパスウェイを近くに配置し、機能的なまとまりとして色分けします (Jin et al. 2021)。",
  river = "グループとパスウェイを少数の「通信パターン」にまとめ、どのグループがどのパターンを使うかを示します (NMF)。",
  pattern_dot = "通信パターンへの各グループ・各パスウェイの寄与。"
)
