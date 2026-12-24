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

#' Run CellChat separately per condition and merge for comparison
#' (Jin et al., Nat Commun 2021, "comparison analysis of multiple datasets").
#' Groups missing from one condition are added with zero signalling
#' (liftCellChat) so that both objects share the same groups.
run_cellchat_compare <- function(obj, groups, condition, conditions, progress = NULL, ...) {
  if (!cellchat_available()) stop(cellchat_install_hint())
  if (length(conditions) != 2) stop("比較する条件を2つ選んでください。")
  groups <- cellchat_group_labels(groups)
  cond <- as.character(condition)
  lv <- levels(groups)
  ccs <- list()
  for (cnd in conditions) {
    if (is.function(progress)) progress(sprintf("CellChat: %s", cnd))
    keep <- cond == cnd & !is.na(groups)
    if (sum(keep) < 50) stop(sprintf("条件「%s」の細胞が少なすぎます (%d 細胞)。", cnd, sum(keep)))
    ccs[[cnd]] <- run_cellchat(obj[, keep], factor(as.character(groups[keep]), levels = lv), ...)
  }
  all_lv <- lv[lv %in% unique(unlist(lapply(ccs, function(z) levels(z@idents))))]
  ccs <- lapply(ccs, function(z) {
    if (!identical(levels(z@idents), all_lv)) z <- CellChat::liftCellChat(z, group.new = all_lv)
    CellChat::netAnalysis_computeCentrality(z, slot.name = "netP")
  })
  cm <- CellChat::mergeCellChat(ccs, add.names = conditions)
  cm@options$seuratMilkGUI <- list(conditions = conditions,
                                   excluded = lapply(ccs, function(z) z@options$seuratMilkGUI$excluded_groups))
  cm
}

cellchat_compare_types <- c(
  "変化したパスウェイ (まとめ)" = "pathway_change",
  "変化したリガンド-受容体 (まとめ)" = "lr_change",
  "相互作用の総数・総強度" = "bar",
  "相互作用の差 (円、赤 = 増加)" = "diff_circle",
  "相互作用の差 (ヒートマップ)" = "diff_heatmap",
  "パスウェイごとの情報量の比較" = "rank",
  "リガンド-受容体の比較 (バブル)" = "bubble",
  "シグナル役割の変化 (散布図)" = "role_change"
)

cellchat_compare_help <- c(
  pathway_change = "情報量 (通信確率の合計) が条件間で有意に変化したパスウェイ。右 = 2番目の条件で増加、左 = 減少。only は一方の条件でのみ検出。細胞数不足で除外したグループによる見かけの変化は除いています (下の表の「備考」)。",
  lr_change = "通信確率の差が大きいリガンド-受容体の組 (送り手 → 受け手)。左の送り手・受け手・パスウェイで絞り込めます。細胞数不足で一方の条件では解析されていない組は除いています。",
  bar = "条件ごとの、推定された相互作用の数と強さの合計。",
  diff_circle = "2番目の条件で増えた相互作用 (赤) と減った相互作用 (青)。線が太いほど差が大きい。",
  diff_heatmap = "送り手 (行) から受け手 (列) への相互作用の強さの差。上と右の棒は合計。",
  rank = "パスウェイごとの情報量 (通信確率の合計) を条件間で比較 (各条件の上位25パスウェイ)。色付きの名前は有意に条件へ偏るパスウェイ (対応のある Wilcoxon 検定)。",
  bubble = "選んだ送り手・受け手で、条件ごとのリガンド-受容体の通信確率を並べます。送り手か受け手を絞ってください。",
  role_change = "選んだ細胞グループについて、パスウェイごとの送信・受信の強さが条件間でどう変わったか。左の「送り手」で1つ選んでください。"
)

#' Draw one comparison figure on the current device.
cellchat_compare_draw <- function(cm, type, sources = NULL, targets = NULL, measure = "weight", pathway = NULL) {
  if (!is.null(pathway) && !nzchar(pathway)) pathway <- NULL
  lv <- levels(cm@idents$joint)
  idx <- function(x) if (length(x)) match(x, lv) else seq_along(lv)
  switch(type,
    pathway_change = print(cellchat_pathway_change_plot(cellchat_pathway_changes(cm))),
    lr_change = print(cellchat_lr_change_plot(cellchat_lr_changes(cm), sources = sources, targets = targets, pathway = pathway)),
    bar = print(patchwork::wrap_plots(
      CellChat::compareInteractions(cm, show.legend = FALSE, group = 1:2, measure = "count"),
      CellChat::compareInteractions(cm, show.legend = FALSE, group = 1:2, measure = "weight"))),
    diff_circle = CellChat::netVisual_diffInteraction(cm, weight.scale = TRUE, measure = measure),
    diff_heatmap = ComplexHeatmap::draw(CellChat::netVisual_heatmap(cm, measure = measure)),
    rank = {
      # show the pathways with the largest total flow so labels stay readable
      top <- unique(unlist(lapply(cm@netP, function(z) if (length(z$pathways)) utils::head(z$pathways, 25))))
      print(CellChat::rankNet(cm, mode = "comparison", stacked = TRUE, do.stat = TRUE, signaling = top, font.size = 9))
    },
    bubble = {
      if (!length(sources) && !length(targets)) stop("送り手か受け手を選んでください。")
      print(CellChat::netVisual_bubble(cm, sources.use = idx(sources), targets.use = idx(targets),
                                       comparison = c(1, 2), signaling = pathway, angle.x = 45, remove.isolate = TRUE))
    },
    role_change = {
      if (length(sources) != 1) stop("左の「送り手」で細胞グループを1つだけ選んでください。")
      print(CellChat::netAnalysis_signalingChanges_scatter(cm, idents.use = sources))
    },
    stop("未知の図の種類です: ", type))
  invisible(NULL)
}

#' Change of each pathway between the two conditions of a merged object.
#'
#' Information flow = sum of communication probabilities of the pathway
#' (CellChat rankNet). The p-value is CellChat's paired Wilcoxon test over the
#' communication probabilities of all group pairs.
cellchat_pathway_changes <- function(cm, p_cut = 0.05, eps = 1e-4) {
  cond <- cm@options$seuratMilkGUI$conditions
  if (is.null(cond)) cond <- names(cm@net)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  r <- CellChat::rankNet(cm, mode = "comparison", stacked = TRUE, do.stat = TRUE, return.data = TRUE)$signaling.contribution
  r$name <- as.character(r$name); r$group <- as.character(r$group)
  ref <- r[r$group == cond[1], ]; test <- r[r$group == cond[2], ]
  pw <- union(ref$name, test$name)
  out <- data.frame(pathway = pw,
                    flow_ref = ref$contribution[match(pw, ref$name)],
                    flow_test = test$contribution[match(pw, test$name)],
                    pvalue = ref$pvalues[match(pw, ref$name)], stringsAsFactors = FALSE)
  out$flow_ref[is.na(out$flow_ref)] <- 0; out$flow_test[is.na(out$flow_test)] <- 0
  out$log2FC <- log2((out$flow_test + eps) / (out$flow_ref + eps))
  sig <- !is.na(out$pvalue) & out$pvalue < p_cut
  out$change <- ifelse(out$flow_ref == 0 & out$flow_test > 0, paste(cond[2], "のみ"),
                ifelse(out$flow_test == 0 & out$flow_ref > 0, paste(cond[1], "のみ"),
                ifelse(sig & out$log2FC > 0, paste(cond[2], "で増加"),
                ifelse(sig & out$log2FC < 0, paste(cond[2], "で減少"), "有意差なし"))))
  # Changes that come mostly from groups excluded in one condition (too few
  # cells) are not real differences in signalling.
  out$note <- ""
  lc <- tryCatch(cellchat_lr_changes(cm), error = function(e) NULL)
  if (!is.null(lc)) {
    tot <- tapply(abs(lc$diff), lc$pathway, sum)
    art <- tapply(abs(lc$diff) * (lc$note != ""), lc$pathway, sum)
    frac <- art[out$pathway] / tot[out$pathway]
    out$note[!is.na(frac) & frac > 0.5] <- "変化の大半が細胞数不足で除外したグループによる"
  }
  out <- out[order(out$change == "有意差なし", out$note != "", -abs(out$log2FC)), ]
  rownames(out) <- NULL
  attr(out, "conditions") <- cond
  attr(out, "excluded") <- cm@options$seuratMilkGUI$excluded
  out
}

#' One-paragraph summary of the comparison for the screen.
cellchat_change_summary <- function(pc, lc, n = 5) {
  cond <- attr(pc, "conditions")
  real <- pc$note == ""
  up <- pc$pathway[real & pc$change %in% c(paste(cond[2], "で増加"), paste(cond[2], "のみ"))]
  down <- pc$pathway[real & pc$change %in% c(paste(cond[2], "で減少"), paste(cond[1], "のみ"))]
  artifact <- pc$pathway[!real & pc$change != "有意差なし"]
  ex <- attr(pc, "excluded")
  ex_txt <- unlist(lapply(names(ex), function(k) if (length(ex[[k]])) sprintf("%s: %s", k, paste(ex[[k]], collapse = ", "))))
  top_lr <- function(d) {
    d <- utils::head(d[d$note == "", ], n)
    if (!nrow(d)) return("なし")
    paste(sprintf("%s (%s → %s)", d$interaction, d$source, d$target), collapse = ", ")
  }
  list(
    up = sprintf("%sで強まったパスウェイ (%d): %s", cond[2], length(up), if (length(up)) paste(utils::head(up, 10), collapse = ", ") else "なし"),
    down = sprintf("%sで弱まったパスウェイ (%d): %s", cond[2], length(down), if (length(down)) paste(utils::head(down, 10), collapse = ", ") else "なし"),
    lr_up = sprintf("増加が大きいリガンド-受容体: %s", top_lr(lc[lc$diff > 0, ])),
    lr_down = sprintf("減少が大きいリガンド-受容体: %s", top_lr(lc[lc$diff < 0, ])),
    excluded = if (length(ex_txt)) paste0("細胞数不足で解析から除外したグループ: ", paste(ex_txt, collapse = " / "),
                                       if (length(artifact)) sprintf("。次のパスウェイの変化は主にこのためで、上の一覧から除いています: %s",
                                                                     paste(artifact, collapse = ", ")) else "") else NULL
  )
}

#' Change of each ligand-receptor pair between conditions, per sender-receiver.
#' Pairs significant in at least one condition are listed; a missing pair
#' has probability 0 in that condition.
cellchat_lr_changes <- function(cm, eps = 1e-6) {
  cond <- cm@options$seuratMilkGUI$conditions
  if (is.null(cond)) cond <- names(cm@net)
  lr <- CellChat::subsetCommunication(cm)
  key <- function(d) paste(d$source, d$target, d$interaction_name, sep = "\r")
  a <- lr[[cond[1]]]; b <- lr[[cond[2]]]
  keys <- union(key(a), key(b))
  pick <- function(d, col) d[[col]][match(keys, key(d))]
  parts <- do.call(rbind, strsplit(keys, "\r", fixed = TRUE))
  both <- rbind(a, b)
  info <- both[match(keys, key(both)), c("ligand", "receptor", "pathway_name")]
  out <- data.frame(source = parts[, 1], target = parts[, 2], interaction = parts[, 3],
                    ligand = info$ligand, receptor = info$receptor, pathway = info$pathway_name,
                    prob_ref = pick(a, "prob"), prob_test = pick(b, "prob"), stringsAsFactors = FALSE)
  out$prob_ref[is.na(out$prob_ref)] <- 0; out$prob_test[is.na(out$prob_test)] <- 0
  out$diff <- out$prob_test - out$prob_ref
  out$log2FC <- log2((out$prob_test + eps) / (out$prob_ref + eps))
  out$change <- ifelse(out$prob_ref == 0, paste(cond[2], "のみ"),
                ifelse(out$prob_test == 0, paste(cond[1], "のみ"),
                ifelse(out$diff > 0, "増加", "減少")))
  # a pair is absent if its sender/receiver had too few cells in that condition
  ex <- cm@options$seuratMilkGUI$excluded
  out$note <- ""
  for (k in 1:2) {
    e <- ex[[cond[k]]]
    if (!length(e)) next
    zero <- if (k == 1) out$prob_ref == 0 else out$prob_test == 0
    hit <- zero & (out$source %in% e | out$target %in% e)
    out$note[hit] <- sprintf("%sで細胞数不足のため未解析", cond[k])
  }
  out <- out[order(-abs(out$diff)), ]
  rownames(out) <- NULL
  attr(out, "conditions") <- cond
  attr(out, "excluded") <- ex
  out
}

#' Pathways with the largest changes (log2 ratio of information flow).
cellchat_pathway_change_plot <- function(pc, top = 15) {
  cond <- attr(pc, "conditions")
  d <- pc[pc$change != "有意差なし" & pc$note == "", , drop = FALSE]
  if (!nrow(d)) stop("有意に変化したパスウェイはありません。")
  d <- rbind(utils::head(d[d$log2FC > 0, ], top), utils::head(d[d$log2FC < 0, ], top))
  lim <- max(abs(d$log2FC[is.finite(d$log2FC)]))
  d$shown <- pmax(pmin(d$log2FC, lim), -lim)
  d$pathway <- factor(d$pathway, levels = d$pathway[order(d$shown)])
  ggplot2::ggplot(d, ggplot2::aes(x = .data$shown, y = .data$pathway, fill = .data$shown > 0)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_vline(xintercept = 0, color = "grey40") +
    ggplot2::geom_text(ggplot2::aes(label = ifelse(grepl("のみ", .data$change), "only", ""),
                                    hjust = ifelse(.data$shown > 0, -0.2, 1.2)), size = 3) +
    ggplot2::scale_fill_manual(values = c(`TRUE` = "#D7301F", `FALSE` = "#2C7FB8"),
                               labels = c(`TRUE` = paste("Up in", cond[2]), `FALSE` = paste("Down in", cond[2])), name = NULL) +
    ggplot2::labs(x = sprintf("log2 information flow (%s / %s)", cond[2], cond[1]), y = NULL,
                  title = "Pathways changed between conditions (CellChat, p < 0.05)") +
    ggplot2::theme_minimal(base_size = 11)
}

#' Ligand-receptor pairs (sender -> receiver) with the largest changes.
cellchat_lr_change_plot <- function(lc, top = 15, sources = NULL, targets = NULL, pathway = NULL) {
  cond <- attr(lc, "conditions")
  lc <- lc[lc$note == "", , drop = FALSE]
  if (length(sources)) lc <- lc[lc$source %in% sources, ]
  if (length(targets)) lc <- lc[lc$target %in% targets, ]
  if (!is.null(pathway) && nzchar(pathway)) lc <- lc[lc$pathway == pathway, ]
  if (!nrow(lc)) stop("この条件に合うリガンド-受容体の組がありません。")
  d <- rbind(utils::head(lc[lc$diff > 0, ], top), utils::head(lc[lc$diff < 0, ], top))
  d$label <- sprintf("%s  (%s -> %s)", d$interaction, d$source, d$target)
  d$label <- factor(make.unique(d$label), levels = make.unique(d$label)[order(d$diff)])
  ggplot2::ggplot(d, ggplot2::aes(x = .data$diff, y = .data$label)) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$diff, yend = .data$label), color = "grey60") +
    ggplot2::geom_point(ggplot2::aes(size = pmax(.data$prob_ref, .data$prob_test), color = .data$pathway)) +
    ggplot2::geom_vline(xintercept = 0, color = "grey40") +
    ggplot2::scale_size_continuous(range = c(1.5, 5), name = "Max prob.") +
    ggplot2::labs(x = sprintf("Change in communication probability (%s - %s)", cond[2], cond[1]), y = NULL,
                  color = "Pathway", title = "Ligand-receptor pairs with the largest changes") +
    ggplot2::theme_minimal(base_size = 10)
}
