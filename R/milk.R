# MILK (https://github.com/yachielab/milk) integration.
#
# MILK takes a CSV (no header, first column = cell ID) and writes
# <outdir>/output/vertices.csv.gz and edges.csv.gz describing a tree whose
# leaves are cells and whose internal nodes ("I1", "I2", ...) are groups formed
# at a given recursive iteration. Cutting the tree at iteration k gives a
# partition of all cells; higher k means fewer, larger groups.

#' Find a way to call MILK.
#'
#' Order: explicit `path` (a `milk` executable, or a `julia` executable when
#' `julia = TRUE`), the MILK_PATH environment variable, `milk` on PATH, then
#' `julia` on PATH with the Milk package installed (Windows route).
#' @return list(command, prefix_args, label) or NULL when nothing is found.
milk_find_command <- function(path = NULL, julia = FALSE, check_julia = TRUE) {
  julia_cmd <- function(j) list(
    command = j,
    prefix_args = c("--startup-file=no", "-e", shQuote("using Milk; exit(Milk.julia_main())"), "--"),
    label = paste("Julia:", j)
  )
  if (!is.null(path) && nzchar(path)) {
    if (!file.exists(path)) stop(sprintf("指定されたパスが見つかりません: %s", path))
    if (julia || grepl("julia(\\.exe)?$", basename(path), ignore.case = TRUE)) return(julia_cmd(path))
    return(list(command = path, prefix_args = character(0), label = path))
  }
  env <- Sys.getenv("MILK_PATH")
  if (nzchar(env) && file.exists(env)) return(list(command = env, prefix_args = character(0), label = env))
  milk <- Sys.which("milk")
  if (nzchar(milk)) return(list(command = unname(milk), prefix_args = character(0), label = unname(milk)))
  j <- Sys.which("julia")
  if (nzchar(j)) {
    if (!check_julia) return(julia_cmd(unname(j)))
    ok <- suppressWarnings(system2(j, c("--startup-file=no", "-e", shQuote("using Milk")),
                                   stdout = FALSE, stderr = FALSE))
    if (identical(ok, 0L)) return(julia_cmd(unname(j)))
  }
  NULL
}

#' Write a reduction (default PCA) to the CSV format MILK expects.
milk_write_input <- function(obj, file, reduction = "pca", dims = 30) {
  if (!reduction %in% names(obj@reductions)) stop(sprintf("次元削減 '%s' がありません。", reduction))
  emb <- SeuratObject::Embeddings(obj, reduction)
  emb <- emb[, seq_len(min(dims, ncol(emb))), drop = FALSE]
  if (any(grepl(",", rownames(emb)))) stop("細胞IDにカンマが含まれているため、MILK用のCSVを書き出せません。")
  utils::write.table(emb, file, sep = ",", col.names = FALSE, row.names = TRUE, quote = FALSE)
  invisible(file)
}

#' Run MILK.
#'
#' @param cmd Output of [milk_find_command()].
#' @return Path of the output directory. The log is written next to it, as
#'   `<outdir>.log`.
milk_run <- function(cmd, input, outdir, percentile = 1.0, metric = "euclidean",
                     linkage = "ward", threads = 1, seed = 21, extra_args = character(0)) {
  parent <- dirname(outdir)
  dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  outdir <- file.path(normalizePath(parent), basename(outdir))
  # The log must live outside `outdir`: MILK deletes `outdir` on start, and on
  # Windows a file that is open (our log redirect) cannot be deleted.
  log <- paste0(outdir, ".log")
  # Remove the previous result ourselves so MILK does not have to.
  if (dir.exists(outdir)) {
    unlink(outdir, recursive = TRUE, force = TRUE)
    if (dir.exists(outdir)) {
      stop(sprintf("前回のMILK出力フォルダを削除できません。エクスプローラー等で開いていないか確認してください: %s", outdir))
    }
  }
  args <- c(cmd$prefix_args,
            "-i", shQuote(normalizePath(input)),
            "-o", shQuote(outdir),
            "-t", format(percentile),
            "-m", metric,
            "--linkage", linkage,
            "-T", as.integer(threads),
            "-r", as.integer(seed),
            "--force-overwrite",
            extra_args)
  status <- system2(cmd$command, args, stdout = log, stderr = log)
  vert <- file.path(outdir, "output", "vertices.csv.gz")
  if (!identical(as.integer(status), 0L) || !file.exists(vert)) {
    log_lines <- if (file.exists(log)) readLines(log, warn = FALSE) else character(0)
    hint <- milk_error_hint(log_lines)
    tail_log <- paste(utils::tail(log_lines, 15), collapse = "\n")
    stop(sprintf("MILKの実行に失敗しました (終了コード %s)。%s\nログ: %s\n%s",
                 status, if (nzchar(hint)) paste0("\n", hint) else "", log, tail_log))
  }
  outdir
}

# Translate known MILK failures into an actionable message.
milk_error_hint <- function(log_lines) {
  txt <- paste(log_lines, collapse = "\n")
  if (grepl("symlink", txt, ignore.case = TRUE)) {
    return(paste("原因: Windowsでシンボリックリンクを作成できませんでした。",
                 "「設定 → システム → 開発者向け → 開発者モード」をオンにしてから、Rを再起動して実行し直してください。"))
  }
  if (grepl("EBUSY|EPERM|EACCES|resource busy|permission denied", txt, ignore.case = TRUE)) {
    return(paste("原因: ファイルが使用中か、書き込み権限がありません。",
                 "作業フォルダをエクスプローラー等で開いていないか確認するか、別の作業フォルダを指定してください。"))
  }
  if (grepl("Package Milk not found|ArgumentError: Package Milk", txt)) {
    return("原因: JuliaにMILKがインストールされていません。READMEの手順3を実行してください。")
  }
  ""
}

#' Read MILK output tables.
milk_read <- function(outdir) {
  base <- file.path(outdir, "output")
  if (!dir.exists(base)) base <- outdir
  v <- utils::read.csv(gzfile(file.path(base, "vertices.csv.gz")), stringsAsFactors = FALSE)
  e <- utils::read.csv(gzfile(file.path(base, "edges.csv.gz")), stringsAsFactors = FALSE)
  v$parent <- e$source[match(v$node_id, e$target)]
  structure(list(vertices = v, edges = e), class = "milk_tree")
}

#' Number of groups at each iteration.
milk_level_table <- function(milk) {
  v <- milk$vertices
  internal <- v[v$iteration > 0, , drop = FALSE]
  tab <- stats::aggregate(node_id ~ iteration, data = internal, FUN = length)
  names(tab)[2] <- "n_groups"
  thr <- tapply(internal$threshold, internal$iteration, function(x) x[1])
  tab$threshold <- as.numeric(thr[as.character(tab$iteration)])
  tab
}

# For every node, its ancestor at iteration <= `level` that is closest to the
# root. Leaves (cells) are at iteration 0.
.ancestor_at <- function(v, nodes, level) {
  idx <- match(nodes, v$node_id)
  parent_idx <- match(v$parent, v$node_id)
  repeat {
    p <- parent_idx[idx]
    move <- !is.na(p) & v$iteration[p] <= level
    if (!any(move)) break
    idx[move] <- p[move]
  }
  v$node_id[idx]
}

#' Assign each cell to its MILK group at a given iteration.
#'
#' @return Character vector named by cell (NA for cells not in the tree).
milk_assign <- function(milk, cells, level) {
  v <- milk$vertices
  in_tree <- cells %in% v$node_id
  out <- rep(NA_character_, length(cells))
  out[in_tree] <- .ancestor_at(v, cells[in_tree], level)
  stats::setNames(out, cells)
}

#' Plot the upper part of the MILK tree.
#'
#' @param min_level Lowest iteration to draw (higher = fewer nodes).
#' @param values Optional named numeric (per cell) used to colour nodes by the
#'   mean over member cells, e.g. a gene's expression.
#' @param labels Optional named character (per cell); nodes are coloured by
#'   the most frequent label among member cells.
milk_tree_plot <- function(milk, cells, min_level, values = NULL, labels = NULL,
                           value_name = "Mean expression") {
  v <- milk$vertices
  nodes <- v[v$iteration >= min_level, , drop = FALSE]
  if (nrow(nodes) > 3000) stop("表示するノードが多すぎます。最下層の反復を上げてください。")
  edges <- data.frame(from = nodes$parent, to = nodes$node_id, stringsAsFactors = FALSE)
  edges <- edges[!is.na(edges$from) & edges$from %in% nodes$node_id, , drop = FALSE]
  g <- igraph::graph_from_data_frame(edges, directed = TRUE, vertices = nodes["node_id"])
  roots <- which(igraph::degree(g, mode = "in") == 0)
  lay <- igraph::layout_as_tree(g, root = roots, mode = "out")
  pos <- data.frame(node_id = igraph::V(g)$name, x = lay[, 1], y = lay[, 2])
  pos <- merge(pos, nodes[, c("node_id", "total_group_size", "iteration")], by = "node_id")

  # member cells of each drawn node: walk each cell up to every drawn level
  fill <- NULL
  if (!is.null(values) || !is.null(labels)) {
    stat <- stats::setNames(rep(NA, nrow(pos)), pos$node_id)
    for (lvl in sort(unique(pos$iteration))) {
      grp <- milk_assign(milk, cells, lvl)
      at_lvl <- pos$node_id[pos$iteration == lvl]
      grp[!grp %in% at_lvl] <- NA
      if (!is.null(values)) {
        m <- tapply(values[cells], grp, mean, na.rm = TRUE)
      } else {
        m <- tapply(as.character(labels[cells]), grp, function(x) names(which.max(table(x))))
      }
      stat[names(m)] <- m
    }
    fill <- stat[pos$node_id]
  }
  pos$fill <- if (is.null(fill)) NA else unname(fill)

  seg <- merge(edges, pos[, c("node_id", "x", "y")], by.x = "from", by.y = "node_id")
  seg <- merge(seg, pos[, c("node_id", "x", "y")], by.x = "to", by.y = "node_id", suffixes = c("", "_end"))

  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = seg, ggplot2::aes(x = .data$x, y = .data$y, xend = .data$x_end, yend = .data$y_end),
                          color = "grey70", linewidth = 0.3)
  if (!is.null(values)) {
    p <- p + ggplot2::geom_point(data = pos, ggplot2::aes(x = .data$x, y = .data$y, size = .data$total_group_size, color = .data$fill)) +
      ggplot2::scale_color_gradient(low = "grey85", high = "#D7301F", name = value_name)
  } else if (!is.null(labels)) {
    p <- p + ggplot2::geom_point(data = pos, ggplot2::aes(x = .data$x, y = .data$y, size = .data$total_group_size, color = .data$fill)) +
      ggplot2::labs(color = "Majority label")
  } else {
    p <- p + ggplot2::geom_point(data = pos, ggplot2::aes(x = .data$x, y = .data$y, size = .data$total_group_size), color = "#4C72B0")
  }
  p + ggplot2::scale_size_continuous(range = c(0.8, 6), name = "Cells") +
    ggplot2::theme_void(base_size = 12)
}

milk_code <- function(dims, percentile, metric, linkage, level, reduction = "pca") {
  c(
    sprintf('write.table(Embeddings(obj, "%s")[, 1:%d], "milk_input.csv", sep = ",", col.names = FALSE, quote = FALSE)', reduction, as.integer(dims)),
    sprintf('system2("milk", c("-i", "milk_input.csv", "-o", "milk.out", "-t", "%s", "-m", "%s", "--linkage", "%s", "--force-overwrite"))',
            format(percentile), metric, linkage),
    "# MILKの木を反復 level で切って細胞をグループ化 (seuratMilkGUI::milk_read / milk_assign)",
    'milk <- seuratMilkGUI::milk_read("milk.out")',
    sprintf('obj$milk_group <- seuratMilkGUI::milk_assign(milk, colnames(obj), level = %d)', as.integer(level))
  )
}
