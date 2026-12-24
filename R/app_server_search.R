# Server logic for "4. 設定の探索" and "5. 細胞型の推定".

parse_number_list <- function(text) {
  x <- suppressWarnings(as.numeric(unlist(strsplit(text, "[,;\\s]+", perl = TRUE))))
  sort(unique(x[!is.na(x)]))
}

server_celltype <- function(input, output, session, rv, add_script) {
  marker_db <- reactive({
    f <- input$ct_db_file
    tryCatch(load_marker_db(if (is.null(f)) NULL else f$datapath), error = notify_error)
  })

  output$ct_db_download <- downloadHandler(
    filename = "mouse_markers.csv",
    content = function(file) file.copy(system.file("extdata", "mouse_markers.csv", package = "seuratMilkGUI"), file)
  )

  observeEvent(input$ct_run, {
    obj <- rv$obj
    if (is.null(obj) || !input$ct_group_by %in% colnames(obj[[]])) {
      showNotification("先に「3. 解析」でクラスタリングまで実行してください。", type = "error")
      return()
    }
    db <- marker_db()
    req(db)
    withProgress(message = "細胞型を推定中...", value = 0.3, {
      tryCatch({
        groups <- obj[[input$ct_group_by, drop = TRUE]]
        bg <- if (length(rv$focus_stack)) full_object(rv) else NULL
        res <- predict_cell_types(obj, groups, tissues = input$ct_tissues, db = db,
                                  min_margin = input$ct_margin, background = bg,
                                  lineages = input$ct_lineages, exclude_erythroid = isTRUE(input$ct_no_erythroid))
        res$group_by <- input$ct_group_by
        if (isTRUE(input$ct_singler)) {
          need <- if (input$ct_singler_ref == "custom") requireNamespace("SingleR", quietly = TRUE) else singler_available()
          if (!need) stop(singler_install_hint())
          incProgress(0.3, detail = "SingleR (参照データの読み込みと判定)")
          if (input$ct_singler_ref == "custom") {
            if (is.null(rv$custom_ref_obj)) stop("先に「参照データを読み込む」を押してください。")
            ref <- seurat_to_reference(rv$custom_ref_obj, input$ct_ref_label)
            res <- add_singler_result(res, obj, groups, ref, "label")
          } else {
            res <- add_singler_result(res, obj, groups, input$ct_singler_ref, input$ct_singler_level)
          }
          obj$singler_label <- res$singler$cells$pruned
        }
        rv$celltype <- res
        lab <- res$clusters$label[match(as.character(groups), res$clusters$group)]
        obj$predicted_type <- lab
        obj$predicted_type_cell <- unname(res$cells[colnames(obj)])
        rv$obj <- obj
        tissues <- if (length(input$ct_tissues)) paste0('"', input$ct_tissues, '"', collapse = ", ") else ""
        add_script("細胞型の推定 (マーカー遺伝子セット)", c(
          sprintf('pred <- seuratMilkGUI::predict_cell_types(obj, obj$%s, tissues = c(%s), min_margin = %s, lineages = %s, exclude_erythroid = %s)',
                  input$ct_group_by, tissues, input$ct_margin,
                  if (length(input$ct_lineages)) sprintf("c(%s)", paste0('"', input$ct_lineages, '"', collapse = ", ")) else "NULL",
                  isTRUE(input$ct_no_erythroid)),
          sprintf('obj$predicted_type <- pred$clusters$label[match(as.character(obj$%s), pred$clusters$group)]', input$ct_group_by),
          "obj$predicted_type_cell <- unname(pred$cells[colnames(obj)])",
          if (isTRUE(input$ct_singler) && input$ct_singler_ref == "custom") c(
            sprintf('ref <- seuratMilkGUI::seurat_to_reference("%s", label_col = "%s")', input$ct_ref_path, input$ct_ref_label),
            'sr <- SingleR::SingleR(test = GetAssayData(obj, layer = "data"), ref = ref, labels = ref$label)',
            "obj$singler_label <- sr$pruned.labels") else
          if (isTRUE(input$ct_singler)) c(
            sprintf('ref <- celldex::%s()', if (input$ct_singler_ref == "ImmGen") "ImmGenData" else "MouseRNAseqData"),
            sprintf('sr <- SingleR::SingleR(test = GetAssayData(obj, layer = "data"), ref = ref, labels = ref$%s)', input$ct_singler_level),
            "obj$singler_label <- sr$pruned.labels")))
      }, error = notify_error)
    })
  })

  output$ct_status <- renderUI({
    res <- rv$celltype
    if (is.null(res)) return(div(class = "step-help", "組織を選んで「細胞型を推定」を押してください。"))
    n_low <- sum(res$clusters$confidence == "低")
    msg <- sprintf("%d グループを推定しました (確信度「低」: %d)。メタデータ predicted_type (グループ単位) と predicted_type_cell (細胞単位)%s に保存済みです。",
                   nrow(res$clusters), n_low, if (!is.null(res$singler)) "、singler_label (SingleR、細胞単位)" else "")
    dropped <- res$scored$dropped
    # Real erythroid cells have tens of percent of UMIs from hemoglobin; an
    # "Erythroid" call with little hemoglobin points to ambient RNA.
    suspicious <- res$clusters$group[res$clusters$compartment == "Erythroid" & res$clusters$hb_pct < 5]
    alt <- res$clusters[nzchar(res$clusters$other_lineage), , drop = FALSE]
    tagList(
      div(class = "status-box", msg),
      if (nrow(alt))
        div(class = "warn-box", sprintf("大分類で選ばれなかった系統に、より強い候補があるグループ: %s。含まれる系統を指定して推定し直すと確かめられます。",
                                        paste(sprintf("%s (%s)", alt$group, alt$other_lineage), collapse = ", "))),
      if (length(suspicious))
        div(class = "warn-box", sprintf("グループ %s は「Erythroid」と判定されましたが、ヘモグロビン遺伝子の割合が5%%未満です。赤血球由来のRNAの混入による誤判定の可能性が高いので、「赤血球系を候補から除く」か、含まれる系統の指定を試してください。",
                                        paste(suspicious, collapse = ", "))),
      if (length(dropped)) div(class = "warn-box", paste("マーカー遺伝子がデータにほとんどないため使わなかったセット:", paste(dropped, collapse = ", ")))
    )
  })

  output$ct_table <- DT::renderDT({
    res <- rv$celltype
    req(res)
    tab <- res$clusters[, c("group", "n_cells", "compartment", "label", "confidence", "margin", "other_lineage", "hb_pct", "candidates")]
    names(tab) <- c("グループ", "細胞数", "大分類", "推定 (マーカー)", "確信度", "差", "別系統の有力候補", "ヘモグロビン %", "候補 (スコア)")
    if ("singler" %in% names(res$clusters)) {
      tab[["SingleR"]] <- res$clusters$singler
      tab[["SingleR 一致率 %"]] <- res$clusters$singler_pct
      tab[["SingleR 内訳"]] <- res$clusters$singler_top
    }
    DT::datatable(tab, rownames = FALSE, selection = "none",
                  options = list(pageLength = 50, dom = "t", scrollX = TRUE)) |>
      DT::formatStyle("確信度", color = DT::styleEqual(c("高", "低"), c("#1a7f37", "#C44E52")))
  })

  output$ct_umap <- renderPlot({
    obj <- rv$obj
    req(rv$celltype, obj, "predicted_type" %in% colnames(obj[[]]), "umap" %in% names(obj@reductions))
    col <- if (identical(input$ct_umap_level, "cell")) "predicted_type_cell" else "predicted_type"
    cluster_plot(obj, group_by = col) + Seurat::NoLegend() +
      ggplot2::labs(title = if (col == "predicted_type") "Predicted cell types (per cluster)" else "Predicted cell types (per cell)")
  }, res = 96)

  observeEvent(input$board_ct_umap, {
    obj <- rv$obj
    req(rv$celltype, obj)
    col <- if (identical(input$ct_umap_level, "cell")) "predicted_type_cell" else "predicted_type"
    session$userData$board_add(sprintf("Predicted cell types (%s)", if (col == "predicted_type") "cluster" else "cell"),
                               cluster_plot(obj, group_by = col) + Seurat::NoLegend())
  })
  observeEvent(input$board_ct_heat, {
    res <- rv$celltype
    req(res, rv$obj)
    session$userData$board_add("Marker set scores",
                               marker_score_heatmap(res$scored, rv$obj[[res$group_by, drop = TRUE]], res$clusters, max_sets = 35))
  })

  output$ct_minority <- renderTable({
    res <- rv$celltype
    obj <- rv$obj
    req(res, obj, res$group_by %in% colnames(obj[[]]))
    lab <- res$cells[colnames(obj)]
    lab[lab == "Unassigned"] <- NA
    m <- minority_labels(obj[[res$group_by, drop = TRUE]], lab)
    if (nrow(m) == 0) return(data.frame(結果 = "クラスタ内に目立つ少数の細胞型はありません。"))
    names(m) <- c("グループ", "多数派 (細胞ごと)", "少数の細胞型", "細胞数", "割合 %")
    m
  })

  output$ct_heat <- renderPlot({
    res <- rv$celltype
    obj <- rv$obj
    req(res, obj, res$group_by %in% colnames(obj[[]]))
    marker_score_heatmap(res$scored, obj[[res$group_by, drop = TRUE]], res$clusters, max_sets = 35)
  }, res = 96)

  observeEvent(input$ct_to_annot, {
    res <- rv$celltype
    req(res)
    names_map <- stats::setNames(res$clusters$label, res$clusters$group)
    if (identical(isolate(input$mk_group_by), res$group_by) && !is.null(rv$annot)) {
      an <- rv$annot
      hit <- an$group %in% names(names_map)
      an$name[hit] <- names_map[an$group[hit]]
      rv$annot <- an
    } else {
      rv$pending_annot <- names_map
      updateSelectInput(session, "mk_group_by", selected = res$group_by)
    }
    updateNavbarPage(session, "main_tabs", "markers")
    showNotification("推定を注釈表に入れました。確認・修正してから「注釈を保存」を押してください。", type = "message")
  })
}

server_custom_reference <- function(input, output, session, rv) {
  observeEvent(input$ct_ref_load, {
    path <- gsub('^"|"$', "", trimws(input$ct_ref_path))
    withProgress(message = "参照データを読み込み中...", value = 0.5, {
      tryCatch({
        if (!file.exists(path)) stop(sprintf("ファイルが見つかりません: %s", path))
        ref <- readRDS(path)
        if (!methods::is(ref, "Seurat")) stop("Seurat オブジェクトではありません。")
        rv$custom_ref_obj <- ref
        cols <- reference_label_columns(ref)
        updateSelectInput(session, "ct_ref_label", choices = cols, selected = cols[1])
      }, error = notify_error)
    })
  })
  output$ct_ref_status <- renderUI({
    ref <- rv$custom_ref_obj
    req(ref, input$ct_ref_label %in% colnames(ref[[]]))
    tab <- sort(table(ref[[input$ct_ref_label, drop = TRUE]]), decreasing = TRUE)
    div(class = "status-box", style = "font-size: 90%;",
        sprintf("%d 細胞、ラベル %d 種類: %s", ncol(ref), length(tab),
                paste(sprintf("%s (%d)", names(utils::head(tab, 12)), utils::head(tab, 12)), collapse = ", ")))
  })
}

server_search <- function(input, output, session, rv, add_script) {
  output$ps_agree_note <- renderUI({
    if (is.null(rv$celltype)) {
      div(class = "warn-box", "「推定細胞型との一致」を使うには、先に「5. 細胞型の推定」を実行してください (未実行の場合は無視されます)。")
    }
  })

  observeEvent(input$ps_run, {
    obj <- rv$obj
    if (is.null(obj) || !"pca" %in% names(obj@reductions)) {
      showNotification("先に「3. 解析」を実行してください。", type = "error")
      return()
    }
    dims <- parse_number_list(input$ps_dims)
    ks <- parse_number_list(input$ps_k)
    res <- parse_number_list(input$ps_res)
    if (!length(dims) || !length(ks) || !length(res)) {
      showNotification("主成分の数・近傍の数・解像度を数値で入力してください。", type = "error")
      return()
    }
    ref <- if (!is.null(rv$celltype) && "predicted_type_cell" %in% colnames(obj[[]])) {
      stats::setNames(as.character(obj$predicted_type_cell), colnames(obj))
    } else NULL
    weights <- c(silhouette = input$ps_w_sil, specificity = input$ps_w_spec, agreement = input$ps_w_agree)
    if (sum(weights) == 0) {
      showNotification("重みが全て0です。", type = "error")
      return()
    }
    withProgress(message = "設定を探索中...", value = 0, {
      tryCatch({
        tab <- param_search(obj, dims_grid = dims, k_grid = ks, res_grid = res, ref_labels = ref,
                            weights = weights, max_cells = input$ps_max_cells,
                            progress = function(lbl, inc) incProgress(inc * 0.8, detail = lbl))
        tab$stability <- NA_real_
        n_top <- min(input$ps_top, nrow(tab))
        if (n_top > 0) {
          top <- structure(tab[seq_len(n_top), ], cells = attr(tab, "cells"))
          tab$stability[seq_len(n_top)] <- cluster_stability(
            obj, top, n_boot = input$ps_boot,
            progress = function(lbl, inc) incProgress(inc * 0.2, detail = lbl))
        }
        rv$search <- list(tab = tab, res_grid = res, used_ref = !is.null(ref))
        add_script("設定の探索 (参考: 結果の表は画面で確認)", c(
          sprintf("search <- seuratMilkGUI::param_search(obj, dims_grid = c(%s), k_grid = c(%s), res_grid = c(%s)%s)",
                  paste(dims, collapse = ", "), paste(ks, collapse = ", "), paste(res, collapse = ", "),
                  if (!is.null(ref)) ", ref_labels = setNames(obj$predicted_type_cell, colnames(obj))" else ""),
          "head(search)"))
      }, error = notify_error)
    })
  })

  output$ps_status <- renderUI({
    s <- rv$search
    if (is.null(s)) return(div(class = "step-help", "範囲を指定して「探索を実行」を押してください。"))
    div(class = "status-box", sprintf("%d 通りを評価しました%s。上位から順に表示しています。",
                                      nrow(s$tab), if (s$used_ref) " (推定細胞型との一致を含む)" else ""))
  })

  search_view <- reactive({
    s <- rv$search
    req(s)
    t <- s$tab
    data.frame(順位 = seq_len(nrow(t)), 主成分 = t$dims, k = t$k, 解像度 = t$resolution,
               クラスタ数 = t$n_clusters, 最小クラスタ = t$min_cluster,
               シルエット = round(t$silhouette, 3), マーカー明瞭さ = round(t$specificity, 3),
               細胞型一致 = round(t$agreement, 3), 安定性 = round(t$stability, 3),
               総合 = round(t$score, 3), check.names = FALSE)
  })

  output$ps_table <- DT::renderDT({
    DT::datatable(search_view(), rownames = FALSE, selection = list(mode = "single", selected = 1),
                  options = list(pageLength = 10, scrollX = TRUE))
  })

  selected_row <- reactive({
    s <- rv$search
    req(s)
    i <- input$ps_table_rows_selected
    if (length(i) == 0) i <- 1
    s$tab[i, ]
  })

  output$ps_heat <- renderPlot({
    s <- rv$search
    req(s)
    t <- s$tab
    sel <- selected_row()
    ggplot2::ggplot(t, ggplot2::aes(x = factor(.data$resolution), y = factor(.data$dims), fill = .data$score)) +
      ggplot2::geom_tile(color = "white") +
      ggplot2::geom_text(ggplot2::aes(label = .data$n_clusters), size = 3) +
      ggplot2::geom_tile(data = sel, color = "black", fill = NA, linewidth = 1) +
      ggplot2::facet_wrap(~ paste("k =", k)) +
      ggplot2::scale_fill_viridis_c(name = "Score") +
      ggplot2::labs(x = "Resolution", y = "PCs", title = "Combined score (numbers = clusters)") +
      ggplot2::theme_minimal(base_size = 11)
  }, res = 96)

  output$ps_tree <- renderPlot({
    s <- rv$search
    obj <- rv$obj
    req(s, obj)
    sel <- selected_row()
    resolution_tree(obj, dims = sel$dims, k = sel$k, res_grid = s$res_grid)
  }, res = 96)

  observeEvent(input$ps_apply, {
    obj <- rv$obj
    req(obj, rv$search)
    p <- selected_row()
    withProgress(message = "選んだ設定でクラスタリング中...", value = 0.3, {
      tryCatch({
        prev_dims <- obj@misc$pipeline$dims
        redo_umap <- is.null(prev_dims) || prev_dims != p$dims || !"umap" %in% names(obj@reductions)
        obj <- recluster(obj, dims = p$dims, resolution = p$resolution, k = p$k, umap = redo_umap)
        obj@misc$pipeline$dims <- p$dims
        obj@misc$pipeline$k <- p$k
        obj@misc$pipeline$resolution <- p$resolution
        rv$obj <- obj
        rv$markers <- NULL
        rv$celltype <- NULL
        updateNumericInput(session, "pl_dims", value = p$dims)
        updateNumericInput(session, "pl_k", value = p$k)
        updateNumericInput(session, "pl_res", value = p$resolution)
        lines <- recluster_code(p$dims, p$resolution, p$k, reduction = analysis_reduction(obj))
        add_script("探索で選んだ設定を適用", if (redo_umap) lines else lines[1:2])
        showNotification(sprintf("主成分 %d、k %d、解像度 %s を適用しました (%d クラスタ)。クラスタが変わったので、細胞型の推定はやり直してください。",
                                 p$dims, p$k, format(p$resolution), p$n_clusters), type = "message", duration = 10)
      }, error = notify_error)
    })
  })
}
