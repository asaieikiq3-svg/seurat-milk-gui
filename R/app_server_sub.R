# Server logic for "6. サブクラスタリング", SingleR in "5. 細胞型の推定", and
# "10. 細胞間相互作用".

# The object at the bottom of the focus stack (all cells), or the current one.
full_object <- function(rv) {
  if (length(rv$focus_stack)) rv$focus_stack[[1]]$obj else rv$obj
}

reset_downstream <- function(rv) {
  rv$markers <- NULL
  rv$celltype <- NULL
  rv$search <- NULL
  rv$milk <- NULL
  rv$cellchat <- NULL
  rv$cellchat_cmp <- NULL
  rv$annot <- NULL
  rv$de <- NULL
  rv$comp <- NULL
  rv$gsea <- NULL
}

server_subcluster <- function(input, output, session, rv, add_script) {
  observeEvent(list(rv$obj, input$sc_group_by), {
    obj <- rv$obj
    req(obj, input$sc_group_by %in% colnames(obj[[]]))
    lv <- levels(factor(obj[[input$sc_group_by, drop = TRUE]]))
    updateSelectizeInput(session, "sc_groups", choices = lv,
                         selected = intersect(isolate(input$sc_groups), lv))
  })

  output$sc_choir_note <- renderUI({
    if (!choir_available()) div(class = "warn-box", style = "white-space: pre-wrap; font-size: 90%;", choir_install_hint())
    else tagList(
      div(class = "step-help", "CHOIRは細胞数によっては数十分以上かかります。"),
      if (.Platform$OS.type == "windows") div(class = "warn-box", "WindowsではCHOIRの並列計算が使えないため、並列数は1で実行します。")
    )
  })

  observeEvent(input$sc_run, {
    obj <- rv$obj
    if (is.null(obj) || length(input$sc_groups) == 0) {
      showNotification("取り出すグループを選んでください。", type = "warning")
      return()
    }
    if (input$sc_method == "choir" && !choir_available()) {
      showNotification(choir_install_hint(), type = "error", duration = 20)
      return()
    }
    withProgress(message = "サブクラスタリング中...", value = 0, {
      tryCatch({
        cells <- select_cells(obj, input$sc_group_by, input$sc_groups)
        name <- trimws(input$sc_name)
        if (!nzchar(name)) name <- paste(input$sc_groups, collapse = "+")
        sub <- subcluster(obj, cells, parent_label = name, method = input$sc_norm,
                          nfeatures = input$sc_nfeatures, dims = input$sc_dims,
                          resolution = input$sc_res, k = input$sc_k,
                          method_cluster = input$sc_method, choir_alpha = input$sc_alpha,
                          n_cores = input$sc_cores,
                          progress = function(l) incProgress(1 / 8, detail = l))
        sub$parent_group <- as.character(obj[[input$sc_group_by, drop = TRUE]][match(colnames(sub), colnames(obj))])
        rv$sub_preview <- list(obj = sub, name = name, group_by = input$sc_group_by, groups = input$sc_groups,
                               code = subcluster_code(input$sc_group_by, input$sc_groups, input$sc_norm,
                                                      input$sc_nfeatures, input$sc_dims, input$sc_res,
                                                      input$sc_k, input$sc_method, input$sc_alpha,
                                                      batch = obj@misc$pipeline$batch))
      }, error = notify_error)
    })
  })

  output$sc_status <- renderUI({
    p <- rv$sub_preview
    if (is.null(p)) return(div(class = "step-help", "グループを選んで「サブクラスタリングを実行」を押してください。"))
    div(class = "status-box", sprintf("「%s」: %d 細胞を %d のサブクラスタに分けました。良ければ「このサブセットに切り替えて詳しく解析」を押してください。",
                                      p$name, ncol(p$obj), nlevels(p$obj$seurat_clusters)))
  })

  output$sc_parent_umap <- renderPlot({
    obj <- rv$obj
    req(obj, "umap" %in% names(obj@reductions), input$sc_group_by %in% colnames(obj[[]]))
    obj$.selected <- ifelse(as.character(obj[[input$sc_group_by, drop = TRUE]]) %in% input$sc_groups, "selected", "other")
    Seurat::DimPlot(obj, group.by = ".selected", cols = c(other = "grey85", selected = "#C44E52"),
                    order = "selected", raster = ncol(obj) > 1e5) +
      ggplot2::labs(title = "Selected cells") + clean_theme()
  }, res = 96)

  output$sc_umap <- renderPlot({
    p <- rv$sub_preview
    req(p)
    cluster_plot(p$obj) + ggplot2::labs(title = sprintf("%s: subclusters", p$name))
  }, res = 96)

  output$sc_crosstab <- renderTable({
    p <- rv$sub_preview
    req(p)
    tab <- table(サブクラスタ = p$obj$seurat_clusters, 元のグループ = p$obj$parent_group)
    as.data.frame.matrix(tab)
  }, rownames = TRUE)

  observeEvent(input$board_sc, {
    p <- rv$sub_preview
    req(p)
    session$userData$board_add(sprintf("Subclusters: %s", p$name), cluster_plot(p$obj) + ggplot2::labs(title = p$name))
  })

  observeEvent(input$sc_enter, {
    p <- rv$sub_preview
    req(p)
    rv$focus_stack <- c(rv$focus_stack, list(list(obj = rv$obj, name = p$name, annot = rv$annot)))
    rv$obj <- p$obj
    rv$sub_preview <- NULL
    reset_downstream(rv)
    add_script(sprintf("サブクラスタリング: %s", p$name), p$code)
    updateNavbarPage(session, "main_tabs", "celltype")
    showNotification(sprintf("サブセット「%s」に切り替えました。", p$name), type = "message")
  })

  output$focus_banner <- renderUI({
    st <- rv$focus_stack
    if (length(st) == 0) return(NULL)
    path <- paste(c("全細胞", vapply(st, function(x) x$name, character(1))), collapse = " › ")
    div(class = "focus-banner",
        strong("サブセットを解析中: "), path, sprintf(" (%d 細胞) ", ncol(rv$obj)),
        actionButton("sc_exit", "全体に戻る (結果を書き戻す)", class = "btn-sm btn-warning"))
  })

  observeEvent(input$sc_exit, {
    st <- rv$focus_stack
    req(length(st) > 0)
    top <- st[[length(st)]]
    merged <- tryCatch(merge_subclusters(top$obj, rv$obj, prefix = make.names(top$name)), error = notify_error)
    req(merged)
    rv$focus_stack <- st[-length(st)]
    rv$obj <- merged
    reset_downstream(rv)
    add_script(sprintf("サブクラスタの結果を書き戻す: %s", top$name), c(
      sprintf('obj$subcluster <- as.character(obj$%s)', if ("subcluster" %in% colnames(top$obj[[]])) "subcluster" else "seurat_clusters"),
      sprintf('obj$subcluster[match(colnames(sub), colnames(obj))] <- paste0("%s_", sub$seurat_clusters)', make.names(top$name))))
    showNotification("サブクラスタを subcluster 列に書き戻しました (サブセット内で付けた注釈は cell_type_fine 列)。",
                     type = "message", duration = 10)
  })
}

server_singler <- function(input, output, session, rv) {
  output$ct_singler_note <- renderUI({
    if (!singler_available()) {
      div(class = "warn-box", style = "white-space: pre-wrap; font-size: 90%;", singler_install_hint())
    } else {
      div(class = "step-help", "初回は参照データのダウンロードに数分かかります (インターネット接続が必要)。")
    }
  })
}

# Called from the cell type observer when the SingleR box is ticked.
add_singler_result <- function(res, obj, groups, ref, label_col) {
  sr <- run_singler(obj, groups, ref = ref, label_col = label_col)
  res$clusters <- merge(res$clusters, sr$clusters, by = "group", all.x = TRUE, sort = FALSE)
  res$clusters <- res$clusters[order(match(res$clusters$group, levels(droplevels(factor(groups))))), ]
  res$singler <- sr
  res
}

server_cellchat <- function(input, output, session, rv, add_script) {
  output$cc_install_note <- renderUI({
    if (!cellchat_available()) div(class = "warn-box", style = "white-space: pre-wrap; font-size: 90%;", cellchat_install_hint())
  })

  observeEvent(rv$obj, {
    obj <- rv$obj
    if (is.null(obj)) return()
    cols <- discrete_columns(obj)
    cur <- isolate(input$cc_group_by)
    pref <- intersect(c("cell_type", "predicted_type", "seurat_clusters"), cols)[1]
    updateSelectInput(session, "cc_group_by", choices = cols,
                      selected = if (!is.null(cur) && cur %in% cols && cur != "seurat_clusters") cur else pref)
  })

  observeEvent(input$cc_run, {
    obj <- rv$obj
    if (!cellchat_available()) {
      showNotification(cellchat_install_hint(), type = "error", duration = 20)
      return()
    }
    req(obj, input$cc_group_by %in% colnames(obj[[]]))
    if (length(input$cc_categories) == 0) {
      showNotification("相互作用の種類を1つ以上選んでください。", type = "warning")
      return()
    }
    withProgress(message = "CellChatを実行中...", value = 0, {
      tryCatch({
        cc <- run_cellchat(obj, obj[[input$cc_group_by, drop = TRUE]], categories = input$cc_categories,
                           min_cells = input$cc_min_cells,
                           progress = function(l) incProgress(0.2, detail = l))
        rv$cellchat <- cc
        lv <- levels(cc@idents)
        updateSelectInput(session, "cc_pathway", choices = c("全体" = "", cellchat_pathways(cc)))
        updateSelectizeInput(session, "cc_sources", choices = lv, selected = character(0))
        updateSelectizeInput(session, "cc_targets", choices = lv, selected = character(0))
        add_script("細胞間相互作用 (CellChat v2)", cellchat_code(input$cc_group_by, input$cc_categories, input$cc_min_cells))
      }, error = notify_error)
    })
  })

  output$cc_status <- renderUI({
    cc <- rv$cellchat
    if (is.null(cc)) return(div(class = "step-help", "グループの列を選んで「CellChat を実行」を押してください。細胞型の名前を付けた列 (cell_type など) を使うと図が読みやすくなります。"))
    ex <- cc@options$seuratMilkGUI$excluded_groups
    tagList(
      div(class = "status-box", sprintf("%d グループ、有意なリガンド-受容体の組み合わせ %d 件、パスウェイ %d 件。",
                                        nlevels(cc@idents), nrow(CellChat::subsetCommunication(cc)),
                                        length(cc@netP$pathways))),
      if (length(ex)) div(class = "warn-box", paste("細胞数が少ないため除外したグループ:", paste(ex, collapse = ", "))),
      div(class = "warn-box", "推定は発現量に基づく予測で、実際に相互作用していることの証明ではありません。手法によって結果が異なることも報告されています (Dimitrov et al., Nat Commun 2022)。")
    )
  })

  output$cc_plot_help <- renderUI({
    div(class = "step-help", cellchat_plot_help[[input$cc_plot_type]])
  })

  output$cc_main <- renderPlot({
    cc <- rv$cellchat
    store <- isolate(rv$cellchat_cache_store)
    if (!is.null(store) && identical(store@net$weight, cc@net$weight)) cc <- store
    req(cc)
    tryCatch({
      upd <- cellchat_draw(cc, input$cc_plot_type, pathway = input$cc_pathway,
                           sources = input$cc_sources, targets = input$cc_targets,
                           measure = input$cc_measure, top_pathways = input$cc_top_pw,
                           pattern = input$cc_pattern, k = input$cc_k)
      if (input$cc_plot_type %in% c("functional", "river", "pattern_dot")) isolate(rv$cellchat_cache_store <- upd)
    }, error = function(e) { graphics::plot.new(); graphics::text(0.5, 0.5, conditionMessage(e)) })
  }, res = 96)

  output$cc_dl <- downloadHandler(
    filename = function() sprintf("cellchat_%s_%s.%s", input$cc_plot_type, format(Sys.Date(), "%Y%m%d"), input$cc_fmt),
    content = function(file) {
      cc <- rv$cellchat
      store <- rv$cellchat_cache_store
      if (!is.null(store) && identical(store@net$weight, cc@net$weight)) cc <- store
      open_device(file, input$cc_fmt, input$cc_w, input$cc_h)
      on.exit(grDevices::dev.off())
      cellchat_draw(cc, input$cc_plot_type, pathway = input$cc_pathway,
                    sources = input$cc_sources, targets = input$cc_targets,
                    measure = input$cc_measure, top_pathways = input$cc_top_pw,
                    pattern = input$cc_pattern, k = input$cc_k)
    }
  )

  # --- condition comparison -------------------------------------------------
  observeEvent(rv$obj, {
    obj <- rv$obj
    if (is.null(obj)) return()
    cols <- discrete_columns(obj)
    cur <- isolate(input$ccc_condition)
    updateSelectInput(session, "ccc_condition", choices = cols,
                      selected = if (!is.null(cur) && cur %in% cols) cur else intersect(c("condition", cols), cols)[1])
  })
  observeEvent(list(rv$obj, input$ccc_condition), {
    obj <- rv$obj
    req(obj, input$ccc_condition %in% colnames(obj[[]]))
    lv <- order_conditions(as.character(obj[[input$ccc_condition, drop = TRUE]]))
    updateSelectInput(session, "ccc_ref", choices = lv, selected = lv[1])
    updateSelectInput(session, "ccc_test", choices = lv, selected = lv[min(2, length(lv))])
  })

  observeEvent(input$ccc_run, {
    obj <- rv$obj
    if (!cellchat_available()) { showNotification(cellchat_install_hint(), type = "error", duration = 20); return() }
    req(obj, input$cc_group_by %in% colnames(obj[[]]), input$ccc_condition %in% colnames(obj[[]]))
    if (identical(input$ccc_ref, input$ccc_test)) { showNotification("異なる2つの条件を選んでください。", type = "warning"); return() }
    withProgress(message = "条件ごとにCellChatを実行中...", value = 0, {
      tryCatch({
        cm <- run_cellchat_compare(obj, obj[[input$cc_group_by, drop = TRUE]], obj[[input$ccc_condition, drop = TRUE]],
                                   conditions = c(input$ccc_ref, input$ccc_test), categories = input$cc_categories,
                                   min_cells = input$cc_min_cells,
                                   progress = function(l) incProgress(0.45, detail = l))
        rv$cellchat_cmp <- cm
        all_pw <- unique(unlist(lapply(cm@netP, function(z) z$pathways)))
        updateSelectInput(session, "cc_pathway", choices = c("全体" = "", all_pw))
        lv <- levels(cm@idents$joint)
        updateSelectizeInput(session, "cc_sources", choices = lv, selected = character(0))
        updateSelectizeInput(session, "cc_targets", choices = lv, selected = character(0))
        add_script("細胞間相互作用の条件間比較 (CellChat)", c(
          "# 条件ごとに上の手順で cc_ref, cc_test を作成し、細胞グループを揃えてから統合",
          sprintf('cm <- mergeCellChat(list(%s = cc_ref, %s = cc_test), add.names = c("%s", "%s"))',
                  make.names(input$ccc_ref), make.names(input$ccc_test), input$ccc_ref, input$ccc_test),
          'rankNet(cm, mode = "comparison", stacked = TRUE, do.stat = TRUE)'))
      }, error = notify_error)
    })
  })

  output$ccc_status <- renderUI({
    cm <- rv$cellchat_cmp
    if (is.null(cm)) return(NULL)
    o <- cm@options$seuratMilkGUI
    div(class = "status-box", sprintf("%s (基準) と %s を比較。グループ %d 個。", o$conditions[1], o$conditions[2], nlevels(cm@idents$joint)))
  })
  observeEvent(input$board_ccc, {
    cm <- rv$cellchat_cmp
    req(cm)
    type <- input$ccc_plot_type; src <- input$cc_sources; tgt <- input$cc_targets
    meas <- input$cc_measure; pw <- input$cc_pathway
    session$userData$board_add(sprintf("CellChat comparison: %s", names(cellchat_compare_types)[cellchat_compare_types == type]),
                               function() cellchat_compare_draw(cm, type, src, tgt, meas, pw),
                               kind = cellchat_kind(type))
  })
  observeEvent(input$board_cc, {
    cc <- rv$cellchat
    req(cc)
    store <- rv$cellchat_cache_store
    if (!is.null(store) && identical(store@net$weight, cc@net$weight)) cc <- store
    type <- input$cc_plot_type
    args <- list(pathway = input$cc_pathway, sources = input$cc_sources, targets = input$cc_targets,
                 measure = input$cc_measure, top_pathways = input$cc_top_pw, pattern = input$cc_pattern, k = input$cc_k)
    session$userData$board_add(sprintf("CellChat: %s%s", names(cellchat_plot_types)[cellchat_plot_types == type],
                                       if (nzchar(input$cc_pathway)) paste0(" (", input$cc_pathway, ")") else ""),
                               function() do.call(cellchat_draw, c(list(cc, type), args)),
                               kind = cellchat_kind(type))
  })

  ccc_changes <- reactive({
    cm <- rv$cellchat_cmp
    req(cm)
    list(pw = cellchat_pathway_changes(cm), lr = cellchat_lr_changes(cm))
  })

  output$ccc_summary <- renderUI({
    req(rv$cellchat_cmp)
    ch <- tryCatch(ccc_changes(), error = function(e) NULL)
    if (is.null(ch)) return(NULL)
    sm <- cellchat_change_summary(ch$pw, ch$lr)
    tagList(
      div(class = "status-box", style = "white-space: normal;",
          strong(sm$up), br(), strong(sm$down), br(), sm$lr_up, br(), sm$lr_down),
      if (!is.null(sm$excluded)) div(class = "warn-box", sm$excluded))
  })

  fmt_num <- function(d) { num <- vapply(d, is.numeric, logical(1)); d[num] <- lapply(d[num], signif, 3); d }

  output$ccc_pw_table <- DT::renderDT({
    ch <- ccc_changes()
    cond <- attr(ch$pw, "conditions")
    d <- fmt_num(ch$pw)
    names(d) <- c("パスウェイ", paste("情報量", cond[1]), paste("情報量", cond[2]), "p", "log2比", "変化", "備考")
    DT::datatable(d, rownames = FALSE, selection = "single", filter = "top", options = list(pageLength = 10, scrollX = TRUE)) |>
      DT::formatStyle("変化", color = DT::styleEqual(unique(d[["変化"]]),
        ifelse(grepl("増加|のみ", unique(d[["変化"]])) & !grepl(cond[1], unique(d[["変化"]])), "#D7301F",
               ifelse(unique(d[["変化"]]) == "有意差なし", "grey", "#2C7FB8"))))
  })
  observeEvent(input$ccc_pw_table_rows_selected, {
    pw <- ccc_changes()$pw$pathway[input$ccc_pw_table_rows_selected]
    cm <- rv$cellchat_cmp
    all_pw <- unique(unlist(lapply(cm@netP, function(z) z$pathways)))
    updateSelectInput(session, "cc_pathway", choices = c("全体" = "", all_pw), selected = pw)
  })

  lr_view <- reactive({
    lc <- ccc_changes()$lr
    if (length(input$cc_sources)) lc <- lc[lc$source %in% input$cc_sources, ]
    if (length(input$cc_targets)) lc <- lc[lc$target %in% input$cc_targets, ]
    if (!is.null(input$cc_pathway) && nzchar(input$cc_pathway)) lc <- lc[lc$pathway == input$cc_pathway, ]
    lc
  })
  output$ccc_lr_table <- DT::renderDT({
    lc <- lr_view()
    cond <- attr(ccc_changes()$lr, "conditions")
    d <- fmt_num(lc[, c("source", "target", "ligand", "receptor", "pathway", "prob_ref", "prob_test", "diff", "log2FC", "change", "note")])
    names(d) <- c("送り手", "受け手", "リガンド", "受容体", "パスウェイ", paste("確率", cond[1]), paste("確率", cond[2]), "差", "log2比", "変化", "備考")
    DT::datatable(d, rownames = FALSE, filter = "top", options = list(pageLength = 10, scrollX = TRUE))
  })
  output$ccc_pw_csv <- downloadHandler(filename = "cellchat_pathway_changes.csv",
    content = function(file) utils::write.csv(ccc_changes()$pw, file, row.names = FALSE))
  output$ccc_lr_csv <- downloadHandler(filename = "cellchat_LR_changes.csv",
    content = function(file) utils::write.csv(ccc_changes()$lr, file, row.names = FALSE))

  output$ccc_help <- renderUI(div(class = "step-help", cellchat_compare_help[[input$ccc_plot_type]]))
  ccc_draw <- function() {
    cm <- rv$cellchat_cmp
    req(cm)
    cellchat_compare_draw(cm, input$ccc_plot_type, input$cc_sources, input$cc_targets, input$cc_measure, input$cc_pathway)
  }
  output$ccc_main <- renderPlot(tryCatch(ccc_draw(), error = function(e) { graphics::plot.new(); graphics::text(0.5, 0.5, conditionMessage(e)) }), res = 96)
  output$ccc_dl <- downloadHandler(
    filename = function() sprintf("cellchat_compare_%s.%s", input$ccc_plot_type, input$ccc_fmt),
    content = function(file) { open_device(file, input$ccc_fmt, input$ccc_w, input$ccc_h); on.exit(grDevices::dev.off()); ccc_draw() })

  cc_table_view <- reactive({
    cc <- rv$cellchat
    req(cc)
    df <- cellchat_table(cc, input$cc_sources, input$cc_targets,
                         if (nzchar(input$cc_pathway)) input$cc_pathway else NULL)
    df[, intersect(c("source", "target", "ligand", "receptor", "prob", "pval", "pathway_name", "annotation"), names(df))]
  })

  output$cc_table <- DT::renderDT({
    df <- cc_table_view()
    df$prob <- signif(df$prob, 3)
    DT::datatable(df, rownames = FALSE, filter = "top", options = list(pageLength = 15, scrollX = TRUE))
  })

  output$cc_dl_table <- downloadHandler(
    filename = function() sprintf("cellchat_LR_%s.csv", format(Sys.Date(), "%Y%m%d")),
    content = function(file) utils::write.csv(CellChat::subsetCommunication(rv$cellchat), file, row.names = FALSE)
  )
  output$cc_dl_obj <- downloadHandler(
    filename = function() sprintf("cellchat_%s.rds", format(Sys.Date(), "%Y%m%d")),
    content = function(file) saveRDS(rv$cellchat, file)
  )
}
