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
  rv$annot <- NULL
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

  output$cc_circle <- renderPlot({
    cc <- rv$cellchat
    req(cc)
    tryCatch(cellchat_circle(cc, measure = input$cc_measure, pathway = input$cc_pathway),
             error = function(e) { plot.new(); text(0.5, 0.5, conditionMessage(e)) })
  }, res = 96)

  output$cc_bubble <- renderPlot({
    cc <- rv$cellchat
    req(cc)
    src <- if (length(input$cc_sources)) input$cc_sources else levels(cc@idents)
    tgt <- if (length(input$cc_targets)) input$cc_targets else levels(cc@idents)
    if (length(src) * length(tgt) > 60) {
      plot.new(); text(0.5, 0.5, "送り手または受け手を絞ると、\nリガンド-受容体のバブル図を表示します。")
      return()
    }
    sig <- if (nzchar(input$cc_pathway)) input$cc_pathway else NULL
    tryCatch(print(cellchat_bubble(cc, input$cc_sources, input$cc_targets, sig, top_n = 30)),
             error = function(e) { plot.new(); text(0.5, 0.5, conditionMessage(e)) })
  }, res = 96)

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
