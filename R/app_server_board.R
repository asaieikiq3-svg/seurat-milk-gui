# Server logic for "9. 遺伝子セットのスコア" and "13. 図版".

cellchat_base_types <- c("circle", "chord", "diff_circle")
cellchat_raster_types <- c("heatmap", "role_heatmap", "diff_heatmap")
cellchat_kind <- function(type) {
  if (type %in% cellchat_raster_types) "raster" else if (type %in% cellchat_base_types) "base" else "grid"
}

server_board <- function(input, output, session, rv) {
  rv$board <- list()
  rv$board_id <- 0L

  # Add a figure. `x` is a ggplot or a drawing function (see as_panel()).
  board_add <- function(title, x, kind = "grid") {
    tryCatch({
      panel <- as_panel(x, kind)
      # build now so that errors show here, not later in the board
      if (inherits(panel, "patchwork")) patchwork::patchworkGrob(panel) else ggplot2::ggplot_build(panel)
      rv$board_id <- rv$board_id + 1L
      rv$board[[length(rv$board) + 1]] <- list(id = rv$board_id, title = title, plot = panel)
      showNotification(sprintf("図版に追加しました (%d 枚目): %s", length(rv$board), title), type = "message")
    }, error = function(e) showNotification(paste("図版に追加できません:", conditionMessage(e)), type = "error", duration = 10))
  }
  session$userData$board_add <- board_add

  observeEvent(input$bd_clear, rv$board <- list())

  output$bd_list <- renderUI({
    b <- rv$board
    if (!length(b)) return(div(class = "step-help", "まだ図がありません。各タブの「図版に追加」を押してください。"))
    tags_lv <- if (nzchar(input$bd_tags)) switch(input$bd_tags, A = LETTERS, a = letters, "1" = as.character(1:100)) else rep("", 100)
    tagList(lapply(seq_along(b), function(i) {
      id <- b[[i]]$id
      fluidRow(
        column(1, strong(tags_lv[i])),
        column(7, textInput(paste0("bd_title_", id), NULL, b[[i]]$title, width = "100%")),
        column(4, actionButton(paste0("bd_up_", id), "↑", class = "btn-sm"),
               actionButton(paste0("bd_down_", id), "↓", class = "btn-sm"),
               actionButton(paste0("bd_rm_", id), "削除", class = "btn-sm"))
      )
    }))
  })

  registered <- new.env()
  observe({
    for (e in rv$board) local({
      id <- e$id
      if (exists(as.character(id), envir = registered)) return()
      assign(as.character(id), TRUE, envir = registered)
      pos <- function() which(vapply(isolate(rv$board), function(z) z$id, integer(1)) == id)
      swap <- function(i, j) {
        b <- isolate(rv$board)
        if (j < 1 || j > length(b)) return()
        tmp <- b[[i]]; b[[i]] <- b[[j]]; b[[j]] <- tmp
        rv$board <- b
      }
      observeEvent(input[[paste0("bd_up_", id)]], { i <- pos(); if (length(i)) swap(i, i - 1) }, ignoreInit = TRUE)
      observeEvent(input[[paste0("bd_down_", id)]], { i <- pos(); if (length(i)) swap(i, i + 1) }, ignoreInit = TRUE)
      observeEvent(input[[paste0("bd_rm_", id)]], {
        i <- pos(); if (length(i)) { b <- isolate(rv$board); b[[i]] <- NULL; rv$board <- b }
      }, ignoreInit = TRUE)
      observeEvent(input[[paste0("bd_title_", id)]], {
        i <- pos(); if (length(i)) { b <- isolate(rv$board); b[[i]]$title <- input[[paste0("bd_title_", id)]]; rv$board <- b }
      }, ignoreInit = TRUE)
    })
  })

  output$bd_layout_check <- renderUI({
    msg <- check_layout(input$bd_layout, length(rv$board))
    if (length(msg)) div(class = "warn-box", msg)
  })

  figure <- reactive({
    b <- rv$board
    validate(need(length(b) > 0, "図版に図がありません。"))
    lay <- if (length(check_layout(input$bd_layout, length(b)))) NULL else input$bd_layout
    compose_figure(lapply(b, `[[`, "plot"), ncol = input$bd_ncol, tags = input$bd_tags,
                   tag_size = input$bd_tag_size, layout = lay, title = input$bd_title)
  })

  output$bd_preview <- renderPlot(print(figure()), res = 60)

  output$bd_dl <- downloadHandler(
    filename = function() sprintf("figure_%s.%s", format(Sys.time(), "%Y%m%d_%H%M%S"), input$bd_fmt),
    content = function(file) save_plot_file(figure(), file, input$bd_fmt, input$bd_w, input$bd_h, dpi = input$bd_dpi)
  )
}

server_scoring <- function(input, output, session, rv, add_script) {
  plot_error <- function(e) { graphics::plot.new(); graphics::text(0.5, 0.5, conditionMessage(e)) }

  available_sets <- reactive({
    sets <- list()
    f <- input$sg_gmt
    if (!is.null(f)) sets <- c(sets, tryCatch(read_gmt(f$datapath), error = function(e) { notify_error(e); list() }))
    sets <- c(sets, stats::setNames(rv$gene_sets, paste0("USER_", names(rv$gene_sets))))
    db <- tryCatch(load_marker_db(), error = function(e) NULL)
    if (!is.null(db)) sets <- c(sets, stats::setNames(db$gene_list, paste0("MARKER_", db$label)))
    txt <- trimws(input$sg_custom)
    if (nzchar(txt)) {
      lines <- strsplit(txt, "\n")[[1]]
      sets[[paste0("CUSTOM_", trimws(lines[1]))]] <- parse_gene_input(paste(lines[-1], collapse = " "))
    }
    sets
  })

  observeEvent(available_sets(), {
    nm <- names(available_sets())
    updateSelectizeInput(session, "sg_sets", choices = nm, selected = intersect(isolate(input$sg_sets), nm))
  })

  observeEvent(rv$obj, {
    obj <- rv$obj
    if (is.null(obj)) return()
    cols <- discrete_columns(obj)
    cur <- isolate(input$sg_group)
    updateSelectInput(session, "sg_group", choices = cols,
                      selected = if (!is.null(cur) && cur %in% cols) cur else intersect(c("cell_type", "seurat_clusters", cols), cols)[1])
    updateSelectInput(session, "sg_split", choices = c("なし" = "", cols), selected = isolate(input$sg_split))
    sc <- grep("^score_", colnames(obj[[]]), value = TRUE)
    updateSelectInput(session, "sg_show", choices = sc, selected = if (isolate(input$sg_show) %in% sc) isolate(input$sg_show) else sc[1])
    if ("condition" %in% colnames(obj[[]])) {
      lv <- sort(unique(as.character(obj$condition)))
      updateSelectInput(session, "sg_ref", choices = lv, selected = lv[1])
      updateSelectInput(session, "sg_test", choices = lv, selected = lv[min(2, length(lv))])
    }
  })

  observeEvent(input$sg_run, {
    obj <- rv$obj
    req(obj)
    sets <- available_sets()[input$sg_sets]
    if (!length(sets)) { showNotification("遺伝子セットを選んでください。", type = "warning"); return() }
    withProgress(message = "スコアを計算中...", value = 0.5, {
      tryCatch({
        res <- score_gene_sets(obj, sets, method = input$sg_method)
        rv$obj <- res$obj
        rv$score_used <- res$used
        rv$score_cmp <- NULL
        ok <- res$used$column[res$used$status == "OK"]
        updateSelectInput(session, "sg_show", selected = ok[1])
        add_script("遺伝子セットのスコア", c(
          sprintf("sets <- list(%s)", paste(sprintf('"%s" = c(%s)', names(sets),
            vapply(sets, function(g) paste0('"', g, '"', collapse = ", "), character(1))), collapse = ",\n  ")),
          sprintf('obj <- seuratMilkGUI::score_gene_sets(obj, sets, method = "%s")$obj', input$sg_method)))
      }, error = notify_error)
    })
  })

  output$sg_status <- renderUI({
    if (is.null(rv$score_used)) return(div(class = "step-help", HTML(paste(
      "<b>UCell</b> は細胞内での遺伝子の順位に基づくスコア (0〜1) で、他の細胞に左右されないため、サブセットやデータ間でも比べられます。",
      "<b>AddModuleScore</b> は、発現量が近い対照遺伝子との差で、同じデータ内での相対値です。",
      "スコアは score_ で始まるメタデータ列に保存され、他のタブの色分けにも使えます。", sep = "<br>"))))
    div(class = "status-box", sprintf("%d セットを計算しました。", sum(rv$score_used$status == "OK")))
  })

  output$sg_used <- renderTable({
    u <- rv$score_used
    req(u)
    names(u) <- c("遺伝子セット", "列名", "遺伝子数", "データ中で見つかった数", "状態")
    u
  })

  output$sg_help <- renderUI(div(class = "step-help", switch(input$sg_plot,
    umap = "選んだスコアをUMAP上に表示します。",
    violin = "グループごとのスコアの分布。分割を選ぶと条件などで並べて比べます (細胞単位の表示で、検定ではありません)。",
    heatmap = "計算した全スコアのグループ平均を、スコアごとに標準化して比べます。",
    compare = "各サンプルの平均スコアを条件間で比べます (Welch の t 検定、グループ間で FDR 補正)。点は1サンプル。")))

  sg_figure <- function() {
    obj <- rv$obj
    req(obj)
    col <- input$sg_show
    switch(input$sg_plot,
      umap = {
        req(col %in% colnames(obj[[]]), "umap" %in% names(obj@reductions))
        Seurat::FeaturePlot(obj, features = col, order = TRUE, raster = ncol(obj) > 1e5,
                            cols = c("grey88", "#D7301F")) + clean_theme() + ggplot2::labs(title = sub("^score_", "", col))
      },
      violin = { req(col %in% colnames(obj[[]])); score_violin(obj, col, input$sg_group, input$sg_split, title = sub("^score_", "", col)) },
      heatmap = {
        u <- rv$score_used
        req(u)
        ok <- u[u$status == "OK" & u$column %in% colnames(obj[[]]), ]
        score_heatmap(obj, ok$column, input$sg_group, labels = ok$set)
      },
      compare = { sc <- rv$score_cmp; req(sc); score_compare_plot(sc, title = sub("^score_", "", sc$column)) })
  }
  output$sg_plot_out <- renderPlot(tryCatch(print(sg_figure()), error = plot_error), res = 96)
  output$sg_dl <- downloadHandler(
    filename = function() sprintf("score_%s.%s", input$sg_plot, input$sg_fmt),
    content = function(file) save_plot_file(sg_figure(), file, input$sg_fmt, input$sg_w, input$sg_h))
  observeEvent(input$board_sg, session$userData$board_add(sprintf("Score: %s (%s)", sub("^score_", "", input$sg_show), input$sg_plot), sg_figure()))

  observeEvent(input$sg_cmp_run, {
    obj <- rv$obj
    req(obj, input$sg_show)
    tryCatch({
      rv$score_cmp <- score_compare(obj, input$sg_show, input$sg_group, input$sg_ref, input$sg_test)
      updateSelectInput(session, "sg_plot", selected = "compare")
    }, error = notify_error)
  })

  output$sg_cmp_table <- renderTable({
    sc <- rv$score_cmp
    req(sc)
    t <- sc$stats
    t[, 4:6] <- lapply(t[, 4:6], signif, 3)
    t[, 7:9] <- lapply(t[, 7:9], signif, 2)
    names(t) <- c("グループ", paste("n", sc$ref), paste("n", sc$test), paste("平均", sc$ref), paste("平均", sc$test),
                  "差", "p (t検定)", "p (Wilcoxon)", "FDR (t検定)")
    t
  })
}
