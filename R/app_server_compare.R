# Server logic for "10. 条件間の比較".

server_compare <- function(input, output, session, rv, add_script) {
  plot_error <- function(e) { graphics::plot.new(); graphics::text(0.5, 0.5, conditionMessage(e)) }

  observeEvent(rv$obj, {
    obj <- rv$obj
    if (is.null(obj)) return()
    cols <- discrete_columns(obj)
    scols <- sample_column_candidates(obj)
    cur <- isolate(input$cmp_sample)
    updateSelectInput(session, "cmp_sample", choices = scols,
                      selected = if (!is.null(cur) && cur %in% scols) cur else scols[1])
    ccur <- isolate(input$cmp_condition)
    updateSelectInput(session, "cmp_condition", choices = c("なし" = "", cols),
                      selected = if (!is.null(ccur) && ccur %in% cols) ccur else if ("condition" %in% cols) "condition" else "")
    gcur <- isolate(input$cmp_group)
    updateSelectInput(session, "cmp_group", choices = cols,
                      selected = if (!is.null(gcur) && gcur %in% cols) gcur else intersect(c("cell_type", "predicted_type", "seurat_clusters", cols), cols)[1])
    # use an existing consistent sample / condition pair without asking again
    if (is.null(isolate(rv$design_sample_col)) && "condition" %in% colnames(obj[[]])) {
      for (sc in scols) {
        d <- tryCatch(design_table(obj, sc, "condition"), error = function(e) NULL)
        if (!is.null(d) && length(unique(d$condition)) >= 2 && nrow(d) > length(unique(d$condition))) {
          rv$design_sample_col <- sc
          updateSelectInput(session, "cmp_sample", selected = sc)
          break
        }
      }
    }
  })

  # Samples with a suggested condition, rebuilt when the sample or source column changes.
  guess <- reactive({
    obj <- rv$obj
    req(obj, input$cmp_sample %in% colnames(obj[[]]))
    src <- if (!is.null(input$cmp_condition) && input$cmp_condition != input$cmp_sample) input$cmp_condition else NULL
    sample_condition_guess(obj, input$cmp_sample, src)
  })

  output$cmp_design_editor <- renderUI({
    g <- guess()
    if (nrow(g) > 60) return(div(class = "warn-box", sprintf("「%s」は値が %d 種類あり、サンプルの列ではなさそうです。", input$cmp_sample, nrow(g))))
    mixed <- sum(g$n_values > 1)
    tagList(
      div(style = "max-height: 320px; overflow-y: auto; margin-bottom: 6px;",
          fluidRow(column(6, strong("サンプル (細胞数)")), column(6, strong("条件"))),
          lapply(seq_len(nrow(g)), function(i) fluidRow(
            column(6, div(style = "padding-top: 7px; font-size: 90%; word-break: break-all;", sprintf("%s (%d)", g$sample[i], g$cells[i]))),
            column(6, textInput(paste0("cmpc_", i), NULL, g$condition[i], placeholder = "例: WT"))))),
      if (mixed) div(class = "warn-box", sprintf(
        "「%s」の値はサンプルごとに1つに決まらないため (%d サンプル)、条件の列ではないようです。条件を直接入力してください。",
        input$cmp_condition, mixed))
    )
  })

  typed_conditions <- function() {
    g <- guess()
    v <- vapply(seq_len(nrow(g)), function(i) { x <- input[[paste0("cmpc_", i)]]; if (is.null(x)) "" else trimws(x) }, character(1))
    stats::setNames(v, g$sample)
  }

  observeEvent(input$cmp_design_apply, {
    tryCatch({
      cond <- typed_conditions()
      rv$obj <- set_conditions(rv$obj, input$cmp_sample, cond)
      rv$design_sample_col <- input$cmp_sample
      add_script("サンプルごとの条件", c(
        sprintf("cond <- c(%s)", paste(sprintf('"%s" = "%s"', names(cond), cond), collapse = ", ")),
        sprintf("obj$condition <- unname(cond[as.character(obj$%s)])", input$cmp_sample)))
      showNotification("condition 列に条件を保存しました。", type = "message")
    }, error = notify_error)
  })

  # The design used by every analysis: confirmed sample column + "condition".
  design <- reactive({
    obj <- rv$obj
    req(obj)
    sc <- rv$design_sample_col
    if (is.null(sc) || !sc %in% colnames(obj[[]]) || !"condition" %in% colnames(obj[[]])) {
      return(simpleError("ステップ1でサンプルごとの条件を入力し、「この条件で確定」を押してください。"))
    }
    tryCatch(design_table(obj, sc, "condition"), error = function(e) e)
  })

  observeEvent(design(), {
    d <- design()
    if (inherits(d, "error")) return()
    lv <- order_conditions(d$condition)
    updateSelectInput(session, "cmp_ref", choices = lv,
                      selected = if (isTRUE(isolate(input$cmp_ref) %in% lv)) isolate(input$cmp_ref) else lv[1])
    updateSelectInput(session, "cmp_test", choices = lv,
                      selected = if (isTRUE(isolate(input$cmp_test) %in% lv)) isolate(input$cmp_test) else lv[min(2, length(lv))])
    updateSelectInput(session, "sg_ref", choices = lv, selected = lv[1])
    updateSelectInput(session, "sg_test", choices = lv, selected = lv[min(2, length(lv))])
  })

  output$cmp_design_status <- renderUI({
    d <- design()
    if (inherits(d, "error")) return(div(class = "warn-box", conditionMessage(d)))
    tab <- table(d$condition)
    probs <- check_design(d, input$cmp_ref, input$cmp_test)
    div(class = if (length(probs)) "warn-box" else "status-box",
        sprintf("確定済み (サンプルの列: %s)", rv$design_sample_col), br(),
        paste(sprintf("%s: %d サンプル", names(tab), as.integer(tab)), collapse = " / "),
        if (length(probs)) tagList(br(), paste(probs, collapse = " ")))
  })

  dsample <- function() rv$design_sample_col
  need_design <- function() {
    d <- design()
    if (inherits(d, "error")) { showNotification(conditionMessage(d), type = "warning", duration = 8); return(FALSE) }
    TRUE
  }

  # --- pseudo-bulk DE -------------------------------------------------------
  observeEvent(input$cmp_de_run, {
    obj <- rv$obj
    req(obj)
    if (!need_design()) return()
    withProgress(message = "疑似バルク解析中...", value = 0, {
      tryCatch({
        de <- pseudobulk_de(obj, input$cmp_group, ref = input$cmp_ref, test = input$cmp_test,
                            sample_col = dsample(), condition_col = "condition",
                            method = input$cmp_method, min_cells = input$cmp_min_cells,
                            progress = function(l, inc) incProgress(inc, detail = l))
        rv$de <- de
        rv$gsea <- NULL
        ok <- de$summary$group[startsWith(de$summary$status, "OK")]
        if (!length(ok)) showNotification("検定できた細胞型がありませんでした。表の理由を確認してください。", type = "warning", duration = 10)
        best <- if (length(ok)) ok[which.max(de$summary$n_up[de$summary$group %in% ok] + de$summary$n_down[de$summary$group %in% ok])] else NULL
        updateSelectInput(session, "cmp_de_group", choices = ok, selected = best)
        add_script("条件間の発現差 (疑似バルク)", c(
          sprintf('de <- seuratMilkGUI::pseudobulk_de(obj, group_col = "%s", ref = "%s", test = "%s", sample_col = "%s", condition_col = "%s", method = "%s", min_cells = %d)',
                  input$cmp_group, input$cmp_ref, input$cmp_test, dsample(), "condition",
                  input$cmp_method, as.integer(input$cmp_min_cells)),
          "de$summary"))
        updateTabsetPanel(session, "cmp_view", "de")
      }, error = notify_error)
    })
  })

  output$cmp_de_status <- renderUI({
    de <- rv$de
    if (is.null(de)) return(div(class = "step-help", HTML(paste(
      "細胞型ごとに、各サンプルのカウントを合計 (疑似バルク) してから、バルクRNA-seqの手法で検定します。",
      "細胞を反復として扱う検定 (Wilcoxon など) は、個体差を無視するため偽陽性が多くなります (Squair et al., <i>Nat Commun</i> 2021)。",
      "<b>edgeR</b> は保守的で偽陽性が少なく、<b>limma-voom</b> は外れ値サンプルに強く、効果の検出力が高めです。", sep = "<br>"))))
    div(class = "status-box", sprintf("%s: %s vs %s (基準)。log2FC > 0 は %s で高いことを示します。調整p < 0.05 を有意としています。",
                                      de$method, de$test, de$ref, de$test))
  })

  output$cmp_de_summary <- DT::renderDT({
    de <- rv$de
    req(de)
    s <- de$summary
    names(s) <- c("細胞型", paste("サンプル", de$ref), paste("サンプル", de$test), "細胞数", "上昇", "低下", "状態")
    DT::datatable(s, rownames = FALSE, selection = "single", options = list(dom = "t", pageLength = 100, scrollX = TRUE))
  })

  observeEvent(input$cmp_de_summary_rows_selected, {
    de <- rv$de
    g <- de$summary$group[input$cmp_de_summary_rows_selected]
    if (length(g) && startsWith(de$summary$status[de$summary$group == g], "OK")) updateSelectInput(session, "cmp_de_group", selected = g)
  })

  de_group_table <- reactive({
    de <- rv$de
    req(de, input$cmp_de_group)
    r <- de$results[de$results$group == input$cmp_de_group, , drop = FALSE]
    r[order(r$padj), c("gene", "log2FC", "mean_expr", "pvalue", "padj")]
  })

  observeEvent(de_group_table(), {
    r <- de_group_table()
    updateSelectizeInput(session, "cmp_de_gene", choices = r$gene, selected = r$gene[1], server = TRUE)
  })

  output$cmp_de_table <- DT::renderDT({
    r <- de_group_table()
    r$log2FC <- round(r$log2FC, 3); r$mean_expr <- round(r$mean_expr, 2)
    r$pvalue <- signif(r$pvalue, 3); r$padj <- signif(r$padj, 3)
    names(r) <- c("遺伝子", "log2FC", "平均発現 (log2)", "p", "調整p")
    DT::datatable(r, rownames = FALSE, selection = "single", filter = "top", options = list(pageLength = 10, scrollX = TRUE))
  })

  observeEvent(input$cmp_de_table_rows_selected, {
    r <- de_group_table()
    g <- r$gene[input$cmp_de_table_rows_selected]
    updateSelectizeInput(session, "cmp_de_gene", choices = r$gene, selected = g, server = TRUE)
    updateSelectInput(session, "cmp_de_plot", selected = "gene")
  })

  de_plot <- function() {
    de <- rv$de
    req(de)
    switch(input$cmp_de_plot,
      volcano = { req(input$cmp_de_group); de_volcano(de, input$cmp_de_group) },
      heatmap = { req(input$cmp_de_group); de_heatmap(de, input$cmp_de_group) },
      summary = de_summary_plot(de),
      gene = { req(input$cmp_de_group, input$cmp_de_gene); de_gene_plot(de, input$cmp_de_group, input$cmp_de_gene) })
  }
  output$cmp_de_plot_out <- renderPlot(tryCatch(print(de_plot()), error = plot_error), res = 96)
  output$cmp_de_dl <- downloadHandler(
    filename = function() sprintf("pseudobulk_%s_%s.%s", input$cmp_de_plot, format(Sys.Date(), "%Y%m%d"), input$cmp_de_fmt),
    content = function(file) save_plot_file(de_plot(), file, input$cmp_de_fmt, input$cmp_de_w, input$cmp_de_h))
  output$cmp_de_csv <- downloadHandler(
    filename = function() sprintf("pseudobulk_DE_%s_vs_%s.csv", rv$de$test, rv$de$ref),
    content = function(file) utils::write.csv(rv$de$results, file, row.names = FALSE))

  # --- composition ----------------------------------------------------------
  observeEvent(input$cmp_comp_run, {
    obj <- rv$obj
    req(obj)
    if (!need_design()) return()
    tryCatch({
      rv$comp <- composition_test(obj, input$cmp_group, dsample(), "condition",
                                  conditions = c(input$cmp_ref, input$cmp_test), transform = input$cmp_transform)
      add_script("細胞組成の比較 (propeller)", sprintf(
        'comp <- seuratMilkGUI::composition_test(obj, "%s", "%s", "%s", conditions = c("%s", "%s"), transform = "%s")',
        input$cmp_group, dsample(), "condition", input$cmp_ref, input$cmp_test, input$cmp_transform))
      updateTabsetPanel(session, "cmp_view", "comp")
    }, error = notify_error)
  })

  output$cmp_comp_status <- renderUI({
    if (is.null(rv$comp)) return(div(class = "step-help", HTML(
      "サンプルごとの細胞型の割合を、propeller (Phipson et al., <i>Bioinformatics</i> 2022) で条件間比較します。割合を変換してから limma で検定し、サンプルを反復として扱います。")))
    div(class = "status-box", sprintf("%s。図は FDR の小さい順。点は1サンプル。", rv$comp$test))
  })
  comp_plot <- function() { req(rv$comp); composition_test_plot(rv$comp) }
  output$cmp_comp_plot <- renderPlot(tryCatch(print(comp_plot()), error = plot_error), res = 96)
  output$cmp_comp_dl <- downloadHandler(
    filename = function() sprintf("composition_%s.%s", format(Sys.Date(), "%Y%m%d"), input$cmp_comp_fmt),
    content = function(file) save_plot_file(comp_plot(), file, input$cmp_comp_fmt, input$cmp_comp_w, input$cmp_comp_h))
  output$cmp_comp_table <- DT::renderDT({
    ct <- rv$comp
    req(ct)
    t <- ct$table
    num <- vapply(t, is.numeric, logical(1))
    t[num] <- lapply(t[num], signif, 3)
    DT::datatable(t[order(t$FDR), c("group", setdiff(names(t), c("group", "BaselineProp.clusters")))],
                  rownames = FALSE, options = list(dom = "t", pageLength = 100, scrollX = TRUE))
  })

  # --- GSEA -------------------------------------------------------------------
  gene_sets_for_gsea <- reactive({
    sets <- list()
    f <- input$cmp_gmt
    if (!is.null(f)) sets <- c(sets, tryCatch(read_gmt(f$datapath), error = function(e) { notify_error(e); list() }))
    if (isTRUE(input$cmp_gs_builtin)) {
      db <- tryCatch(load_marker_db(), error = function(e) NULL)
      if (!is.null(db)) sets <- c(sets, stats::setNames(db$gene_list, paste0("MARKER_", db$label)))
      sets <- c(sets, stats::setNames(rv$gene_sets, paste0("USER_", names(rv$gene_sets))))
    }
    sets
  })

  observeEvent(input$cmp_gsea_run, {
    de <- rv$de
    if (is.null(de) || !length(input$cmp_de_group)) {
      showNotification("先に「発現差を解析」を実行し、細胞型を選んでください。", type = "warning")
      return()
    }
    sets <- gene_sets_for_gsea()
    if (!length(sets)) {
      showNotification("遺伝子セットがありません。.gmt を読み込むか、アプリの遺伝子セットを使ってください。", type = "warning")
      return()
    }
    withProgress(message = "GSEA を実行中...", value = 0.5, {
      tryCatch({
        rv$gsea <- list(res = de_gsea(de, input$cmp_de_group, sets), group = input$cmp_de_group)
        add_script("遺伝子セット濃縮 (fgsea)", c(
          '# sets <- seuratMilkGUI::read_gmt("<GMTファイル>")',
          sprintf('gsea <- seuratMilkGUI::de_gsea(de, "%s", sets)', input$cmp_de_group)))
        updateTabsetPanel(session, "cmp_view", "gsea")
      }, error = notify_error)
    })
  })

  output$cmp_gsea_status <- renderUI({
    g <- rv$gsea
    if (is.null(g)) return(div(class = "step-help", HTML(paste(
      "疑似バルクの検定統計量で遺伝子を順位付けし、fgsea (Korotkevich et al. 2021) で遺伝子セットの濃縮を調べます。「発現差」タブで選んでいる細胞型が対象です。",
      "MSigDB のマウス用遺伝子セット (例: MH hallmark) は gsea-msigdb.org から .gmt 形式でダウンロードできます。", sep = "<br>"))))
    div(class = "status-box", sprintf("%s: %s vs %s。NES > 0 は %s で上昇している遺伝子に濃縮。", g$group, rv$de$test, rv$de$ref, rv$de$test))
  })
  gsea_fig <- function() { g <- rv$gsea; req(g); gsea_plot(g$res, title = g$group) }
  output$cmp_gsea_plot <- renderPlot(tryCatch(print(gsea_fig()), error = plot_error), res = 96)
  output$cmp_gsea_dl <- downloadHandler(
    filename = function() sprintf("gsea_%s.%s", format(Sys.Date(), "%Y%m%d"), input$cmp_gsea_fmt),
    content = function(file) save_plot_file(gsea_fig(), file, input$cmp_gsea_fmt, input$cmp_gsea_w, input$cmp_gsea_h))
  output$cmp_gsea_table <- DT::renderDT({
    g <- rv$gsea
    req(g)
    r <- g$res[, c("pathway", "NES", "pval", "padj", "size", "leadingEdge")]
    r$NES <- round(r$NES, 2); r$pval <- signif(r$pval, 3); r$padj <- signif(r$padj, 3)
    DT::datatable(r, rownames = FALSE, filter = "top", options = list(pageLength = 15, scrollX = TRUE))
  })

  board <- function(title, f) {
    p <- tryCatch(f(), error = function(e) NULL)
    if (is.null(p)) { showNotification("先に解析を実行してください。", type = "warning"); return() }
    session$userData$board_add(title, p)
  }
  observeEvent(input$board_de, board(sprintf("DE %s vs %s: %s (%s)", rv$de$test, rv$de$ref, input$cmp_de_group, input$cmp_de_plot), de_plot))
  observeEvent(input$board_comp, board("Composition", comp_plot))
  observeEvent(input$board_gsea, board(sprintf("GSEA: %s", rv$gsea$group), gsea_fig))
}
