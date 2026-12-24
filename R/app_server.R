metric_keys <- c(nFeature_RNA = "nFeature", nCount_RNA = "nCount", percent.mt = "pmt")

discrete_columns <- function(obj) {
  m <- obj[[]]
  keep <- vapply(m, function(x) {
    (is.factor(x) || is.character(x) || is.logical(x)) && length(unique(x)) <= 300
  }, logical(1))
  names(m)[keep]
}

notify_error <- function(e) {
  showNotification(conditionMessage(e), type = "error", duration = 15)
  NULL
}

app_server <- function(input, output, session) {
  rv <- reactiveValues(
    raw = NULL, obj = NULL, th = NULL, script = character(0),
    milk = NULL, milk_cmd = milk_find_command(check_julia = FALSE),
    markers = NULL, annot = NULL, gene_sets = load_gene_sets(), missing = character(0),
    load_msg = NULL, celltype = NULL, search = NULL, pending_annot = NULL,
    focus_stack = list(), sub_preview = NULL, cellchat = NULL, de = NULL, comp = NULL, gsea = NULL
  )

  add_script <- function(title, lines) {
    rv$script <- c(rv$script, "", paste("##", title), lines)
  }

  # --- 1. Load ----------------------------------------------------------------
  # Sample list: one row per sample; type = "10x" or "rds"; files = list column.
  # Sample list: one row per sample. `id` is stable so the text inputs keep
  # their values when rows are added or removed.
  rv$samples <- data.frame(id = integer(0), name = character(0), type = character(0),
                           source = character(0), stringsAsFactors = FALSE)
  rv$sample_files <- list()
  rv$next_id <- 1L

  add_samples <- function(entries, type, source_fun) {
    sl <- current_samples()
    files <- rv$sample_files
    for (nm in names(entries)) {
      name <- make.unique(c(sl$name, nm))[nrow(sl) + 1]
      sl <- rbind(sl, data.frame(id = rv$next_id, name = name, type = type, source = source_fun(nm),
                                 condition = name, stringsAsFactors = FALSE))
      rv$next_id <- rv$next_id + 1L
      files[[length(files) + 1]] <- entries[[nm]]
    }
    rv$samples <- sl[, c("id", "name", "type", "source")]
    rv$sample_init <- sl
    rv$sample_files <- files
  }

  # Names / conditions as currently typed in the editor.
  current_samples <- function() {
    sl <- isolate(rv$samples)
    if (nrow(sl) == 0) return(cbind(sl, condition = character(0)))
    init <- isolate(rv$sample_init)
    get <- function(prefix, id, fallback) {
      v <- isolate(input[[paste0(prefix, id)]])
      if (is.null(v) || !nzchar(trimws(v))) fallback else trimws(v)
    }
    sl$name <- mapply(function(id, nm) get("sname_", id, nm), sl$id, sl$name)
    sl$condition <- mapply(function(id, nm) get("scond_", id, init$condition[init$id == id][1]), sl$id, sl$name)
    sl
  }

  output$sample_editor <- renderUI({
    sl <- rv$samples
    if (nrow(sl) == 0) return(div(class = "step-help", "まだサンプルがありません。左で選んで「リストに追加」を押してください。"))
    init <- isolate(rv$sample_init)
    header <- fluidRow(column(3, strong("サンプル名")), column(3, strong("条件")),
                       column(5, strong("ファイル")), column(1, ""))
    rows <- lapply(seq_len(nrow(sl)), function(i) {
      id <- sl$id[i]
      cur_name <- isolate(input[[paste0("sname_", id)]])
      cur_cond <- isolate(input[[paste0("scond_", id)]])
      fluidRow(
        column(3, textInput(paste0("sname_", id), NULL, if (is.null(cur_name)) sl$name[i] else cur_name)),
        column(3, textInput(paste0("scond_", id), NULL,
                            if (is.null(cur_cond)) init$condition[init$id == id][1] else cur_cond)),
        column(5, div(style = "padding-top: 7px; font-size: 90%; word-break: break-all;",
                      sprintf("[%s] %s", sl$type[i], sl$source[i]))),
        column(1, actionButton(paste0("srm_", id), "×", class = "btn-sm"))
      )
    })
    tagList(header, rows)
  })

  registered <- new.env()
  observe({
    sl <- rv$samples
    lapply(setdiff(sl$id, as.integer(ls(registered))), function(id) {
      assign(as.character(id), TRUE, envir = registered)
      observeEvent(input[[paste0("srm_", id)]], {
        keep <- rv$samples$id != id
        rv$samples <- rv$samples[keep, , drop = FALSE]
        rv$sample_files <- rv$sample_files[keep]
      }, ignoreInit = TRUE, once = TRUE)
    })
  })

  observeEvent(input$add_btn, {
    tryCatch({
      mode <- input$load_mode
      if (mode == "upload") {
        f <- input$tenx_files
        if (is.null(f) || nrow(f) == 0) stop("ファイルが選択されていません。")
        g <- group_10x_files(f$name, f$datapath)
        shown <- group_10x_files(f$name, f$name)
        add_samples(g, "10x", function(nm) paste(basename(unlist(shown[[nm]])), collapse = ", "))
      } else if (mode == "dir") {
        g <- scan_10x_dir(trimws(input$tenx_dir))
        add_samples(g, "10x", function(nm) dirname(g[[nm]]$matrix))
      } else if (mode == "rds") {
        f <- input$rds_file
        if (is.null(f) || nrow(f) == 0) stop(".rds ファイルが選択されていません。")
        e <- stats::setNames(as.list(f$datapath), tools::file_path_sans_ext(f$name))
        add_samples(e, "rds", function(nm) paste0(nm, ".rds"))
      } else {
        paths <- trimws(unlist(strsplit(input$rds_paths, "\n")))
        paths <- gsub('^"|"$', "", paths[nzchar(paths)])
        if (length(paths) == 0) stop(".rds のパスを入力してください。")
        miss <- paths[!file.exists(paths)]
        if (length(miss)) stop(paste("ファイルが見つかりません:", paste(miss, collapse = ", ")))
        e <- stats::setNames(as.list(paths), tools::file_path_sans_ext(basename(paths)))
        add_samples(e, "rds", function(nm) e[[nm]])
      }
    }, error = notify_error)
  })

  observeEvent(input$clear_btn, {
    rv$samples <- rv$samples[0, , drop = FALSE]
    rv$sample_files <- list()
  })

  observeEvent(input$load_btn, {
    sl <- current_samples()
    if (nrow(sl) == 0) {
      showNotification("先に「リストに追加」でサンプルを追加してください。", type = "warning")
      return()
    }
    if (anyDuplicated(sl$name)) {
      showNotification(sprintf("サンプル名が重複しています: %s", paste(unique(sl$name[duplicated(sl$name)]), collapse = ", ")),
                       type = "error")
      return()
    }
    withProgress(message = "読み込み中...", value = 0.2, {
      tryCatch({
        files <- stats::setNames(rv$sample_files, sl$name)
        single_rds <- nrow(sl) == 1 && sl$type == "rds" && isTRUE(input$keep_processed)
        if (single_rds) {
          obj <- load_samples(rds = files[[1]])
          if (!"condition" %in% colnames(obj[[]])) obj$condition <- obj$sample
          if (!"batch" %in% colnames(obj[[]])) obj$batch <- obj$sample
        } else {
          tenx <- files[sl$type == "10x"]
          rds <- unlist(files[sl$type == "rds"])
          obj <- combine_inputs(tenx = if (length(tenx)) tenx else NULL,
                                rds = if (length(rds)) rds else NULL,
                                min_cells = input$min_cells, min_features = input$min_features)
          # condition per input sample (an .rds may hold several inner samples)
          prefix <- vapply(as.character(obj$sample), function(x) {
            hit <- sl$name[x == sl$name | startsWith(x, paste0(sl$name, "_"))]
            if (length(hit)) hit[which.max(nchar(hit))] else x
          }, character(1))
          obj$input_file <- unname(prefix)
          obj$condition <- unname(sl$condition[match(prefix, sl$name)])
        }
        incProgress(0.6)
        if (!"percent.mt" %in% colnames(obj[[]])) obj <- add_qc_metrics(obj)
        if (is.null(obj@misc$mt_pattern)) obj@misc$mt_pattern <- detect_mt_pattern(rownames(obj))
        rv$raw <- obj
        rv$th <- full_range_thresholds(obj[[]])
        rv$focus_stack <- list()
        rv$sub_preview <- NULL
        rv$cellchat <- NULL
        rv$milk <- NULL
        rv$markers <- NULL
        rv$annot <- NULL
        rv$celltype <- NULL
        rv$search <- NULL
        rv$de <- NULL; rv$comp <- NULL; rv$gsea <- NULL; rv$design_sample_col <- NULL
        st <- object_status(obj)
        processed <- single_rds && st$has_umap && st$has_clusters
        rv$obj <- if (processed) obj else NULL

        rv$script <- c("library(Seurat)", "library(seuratMilkGUI)")
        if (single_rds) {
          add_script("読み込み", sprintf('obj <- readRDS("%s")', sl$source[1]))
        } else {
          tenx_lines <- unlist(lapply(which(sl$type == "10x"), function(i) {
            g <- files[[i]]
            sprintf('#   %s: read_10x_files("%s", "%s", "%s")', sl$name[i], basename(g$matrix), basename(g$features), basename(g$barcodes))
          }))
          add_script("読み込みと統合", c(
            "# 10x: seuratMilkGUI::group_10x_files() / scan_10x_dir() の結果を tenx に、.rds のパスを rds に入れる",
            tenx_lines,
            if (any(sl$type == "rds")) sprintf("rds <- c(%s)", paste(sprintf('"%s" = "%s"', sl$name[sl$type == "rds"], sl$source[sl$type == "rds"]), collapse = ", ")),
            sprintf("obj <- seuratMilkGUI::combine_inputs(tenx = tenx, rds = rds, min_cells = %d, min_features = %d)",
                    as.integer(input$min_cells), as.integer(input$min_features)),
            sprintf("obj$condition <- c(%s)[obj$input_file]",
                    paste(sprintf('"%s" = "%s"', sl$name, sl$condition), collapse = ", "))))
        }
        n_s <- length(st$samples)
        rv$load_msg <- sprintf("%d 細胞 × %d 遺伝子、サンプル %d 個: %s%s",
                               st$n_cells, st$n_genes, n_s, paste(st$samples, collapse = ", "),
                               if (processed) "\n解析済みのデータです (UMAPとクラスタあり)。QCと解析を省略して 4〜13 に進めます。" else
                                 paste0("\n次に「2. QC」で閾値を決めてください。",
                                        if (n_s > 1) "サンプルが複数あるので、「3. 解析」でバッチ補正 (Harmony) を使うことをおすすめします。" else ""))
        if (!processed) updateNavbarPage(session, "main_tabs", "qc")
        TRUE
      }, error = notify_error)
    })
  })

  output$load_status <- renderUI({
    if (is.null(rv$load_msg)) return(div(class = "step-help", "データを選んで「読み込む」を押してください。"))
    div(class = "status-box", rv$load_msg)
  })

  output$load_samples_table <- renderTable({
    req(rv$raw)
    m <- rv$raw[[]]
    cond <- if ("condition" %in% names(m)) tapply(as.character(m$condition), m$sample, function(x) x[1]) else NULL
    data.frame(サンプル = names(table(m$sample)),
               条件 = if (is.null(cond)) "" else as.character(cond[names(table(m$sample))]),
               細胞数 = as.integer(table(m$sample)),
               遺伝子数の中央値 = as.integer(tapply(m$nFeature_RNA, m$sample, stats::median)),
               UMI数の中央値 = as.integer(tapply(m$nCount_RNA, m$sample, stats::median)),
               check.names = FALSE)
  })

  # --- 2. QC ----------------------------------------------------------------
  observeEvent(rv$raw, {
    s <- sort(unique(as.character(rv$raw$sample)))
    updateSelectInput(session, "qc_sample", choices = s, selected = s[1])
    updateCheckboxInput(session, "qc_common", value = length(s) == 1 || isTRUE(input$qc_common))
    push_thresholds(s[1])
  })

  current_sample <- reactive({
    req(rv$th)
    s <- input$qc_sample
    if (is.null(s) || !s %in% rv$th$sample) rv$th$sample[1] else s
  })

  push_thresholds <- function(sample) {
    th <- isolate(rv$th)
    if (is.null(th)) return()
    row <- th[th$sample == sample, , drop = FALSE]
    if (nrow(row) == 0) row <- th[1, , drop = FALSE]
    for (m in names(metric_keys)) {
      k <- metric_keys[[m]]
      updateNumericInput(session, paste0("th_", k, "_min"), value = row[[paste0(m, "_min")]])
      updateNumericInput(session, paste0("th_", k, "_max"), value = row[[paste0(m, "_max")]])
    }
  }

  observeEvent(input$qc_sample, push_thresholds(input$qc_sample), ignoreInit = TRUE)

  threshold_inputs <- reactive({
    vals <- lapply(names(metric_keys), function(m) {
      k <- metric_keys[[m]]
      c(input[[paste0("th_", k, "_min")]], input[[paste0("th_", k, "_max")]])
    })
    stats::setNames(vals, names(metric_keys))
  })

  observeEvent(threshold_inputs(), {
    req(rv$th)
    vals <- threshold_inputs()
    if (any(vapply(vals, function(v) length(v) != 2 || anyNA(v), logical(1)))) return()
    th <- rv$th
    rows <- if (isTRUE(input$qc_common)) seq_len(nrow(th)) else which(th$sample == current_sample())
    for (m in names(vals)) {
      th[rows, paste0(m, "_min")] <- vals[[m]][1]
      th[rows, paste0(m, "_max")] <- vals[[m]][2]
    }
    if (!identical(th, rv$th)) rv$th <- th
  }, ignoreInit = TRUE)

  for (m in names(metric_keys)) local({
    metric <- m
    k <- metric_keys[[m]]
    observeEvent(input[[paste0("brush_", k)]], {
      b <- input[[paste0("brush_", k)]]
      digits <- if (metric == "percent.mt") 1 else 0
      updateNumericInput(session, paste0("th_", k, "_min"), value = round(max(0, b$xmin), digits))
      updateNumericInput(session, paste0("th_", k, "_max"), value = round(b$xmax, digits))
    })
  })

  observeEvent(input$qc_suggest, {
    req(rv$raw)
    meta <- rv$raw[[]]
    if (isTRUE(input$qc_common)) {
      sug <- suggest_thresholds(meta, n_mad = input$qc_nmad, sample_col = "__none__")
      th <- rv$th
      for (col in setdiff(names(th), "sample")) th[[col]] <- sug[[col]][1]
    } else {
      th <- suggest_thresholds(meta, n_mad = input$qc_nmad)
    }
    rv$th <- th
    push_thresholds(current_sample())
  })

  observeEvent(input$qc_reset, {
    req(rv$raw)
    rv$th <- full_range_thresholds(rv$raw[[]])
    push_thresholds(current_sample())
  })

  qc_meta_view <- reactive({
    req(rv$raw)
    m <- rv$raw[[]]
    if (isTRUE(input$qc_common)) m else m[m$sample == current_sample(), , drop = FALSE]
  })

  qc_row <- reactive({
    req(rv$th)
    rv$th[rv$th$sample == current_sample(), , drop = FALSE]
  })

  for (m in names(metric_keys)) local({
    metric <- m
    output[[paste0("qc_hist_", metric_keys[[m]])]] <- renderPlot({
      row <- qc_row()
      qc_histogram(qc_meta_view(), metric, row[[paste0(metric, "_min")]], row[[paste0(metric, "_max")]])
    })
  })

  output$qc_scatter <- renderPlot({
    m <- qc_meta_view()
    qc_scatter(m, qc_pass(m, rv$th))
  })

  output$qc_table <- renderTable({
    req(rv$raw, rv$th)
    tab <- qc_summary(rv$raw[[]], rv$th)
    names(tab) <- c("サンプル", "QC前", "QC後", "除外 %")
    tab
  })

  output$qc_info <- renderUI({
    if (is.null(rv$raw)) return(div(class = "warn-box", "先に「1. 読み込み」でデータを読み込んでください。"))
    tab <- qc_summary(rv$raw[[]], rv$th)
    div(class = "status-box", sprintf("残る細胞: %d / %d (%.1f%% 除外)",
                                      sum(tab$after), sum(tab$before),
                                      100 * (1 - sum(tab$after) / sum(tab$before))))
  })

  observeEvent(input$qc_apply, {
    req(rv$raw, rv$th)
    tryCatch({
      rv$obj <- apply_qc(rv$raw, rv$th)
      rv$milk <- NULL
      rv$markers <- NULL
      rv$celltype <- NULL
      rv$search <- NULL
      add_script("QC", qc_code(rv$th, rv$raw@misc$mt_pattern))
      showNotification(sprintf("QC後: %d 細胞", ncol(rv$obj)), type = "message")
      updateNavbarPage(session, "main_tabs", "analysis")
    }, error = notify_error)
  })

  # --- 3. Analysis ----------------------------------------------------------
  run_with_progress <- function(msg, n, expr_fun) {
    withProgress(message = msg, value = 0, {
      expr_fun(function(label) incProgress(1 / n, detail = label))
    })
  }

  observeEvent(input$pl_run, {
    obj <- rv$obj
    if (is.null(obj)) {
      req(rv$raw)
      showNotification("QCが未確定のため、全細胞で解析します。", type = "warning")
      obj <- rv$raw
    }
    tryCatch({
      res <- run_with_progress("解析中...", 7, function(p) {
        run_pipeline(obj, method = input$pl_method, nfeatures = input$pl_nfeatures,
                     dims = input$pl_dims, resolution = input$pl_res, k = input$pl_k,
                     batch = input$pl_batch, harmony_theta = input$pl_theta, progress = p)
      })
      rv$obj <- res
      rv$milk <- NULL
      rv$markers <- NULL
      rv$celltype <- NULL
      rv$search <- NULL
      add_script("正規化〜UMAP", pipeline_code(input$pl_method, input$pl_nfeatures, input$pl_dims, input$pl_res, input$pl_k,
                                         batch = res@misc$pipeline$batch, theta = input$pl_theta))
    }, error = notify_error)
  })

  observeEvent(input$pl_recluster, {
    req(rv$obj)
    tryCatch({
      prev_dims <- rv$obj@misc$pipeline$dims
      redo_umap <- is.null(prev_dims) || prev_dims != input$pl_dims || !"umap" %in% names(rv$obj@reductions)
      res <- run_with_progress("再クラスタリング中...", 3, function(p) {
        recluster(rv$obj, dims = input$pl_dims, resolution = input$pl_res, k = input$pl_k,
                  umap = redo_umap, progress = p)
      })
      res@misc$pipeline$dims <- input$pl_dims
      res@misc$pipeline$k <- input$pl_k
      res@misc$pipeline$resolution <- input$pl_res
      rv$obj <- res
      rv$markers <- NULL
      rv$celltype <- NULL
      lines <- recluster_code(input$pl_dims, input$pl_res, input$pl_k, reduction = analysis_reduction(res))
      add_script("再クラスタリング", if (redo_umap) lines else lines[1:2])
    }, error = notify_error)
  })

  output$pl_status <- renderUI({
    obj <- rv$obj
    if (is.null(obj)) return(div(class = "warn-box", "QCを確定してから「解析を実行」を押してください。"))
    n_cl <- if ("seurat_clusters" %in% colnames(obj[[]])) length(unique(obj$seurat_clusters)) else NA
    red <- analysis_reduction(obj)
    div(class = "status-box", sprintf("%d 細胞、クラスタ数: %s%s", ncol(obj), ifelse(is.na(n_cl), "未実行", n_cl),
                                      if (red == "harmony") sprintf("、Harmonyで補正済み (列: %s)", obj@misc$pipeline$batch) else ""))
  })

  # keep selectors in sync with the current object
  observeEvent(rv$obj, {
    obj <- rv$obj
    if (is.null(obj)) return()
    cols <- discrete_columns(obj)
    def <- if ("seurat_clusters" %in% cols) "seurat_clusters" else cols[1]
    clusters_new <- "seurat_clusters" %in% cols && !"seurat_clusters" %in% isolate(rv$prev_cols)
    rv$prev_cols <- cols
    keep_sel <- function(id, default) {
      cur <- isolate(input[[id]])
      if (!clusters_new && !is.null(cur) && cur %in% cols) cur else default
    }
    for (id in c("pl_group_by", "gv_group_by", "mk_group_by", "ct_group_by", "sc_group_by")) {
      updateSelectInput(session, id, choices = cols, selected = keep_sel(id, def))
    }
    comp_pref <- intersect(c("condition", "sample"), cols)
    updateSelectInput(session, "gv_comp_split", choices = cols,
                      selected = if (length(comp_pref)) comp_pref[1] else cols[1])
    for (id in c("pl_split_by", "gv_split_by")) {
      cur <- isolate(input[[id]])
      updateSelectInput(session, id, choices = c("なし" = "", cols),
                        selected = if (!is.null(cur) && cur %in% cols) cur else "")
    }
    reds <- rev(names(obj@reductions))
    updateSelectInput(session, "gv_reduction", choices = reds,
                      selected = if ("umap" %in% reds) "umap" else reds[1])
    genes <- rownames(obj)
    sel <- intersect(isolate(input$gv_genes), genes)
    updateSelectizeInput(session, "gv_genes", choices = genes, selected = sel, server = TRUE)
    updateSelectizeInput(session, "milk_tree_gene", choices = genes, server = TRUE)
    if (!is.null(obj@misc$pipeline$dims)) updateNumericInput(session, "milk_dims", value = obj@misc$pipeline$dims)
  })

  output$pl_umap <- renderPlot({
    obj <- rv$obj
    req(obj, "umap" %in% names(obj@reductions), input$pl_group_by %in% colnames(obj[[]]))
    cluster_plot(obj, group_by = input$pl_group_by, split_by = input$pl_split_by)
  })

  # batch column choices: default to "batch" when several samples were loaded
  observeEvent(rv$raw, {
    cols <- discrete_columns(rv$raw)
    multi <- length(unique(rv$raw$sample)) > 1
    updateSelectInput(session, "pl_batch", choices = c("補正しない" = "", cols),
                      selected = if (multi && "batch" %in% cols) "batch" else "")
  })

  output$pl_harmony_note <- renderUI({
    if (!harmony_available()) div(class = "warn-box", style = "white-space: pre-wrap;", harmony_install_hint())
    else div(class = "step-help", "サンプル間の技術的な差を補正します。条件 (WT/KO など) の列を選ぶと、条件間の本当の違いまで消してしまうので、通常は batch (= サンプル) を選んでください。")
  })

  output$pl_composition <- renderPlot({
    obj <- rv$obj
    req(obj, "seurat_clusters" %in% colnames(obj[[]]), "sample" %in% colnames(obj[[]]))
    req(length(unique(obj$sample)) > 1)
    df <- as.data.frame(table(cluster = obj$seurat_clusters, sample = obj$sample))
    ggplot2::ggplot(df, ggplot2::aes(x = .data$cluster, y = .data$Freq, fill = .data$sample)) +
      ggplot2::geom_col(position = "fill") +
      ggplot2::labs(x = "Cluster", y = "Fraction of cells", fill = "Sample",
                    title = "Samples per cluster") +
      ggplot2::theme_minimal(base_size = 10) +
      ggplot2::theme(legend.position = "bottom", legend.key.size = ggplot2::unit(0.3, "cm"))
  }, res = 96)

  output$pl_elbow <- renderPlot({
    obj <- rv$obj
    req(obj, "pca" %in% names(obj@reductions))
    Seurat::ElbowPlot(obj, ndims = ncol(SeuratObject::Embeddings(obj, "pca"))) +
      ggplot2::labs(title = "Elbow plot") + ggplot2::theme_bw()
  })

  # --- 4. MILK --------------------------------------------------------------
  observeEvent(input$milk_detect, {
    rv$milk_cmd <- tryCatch(
      milk_find_command(path = trimws(input$milk_path), julia = input$milk_is_julia, check_julia = TRUE),
      error = notify_error)
  })

  output$milk_cmd_status <- renderUI({
    cmd <- rv$milk_cmd
    if (is.null(cmd)) {
      div(class = "warn-box", "MILKが見つかりません。READMEの手順でインストールし、パスを指定してください。既存のMILK出力の読み込みは可能です。")
    } else {
      div(class = "status-box", paste("MILK:", cmd$label))
    }
  })

  observeEvent(input$milk_run, {
    obj <- rv$obj
    if (is.null(obj) || !"pca" %in% names(obj@reductions)) {
      showNotification("先に「3. 解析」でPCAまで実行してください。", type = "error")
      return()
    }
    cmd <- rv$milk_cmd
    if (!is.null(input$milk_path) && nzchar(trimws(input$milk_path))) {
      cmd <- tryCatch(milk_find_command(trimws(input$milk_path), julia = input$milk_is_julia), error = notify_error)
    }
    if (is.null(cmd)) {
      showNotification("MILKの実行ファイルが見つかりません。", type = "error")
      return()
    }
    withProgress(message = "MILKを実行中...", detail = "細胞数によっては数分以上かかります", value = 0.3, {
      tryCatch({
        wd <- trimws(input$milk_workdir)
        dir.create(wd, recursive = TRUE, showWarnings = FALSE)
        inp <- file.path(wd, "milk_input.csv")
        out <- file.path(wd, "milk.out")
        milk_write_input(obj, inp, reduction = analysis_reduction(obj), dims = input$milk_dims)
        incProgress(0.1)
        milk_run(cmd, inp, out, percentile = input$milk_percentile, metric = input$milk_metric,
                 linkage = input$milk_linkage, threads = input$milk_threads)
        incProgress(0.5)
        rv$milk <- milk_read(out)
        rv$milk_params <- list(dims = input$milk_dims, percentile = input$milk_percentile,
                               metric = input$milk_metric, linkage = input$milk_linkage,
                               reduction = analysis_reduction(obj))
        showNotification("MILKが完了しました。", type = "message")
      }, error = notify_error)
    })
  })

  observeEvent(input$milk_load, {
    tryCatch({
      rv$milk <- milk_read(trimws(input$milk_load_dir))
      rv$milk_params <- NULL
    }, error = notify_error)
  })

  milk_levels <- reactive({
    req(rv$milk)
    milk_level_table(rv$milk)
  })

  output$milk_status <- renderUI({
    if (is.null(rv$milk)) return(div(class = "step-help", "MILKを実行するか、既存の出力を読み込んでください。"))
    obj <- rv$obj
    v <- rv$milk$vertices
    n_leaf <- sum(v$iteration == 0)
    overlap <- if (!is.null(obj)) sum(colnames(obj) %in% v$node_id) else NA
    msg <- sprintf("MILKの木: 細胞 %d、反復 %d 回", n_leaf, max(v$iteration))
    if (!is.na(overlap) && overlap < ncol(obj)) {
      msg <- paste0(msg, sprintf("\n注意: 現在のデータ %d 細胞のうち、木に含まれるのは %d 細胞です。", ncol(obj), overlap))
    }
    div(class = "status-box", msg)
  })

  output$milk_level_ui <- renderUI({
    tab <- milk_levels()
    default <- tab$iteration[which.min(abs(tab$n_groups - 20))]
    sliderInput("milk_level", "木を切る反復 (大きいほどグループが少ない)",
                min = min(tab$iteration), max = max(tab$iteration), value = default, step = 1, width = "100%")
  })

  milk_groups <- reactive({
    req(rv$milk, rv$obj, input$milk_level)
    milk_assign(rv$milk, colnames(rv$obj), input$milk_level)
  })

  output$milk_umap <- renderPlot({
    obj <- rv$obj
    req(obj, "umap" %in% names(obj@reductions))
    g <- milk_groups()
    n <- length(unique(stats::na.omit(g)))
    obj$milk_tmp <- factor(g)
    p <- Seurat::DimPlot(obj, group.by = "milk_tmp", label = n <= 40, repel = TRUE,
                         raster = ncol(obj) > 1e5) +
      ggplot2::labs(title = sprintf("MILK level %d: %d groups", input$milk_level, n)) + clean_theme()
    if (n > 30) p <- p + Seurat::NoLegend()
    p
  })

  output$milk_tree <- renderPlot({
    req(rv$milk, rv$obj, input$milk_level)
    obj <- rv$obj
    cells <- colnames(obj)
    tryCatch({
      if (input$milk_tree_color == "gene") {
        req(input$milk_tree_gene)
        vals <- stats::setNames(Seurat::FetchData(obj, input$milk_tree_gene)[, 1], cells)
        milk_tree_plot(rv$milk, cells, input$milk_level, values = vals, value_name = input$milk_tree_gene)
      } else if (input$milk_tree_color == "cluster" && "seurat_clusters" %in% colnames(obj[[]])) {
        milk_tree_plot(rv$milk, cells, input$milk_level,
                       labels = stats::setNames(as.character(obj$seurat_clusters), cells))
      } else {
        milk_tree_plot(rv$milk, cells, input$milk_level)
      }
    }, error = function(e) {
      ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0, label = conditionMessage(e)) + ggplot2::theme_void()
    })
  })

  output$milk_levels <- renderTable({
    tab <- milk_levels()
    names(tab) <- c("反復", "グループ数", "距離の閾値")
    tab
  }, digits = 3)

  observeEvent(input$milk_save_meta, {
    req(rv$obj, rv$milk, input$milk_level)
    obj <- rv$obj
    g <- milk_groups()
    obj$milk_group <- g
    obj[[paste0("milk_L", input$milk_level)]] <- g
    rv$obj <- obj
    p <- rv$milk_params
    add_script("MILK", if (is.null(p)) {
      c('milk <- seuratMilkGUI::milk_read("<MILK出力フォルダ>")',
        sprintf("obj$milk_group <- seuratMilkGUI::milk_assign(milk, colnames(obj), level = %d)", as.integer(input$milk_level)))
    } else {
      milk_code(p$dims, p$percentile, p$metric, p$linkage, input$milk_level, reduction = p$reduction)
    })
    showNotification(sprintf("milk_group と milk_L%d を保存しました。", input$milk_level), type = "message")
  })

  # --- 5. Gene visualisation ------------------------------------------------
  add_genes <- function(genes, replace = FALSE) {
    req(rv$obj)
    m <- match_genes(genes, rownames(rv$obj))
    rv$missing <- m$missing
    sel <- if (replace) m$found else union(input$gv_genes, m$found)
    updateSelectizeInput(session, "gv_genes", choices = rownames(rv$obj), selected = sel, server = TRUE)
  }

  observeEvent(input$gv_paste_add, {
    add_genes(parse_gene_input(input$gv_paste))
    updateTextAreaInput(session, "gv_paste", value = "")
  })

  observeEvent(input$gv_clear, {
    req(rv$obj)
    rv$missing <- character(0)
    updateSelectizeInput(session, "gv_genes", choices = rownames(rv$obj), selected = character(0), server = TRUE)
  })

  output$gv_missing <- renderUI({
    if (length(rv$missing) == 0) return(NULL)
    div(class = "warn-box", paste("見つからない遺伝子:", paste(rv$missing, collapse = ", ")))
  })

  observe({
    sets <- rv$gene_sets
    updateSelectInput(session, "gv_set", choices = names(sets), selected = isolate(input$gv_set))
  })

  observeEvent(input$gv_set_load, {
    req(input$gv_set, rv$gene_sets[[input$gv_set]])
    add_genes(rv$gene_sets[[input$gv_set]], replace = TRUE)
  })

  observeEvent(input$gv_set_save, {
    name <- trimws(input$gv_set_name)
    if (!nzchar(name) || length(input$gv_genes) == 0) {
      showNotification("セット名と遺伝子を指定してください。", type = "warning")
      return()
    }
    sets <- rv$gene_sets
    sets[[name]] <- input$gv_genes
    rv$gene_sets <- sets
    tryCatch(save_gene_sets(sets), error = notify_error)
    updateSelectInput(session, "gv_set", choices = names(sets), selected = name)
    updateTextInput(session, "gv_set_name", value = "")
    showNotification(sprintf("遺伝子セット「%s」を保存しました。", name), type = "message")
  })

  observeEvent(input$gv_set_delete, {
    req(input$gv_set)
    sets <- rv$gene_sets
    sets[[input$gv_set]] <- NULL
    rv$gene_sets <- sets
    tryCatch(save_gene_sets(sets), error = notify_error)
  })

  gv_genes <- debounce(reactive(input$gv_genes), 600)

  gv_ready <- reactive({
    obj <- rv$obj
    validate(need(!is.null(obj), "データを読み込んで解析してください。"),
             need(length(gv_genes()) > 0, "左で遺伝子を選んでください。"))
    obj
  })

  split_or_null <- function(x) if (is.null(x) || !nzchar(x)) NULL else x
  num_or_null <- function(x) if (is.null(x) || is.na(x)) NULL else x

  feature_plot_r <- function(combine = TRUE, genes = gv_genes()) {
    obj <- gv_ready()
    feature_plot_grid(obj, genes, reduction = input$gv_reduction, ncol = input$gv_ncol,
                      split_by = split_or_null(input$gv_split_by), pt_size = num_or_null(input$gv_pt_size),
                      max_cutoff = if (is.na(input$gv_max_q)) NA else input$gv_max_q,
                      colors = color_schemes[[input$gv_colors]], combine = combine)
  }

  violin_r <- function(genes = gv_genes()) {
    obj <- gv_ready()
    violin_grid(obj, genes, group_by = input$gv_group_by, split_by = split_or_null(input$gv_split_by),
                ncol = input$gv_ncol)
  }

  panel_rows <- function(ncol_per_row) {
    n <- length(gv_genes())
    if (n == 0) return(1)
    ceiling(n / max(1, ncol_per_row))
  }

  output$gv_feature_ui <- renderUI({
    split <- split_or_null(input$gv_split_by)
    rows <- if (!is.null(split) && !is.null(rv$obj)) length(gv_genes()) else panel_rows(input$gv_ncol)
    plotOutput("gv_feature", height = paste0(max(1, rows) * input$gv_panel_px, "px"))
  })
  output$gv_feature <- renderPlot(feature_plot_r(), res = 96)

  output$gv_violin_ui <- renderUI({
    plotOutput("gv_violin", height = paste0(panel_rows(input$gv_ncol) * input$gv_panel_px, "px"))
  })
  output$gv_violin <- renderPlot(violin_r(), res = 96)

  output$gv_dot <- renderPlot({
    obj <- gv_ready()
    dot_plot(obj, gv_genes(), group_by = input$gv_group_by)
  }, res = 96)

  output$gv_cluster <- renderPlot({
    obj <- rv$obj
    req(obj, input$gv_reduction %in% names(obj@reductions), input$gv_group_by %in% colnames(obj[[]]))
    cluster_plot(obj, group_by = input$gv_group_by, reduction = input$gv_reduction,
                 split_by = input$gv_split_by)
  }, res = 96)

  output$gv_download <- downloadHandler(
    filename = function() {
      sprintf("%s_%s.%s", input$gv_type, format(Sys.time(), "%Y%m%d_%H%M%S"),
              if (isTRUE(input$gv_one_per_page)) "pdf" else input$gv_fmt)
    },
    content = function(file) {
      type <- input$gv_type
      per_page <- isTRUE(input$gv_one_per_page) && type %in% c("feature", "violin")
      plot <- if (per_page) {
        if (type == "feature") feature_plot_r(combine = FALSE)
        else lapply(gv_genes(), function(g) violin_r(genes = g))
      } else gv_current_plot()
      save_plot_file(plot, file, format = if (per_page) "pdf" else input$gv_fmt,
                     width = input$gv_w, height = input$gv_h, dpi = input$gv_dpi)
    }
  )

  gv_current_plot <- function() {
    type <- input$gv_type
    switch(type,
        feature = feature_plot_r(),
        violin = violin_r(),
        dot = dot_plot(gv_ready(), gv_genes(), group_by = input$gv_group_by),
        cluster = cluster_plot(rv$obj, group_by = input$gv_group_by, reduction = input$gv_reduction,
                               split_by = input$gv_split_by),
        composition = composition_plot(rv$obj, input$gv_group_by, input$gv_comp_split, input$gv_comp_pos))
  }

  # --- 6. Markers & annotation ----------------------------------------------
  observeEvent(list(rv$obj, input$mk_group_by), {
    obj <- rv$obj
    req(obj, input$mk_group_by %in% colnames(obj[[]]))
    lv <- levels(factor(obj[[input$mk_group_by, drop = TRUE]]))
    updateSelectInput(session, "mk_ident", choices = c("全グループ" = "__all__", lv))
    old <- isolate(rv$annot)
    pending <- isolate(rv$pending_annot)
    nm <- if (!is.null(pending) && all(lv %in% names(pending))) {
      rv$pending_annot <- NULL
      unname(pending[lv])
    } else if (!is.null(old) && identical(old$group, lv)) old$name else {
      if ("cell_type" %in% colnames(obj[[]])) {
        ct <- tapply(as.character(obj$cell_type), obj[[input$mk_group_by, drop = TRUE]], function(x) names(which.max(table(x))))
        as.character(ct[lv])
      } else rep("", length(lv))
    }
    rv$annot <- data.frame(group = lv,
                           n_cells = as.integer(table(obj[[input$mk_group_by, drop = TRUE]])[lv]),
                           top_markers = "", name = nm, stringsAsFactors = FALSE)
  })

  observeEvent(input$mk_run, {
    obj <- rv$obj
    req(obj, input$mk_group_by)
    withProgress(message = "マーカー遺伝子を計算中...", value = 0.3, {
      tryCatch({
        SeuratObject::Idents(obj) <- input$mk_group_by
        res <- if (input$mk_ident == "__all__") {
          Seurat::FindAllMarkers(obj, logfc.threshold = input$mk_logfc, min.pct = input$mk_minpct,
                                 only.pos = input$mk_onlypos, verbose = FALSE)
        } else {
          r <- Seurat::FindMarkers(obj, ident.1 = input$mk_ident, logfc.threshold = input$mk_logfc,
                                   min.pct = input$mk_minpct, only.pos = input$mk_onlypos, verbose = FALSE)
          r$cluster <- input$mk_ident
          r$gene <- rownames(r)
          r
        }
        if (nrow(res) == 0) stop("条件を満たすマーカー遺伝子がありませんでした。")
        rv$markers <- res
        add_script("マーカー遺伝子", c(
          sprintf('Idents(obj) <- "%s"', input$mk_group_by),
          if (input$mk_ident == "__all__") {
            sprintf("markers <- FindAllMarkers(obj, logfc.threshold = %s, min.pct = %s, only.pos = %s)",
                    input$mk_logfc, input$mk_minpct, input$mk_onlypos)
          } else {
            sprintf('markers <- FindMarkers(obj, ident.1 = "%s", logfc.threshold = %s, min.pct = %s, only.pos = %s)',
                    input$mk_ident, input$mk_logfc, input$mk_minpct, input$mk_onlypos)
          }))
        an <- rv$annot
        if (!is.null(an)) {
          top <- tapply(res$gene, res$cluster, function(g) paste(utils::head(g, 5), collapse = ", "))
          an$top_markers <- ifelse(an$group %in% names(top), as.character(top[an$group]), an$top_markers)
          rv$annot <- an
        }
      }, error = notify_error)
    })
  })

  markers_view <- reactive({
    res <- rv$markers
    req(res)
    fc_col <- intersect(c("avg_log2FC", "avg_logFC"), colnames(res))[1]
    res <- res[order(res$cluster, -res[[fc_col]]), , drop = FALSE]
    res <- do.call(rbind, lapply(split(res, res$cluster), utils::head, n = input$mk_top))
    out <- data.frame(グループ = res$cluster, 遺伝子 = res$gene, log2FC = round(res[[fc_col]], 3),
                      pct.1 = res$pct.1, pct.2 = res$pct.2, p_val_adj = signif(res$p_val_adj, 3),
                      check.names = FALSE)
    rownames(out) <- NULL
    out
  })

  mk_plot_genes <- reactive({
    res <- rv$markers
    req(res)
    genes <- top_markers(res, input$mk_plot_n)
    intersect(genes, rownames(rv$obj))
  })

  mk_plot <- function() {
    obj <- rv$obj
    res <- rv$markers
    req(obj, res, input$mk_group_by %in% colnames(obj[[]]))
    genes <- mk_plot_genes()
    switch(input$mk_plot_type,
      avg_heatmap = avg_heatmap(obj, genes, input$mk_group_by, cluster_rows = isTRUE(input$mk_plot_cluster)),
      cell_heatmap = cell_heatmap(obj, genes, input$mk_group_by),
      dot = dot_plot(obj, if (isTRUE(input$mk_plot_cluster)) rev(genes) else genes, group_by = input$mk_group_by),
      stacked_violin = stacked_violin(obj, utils::head(genes, 40), input$mk_group_by),
      volcano = {
        if (length(unique(res$cluster)) > 1) {
          stop("ボルケーノプロットは、左の「対象」で1つのグループを選び、発現上昇のみのチェックを外して実行した結果で表示します。")
        }
        volcano_plot(res, title = sprintf("%s vs rest", unique(res$cluster)))
      })
  }

  output$mk_plot_help <- renderUI({
    txt <- c(avg_heatmap = "各グループの平均発現を遺伝子ごとに標準化 (z-score) した図。細胞数が多くても見やすい形式です。",
             cell_heatmap = "細胞ごとの発現 (各グループ最大100細胞を抽出)。グループ内のばらつきが分かります。",
             dot = "点の大きさ = 発現している細胞の割合、色 = 平均発現量。",
             stacked_violin = "遺伝子ごとの発現の分布をグループ間で比較します (最大40遺伝子)。",
             volcano = "1つのグループと残りの比較。赤 = 上昇、青 = 低下 (調整p < 0.05、|log2FC| > 0.5)。")
    div(class = "step-help", txt[[input$mk_plot_type]])
  })

  output$mk_plot_ui <- renderUI({
    n <- tryCatch(length(mk_plot_genes()), error = function(e) 20)
    h <- switch(input$mk_plot_type, volcano = 550, stacked_violin = max(400, min(n, 40) * 45),
                avg_heatmap = max(400, n * 16), cell_heatmap = max(450, n * 14), 520)
    plotOutput("mk_plot", height = paste0(h, "px"))
  })

  output$mk_plot <- renderPlot({
    tryCatch(print(mk_plot()), error = function(e) {
      graphics::plot.new(); graphics::text(0.5, 0.5, conditionMessage(e))
    })
  }, res = 96)

  output$mk_dl <- downloadHandler(
    filename = function() sprintf("markers_%s_%s.%s", input$mk_plot_type, format(Sys.Date(), "%Y%m%d"), input$mk_fmt),
    content = function(file) save_plot_file(mk_plot(), file, input$mk_fmt, input$mk_w, input$mk_h)
  )

  output$gv_composition <- renderPlot({
    obj <- rv$obj
    req(obj, input$gv_group_by %in% colnames(obj[[]]), input$gv_comp_split %in% colnames(obj[[]]))
    composition_plot(obj, input$gv_group_by, input$gv_comp_split, input$gv_comp_pos)
  }, res = 96)

  output$mk_table <- DT::renderDT({
    DT::datatable(markers_view(), selection = "multiple", filter = "top", rownames = FALSE,
                  options = list(pageLength = 15, scrollX = TRUE))
  })

  observeEvent(input$mk_to_plot, {
    sel <- input$mk_table_rows_selected
    if (length(sel) == 0) {
      showNotification("表で遺伝子を選択してください (行をクリック)。", type = "warning")
      return()
    }
    add_genes(markers_view()[["遺伝子"]][sel])
    updateNavbarPage(session, "main_tabs", "genes")
  })

  observeEvent(input$mk_top_to_plot, {
    mv <- markers_view()
    top1 <- mv[["遺伝子"]][!duplicated(mv[["グループ"]])]
    add_genes(unique(top1), replace = TRUE)
    updateNavbarPage(session, "main_tabs", "genes")
  })

  output$an_table <- DT::renderDT({
    an <- rv$annot
    req(an)
    DT::datatable(an, rownames = FALSE, selection = "none",
                  colnames = c("グループ", "細胞数", "上位マーカー", "名前"),
                  editable = list(target = "cell", disable = list(columns = 0:2)),
                  options = list(pageLength = 50, dom = "t"))
  })

  observeEvent(input$an_table_cell_edit, {
    info <- input$an_table_cell_edit
    an <- rv$annot
    an[info$row, info$col + 1] <- info$value
    rv$annot <- an
  })

  observeEvent(input$an_save, {
    req(rv$obj, rv$annot, input$mk_group_by)
    an <- rv$annot
    name <- ifelse(nzchar(trimws(an$name)), trimws(an$name), an$group)
    map <- stats::setNames(name, an$group)
    obj <- rv$obj
    grp <- as.character(obj[[input$mk_group_by, drop = TRUE]])
    obj$cell_type <- factor(unname(map[grp]), levels = unique(name))
    rv$obj <- obj
    add_script("細胞型の注釈", c(
      sprintf("annot <- c(%s)", paste(sprintf('"%s" = "%s"', an$group, name), collapse = ", ")),
      sprintf('obj$cell_type <- unname(annot[as.character(obj$%s)])', input$mk_group_by)))
    showNotification("cell_type を保存しました。「8. 遺伝子の可視化」の色分けで選べます。", type = "message")
  })

  server_board(input, output, session, rv)
  board_add <- session$userData$board_add
  server_scoring(input, output, session, rv, add_script)
  server_celltype(input, output, session, rv, add_script)
  server_search(input, output, session, rv, add_script)
  server_subcluster(input, output, session, rv, add_script)
  server_singler(input, output, session, rv)
  server_custom_reference(input, output, session, rv)
  server_cellchat(input, output, session, rv, add_script)
  server_compare(input, output, session, rv, add_script)
  server_session(input, output, session, rv)

  # --- figure board buttons ---------------------------------------------------
  observeEvent(input$board_pl, {
    req(rv$obj)
    board_add(sprintf("UMAP: %s", input$pl_group_by),
              cluster_plot(rv$obj, group_by = input$pl_group_by, split_by = input$pl_split_by))
  })
  observeEvent(input$board_gv, {
    p <- tryCatch(gv_current_plot(), error = function(e) NULL)
    if (is.null(p)) { showNotification("先に図を表示してください。", type = "warning"); return() }
    board_add(sprintf("%s: %s", input$gv_type, paste(utils::head(input$gv_genes, 4), collapse = ", ")), p)
  })
  observeEvent(input$board_mk, {
    p <- tryCatch(mk_plot(), error = function(e) NULL)
    if (is.null(p)) { showNotification("先にマーカー遺伝子を探してください。", type = "warning"); return() }
    board_add(sprintf("Markers: %s", input$mk_plot_type), p, kind = "grid")
  })

  # --- 9. Export ------------------------------------------------------------
  full_script <- reactive({
    c("# seuratMilkGUI が生成したスクリプト", paste("#", format(Sys.time())), rv$script)
  })

  output$script_preview <- renderText(paste(full_script(), collapse = "\n"))

  output$dl_rds <- downloadHandler(
    filename = function() sprintf("seurat_%s.rds", format(Sys.Date(), "%Y%m%d")),
    content = function(file) {
      obj <- if (is.null(rv$obj)) rv$raw else rv$obj
      req(obj)
      saveRDS(obj, file)
    }
  )
  output$dl_meta <- downloadHandler(
    filename = function() sprintf("metadata_%s.csv", format(Sys.Date(), "%Y%m%d")),
    content = function(file) {
      obj <- if (is.null(rv$obj)) rv$raw else rv$obj
      req(obj)
      utils::write.csv(cbind(cell = colnames(obj), obj[[]]), file, row.names = FALSE)
    }
  )
  output$dl_script <- downloadHandler(
    filename = function() sprintf("analysis_%s.R", format(Sys.Date(), "%Y%m%d")),
    content = function(file) writeLines(full_script(), file, useBytes = TRUE)
  )
}
