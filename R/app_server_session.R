# Server logic for saving / restoring the working state ("14. 保存").

server_session <- function(input, output, session, rv) {
  last <- reactiveVal(NULL)

  do_save <- function(file, quiet = FALSE) {
    dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
    t0 <- Sys.time()
    save_session(isolate(reactiveValuesToList(rv)), file, include_raw = isTRUE(input$ss_raw),
                 compress = !isTRUE(input$ss_fast))
    msg <- sprintf("%s に保存しました (%.0f MB、%.0f 秒)。", format(Sys.time(), "%H:%M:%S"),
                   file.size(file) / 1024^2, as.numeric(difftime(Sys.time(), t0, units = "secs")))
    last(list(file = file, msg = msg))
    if (!quiet) showNotification(msg, type = "message")
  }

  observeEvent(input$ss_save, {
    path <- gsub('^"|"$', "", trimws(input$ss_path))
    if (!nzchar(path)) return()
    if (!grepl("\\.rds$", path, ignore.case = TRUE)) path <- paste0(path, ".rds")
    withProgress(message = "作業状態を保存中...", value = 0.5, tryCatch(do_save(path), error = notify_error))
  })

  output$ss_download <- downloadHandler(
    filename = function() sprintf("seuratMilkGUI_session_%s.rds", format(Sys.time(), "%Y%m%d_%H%M")),
    content = function(file) save_session(isolate(reactiveValuesToList(rv)), file,
                                          include_raw = isTRUE(input$ss_raw), compress = !isTRUE(input$ss_fast)))

  # autosave after long computations finish
  observeEvent(list(rv$cellchat, rv$cellchat_cmp, rv$de, rv$search, rv$milk, rv$sub_preview,
                    rv$focus_stack, rv$celltype, rv$markers), {
    if (!isTRUE(input$ss_auto) || is.null(rv$obj)) return()
    path <- gsub('^"|"$', "", trimws(input$ss_path))
    tryCatch(do_save(path, quiet = TRUE), error = function(e)
      showNotification(paste("自動保存に失敗しました:", conditionMessage(e)), type = "warning"))
  }, ignoreInit = TRUE)

  output$ss_status <- renderUI({
    l <- last()
    if (is.null(l)) return(div(class = "step-help", "まだ保存していません。"))
    div(class = "status-box", l$msg)
  })

  restore <- function(file) {
    s <- read_session(file)
    st <- s$state
    for (f in session_fields) rv[[f]] <- NULL
    for (f in names(st)) rv[[f]] <- st[[f]]
    if (is.null(rv$focus_stack)) rv$focus_stack <- list()
    if (is.null(rv$board)) rv$board <- list()
    if (is.null(rv$gene_sets)) rv$gene_sets <- load_gene_sets()
    if (is.null(rv$board_id)) rv$board_id <- 0L
    refresh_inputs(st)
    s
  }

  # Choices that are normally set by the step that produced a result.
  refresh_inputs <- function(st) {
    cc <- st$cellchat
    if (!is.null(cc)) {
      lv <- levels(cc@idents)
      updateSelectInput(session, "cc_pathway", choices = c("全体" = "", cellchat_pathways(cc)))
      updateSelectizeInput(session, "cc_sources", choices = lv, selected = character(0))
      updateSelectizeInput(session, "cc_targets", choices = lv, selected = character(0))
    }
    cm <- st$cellchat_cmp
    if (!is.null(cm)) {
      lv <- levels(cm@idents$joint)
      updateSelectInput(session, "cc_pathway", choices = c("全体" = "", unique(unlist(lapply(cm@netP, function(z) z$pathways)))))
      updateSelectizeInput(session, "cc_sources", choices = lv, selected = character(0))
      updateSelectizeInput(session, "cc_targets", choices = lv, selected = character(0))
    }
    de <- st$de
    if (!is.null(de)) {
      ok <- de$summary$group[startsWith(de$summary$status, "OK")]
      updateSelectInput(session, "cmp_de_group", choices = ok, selected = ok[1])
    }
    if (!is.null(st$score_used)) {
      ok <- st$score_used$column[st$score_used$status == "OK"]
      updateSelectInput(session, "sg_show", choices = ok, selected = ok[1])
    }
    if (!is.null(st$sub_preview$obj)) {
      updateTextInput(session, "sc_name", value = st$sub_preview$name)
    }
  }

  load_status <- reactiveVal(NULL)
  do_load <- function(file) {
    withProgress(message = "作業状態を読み込み中...", value = 0.5, {
      tryCatch({
        s <- restore(file)
        load_status(session_contents(s))
        showNotification("作業状態を読み込みました。各タブで続きから操作できます。", type = "message", duration = 8)
      }, error = notify_error)
    })
  }
  observeEvent(input$ss_load, {
    path <- gsub('^"|"$', "", trimws(input$ss_load_path))
    if (!file.exists(path)) { showNotification(sprintf("ファイルが見つかりません: %s", path), type = "error"); return() }
    do_load(path)
  })
  observeEvent(input$ss_upload, do_load(input$ss_upload$datapath))

  output$ss_load_status <- renderUI({
    if (is.null(load_status())) return(NULL)
    div(class = "status-box", load_status())
  })
}
