app_ui <- function() {
  css <- "
    body { font-family: 'Segoe UI', 'Hiragino Sans', 'Meiryo', sans-serif; }
    .step-help { color: #555; margin-bottom: 12px; }
    .status-box { background: #f5f7fa; border-left: 4px solid #4C72B0; padding: 8px 12px; margin: 8px 0; white-space: pre-wrap; }
    .warn-box { background: #fff6e5; border-left: 4px solid #E69F00; padding: 8px 12px; margin: 8px 0; }
    .well { background: #fafbfc; }
    .qc-row { border-bottom: 1px solid #eee; padding-bottom: 6px; margin-bottom: 6px; }
  "
  navbarPage(
    title = "Seurat × MILK GUI",
    id = "main_tabs",
    header = tags$head(tags$style(HTML(css))),

    # 1. Load -----------------------------------------------------------------
    tabPanel(
      "1. 読み込み", value = "load",
      sidebarLayout(
        sidebarPanel(
          radioButtons("load_mode", "データの種類",
                       c("10xファイルをアップロード (.gz 可)" = "upload",
                         "10xファイルのあるフォルダを指定" = "dir",
                         "Seuratオブジェクト (.rds)" = "rds")),
          conditionalPanel(
            "input.load_mode == 'upload'",
            fileInput("tenx_files", "barcodes / features / matrix を選択 (複数サンプル可)",
                      multiple = TRUE, accept = c(".gz", ".tsv", ".mtx")),
            div(class = "step-help", "複数サンプルは「サンプル名_barcodes.tsv.gz」のように接頭辞で区別します。")
          ),
          conditionalPanel(
            "input.load_mode == 'dir'",
            textInput("tenx_dir", "フォルダのパス", placeholder = "C:/data/project1"),
            div(class = "step-help", "サブフォルダごとに別サンプルとして読み込みます。")
          ),
          conditionalPanel(
            "input.load_mode == 'rds'",
            fileInput("rds_file", ".rds ファイルを選択", accept = ".rds"),
            textInput("rds_path", "または .rds のパス", placeholder = "C:/data/obj.rds")
          ),
          conditionalPanel(
            "input.load_mode != 'rds'",
            numericInput("min_cells", "遺伝子を残す最小細胞数 (min.cells)", 3, min = 0),
            numericInput("min_features", "細胞を残す最小遺伝子数 (min.features)", 200, min = 0)
          ),
          actionButton("load_btn", "読み込む", class = "btn-primary")
        ),
        mainPanel(
          uiOutput("load_status"),
          tableOutput("load_samples_table")
        )
      )
    ),

    # 2. QC -------------------------------------------------------------------
    tabPanel(
      "2. QC", value = "qc",
      sidebarLayout(
        sidebarPanel(
          width = 3,
          selectInput("qc_sample", "編集するサンプル", choices = NULL),
          checkboxInput("qc_common", "全サンプルに同じ閾値を使う", TRUE),
          div(class = "step-help", "グラフ上を左右にドラッグすると、その範囲が閾値になります。"),
          div(class = "qc-row",
              strong("検出遺伝子数"),
              fluidRow(column(6, numericInput("th_nFeature_min", "下限", 0)),
                       column(6, numericInput("th_nFeature_max", "上限", 1e5)))),
          div(class = "qc-row",
              strong("UMI数"),
              fluidRow(column(6, numericInput("th_nCount_min", "下限", 0)),
                       column(6, numericInput("th_nCount_max", "上限", 1e7)))),
          div(class = "qc-row",
              strong("ミトコンドリア %"),
              fluidRow(column(6, numericInput("th_pmt_min", "下限", 0)),
                       column(6, numericInput("th_pmt_max", "上限", 100)))),
          fluidRow(
            column(7, numericInput("qc_nmad", "推奨値の幅 (MAD)", 3, min = 1, max = 10, step = 0.5)),
            column(5, br(), actionButton("qc_suggest", "推奨値"))
          ),
          actionButton("qc_reset", "全細胞を残す"),
          hr(),
          actionButton("qc_apply", "QCを確定して次へ", class = "btn-primary")
        ),
        mainPanel(
          width = 9,
          uiOutput("qc_info"),
          fluidRow(
            column(4, plotOutput("qc_hist_nFeature", height = 260,
                                 brush = brushOpts("brush_nFeature", direction = "x", resetOnNew = TRUE))),
            column(4, plotOutput("qc_hist_nCount", height = 260,
                                 brush = brushOpts("brush_nCount", direction = "x", resetOnNew = TRUE))),
            column(4, plotOutput("qc_hist_pmt", height = 260,
                                 brush = brushOpts("brush_pmt", direction = "x", resetOnNew = TRUE)))
          ),
          fluidRow(
            column(6, plotOutput("qc_scatter", height = 340)),
            column(6, h4("サンプルごとの細胞数"), tableOutput("qc_table"))
          )
        )
      )
    ),

    # 3. Analysis ---------------------------------------------------------------
    tabPanel(
      "3. 解析", value = "analysis",
      sidebarLayout(
        sidebarPanel(
          width = 3,
          radioButtons("pl_method", "正規化", c("LogNormalize" = "LogNormalize", "SCTransform" = "SCT"), inline = TRUE),
          numericInput("pl_nfeatures", "高変動遺伝子の数", 2000, min = 200, step = 500),
          numericInput("pl_dims", "使う主成分の数", 30, min = 2, max = 100),
          numericInput("pl_res", "クラスタリングの解像度", 0.5, min = 0.05, max = 5, step = 0.1),
          actionButton("pl_run", "解析を実行", class = "btn-primary"),
          br(), br(),
          actionButton("pl_recluster", "解像度・主成分数だけ変えて再クラスタリング"),
          hr(),
          selectInput("pl_group_by", "色分け", choices = "seurat_clusters"),
          selectInput("pl_split_by", "分割表示", choices = c("なし" = ""))
        ),
        mainPanel(
          width = 9,
          uiOutput("pl_status"),
          fluidRow(
            column(8, plotOutput("pl_umap", height = 520)),
            column(4, plotOutput("pl_elbow", height = 300))
          )
        )
      )
    ),

    # 4. MILK -----------------------------------------------------------------
    tabPanel(
      "4. MILK", value = "milk",
      sidebarLayout(
        sidebarPanel(
          width = 3,
          uiOutput("milk_cmd_status"),
          textInput("milk_path", "MILK または julia のパス (空欄なら自動検出)", ""),
          checkboxInput("milk_is_julia", "Julia 経由で実行する (Windows)", FALSE),
          actionButton("milk_detect", "検出し直す"),
          hr(),
          numericInput("milk_dims", "入力に使う主成分の数", 30, min = 2, max = 100),
          numericInput("milk_percentile", "類似度の閾値 (パーセンタイル, -t)", 1.0, min = 0.001, max = 50, step = 0.1),
          div(class = "step-help", "大規模データ(10万細胞以上)では 0.1 や 0.01 が推奨されています。"),
          selectInput("milk_metric", "距離 (-m)", c("euclidean", "cosine", "correlation", "manhattan")),
          selectInput("milk_linkage", "リンケージ", c("ward", "ward_balanced", "medoid")),
          numericInput("milk_threads", "並列数 (-T)", 1, min = 1, max = 64),
          textInput("milk_workdir", "作業フォルダ", file.path(tempdir(), "milk")),
          actionButton("milk_run", "MILK を実行", class = "btn-primary"),
          hr(),
          textInput("milk_load_dir", "既存のMILK出力フォルダを読み込む", placeholder = ".../milk.out"),
          actionButton("milk_load", "読み込む")
        ),
        mainPanel(
          width = 9,
          uiOutput("milk_status"),
          uiOutput("milk_level_ui"),
          fluidRow(
            column(6, plotOutput("milk_umap", height = 480)),
            column(6,
                   fluidRow(
                     column(6, selectInput("milk_tree_color", "木の色分け", c("なし" = "none", "クラスタ" = "cluster", "遺伝子" = "gene"))),
                     column(6, conditionalPanel("input.milk_tree_color == 'gene'",
                                                selectizeInput("milk_tree_gene", "遺伝子", choices = NULL)))
                   ),
                   plotOutput("milk_tree", height = 420))
          ),
          actionButton("milk_save_meta", "このレベルのグループをメタデータ (milk_group) に保存"),
          br(), br(),
          tableOutput("milk_levels")
        )
      )
    ),

    # 5. Gene visualisation -----------------------------------------------------
    tabPanel(
      "5. 遺伝子の可視化", value = "genes",
      sidebarLayout(
        sidebarPanel(
          width = 3,
          selectizeInput("gv_genes", "遺伝子 (入力で検索、複数可)", choices = NULL, multiple = TRUE,
                         options = list(placeholder = "CD3E, MS4A1 ...", plugins = list("remove_button", "drag_drop"))),
          textAreaInput("gv_paste", "まとめて貼り付け (改行・カンマ・空白区切り)", rows = 3),
          fluidRow(column(6, actionButton("gv_paste_add", "追加")),
                   column(6, actionButton("gv_clear", "全部消す"))),
          uiOutput("gv_missing"),
          hr(),
          strong("遺伝子セット"),
          selectInput("gv_set", NULL, choices = NULL),
          fluidRow(column(6, actionButton("gv_set_load", "読み込む")),
                   column(6, actionButton("gv_set_delete", "削除"))),
          fluidRow(column(7, textInput("gv_set_name", NULL, placeholder = "新しいセット名")),
                   column(5, actionButton("gv_set_save", "保存"))),
          hr(),
          selectInput("gv_reduction", "次元削減", choices = "umap"),
          selectInput("gv_group_by", "グループ (バイオリン・ドット)", choices = "seurat_clusters"),
          selectInput("gv_split_by", "分割表示", choices = c("なし" = "")),
          fluidRow(column(6, numericInput("gv_ncol", "列数", 3, min = 1, max = 10)),
                   column(6, numericInput("gv_panel_px", "1枚の高さ(px)", 320, min = 150, max = 1000, step = 20))),
          fluidRow(column(6, numericInput("gv_pt_size", "点の大きさ", NA, min = 0.01, step = 0.1)),
                   column(6, numericInput("gv_max_q", "色の上限(分位%)", NA, min = 50, max = 100))),
          selectInput("gv_colors", "配色", names(color_schemes)),
          hr(),
          strong("書き出し"),
          fluidRow(column(4, selectInput("gv_fmt", NULL, c("png", "pdf", "svg"))),
                   column(4, numericInput("gv_w", "幅(in)", 12, min = 1)),
                   column(4, numericInput("gv_h", "高さ(in)", 8, min = 1))),
          fluidRow(column(6, numericInput("gv_dpi", "dpi", 300, min = 72)),
                   column(6, checkboxInput("gv_one_per_page", "1遺伝子1ページ (PDF)", FALSE))),
          downloadButton("gv_download", "図を保存")
        ),
        mainPanel(
          width = 9,
          tabsetPanel(
            id = "gv_type",
            tabPanel("Feature plot", value = "feature", uiOutput("gv_feature_ui")),
            tabPanel("バイオリン図", value = "violin", uiOutput("gv_violin_ui")),
            tabPanel("ドットプロット", value = "dot", plotOutput("gv_dot", height = 500)),
            tabPanel("クラスタ", value = "cluster", plotOutput("gv_cluster", height = 600))
          )
        )
      )
    ),

    # 6. Markers & annotation ----------------------------------------------------
    tabPanel(
      "6. マーカー・注釈", value = "markers",
      sidebarLayout(
        sidebarPanel(
          width = 3,
          selectInput("mk_group_by", "グループ", choices = "seurat_clusters"),
          selectInput("mk_ident", "対象", choices = c("全グループ" = "__all__")),
          numericInput("mk_logfc", "log2FC の下限", 0.25, min = 0, step = 0.05),
          numericInput("mk_minpct", "発現細胞割合の下限 (min.pct)", 0.1, min = 0, max = 1, step = 0.05),
          checkboxInput("mk_onlypos", "発現上昇のみ", TRUE),
          numericInput("mk_top", "各グループの上位", 10, min = 1),
          actionButton("mk_run", "マーカー遺伝子を探す", class = "btn-primary"),
          hr(),
          actionButton("mk_to_plot", "表で選んだ遺伝子を可視化へ追加"),
          actionButton("mk_top_to_plot", "各グループの上位1位を可視化へ追加"),
          div(class = "warn-box", "条件間(サンプル間)の比較には、細胞単位の検定ではなく疑似バルク解析を使ってください。")
        ),
        mainPanel(
          width = 9,
          DT::DTOutput("mk_table"),
          hr(),
          h4("細胞型の注釈"),
          div(class = "step-help", "「名前」の列をダブルクリックして入力し、保存すると cell_type 列に入ります。"),
          DT::DTOutput("an_table"),
          actionButton("an_save", "注釈を保存", class = "btn-primary")
        )
      )
    ),

    # 7. Export -----------------------------------------------------------------
    tabPanel(
      "7. 保存", value = "export",
      fluidPage(
        h4("結果の保存"),
        downloadButton("dl_rds", "Seuratオブジェクト (.rds)"),
        downloadButton("dl_meta", "メタデータ (.csv)"),
        downloadButton("dl_script", "操作を再現するRスクリプト (.R)"),
        hr(),
        h4("ここまでの操作 (Rコード)"),
        verbatimTextOutput("script_preview")
      )
    )
  )
}
