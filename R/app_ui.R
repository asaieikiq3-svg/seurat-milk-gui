app_ui <- function() {
  css <- "
    body { font-family: 'Segoe UI', 'Hiragino Sans', 'Meiryo', sans-serif; }
    .step-help { color: #555; margin-bottom: 12px; }
    .status-box { background: #f5f7fa; border-left: 4px solid #4C72B0; padding: 8px 12px; margin: 8px 0; white-space: pre-wrap; }
    .warn-box { background: #fff6e5; border-left: 4px solid #E69F00; padding: 8px 12px; margin: 8px 0; }
    .well { background: #fafbfc; }
    .qc-row { border-bottom: 1px solid #eee; padding-bottom: 6px; margin-bottom: 6px; }
    .focus-banner { background: #fff3cd; border-bottom: 1px solid #e0c060; padding: 6px 16px; margin: -20px 0 12px 0; }
  "
  navbarPage(
    title = "Seurat × MILK GUI v0.9.1",
    id = "main_tabs",
    header = tagList(tags$head(tags$style(HTML(css))), uiOutput("focus_banner")),

    # 1. Load -----------------------------------------------------------------
    tabPanel(
      "1. 読み込み", value = "load",
      sidebarLayout(
        sidebarPanel(
          div(class = "step-help", "サンプルを1つずつ(または まとめて)リストに追加し、最後に「読み込む」を押します。10xファイルと .rds を混ぜて統合することもできます。"),
          radioButtons("load_mode", "追加するデータ",
                       c("10xファイルをアップロード (.gz 可)" = "upload",
                         "10xファイルのあるフォルダを指定" = "dir",
                         "Seuratオブジェクト (.rds) をアップロード" = "rds",
                         "Seuratオブジェクト (.rds) のパスを指定" = "rds_path")),
          conditionalPanel(
            "input.load_mode == 'upload'",
            fileInput("tenx_files", "barcodes / features / matrix を選択 (複数サンプル可)",
                      multiple = TRUE, accept = c(".gz", ".tsv", ".mtx")),
            div(class = "step-help", "1回の選択に複数サンプルを含める場合は「サンプル名_barcodes.tsv.gz」のように接頭辞で区別します。接頭辞がない場合は、1サンプルずつ選んで追加してください。")
          ),
          conditionalPanel(
            "input.load_mode == 'dir'",
            textInput("tenx_dir", "フォルダのパス", placeholder = "C:/data/project1"),
            div(class = "step-help", "サブフォルダごとに別サンプルとして追加します。")
          ),
          conditionalPanel(
            "input.load_mode == 'rds'",
            fileInput("rds_file", ".rds ファイルを選択 (複数可)", accept = ".rds", multiple = TRUE)
          ),
          conditionalPanel(
            "input.load_mode == 'rds_path'",
            textAreaInput("rds_paths", ".rds のパス (1行に1つ)", rows = 3, placeholder = "C:/data/WT.rds\nC:/data/KO.rds")
          ),
          actionButton("add_btn", "リストに追加"),
          hr(),
          numericInput("min_cells", "遺伝子を残す最小細胞数 (min.cells)", 3, min = 0),
          numericInput("min_features", "細胞を残す最小遺伝子数 (min.features)", 200, min = 0),
          checkboxInput("keep_processed", ".rds が1つだけのときは、解析結果を残したまま使う (QC・解析を省略)", TRUE),
          actionButton("load_btn", "読み込む", class = "btn-primary")
        ),
        mainPanel(
          h4("読み込むサンプル"),
          div(class = "step-help", "サンプル名と条件 (例: WT / KO) を入力できます。条件は condition 列に入ります。"),
          uiOutput("sample_editor"),
          actionButton("clear_btn", "リストを空にする"),
          hr(),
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
          numericInput("pl_k", "近傍の数 (k)", 20, min = 5, max = 100),
          numericInput("pl_res", "クラスタリングの解像度", 0.5, min = 0.05, max = 5, step = 0.1),
          selectInput("pl_batch", "バッチ補正 (Harmony) に使う列", choices = c("補正しない" = "")),
          conditionalPanel("input.pl_batch != ''",
                           numericInput("pl_theta", "補正の強さ (theta)", 2, min = 0, max = 10, step = 0.5),
                           uiOutput("pl_harmony_note")),
          actionButton("pl_run", "解析を実行", class = "btn-primary"),
          br(), br(),
          actionButton("pl_recluster", "解像度・主成分数・kだけ変えて再クラスタリング"),
          div(class = "step-help", "最適な値の候補は「4. 設定の探索」で調べられます。"),
          hr(),
          selectInput("pl_group_by", "色分け", choices = "seurat_clusters"),
          selectInput("pl_split_by", "分割表示", choices = c("なし" = ""))
        ),
        mainPanel(
          width = 9,
          uiOutput("pl_status"),
          fluidRow(
            column(8, plotOutput("pl_umap", height = 520), actionButton("board_pl", "図版に追加", icon = icon("plus"), class = "btn-sm")),
            column(4, plotOutput("pl_elbow", height = 260), plotOutput("pl_composition", height = 300))
          )
        )
      )
    ),

    # 4. Parameter search -------------------------------------------------------
    tabPanel(
      "4. 設定の探索", value = "search",
      sidebarLayout(
        sidebarPanel(
          width = 3,
          div(class = "step-help", "主成分の数・近傍の数・解像度の組み合わせを総当たりで試し、評価指標の高い順に並べます。"),
          textInput("ps_dims", "主成分の数", "10, 20, 30, 40"),
          textInput("ps_k", "近傍の数 (k)", "10, 20, 30"),
          textInput("ps_res", "解像度", "0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.6, 2.0"),
          strong("評価指標の重み"),
          sliderInput("ps_w_sil", "クラスタの分離 (シルエット)", 0, 2, 1, step = 0.25),
          sliderInput("ps_w_spec", "マーカーの明瞭さ", 0, 2, 1, step = 0.25),
          sliderInput("ps_w_agree", "推定細胞型との一致", 0, 2, 1, step = 0.25),
          uiOutput("ps_agree_note"),
          numericInput("ps_max_cells", "探索に使う最大細胞数", 20000, min = 1000, step = 5000),
          fluidRow(column(6, numericInput("ps_top", "安定性を測る上位", 5, min = 0, max = 20)),
                   column(6, numericInput("ps_boot", "繰り返し回数", 5, min = 2, max = 20))),
          actionButton("ps_run", "探索を実行", class = "btn-primary")
        ),
        mainPanel(
          width = 9,
          uiOutput("ps_status"),
          div(class = "step-help", HTML(paste(
            "<b>シルエット</b>: 同じクラスタの細胞が近く、他のクラスタと離れているほど高い。",
            "<b>マーカーの明瞭さ</b>: 各クラスタの上位マーカー遺伝子が、そのクラスタだけで発現しているほど高い (似たクラスタに分けすぎると下がる)。",
            "<b>推定細胞型との一致</b>: 「5. 細胞型の推定」の細胞ごとの推定とクラスタの一致度 (ARI)。",
            "<b>安定性</b>: 細胞を80%に間引いてクラスタリングし直しても同じ分かれ方になるか (1 = 完全に同じ)。",
            "<b>総合</b>は各指標の順位を重み付きで平均したもので、候補の並べ替えにだけ使います。", sep = "<br>"))),
          DT::DTOutput("ps_table"),
          actionButton("ps_apply", "表で選んだ設定を適用", class = "btn-primary"),
          br(), br(),
          fluidRow(
            column(6, plotOutput("ps_heat", height = 420)),
            column(6, plotOutput("ps_tree", height = 420))
          )
        )
      )
    ),

    # 5. Cell type prediction ----------------------------------------------------
    tabPanel(
      "5. 細胞型の推定", value = "celltype",
      sidebarLayout(
        sidebarPanel(
          width = 3,
          div(class = "step-help", "マウスのマーカー遺伝子セットのスコアから、クラスタごとに細胞型の候補を出します。結果は「10. マーカー・注釈」で確認・修正してください。"),
          checkboxGroupInput("ct_tissues", "組織", choices = tissue_keywords, selected = tissue_keywords),
          checkboxGroupInput("ct_lineages", "含まれる系統が分かっている場合 (例: CD45- の間質細胞なら間葉系と内皮)",
                             c("免疫" = "Immune", "内皮" = "Endothelial", "間葉系 (線維芽細胞など)" = "Mesenchymal", "上皮" = "Epithelial")),
          checkboxInput("ct_no_erythroid", "赤血球系を候補から除く (血液由来のヘモグロビンRNAの混入が多いとき)", FALSE),
          selectInput("ct_group_by", "グループ", choices = "seurat_clusters"),
          numericInput("ct_margin", "確信度「高」とする差の下限", 0.05, min = 0, step = 0.01),
          fileInput("ct_db_file", "独自のマーカー表 (CSV, 任意)", accept = ".csv"),
          downloadLink("ct_db_download", "同梱のマーカー表をダウンロード (編集の雛形)"),
          br(), br(),
          hr(),
          checkboxInput("ct_singler", "SingleR (参照データ) でも推定する", FALSE),
          conditionalPanel(
            "input.ct_singler",
            selectInput("ct_singler_ref", "参照データ", singler_references),
            conditionalPanel("input.ct_singler_ref != 'custom'",
              radioButtons("ct_singler_level", "ラベルの細かさ", c("詳細 (label.fine)" = "label.fine", "大分類 (label.main)" = "label.main"), inline = TRUE)),
            conditionalPanel("input.ct_singler_ref == 'custom'",
              textInput("ct_ref_path", "参照データ (.rds) のパス", placeholder = "C:/data/spleen_stroma_atlas.rds"),
              actionButton("ct_ref_load", "参照データを読み込む"),
              selectInput("ct_ref_label", "ラベルの列", choices = NULL),
              uiOutput("ct_ref_status")),
            uiOutput("ct_singler_note")
          ),
          actionButton("ct_run", "細胞型を推定", class = "btn-primary"),
          hr(),
          actionButton("ct_to_annot", "推定を注釈表に反映")
        ),
        mainPanel(
          width = 9,
          uiOutput("ct_status"),
          DT::DTOutput("ct_table"),
          h4("クラスタの中に混ざった少数の細胞型 (細胞ごとの推定)"),
          div(class = "step-help", "クラスタ単位の推定では、少数の細胞型 (FDC など) が多数派の名前に隠れます。細胞ごとの推定で、各クラスタの10%以上かつ5細胞以上を占める別の細胞型を示します。見つかったら「6. サブクラスタリング」でそのクラスタを細かく分けてください。"),
          tableOutput("ct_minority"),
          radioButtons("ct_umap_level", "UMAPの色分け", c("クラスタ単位の推定" = "cluster", "細胞ごとの推定" = "cell"), inline = TRUE),
          fluidRow(
            column(6, plotOutput("ct_umap", height = 520), actionButton("board_ct_umap", "図版に追加", icon = icon("plus"), class = "btn-sm")),
            column(6, plotOutput("ct_heat", height = 620), actionButton("board_ct_heat", "図版に追加", icon = icon("plus"), class = "btn-sm"))
          )
        )
      )
    ),

    # 6. Sub-clustering ---------------------------------------------------------
    tabPanel(
      "6. サブクラスタリング", value = "subcluster",
      sidebarLayout(
        sidebarPanel(
          width = 3,
          div(class = "step-help", "選んだクラスタ(細胞型)だけを取り出し、高変動遺伝子・PCAから計算し直して細かく分けます。"),
          selectInput("sc_group_by", "グループの列", choices = "seurat_clusters"),
          selectizeInput("sc_groups", "取り出すグループ (複数可)", choices = NULL, multiple = TRUE),
          textInput("sc_name", "サブセットの名前", placeholder = "例: Fibroblast"),
          radioButtons("sc_norm", "正規化", c("LogNormalize" = "LogNormalize", "SCTransform" = "SCT"), inline = TRUE),
          numericInput("sc_nfeatures", "高変動遺伝子の数", 2000, min = 200, step = 500),
          fluidRow(column(6, numericInput("sc_dims", "主成分の数", 20, min = 2, max = 100)),
                   column(6, numericInput("sc_k", "近傍の数 (k)", 20, min = 5, max = 100))),
          radioButtons("sc_method", "クラスタリング",
                       c("Seurat (解像度を指定)" = "seurat", "CHOIR (統計的に区別できる所まで分ける)" = "choir")),
          conditionalPanel("input.sc_method == 'seurat'",
                           numericInput("sc_res", "解像度", 0.5, min = 0.05, max = 5, step = 0.1)),
          conditionalPanel("input.sc_method == 'choir'",
                           uiOutput("sc_choir_note"),
                           fluidRow(column(6, numericInput("sc_alpha", "有意水準 (alpha)", 0.05, min = 0.001, max = 0.2, step = 0.01)),
                                    column(6, numericInput("sc_cores", "並列数", 1, min = 1, max = 64)))),
          actionButton("sc_run", "サブクラスタリングを実行", class = "btn-primary"),
          hr(),
          actionButton("sc_enter", "このサブセットに切り替えて詳しく解析", class = "btn-success"),
          div(class = "step-help", "切り替えると、他のタブ(設定の探索・細胞型の推定・マーカー・細胞間相互作用など)がサブセットに対して動きます。画面上部の「全体に戻る」で元に戻り、サブクラスタの結果は subcluster 列に書き戻されます。")
        ),
        mainPanel(
          width = 9,
          uiOutput("sc_status"),
          fluidRow(
            column(6, plotOutput("sc_parent_umap", height = 460)),
            column(6, plotOutput("sc_umap", height = 460), actionButton("board_sc", "図版に追加", icon = icon("plus"), class = "btn-sm"))
          ),
          h4("元のクラスタとの対応 (細胞数)"),
          tableOutput("sc_crosstab")
        )
      )
    ),

    # 4. MILK -----------------------------------------------------------------
    tabPanel(
      "7. MILK", value = "milk",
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
      "8. 遺伝子の可視化", value = "genes",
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
          actionButton("board_gv", "図版に追加", icon = icon("plus"), class = "btn-sm"),
          tabsetPanel(
            id = "gv_type",
            tabPanel("Feature plot", value = "feature", uiOutput("gv_feature_ui")),
            tabPanel("バイオリン図", value = "violin", uiOutput("gv_violin_ui")),
            tabPanel("ドットプロット", value = "dot", plotOutput("gv_dot", height = 500)),
            tabPanel("クラスタ", value = "cluster", plotOutput("gv_cluster", height = 600)),
            tabPanel("細胞の構成比", value = "composition",
                     fluidRow(column(4, selectInput("gv_comp_split", "横軸 (サンプル・条件など)", choices = "sample")),
                              column(4, radioButtons("gv_comp_pos", "表示", c("割合" = "fill", "細胞数" = "stack"), inline = TRUE))),
                     div(class = "step-help", "色分けは左の「グループ」の列です。条件間で割合を統計的に比べる機能は今後追加予定です。"),
                     plotOutput("gv_composition", height = 520))
          )
        )
      )
    ),

    # 9. Gene set scores -------------------------------------------------------
    tabPanel(
      "9. 遺伝子セットのスコア", value = "score",
      sidebarLayout(
        sidebarPanel(
          width = 3,
          div(class = "step-help", "遺伝子セット (例: 炎症、低酸素、ECM) の発現をまとめて1つのスコアにし、細胞ごとに比べます。"),
          selectizeInput("sg_sets", "使う遺伝子セット", choices = NULL, multiple = TRUE,
                         options = list(plugins = list("remove_button"))),
          fileInput("sg_gmt", "遺伝子セットを追加 (.gmt)", accept = c(".gmt", ".txt")),
          textAreaInput("sg_custom", "その場で作るセット (1行目: 名前、2行目以降: 遺伝子)", rows = 3,
                        placeholder = "My_ECM\nCol1a1 Col1a2 Col3a1 Fn1"),
          selectInput("sg_method", "方法", scoring_methods),
          actionButton("sg_run", "スコアを計算", class = "btn-primary"),
          hr(),
          selectInput("sg_show", "表示するスコア", choices = NULL),
          selectInput("sg_group", "グループ", choices = "seurat_clusters"),
          selectInput("sg_split", "分割 (バイオリン)", choices = c("なし" = "")),
          hr(),
          strong("条件間の比較 (サンプルを反復)"),
          fluidRow(column(6, selectInput("sg_ref", "基準", choices = NULL)),
                   column(6, selectInput("sg_test", "比較", choices = NULL))),
          actionButton("sg_cmp_run", "スコアを比較")
        ),
        mainPanel(
          width = 9,
          uiOutput("sg_status"),
          fluidRow(column(5, selectInput("sg_plot", "図の種類",
                                         c("UMAP" = "umap", "バイオリン図" = "violin",
                                           "全スコアのヒートマップ (グループ平均)" = "heatmap",
                                           "条件間の比較 (サンプル平均)" = "compare")))),
          uiOutput("sg_help"),
          plotOutput("sg_plot_out", height = 560),
          actionButton("board_sg", "図版に追加", icon = icon("plus"), class = "btn-sm"),
          fluidRow(column(3, selectInput("sg_fmt", NULL, c("pdf", "png", "svg"))),
                   column(3, numericInput("sg_w", "幅(in)", 9, min = 2)),
                   column(3, numericInput("sg_h", "高さ(in)", 6, min = 2)),
                   column(3, br(), downloadButton("sg_dl", "図を保存"))),
          tableOutput("sg_used"),
          tableOutput("sg_cmp_table")
        )
      )
    ),

    # 6. Markers & annotation ----------------------------------------------------
    tabPanel(
      "10. マーカー・注釈", value = "markers",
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
          tabsetPanel(
            id = "mk_view",
            tabPanel("表", value = "table", DT::DTOutput("mk_table")),
            tabPanel("グラフ", value = "plot",
              fluidRow(
                column(4, selectInput("mk_plot_type", "図の種類",
                                      c("平均発現のヒートマップ" = "avg_heatmap", "細胞ごとのヒートマップ" = "cell_heatmap",
                                        "ドットプロット" = "dot", "積み重ねたバイオリン図" = "stacked_violin",
                                        "ボルケーノプロット (対象1つ)" = "volcano"))),
                column(3, numericInput("mk_plot_n", "各グループの上位遺伝子数", 5, min = 1, max = 30)),
                column(3, checkboxInput("mk_plot_cluster", "遺伝子を類似度で並べる", FALSE))),
              uiOutput("mk_plot_help"),
              uiOutput("mk_plot_ui"),
              actionButton("board_mk", "図版に追加", icon = icon("plus"), class = "btn-sm"),
              fluidRow(column(3, selectInput("mk_fmt", NULL, c("pdf", "png", "svg"))),
                   column(3, numericInput("mk_w", "幅(in)", 10, min = 2)),
                   column(3, numericInput("mk_h", "高さ(in)", 8, min = 2)),
                   column(3, br(), downloadButton("mk_dl", "図を保存"))))
          ),
          hr(),
          h4("細胞型の注釈"),
          div(class = "step-help", "「名前」の列をダブルクリックして入力し、保存すると cell_type 列に入ります。"),
          DT::DTOutput("an_table"),
          actionButton("an_save", "注釈を保存", class = "btn-primary")
        )
      )
    ),

    # 10. Condition comparison -------------------------------------------------
    tabPanel(
      "11. 条件間の比較", value = "compare",
      sidebarLayout(
        sidebarPanel(
          width = 3,
          div(class = "step-help", "WTとKOのような条件の違いを、サンプル (個体) を反復として統計的に比べます。各条件に2サンプル以上が必要です。"),
          strong("ステップ1: サンプルと条件"),
          selectInput("cmp_sample", "サンプル (個体) を表す列", choices = "sample"),
          div(class = "step-help", "細胞型やクラスタの列は候補から除いています。1行 = 1個体 (マウス) になる列を選んでください。"),
          uiOutput("cmp_design_editor"),
          selectInput("cmp_condition", "条件を読み込む列 (任意)", choices = c("なし" = "")),
          actionButton("cmp_design_apply", "この条件で確定", class = "btn-success"),
          uiOutput("cmp_design_status"),
          hr(),
          strong("ステップ2: 比較の設定"),
          fluidRow(column(6, selectInput("cmp_ref", "基準 (対照)", choices = NULL)),
                   column(6, selectInput("cmp_test", "比較する条件", choices = NULL))),
          selectInput("cmp_group", "細胞型の列 (ごとに比較)", choices = "seurat_clusters"),
          hr(),
          strong("発現差 (疑似バルク)"),
          selectInput("cmp_method", "検定法", de_methods),
          numericInput("cmp_min_cells", "サンプルを含める最小細胞数", 10, min = 3),
          actionButton("cmp_de_run", "発現差を解析", class = "btn-primary"),
          hr(),
          strong("細胞組成"),
          radioButtons("cmp_transform", "変換", c("arcsin 平方根" = "asin", "logit" = "logit"), inline = TRUE),
          actionButton("cmp_comp_run", "細胞組成を比較", class = "btn-primary"),
          hr(),
          strong("遺伝子セット濃縮 (GSEA)"),
          fileInput("cmp_gmt", "遺伝子セット (.gmt、任意)", accept = c(".gmt", ".txt")),
          checkboxInput("cmp_gs_builtin", "アプリの遺伝子セットとマーカー表も使う", TRUE),
          actionButton("cmp_gsea_run", "GSEAを実行", class = "btn-primary")
        ),
        mainPanel(
          width = 9,
          tabsetPanel(
            id = "cmp_view",
            tabPanel("発現差", value = "de",
              uiOutput("cmp_de_status"),
              DT::DTOutput("cmp_de_summary"),
              fluidRow(column(4, selectInput("cmp_de_group", "表示する細胞型", choices = NULL)),
                       column(4, selectInput("cmp_de_plot", "図の種類",
                                             c("ボルケーノ" = "volcano", "上位遺伝子のヒートマップ (サンプル別)" = "heatmap",
                                               "細胞型ごとの発現差遺伝子数" = "summary", "選んだ遺伝子 (サンプル別)" = "gene"))),
                       column(4, selectizeInput("cmp_de_gene", "遺伝子 (表の行をクリックでも選択)", choices = NULL))),
              plotOutput("cmp_de_plot_out", height = 520),
              actionButton("board_de", "図版に追加", icon = icon("plus"), class = "btn-sm"),
              fluidRow(column(3, selectInput("cmp_de_fmt", NULL, c("pdf", "png", "svg"))),
                     column(3, numericInput("cmp_de_w", "幅(in)", 8, min = 2)),
                     column(3, numericInput("cmp_de_h", "高さ(in)", 6, min = 2)),
                     column(3, br(), downloadButton("cmp_de_dl", "図を保存"))),
              DT::DTOutput("cmp_de_table"),
              downloadButton("cmp_de_csv", "全結果 (.csv)")),
            tabPanel("細胞組成", value = "comp",
              uiOutput("cmp_comp_status"),
              plotOutput("cmp_comp_plot", height = 600),
              actionButton("board_comp", "図版に追加", icon = icon("plus"), class = "btn-sm"),
              fluidRow(column(3, selectInput("cmp_comp_fmt", NULL, c("pdf", "png", "svg"))),
                     column(3, numericInput("cmp_comp_w", "幅(in)", 8, min = 2)),
                     column(3, numericInput("cmp_comp_h", "高さ(in)", 6, min = 2)),
                     column(3, br(), downloadButton("cmp_comp_dl", "図を保存"))),
              DT::DTOutput("cmp_comp_table")),
            tabPanel("遺伝子セット (GSEA)", value = "gsea",
              uiOutput("cmp_gsea_status"),
              plotOutput("cmp_gsea_plot", height = 520),
              actionButton("board_gsea", "図版に追加", icon = icon("plus"), class = "btn-sm"),
              fluidRow(column(3, selectInput("cmp_gsea_fmt", NULL, c("pdf", "png", "svg"))),
                     column(3, numericInput("cmp_gsea_w", "幅(in)", 8, min = 2)),
                     column(3, numericInput("cmp_gsea_h", "高さ(in)", 6, min = 2)),
                     column(3, br(), downloadButton("cmp_gsea_dl", "図を保存"))),
              DT::DTOutput("cmp_gsea_table"))
          )
        )
      )
    ),

    # 11. Cell-cell communication ----------------------------------------------
    tabPanel(
      "12. 細胞間相互作用", value = "cci",
      sidebarLayout(
        sidebarPanel(
          width = 3,
          div(class = "step-help", "CellChat v2 で、リガンドと受容体の発現から細胞グループ間のシグナルを推定します (マウスのデータベース)。"),
          uiOutput("cc_install_note"),
          selectInput("cc_group_by", "細胞グループの列", choices = "seurat_clusters"),
          checkboxGroupInput("cc_categories", "使う相互作用の種類", cellchat_db_categories,
                             selected = cellchat_db_categories[1:3]),
          numericInput("cc_min_cells", "グループの最小細胞数", 10, min = 3),
          actionButton("cc_run", "CellChat を実行", class = "btn-primary"),
          div(class = "step-help", "数千細胞・十数グループで数分かかります。"),
          hr(),
          selectInput("cc_pathway", "パスウェイ", choices = c("全体" = "")),
          radioButtons("cc_measure", "全体の図", c("相互作用の強さ" = "weight", "相互作用の数" = "count"), inline = TRUE),
          selectizeInput("cc_sources", "送り手 (空欄 = すべて)", choices = NULL, multiple = TRUE),
          selectizeInput("cc_targets", "受け手 (空欄 = すべて)", choices = NULL, multiple = TRUE),
          hr(),
          downloadButton("cc_dl_table", "リガンド-受容体の表 (.csv)"),
          downloadButton("cc_dl_obj", "CellChatオブジェクト (.rds)")
        ),
        mainPanel(
          width = 9,
          tabsetPanel(id = "cc_mode",
          tabPanel("1つのデータ", value = "single",
          uiOutput("cc_status"),
          fluidRow(
            column(5, selectInput("cc_plot_type", "図の種類", cellchat_plot_types, width = "100%")),
            column(3, conditionalPanel("input.cc_plot_type == 'role_heatmap'",
                                       numericInput("cc_top_pw", "表示するパスウェイ数", 30, min = 5, max = 100))),
            column(4, conditionalPanel("input.cc_plot_type == 'river' || input.cc_plot_type == 'pattern_dot'",
                                       fluidRow(column(6, selectInput("cc_pattern", "向き", c("送信" = "outgoing", "受信" = "incoming"))),
                                                column(6, numericInput("cc_k", "パターン数", 3, min = 2, max = 10)))))),
          uiOutput("cc_plot_help"),
          plotOutput("cc_main", height = 650),
          actionButton("board_cc", "図版に追加", icon = icon("plus"), class = "btn-sm"),
          fluidRow(column(3, selectInput("cc_fmt", NULL, c("pdf", "png", "svg"))),
                   column(3, numericInput("cc_w", "幅(in)", 10, min = 2)),
                   column(3, numericInput("cc_h", "高さ(in)", 8, min = 2)),
                   column(3, br(), downloadButton("cc_dl", "図を保存"))),
          hr(),
          h4("リガンド-受容体の表"),
          DT::DTOutput("cc_table")),
          tabPanel("条件間の比較", value = "compare",
            div(class = "step-help", "条件ごとにCellChatを実行して統合し、どの相互作用・パスウェイが条件で変わるかを比べます。細胞グループの列と相互作用の種類は左の設定を使います。"),
            fluidRow(column(4, selectInput("ccc_condition", "条件の列", choices = "condition")),
                     column(3, selectInput("ccc_ref", "基準", choices = NULL)),
                     column(3, selectInput("ccc_test", "比較する条件", choices = NULL)),
                     column(2, br(), actionButton("ccc_run", "比較を実行", class = "btn-primary"))),
            uiOutput("ccc_status"),
            uiOutput("ccc_summary"),
            fluidRow(column(6, selectInput("ccc_plot_type", "図の種類", cellchat_compare_types, width = "100%"))),
            uiOutput("ccc_help"),
            plotOutput("ccc_main", height = 650),
            actionButton("board_ccc", "図版に追加", icon = icon("plus"), class = "btn-sm"),
            fluidRow(column(3, selectInput("ccc_fmt", NULL, c("pdf", "png", "svg"))),
                     column(3, numericInput("ccc_w", "幅(in)", 10, min = 2)),
                     column(3, numericInput("ccc_h", "高さ(in)", 8, min = 2)),
                     column(3, br(), downloadButton("ccc_dl", "図を保存"))),
            hr(),
            tabsetPanel(
              tabPanel("パスウェイの変化",
                div(class = "step-help", "行をクリックすると、そのパスウェイを左の「パスウェイ」に設定します (バブル図・リガンド-受容体の図がそのパスウェイに絞られます)。"),
                DT::DTOutput("ccc_pw_table"), downloadButton("ccc_pw_csv", "表を保存 (.csv)")),
              tabPanel("リガンド-受容体の変化",
                div(class = "step-help", "左の送り手・受け手・パスウェイで絞り込まれます。「備考」に記載がある組は、細胞数不足で一方の条件では解析されていません。"),
                DT::DTOutput("ccc_lr_table"), downloadButton("ccc_lr_csv", "表を保存 (.csv)"))))
          )
        )
      )
    ),

    # 13. Figure board ---------------------------------------------------------
    tabPanel(
      "13. 図版", value = "board",
      sidebarLayout(
        sidebarPanel(
          width = 3,
          div(class = "step-help", "各タブの「図版に追加」で集めた図を並べ、パネル記号 (A, B, ...) 付きの1枚の図として保存します。"),
          numericInput("bd_ncol", "列数", 2, min = 1, max = 6),
          textAreaInput("bd_layout", "自由なレイアウト (任意)", rows = 3,
                        placeholder = "AAB\nCDD\n(文字1つ = 図1枚、# = 空白)"),
          uiOutput("bd_layout_check"),
          selectInput("bd_tags", "パネル記号", tag_styles),
          numericInput("bd_tag_size", "パネル記号の大きさ", 16, min = 6, max = 40),
          textInput("bd_title", "図のタイトル (任意)", ""),
          hr(),
          fluidRow(column(4, selectInput("bd_fmt", NULL, c("pdf", "png", "svg"))),
                   column(4, numericInput("bd_w", "幅(in)", 14, min = 2)),
                   column(4, numericInput("bd_h", "高さ(in)", 10, min = 2))),
          numericInput("bd_dpi", "dpi (png)", 300, min = 72),
          downloadButton("bd_dl", "図版を保存", class = "btn-primary"),
          br(), br(),
          actionButton("bd_clear", "図版を空にする")
        ),
        mainPanel(
          width = 9,
          uiOutput("bd_list"),
          hr(),
          div(class = "step-help", "プレビューは画面の大きさに合わせて縮小しています。保存時は左の幅・高さで描きます。CellChatのヒートマップ類は、縮小で文字が切れないよう 300 dpi の画像として取り込みます (他の図はベクター形式のまま)。"),
          plotOutput("bd_preview", height = 760)
        )
      )
    ),

    # 7. Export -----------------------------------------------------------------
    tabPanel(
      "14. 保存", value = "export",
      fluidPage(
        h4("作業状態の保存と再開"),
        div(class = "step-help", "サブクラスタリング、CellChat、発現差などの計算結果と図版を含む作業状態を1つのファイル (.rds) に保存し、後で続きから再開できます。"),
        fluidRow(
          column(6,
            textInput("ss_path", "保存先のファイル", file.path(default_session_dir(), "session.rds"), width = "100%"),
            checkboxInput("ss_raw", "QC前のデータも含める (QCをやり直す場合に必要、ファイルが大きくなります)", TRUE),
            checkboxInput("ss_fast", "圧縮しない (保存・読み込みが速く、ファイルは大きい)", FALSE),
            actionButton("ss_save", "このファイルに保存", class = "btn-primary"),
            downloadButton("ss_download", "ダウンロードで保存"),
            br(), br(),
            checkboxInput("ss_auto", "時間のかかる計算が終わるたびに、上のファイルへ自動保存する", FALSE),
            uiOutput("ss_status")),
          column(6,
            textInput("ss_load_path", "読み込むファイルのパス", file.path(default_session_dir(), "session.rds"), width = "100%"),
            actionButton("ss_load", "パスから再開", class = "btn-success"),
            fileInput("ss_upload", "またはファイルを選んで再開", accept = ".rds"),
            uiOutput("ss_load_status"))
        ),
        hr(),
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
