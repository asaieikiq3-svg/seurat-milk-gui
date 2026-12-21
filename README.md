# Seurat × MILK GUI

シングルセルRNA-seqの解析を、コードを書き換えずにブラウザ上で進めるためのRパッケージ(Shinyアプリ)です。中身はSeuratで、[MILK](https://github.com/yachielab/milk)による階層的なグループ分けも同じ画面から使えます。

## できること

| タブ | 内容 |
|---|---|
| 1. 読み込み | Cell Rangerの出力ファイル(`barcodes.tsv.gz` / `features.tsv.gz` / `matrix.mtx.gz`)のアップロード、それらが入ったフォルダの指定、またはSeuratオブジェクト(`.rds`)の読み込み。`GSM123_A_matrix.mtx.gz` のような接頭辞付きのファイルや、サンプルごとのサブフォルダは、別々のサンプルとして読み込みます。 |
| 2. QC | 検出遺伝子数・UMI数・ミトコンドリア%のヒストグラムを左右にドラッグすると、その範囲が閾値になります。残る細胞数はその場で更新されます。中央値±n MADの推奨値ボタンがあり、閾値はサンプルごとにも全サンプル共通にも設定できます。 |
| 3. 解析 | 正規化(LogNormalize / SCTransform)→ PCA → クラスタリング → UMAP。解像度だけを変えた再クラスタリングもすぐ実行できます。 |
| 4. MILK | PCAを入力にMILKを実行し、木を切る反復(レベル)をスライダーで選ぶと、UMAPと木の図が更新されます。木はクラスタや遺伝子発現で色分けでき、選んだレベルのグループはメタデータ(`milk_group`)に保存できます。既存のMILK出力を読み込むこともできます。 |
| 5. 遺伝子の可視化 | 遺伝子名を入力補完で選ぶか、まとめて貼り付けると、Feature plot、バイオリン図、ドットプロットを一括で表示します。大文字と小文字の違いは自動で補正し、見つからない遺伝子は一覧で示します。遺伝子セットを保存して呼び出せるほか、分割表示、配色の変更、PNG / PDF / SVGでの書き出し(1遺伝子1ページのPDFにも対応)ができます。 |
| 6. マーカー・注釈 | FindAllMarkers / FindMarkersを実行し、表で選んだ遺伝子をそのまま可視化に送れます。表に細胞型名を入力すると `cell_type` 列として保存されます。 |
| 7. 保存 | `.rds`、メタデータCSV、**ここまでの操作を再現するRスクリプト**を保存できます。 |

## インストール(Windows)

### 1. R

1. [CRAN](https://cran.r-project.org/bin/windows/base/) からR(4.3以上)をインストールします。RStudioは使っても使わなくても構いません。
2. Rを起動し、次を実行します(初回は数分かかります)。

```r
install.packages(c("Seurat", "shiny", "DT", "remotes"))
remotes::install_github("asaieikiq3-svg/seurat-milk-gui")
```

### 2. 起動

```r
seuratMilkGUI::run_app()
```

ブラウザが開きます。終了するときは、Rのコンソールで `Esc` キー(RStudioでは赤い停止ボタン)を押してください。

- 数GBのファイルは「フォルダを指定」で読み込むと、アップロードを待たずに済みます。
- アップロードの上限は既定で20GBです。`run_app(max_upload_gb = 50)` のように変更できます。

### 3. MILK(使う場合のみ)

MILKのビルド済み実行ファイルはLinux用だけなので、WindowsではJulia経由で動かします。

1. Juliaをインストールします。Microsoft Storeから「Julia」を入れるか、PowerShellで次を実行してください。
   ```powershell
   winget install --name Julia --id 9NJNWW8PVKMN -e -s msstore
   ```
2. MILKが動作確認されているJulia 1.11に切り替えます(PowerShell)。
   ```powershell
   juliaup add 1.11
   juliaup default 1.11
   ```
3. PowerShellで `julia` と入力してJuliaを起動し、`julia>` の後に次を入力してMILKをインストールします。終わったら `exit()` で閉じます。
   ```julia
   using Pkg; Pkg.add(url="https://github.com/yachielab/milk.git")
   ```
4. **Windowsの開発者モードをオンにします**。MILKは実行中にシンボリックリンクを作るため、Windowsでは開発者モード(または管理者権限)が必要です。「設定 → システム → 開発者向け → 開発者モード」をオンにして、Rを再起動してください。
5. アプリの「4. MILK」タブで「Julia 経由で実行する」にチェックを入れて「検出し直す」を押します。`julia` が見つからない場合は、パス欄に `julia.exe` の場所を入力してください(例:`C:\Users\<名前>\AppData\Local\Microsoft\WindowsApps\julia.exe`)。

初回の実行時は、Juliaのパッケージのコンパイルに数分かかります。

**WSLを使う場合**:WSL(Ubuntu)の中に[リリースページ](https://github.com/yachielab/milk/releases)のLinux版を展開し、WSL上でMILKを実行します。その後、出力フォルダ(`milk.out`)をアプリの「既存のMILK出力フォルダを読み込む」で指定してください。

### MILKのパラメータの目安

- `-t`(パーセンタイル):既定値は1.0です。MILKの作者は、大規模データ(数十万細胞以上)では0.1や0.01を推奨しています。
- 入力:PCAの最初のN主成分を使います(既定は解析で使った主成分の数)。

## 動作確認済みの環境

- R 4.3.1、Seurat 4.4.0、SeuratObject 5.0.0、shiny 1.7.5、MILK v1.1.0(Linux)
- PBMC 3k(10x Genomics、2,700細胞)で、読み込みからQC、解析、MILK、可視化、マーカー、注釈、保存まで、ブラウザ操作で一通り確認しています。

Seurat v5でも動くように書いていますが(複数サンプルのレイヤーは自動で `JoinLayers` します)、v5での確認はまだです。不具合があればIssueで知らせてください。

## 注意

- 「6. マーカー」の検定は細胞単位のWilcoxon検定です。条件間(サンプル間)の比較に使うと偽陽性が増えるので、その場合は疑似バルク解析(例:`AggregateExpression` + DESeq2)を使ってください。
- 図の中の文字は、どの環境でもPDFが文字化けしないように英語にしています。

## 開発

```r
# テスト(MILK_PATH を設定すると、実際のMILKを使うテストも実行されます)
testthat::test_local(".")
```

ライセンス:MIT
