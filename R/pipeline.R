# Standard Seurat workflow: normalisation -> HVG -> PCA -> neighbours ->
# clustering -> UMAP.

#' Run the standard Seurat pipeline.
#'
#' @param method "LogNormalize" or "SCT".
#' @param progress Optional function(step_label) called before each step.
run_pipeline <- function(obj, method = c("LogNormalize", "SCT"), nfeatures = 2000,
                         dims = 30, resolution = 0.5, k = 20, seed = 42, batch = NULL,
                         harmony_theta = 2, progress = NULL) {
  method <- match.arg(method)
  step <- function(label) if (is.function(progress)) progress(label)
  set.seed(seed)
  if (method == "LogNormalize") {
    step("正規化 (LogNormalize)")
    obj <- Seurat::NormalizeData(obj, verbose = FALSE)
    step("高変動遺伝子の選択")
    obj <- Seurat::FindVariableFeatures(obj, nfeatures = nfeatures, verbose = FALSE)
    step("スケーリング")
    obj <- Seurat::ScaleData(obj, verbose = FALSE)
  } else {
    step("SCTransform")
    obj <- Seurat::SCTransform(obj, variable.features.n = nfeatures, verbose = FALSE)
  }
  npcs <- max(dims, 50)
  npcs <- min(npcs, ncol(obj) - 1)
  dims <- min(dims, npcs)
  step("PCA")
  obj <- Seurat::RunPCA(obj, npcs = npcs, verbose = FALSE)
  reduction <- "pca"
  if (needs_integration(obj, batch)) {
    step("バッチ補正 (Harmony)")
    obj <- run_harmony(obj, batch = batch, dims = dims, theta = harmony_theta, seed = seed)
    reduction <- "harmony"
  }
  obj@misc$pipeline <- list(method = method, nfeatures = nfeatures, dims = dims,
                            resolution = resolution, k = k, seed = seed,
                            reduction = reduction, batch = if (reduction == "harmony") batch else NULL,
                            harmony_theta = harmony_theta)
  obj <- recluster(obj, dims = dims, resolution = resolution, k = k, seed = seed, progress = progress)
  obj
}

#' TRUE when `batch` names a metadata column with at least two values.
needs_integration <- function(obj, batch) {
  !is.null(batch) && nzchar(batch) && batch %in% colnames(obj[[]]) &&
    length(unique(stats::na.omit(obj[[batch, drop = TRUE]]))) > 1
}

harmony_available <- function() requireNamespace("harmony", quietly = TRUE)

harmony_install_hint <- function() {
  paste0("harmony がインストールされていません。Rで次を実行してから、Rを再起動してください:\n",
         'install.packages("harmony")')
}

#' Batch correction of the PCA with Harmony (Korsunsky et al., Nat Methods
#' 2019). The corrected embedding is saved as the "harmony" reduction.
run_harmony <- function(obj, batch, dims = 30, theta = 2, seed = 42) {
  if (!harmony_available()) stop(harmony_install_hint())
  set.seed(seed)
  dims <- seq_len(min(dims, ncol(SeuratObject::Embeddings(obj, "pca"))))
  args <- names(formals(utils::getS3method("RunHarmony", "Seurat", envir = asNamespace("harmony"))))
  if ("reduction.use" %in% args) {
    harmony::RunHarmony(obj, group.by.vars = batch, reduction.use = "pca", dims.use = dims,
                        reduction.save = "harmony", theta = theta, verbose = FALSE)
  } else {
    harmony::RunHarmony(obj, group.by.vars = batch, reduction = "pca", dims.use = dims,
                        reduction.save = "harmony", theta = theta, verbose = FALSE)
  }
}

#' Reduction used for clustering: "harmony" after integration, else "pca".
analysis_reduction <- function(obj) {
  r <- obj@misc$pipeline$reduction
  if (!is.null(r) && r %in% names(obj@reductions)) r else "pca"
}

#' Re-run neighbours / clustering / UMAP with new parameters (PCA must exist).
recluster <- function(obj, dims = 30, resolution = 0.5, k = 20, seed = 42, umap = TRUE, progress = NULL) {
  step <- function(label) if (is.function(progress)) progress(label)
  if (!"pca" %in% names(obj@reductions)) stop("PCA がありません。先に解析を実行してください。")
  red <- analysis_reduction(obj)
  dims <- seq_len(min(dims, ncol(SeuratObject::Embeddings(obj, red))))
  step("近傍グラフ")
  obj <- Seurat::FindNeighbors(obj, reduction = red, dims = dims, k.param = k, verbose = FALSE)
  step("クラスタリング")
  obj <- Seurat::FindClusters(obj, resolution = resolution, random.seed = seed, verbose = FALSE)
  if (umap) {
    step("UMAP")
    obj <- Seurat::RunUMAP(obj, reduction = red, dims = dims, seed.use = seed, verbose = FALSE)
  }
  obj
}

pipeline_code <- function(method, nfeatures, dims, resolution, k = 20, seed = 42, batch = NULL, theta = 2) {
  norm <- if (method == "LogNormalize") {
    c("obj <- NormalizeData(obj)",
      sprintf("obj <- FindVariableFeatures(obj, nfeatures = %d)", as.integer(nfeatures)),
      "obj <- ScaleData(obj)")
  } else {
    sprintf("obj <- SCTransform(obj, variable.features.n = %d)", as.integer(nfeatures))
  }
  c(sprintf("set.seed(%d)", as.integer(seed)), norm,
    sprintf("obj <- RunPCA(obj, npcs = %d)", as.integer(max(dims, 50))),
    if (!is.null(batch) && nzchar(batch))
      sprintf('obj <- harmony::RunHarmony(obj, group.by.vars = "%s", reduction.use = "pca", dims.use = 1:%d, theta = %s)',
              batch, as.integer(dims), format(theta)),
    recluster_code(dims, resolution, k, seed, reduction = if (!is.null(batch) && nzchar(batch)) "harmony" else "pca"))
}

recluster_code <- function(dims, resolution, k = 20, seed = 42, reduction = "pca") {
  c(sprintf('obj <- FindNeighbors(obj, reduction = "%s", dims = 1:%d, k.param = %d)', reduction, as.integer(dims), as.integer(k)),
    sprintf("obj <- FindClusters(obj, resolution = %s, random.seed = %d)", format(resolution), as.integer(seed)),
    sprintf('obj <- RunUMAP(obj, reduction = "%s", dims = 1:%d, seed.use = %d)', reduction, as.integer(dims), as.integer(seed)))
}
