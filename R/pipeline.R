# Standard Seurat workflow: normalisation -> HVG -> PCA -> neighbours ->
# clustering -> UMAP.

#' Run the standard Seurat pipeline.
#'
#' @param method "LogNormalize" or "SCT".
#' @param progress Optional function(step_label) called before each step.
run_pipeline <- function(obj, method = c("LogNormalize", "SCT"), nfeatures = 2000,
                         dims = 30, resolution = 0.5, k = 20, seed = 42, progress = NULL) {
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
  obj <- recluster(obj, dims = dims, resolution = resolution, k = k, seed = seed, progress = progress)
  obj@misc$pipeline <- list(method = method, nfeatures = nfeatures, dims = dims,
                            resolution = resolution, k = k, seed = seed)
  obj
}

#' Re-run neighbours / clustering / UMAP with new parameters (PCA must exist).
recluster <- function(obj, dims = 30, resolution = 0.5, k = 20, seed = 42, umap = TRUE, progress = NULL) {
  step <- function(label) if (is.function(progress)) progress(label)
  if (!"pca" %in% names(obj@reductions)) stop("PCA がありません。先に解析を実行してください。")
  dims <- seq_len(min(dims, ncol(SeuratObject::Embeddings(obj, "pca"))))
  step("近傍グラフ")
  obj <- Seurat::FindNeighbors(obj, dims = dims, k.param = k, verbose = FALSE)
  step("クラスタリング")
  obj <- Seurat::FindClusters(obj, resolution = resolution, random.seed = seed, verbose = FALSE)
  if (umap) {
    step("UMAP")
    obj <- Seurat::RunUMAP(obj, dims = dims, seed.use = seed, verbose = FALSE)
  }
  obj
}

pipeline_code <- function(method, nfeatures, dims, resolution, k = 20, seed = 42) {
  norm <- if (method == "LogNormalize") {
    c("obj <- NormalizeData(obj)",
      sprintf("obj <- FindVariableFeatures(obj, nfeatures = %d)", as.integer(nfeatures)),
      "obj <- ScaleData(obj)")
  } else {
    sprintf("obj <- SCTransform(obj, variable.features.n = %d)", as.integer(nfeatures))
  }
  c(sprintf("set.seed(%d)", as.integer(seed)), norm,
    sprintf("obj <- RunPCA(obj, npcs = %d)", as.integer(max(dims, 50))),
    recluster_code(dims, resolution, k, seed))
}

recluster_code <- function(dims, resolution, k = 20, seed = 42) {
  c(sprintf("obj <- FindNeighbors(obj, dims = 1:%d, k.param = %d)", as.integer(dims), as.integer(k)),
    sprintf("obj <- FindClusters(obj, resolution = %s, random.seed = %d)", format(resolution), as.integer(seed)),
    sprintf("obj <- RunUMAP(obj, dims = 1:%d, seed.use = %d)", as.integer(dims), as.integer(seed)))
}
