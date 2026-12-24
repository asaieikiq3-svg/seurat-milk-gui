# Sub-clustering: take a subset of cells (e.g. one cell type), recompute
# variable genes and PCA on that subset only, and cluster again. Re-using the
# global PCA would hide variation that only exists inside the subset.

#' Cells belonging to the chosen groups.
select_cells <- function(obj, group_by, groups) {
  if (!group_by %in% colnames(obj[[]])) stop(sprintf("メタデータに列 '%s' がありません。", group_by))
  g <- as.character(obj[[group_by, drop = TRUE]])
  cells <- colnames(obj)[g %in% as.character(groups)]
  if (length(cells) == 0) stop("選んだグループに細胞がありません。")
  cells
}

#' Re-analyse a subset of cells from scratch.
#'
#' The previous clustering is kept as `parent_group`. Reductions and graphs of
#' the parent object are dropped so that nothing from the global analysis is
#' re-used by accident.
#' @param method_cluster "seurat" (Louvain on a new SNN graph) or "choir".
subcluster <- function(obj, cells, parent_label = NULL, method = c("LogNormalize", "SCT"),
                       nfeatures = 2000, dims = 20, resolution = 0.5, k = 20, seed = 42,
                       method_cluster = c("seurat", "choir"), choir_alpha = 0.05, n_cores = 1,
                       progress = NULL) {
  method <- match.arg(method)
  method_cluster <- match.arg(method_cluster)
  if (length(cells) < 30) stop("サブクラスタリングには30細胞以上が必要です。")
  sub <- obj[, cells]
  if ("RNA" %in% SeuratObject::Assays(sub)) SeuratObject::DefaultAssay(sub) <- "RNA"
  if ("SCT" %in% SeuratObject::Assays(sub)) sub[["SCT"]] <- NULL
  sub@reductions <- list()
  sub@graphs <- list()
  sub@neighbors <- list()
  if ("seurat_clusters" %in% colnames(sub[[]])) sub$parent_cluster <- as.character(sub$seurat_clusters)
  sub@misc$parent_label <- parent_label
  dims <- min(dims, length(cells) - 2)
  k <- min(k, length(cells) - 1)
  # If the parent was batch-corrected, correct again inside the subset.
  batch <- obj@misc$pipeline$batch
  sub <- run_pipeline(sub, method = method, nfeatures = nfeatures, dims = dims,
                      resolution = resolution, k = k, seed = seed, batch = batch,
                      harmony_theta = if (is.null(obj@misc$pipeline$harmony_theta)) 2 else obj@misc$pipeline$harmony_theta,
                      progress = progress)
  if (method_cluster == "choir") {
    if (is.function(progress)) progress("CHOIR")
    sub <- run_choir(sub, alpha = choir_alpha, n_cores = n_cores,
                     batch = if (needs_integration(sub, batch)) batch else NULL)
  }
  sub
}

#' Write sub-cluster labels back to the parent object.
#'
#' Cells outside the subset keep their current label in `column` (or, when
#' the column does not exist yet, the value of `fallback_col`).
merge_subclusters <- function(parent, sub, prefix, column = "subcluster",
                              fallback_col = "seurat_clusters", sub_col = "seurat_clusters") {
  if (column %in% colnames(parent[[]])) {
    lab <- as.character(parent[[column, drop = TRUE]])
  } else if (fallback_col %in% colnames(parent[[]])) {
    lab <- as.character(parent[[fallback_col, drop = TRUE]])
  } else {
    lab <- rep(NA_character_, ncol(parent))
  }
  names(lab) <- colnames(parent)
  sub_lab <- as.character(sub[[sub_col, drop = TRUE]])
  lab[colnames(sub)] <- paste0(prefix, "_", sub_lab)
  parent[[column]] <- unname(lab)
  # carry over finer annotations made inside the subset
  if ("cell_type" %in% colnames(sub[[]])) {
    fine <- if ("cell_type_fine" %in% colnames(parent[[]])) as.character(parent$cell_type_fine) else
      if ("cell_type" %in% colnames(parent[[]])) as.character(parent$cell_type) else rep(NA_character_, ncol(parent))
    names(fine) <- colnames(parent)
    fine[colnames(sub)] <- as.character(sub$cell_type)
    parent$cell_type_fine <- unname(fine)
  }
  parent
}

choir_available <- function() requireNamespace("CHOIR", quietly = TRUE)

#' Cluster with CHOIR (Sant et al., Nature Genetics 2025).
#'
#' CHOIR over-clusters first and then merges clusters that a random-forest
#' classifier cannot tell apart (permutation test at level `alpha`). The final
#' labels are copied to `seurat_clusters` so the rest of the app uses them.
run_choir <- function(obj, alpha = 0.05, n_cores = 1, batch = NULL) {
  if (!choir_available()) stop(choir_install_hint())
  # CHOIR parallelises with parallel::mclapply, which cannot fork on Windows
  # (mc.cores > 1 is an error there).
  n_cores <- effective_cores(n_cores)
  if (!is.null(batch) && requireNamespace("harmony", quietly = TRUE)) patch_harmony_calls()
  bc <- if (is.null(batch)) list(batch_correction_method = "none") else
    list(batch_correction_method = "Harmony", batch_labels = batch)
  # CHOIR builds its own reductions; it expects log-normalised data, which
  # run_pipeline() has already put in the RNA assay.
  obj <- do.call(CHOIR::CHOIR, c(list(obj, alpha = alpha, n_cores = n_cores, normalization_method = "none",
                                      use_assay = "RNA", use_slot = "data"), bc))
  col <- paste0("CHOIR_clusters_", alpha)
  if (!col %in% colnames(obj[[]])) col <- grep("^CHOIR_clusters", colnames(obj[[]]), value = TRUE)[1]
  if (is.na(col)) stop("CHOIRの結果の列 (CHOIR_clusters_*) が見つかりません。")
  obj$seurat_clusters <- factor(obj[[col, drop = TRUE]])
  obj$choir_clusters <- obj$seurat_clusters
  SeuratObject::Idents(obj) <- "seurat_clusters"
  obj
}

choir_install_hint <- function() {
  paste0("CHOIR がインストールされていません。Rで次を実行してから、Rを再起動してください:\n",
         'install.packages(c("remotes", "BiocManager"))\n',
         'remotes::install_github("corceslab/CHOIR", ref = "main", repos = BiocManager::repositories(), upgrade = "never")')
}

subcluster_code <- function(group_by, groups, method, nfeatures, dims, resolution, k, method_cluster, alpha, batch = NULL) {
  c(sprintf('sub <- subset(obj, cells = colnames(obj)[obj$%s %%in%% c(%s)])',
            group_by, paste0('"', groups, '"', collapse = ", ")),
    'DefaultAssay(sub) <- "RNA"',
    pipeline_code(method, nfeatures, dims, resolution, k, batch = batch) |> gsub(pattern = "\\bobj\\b", replacement = "sub"),
    if (method_cluster == "choir") sprintf("sub <- CHOIR::CHOIR(sub, alpha = %s)", alpha))
}

#' Number of cores CHOIR can actually use on this OS.
effective_cores <- function(n_cores, os = .Platform$OS.type) {
  n_cores <- max(1L, as.integer(n_cores))
  if (identical(os, "windows")) 1L else n_cores
}

# --- harmony 2 compatibility for CHOIR ----------------------------------------
# harmony 2.0 removed HarmonyMatrix(); CHOIR 0.3.0 still calls
# harmony::HarmonyMatrix() for batch correction (CHOIR issue #49). Before
# running CHOIR, calls to it inside CHOIR's functions are redirected to this
# forwarder, which calls RunHarmony() with the renamed arguments and returns
# the corrected matrix as HarmonyMatrix() did.
harmony_matrix_compat <- function(data_mat, meta_data, vars_use, ...) {
  args <- list(...)
  rename <- c(max.iter.harmony = "max_iter", plot_convergence = "plot_convergence")
  for (old in names(rename)) if (old %in% names(args)) {
    args[[rename[[old]]]] <- args[[old]]; if (old != rename[[old]]) args[[old]] <- NULL
  }
  # arguments that no longer exist in harmony 2
  args[c("do_pca", "npcs", "tau", "block.size", "max.iter.cluster", "epsilon.cluster",
         "epsilon.harmony", "reference_values", "cluster_prior")] <- NULL
  args$return_object <- NULL
  f <- utils::getS3method("RunHarmony", "default", envir = asNamespace("harmony"))
  args <- args[names(args) %in% names(formals(f))]
  do.call(f, c(list(data_mat = data_mat, meta_data = meta_data, vars_use = vars_use), args))
}

# Replace harmony::HarmonyMatrix inside an expression / function body.
.replace_harmony_matrix <- function(e) {
  if (is.call(e)) {
    if (identical(e, quote(harmony::HarmonyMatrix))) return(quote(seuratMilkGUI:::harmony_matrix_compat))
    for (i in seq_along(e)) if (!is.null(e[[i]])) e[[i]] <- .replace_harmony_matrix(e[[i]])
  }
  e
}

#' Patch every function in `ns` that calls harmony::HarmonyMatrix.
#' @return names of the patched functions (invisibly).
patch_harmony_calls <- function(ns = asNamespace("CHOIR")) {
  if ("HarmonyMatrix" %in% getNamespaceExports("harmony")) return(invisible(character(0)))
  patched <- character(0)
  for (nm in ls(ns, all.names = TRUE)) {
    f <- get(nm, envir = ns)
    if (!is.function(f) || is.primitive(f)) next
    if (!any(grepl("HarmonyMatrix", deparse(body(f)), fixed = TRUE))) next
    body(f) <- .replace_harmony_matrix(body(f))
    locked <- bindingIsLocked(nm, ns)
    if (locked) unlockBinding(nm, ns)
    assign(nm, f, envir = ns)
    if (locked) lockBinding(nm, ns)
    patched <- c(patched, nm)
  }
  invisible(patched)
}
