# Data loading: Cell Ranger style 10x files (plain or .gz, optionally with a
# sample prefix such as "GSM123_sampleA_barcodes.tsv.gz") and Seurat .rds files.

.tenx_pattern <- "(barcodes\\.tsv|features\\.tsv|genes\\.tsv|matrix\\.mtx)(\\.gz)?$"

#' Group 10x files by sample prefix.
#'
#' @param names File names (basename only), e.g. "S1_matrix.mtx.gz".
#' @param paths Paths of the same length as `names` (defaults to `names`).
#' @return A named list; each element is a list with `matrix`, `features`,
#'   `barcodes` paths. Names are the sample prefixes ("sample1" when empty).
group_10x_files <- function(names, paths = names) {
  stopifnot(length(names) == length(paths))
  keep <- grepl(.tenx_pattern, names, ignore.case = TRUE)
  if (!any(keep)) stop("10x形式のファイル(barcodes / features / matrix)が見つかりません。")
  names <- names[keep]
  paths <- paths[keep]
  kind <- tolower(regmatches(names, regexpr(.tenx_pattern, names, ignore.case = TRUE, perl = TRUE)))
  kind <- sub("\\.gz$", "", kind)
  kind[kind %in% c("features.tsv", "genes.tsv")] <- "features"
  kind[kind == "barcodes.tsv"] <- "barcodes"
  kind[kind == "matrix.mtx"] <- "matrix"
  prefix <- sub(.tenx_pattern, "", names, ignore.case = TRUE)
  prefix <- sub("[_.-]+$", "", prefix)
  prefix[prefix == ""] <- "sample1"

  out <- list()
  for (p in unique(prefix)) {
    idx <- which(prefix == p)
    entry <- stats::setNames(as.list(paths[idx]), kind[idx])
    missing <- setdiff(c("matrix", "features", "barcodes"), names(entry))
    if (length(missing) > 0) {
      stop(sprintf("サンプル '%s' に必要なファイルが足りません: %s", p, paste(missing, collapse = ", ")))
    }
    out[[p]] <- entry[c("matrix", "features", "barcodes")]
  }
  out
}

#' Find 10x files in a folder (recursively) and group them by sample.
#'
#' Sub-folder names become part of the sample name, so a layout such as
#' `sampleA/filtered_feature_bc_matrix/*.gz` and `sampleB/...` gives two
#' samples. Files under `raw_feature_bc_matrix` are ignored.
scan_10x_dir <- function(path) {
  if (!dir.exists(path)) stop(sprintf("フォルダが見つかりません: %s", path))
  rel <- list.files(path, pattern = .tenx_pattern, recursive = TRUE, ignore.case = TRUE)
  rel <- rel[!grepl("raw_feature_bc_matrix|raw_gene_bc_matrices", rel)]
  if (length(rel) == 0) stop("フォルダ内に10x形式のファイルがありません。")
  skip <- c(".", "outs", "filtered_feature_bc_matrix", "filtered_gene_bc_matrices")
  dirs <- vapply(strsplit(dirname(rel), "/", fixed = TRUE), function(s) {
    paste(s[!s %in% skip], collapse = "_")
  }, character(1))
  names <- ifelse(nzchar(dirs), paste0(dirs, "_", basename(rel)), basename(rel))
  group_10x_files(names, file.path(path, rel))
}

#' Read one 10x sample from explicit file paths.
#'
#' Keeps only "Gene Expression" features when a feature-type column exists,
#' and uses gene symbols (made unique) as row names, like `Seurat::Read10X`.
read_10x_files <- function(matrix, features, barcodes) {
  m <- Matrix::readMM(matrix)
  feat <- utils::read.table(features, sep = "\t", header = FALSE, quote = "",
                            stringsAsFactors = FALSE, comment.char = "")
  bc <- utils::read.table(barcodes, sep = "\t", header = FALSE, quote = "",
                          stringsAsFactors = FALSE, comment.char = "")[[1]]
  if (nrow(feat) != nrow(m)) stop("features と matrix の行数が一致しません。")
  if (length(bc) != ncol(m)) stop("barcodes と matrix の列数が一致しません。")
  symbol_col <- if (ncol(feat) >= 2) 2 else 1
  keep <- rep(TRUE, nrow(feat))
  if (ncol(feat) >= 3) {
    ge <- feat[[3]] == "Gene Expression"
    if (any(ge)) keep <- ge
  }
  m <- methods::as(m, "CsparseMatrix")[keep, , drop = FALSE]
  rownames(m) <- make.unique(feat[[symbol_col]][keep])
  colnames(m) <- bc
  m
}

#' Load one or more samples into a single Seurat object.
#'
#' @param tenx Output of [group_10x_files()] (may be NULL).
#' @param rds Path to a Seurat .rds file (may be NULL). Ignored if `tenx` given.
#' @param min_cells,min_features Passed to `CreateSeuratObject`.
load_samples <- function(tenx = NULL, rds = NULL, min_cells = 3, min_features = 200) {
  if (!is.null(tenx)) {
    objs <- lapply(names(tenx), function(s) {
      f <- tenx[[s]]
      counts <- read_10x_files(f$matrix, f$features, f$barcodes)
      o <- Seurat::CreateSeuratObject(counts, project = s,
                                      min.cells = min_cells, min.features = min_features)
      o$sample <- s
      o
    })
    obj <- if (length(objs) == 1) {
      objs[[1]]
    } else {
      merge(objs[[1]], objs[-1], add.cell.ids = names(tenx))
    }
    obj <- join_layers_if_needed(obj)
    return(obj)
  }
  if (!is.null(rds)) {
    obj <- readRDS(rds)
    if (!methods::is(obj, "Seurat")) stop(".rds ファイルの中身が Seurat オブジェクトではありません。")
    if (!"sample" %in% colnames(obj[[]])) obj$sample <- as.character(obj$orig.ident)
    obj <- join_layers_if_needed(obj)
    return(obj)
  }
  stop("読み込むデータが指定されていません。")
}

# Seurat v5 keeps merged samples in separate layers; most downstream functions
# (FindMarkers, FetchData on counts) expect them joined.
join_layers_if_needed <- function(obj) {
  if (utils::packageVersion("SeuratObject") >= "5.0.0" &&
      exists("JoinLayers", envir = asNamespace("SeuratObject"))) {
    assay <- obj[[Seurat::DefaultAssay(obj)]]
    if (methods::is(assay, "Assay5")) {
      lyr <- SeuratObject::Layers(assay)
      if (sum(grepl("^counts", lyr)) > 1 || sum(grepl("^data", lyr)) > 1) {
        obj <- SeuratObject::JoinLayers(obj)
      }
    }
  }
  obj
}

# Describe what an object already contains, so the UI can skip steps.
object_status <- function(obj) {
  list(
    n_cells = ncol(obj),
    n_genes = nrow(obj),
    samples = sort(unique(as.character(obj$sample))),
    reductions = names(obj@reductions),
    has_clusters = "seurat_clusters" %in% colnames(obj[[]]),
    has_umap = "umap" %in% names(obj@reductions)
  )
}

# Log-normalised expression matrix, for SeuratObject v4 and v5.
get_norm_data <- function(obj) {
  if (exists("LayerData", envir = asNamespace("SeuratObject"))) {
    SeuratObject::LayerData(obj, layer = "data")
  } else {
    SeuratObject::GetAssayData(obj, slot = "data")
  }
}
