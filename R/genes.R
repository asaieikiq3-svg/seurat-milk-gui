# Gene list parsing, matching and saved gene sets.

#' Split pasted text (commas, spaces, tabs, new lines, semicolons) into genes.
parse_gene_input <- function(text) {
  if (is.null(text) || !nzchar(trimws(text))) return(character(0))
  g <- unlist(strsplit(text, "[,;\\s]+", perl = TRUE))
  g <- trimws(g)
  g <- g[nzchar(g)]
  unique(g)
}

#' Match user-supplied genes against the genes in the data.
#'
#' Exact matches win; otherwise a case-insensitive match is used, so "Cd3e"
#' finds "CD3E" and vice versa.
#' @return list(found = matched gene names in data order of the query,
#'   missing = query genes not found)
match_genes <- function(query, available) {
  if (length(query) == 0) return(list(found = character(0), missing = character(0)))
  exact <- query[query %in% available]
  rest <- setdiff(query, exact)
  hit <- available[match(toupper(rest), toupper(available))]
  found <- query
  found[!(query %in% available)] <- hit
  missing <- query[is.na(found)]
  list(found = unique(found[!is.na(found)]), missing = missing)
}

default_gene_sets <- function() {
  list(
    "T細胞" = c("CD3D", "CD3E", "CD4", "CD8A", "IL7R"),
    "NK細胞" = c("NKG7", "GNLY", "KLRD1", "NCAM1"),
    "B細胞" = c("MS4A1", "CD79A", "CD19"),
    "単球" = c("CD14", "LYZ", "FCGR3A", "MS4A7"),
    "樹状細胞" = c("FCER1A", "CST3", "CLEC10A"),
    "血小板" = c("PPBP", "PF4"),
    "増殖" = c("MKI67", "TOP2A"),
    "QC" = c("MALAT1", "MT-CO1", "RPS27A")
  )
}

gene_set_path <- function() {
  dir <- tools::R_user_dir("seuratMilkGUI", which = "config")
  file.path(dir, "gene_sets.json")
}

#' Load saved gene sets (falls back to built-in defaults).
load_gene_sets <- function(path = gene_set_path()) {
  if (file.exists(path)) {
    sets <- tryCatch(jsonlite::read_json(path, simplifyVector = TRUE), error = function(e) NULL)
    if (is.list(sets) && length(sets) > 0) return(lapply(sets, as.character))
  }
  default_gene_sets()
}

#' Save gene sets as JSON in the user's config directory.
save_gene_sets <- function(sets, path = gene_set_path()) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  jsonlite::write_json(sets, path, auto_unbox = FALSE, pretty = TRUE)
  invisible(path)
}
