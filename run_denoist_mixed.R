#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  required_packages <- c(
    "data.table",
    "hdf5r",
    "Matrix",
    "methods"
  )
})

missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop(
    "Missing required R package(s): ",
    paste(missing_packages, collapse = ", "),
    "\nInstall CRAN packages with install.packages() and Bioconductor packages with BiocManager::install().",
    call. = FALSE
  )
}

if (requireNamespace("devtools", quietly = TRUE)) {
  suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))
} else if (requireNamespace("pkgload", quietly = TRUE)) {
  suppressPackageStartupMessages(pkgload::load_all(".", quiet = TRUE))
} else if (!requireNamespace("DenoIST", quietly = TRUE)) {
  stop(
    "DenoIST is not installed and neither devtools nor pkgload is available to load this source tree.",
    call. = FALSE
  )
} else {
  suppressPackageStartupMessages(library(DenoIST))
}

env_or_default <- function(name, default) {
  value <- Sys.getenv(name, unset = NA_character_)
  if (is.na(value) || value == "") {
    default
  } else {
    value
  }
}

env_int_or_default <- function(name, default) {
  value <- env_or_default(name, as.character(default))
  parsed <- suppressWarnings(as.integer(value))
  if (is.na(parsed)) {
    stop("Environment variable ", name, " must be an integer, got: ", value, call. = FALSE)
  }
  parsed
}

env_num_or_default <- function(name, default) {
  value <- env_or_default(name, as.character(default))
  parsed <- suppressWarnings(as.numeric(value))
  if (is.na(parsed)) {
    stop("Environment variable ", name, " must be numeric, got: ", value, call. = FALSE)
  }
  parsed
}

env_logical_or_default <- function(name, default) {
  value <- tolower(env_or_default(name, as.character(default)))
  if (value %in% c("true", "t", "1", "yes", "y")) {
    TRUE
  } else if (value %in% c("false", "f", "0", "no", "n")) {
    FALSE
  } else {
    stop("Environment variable ", name, " must be TRUE or FALSE, got: ", value, call. = FALSE)
  }
}

read_h5ad_string_dataset <- function(h5, path) {
  value <- h5[[path]]$read()
  as.character(value)
}

read_h5ad_csr_as_gene_by_cell <- function(h5, group_path) {
  group <- h5[[group_path]]
  shape <- as.integer(group$attr_open("shape")$read())
  n_cells <- shape[[1]]
  n_genes <- shape[[2]]

  data <- group[["data"]]$read()
  indices <- group[["indices"]]$read() + 1L
  indptr <- group[["indptr"]]$read() + 1L

  if (length(indptr) != n_cells + 1L) {
    stop(
      "Unexpected CSR indptr length in ", group_path, ": ",
      length(indptr), " for ", n_cells, " cells.",
      call. = FALSE
    )
  }

  row_counts <- diff(indptr)
  cell_indices <- rep.int(seq_len(n_cells), row_counts)

  mat_cell_by_gene <- Matrix::sparseMatrix(
    i = cell_indices,
    j = indices,
    x = data,
    dims = c(n_cells, n_genes)
  )

  Matrix::t(mat_cell_by_gene)
}

read_h5ad_mapped <- function(path) {
  h5 <- hdf5r::H5File$new(path, mode = "r")
  on.exit(h5$close_all(), add = TRUE)

  mat <- read_h5ad_csr_as_gene_by_cell(h5, "/X")
  gene_names <- read_h5ad_string_dataset(h5, "/var/_index")
  cell_names <- read_h5ad_string_dataset(h5, "/obs/mixed_cell_label")

  if (length(gene_names) != nrow(mat)) {
    stop(
      "Gene name count does not match matrix rows: ",
      length(gene_names), " names vs ", nrow(mat), " rows.",
      call. = FALSE
    )
  }
  if (length(cell_names) != ncol(mat)) {
    stop(
      "Cell name count does not match matrix columns: ",
      length(cell_names), " names vs ", ncol(mat), " columns.",
      call. = FALSE
    )
  }

  rownames(mat) <- gene_names
  colnames(mat) <- cell_names

  coords <- data.frame(
    x = as.numeric(h5[["/obs/centroid_x"]]$read()),
    y = as.numeric(h5[["/obs/centroid_y"]]$read())
  )

  if (nrow(coords) != ncol(mat)) {
    stop(
      "Coordinate row count does not match matrix cell count: ",
      nrow(coords), " coords vs ", ncol(mat), " matrix columns.",
      call. = FALSE
    )
  }

  rownames(coords) <- cell_names
  list(mat = mat, coords = coords)
}

h5ad_path <- env_or_default("DENOIST_H5AD", "data/mixed/mixed_maped.h5ad")
gem_path <- env_or_default("DENOIST_GEM", "data/mixed/mixed_maped.gem")
out_dir <- env_or_default("DENOIST_OUT_DIR", "data/mixed/denoist_results")

distance <- env_num_or_default("DENOIST_DISTANCE", 50)
nbins <- env_int_or_default("DENOIST_NBINS", 200)
cl <- env_int_or_default("DENOIST_CORES", 4)
posterior_cutoff <- env_num_or_default("DENOIST_POSTERIOR_CUTOFF", 0.6)
n_inits <- env_int_or_default("DENOIST_N_INITS", 10)
expand_midcount <- env_logical_or_default("DENOIST_EXPAND_MIDCOUNT", FALSE)

if (!file.exists(h5ad_path)) {
  stop("H5AD file does not exist: ", h5ad_path, call. = FALSE)
}
if (!file.exists(gem_path)) {
  stop("GEM file does not exist: ", gem_path, call. = FALSE)
}
if (cl < 1) {
  stop("DENOIST_CORES must be >= 1.", call. = FALSE)
}

message("DenoIST mixed run")
message("  h5ad: ", h5ad_path)
message("  gem: ", gem_path)
message("  out_dir: ", out_dir)
message("  distance: ", distance)
message("  nbins: ", nbins)
message("  cores: ", cl)
message("  posterior_cutoff: ", posterior_cutoff)
message("  n_inits: ", n_inits)
message("  expand_midcount: ", expand_midcount)

message("Reading H5AD directly from HDF5...")
h5ad <- read_h5ad_mapped(h5ad_path)
mat <- h5ad$mat
coords <- h5ad$coords
message("Matrix dim for DenoIST: ", paste(dim(mat), collapse = " x "))
message("Coordinate dim for DenoIST: ", paste(dim(coords), collapse = " x "))

message("Reading mapped GEM...")
tx <- data.table::fread(
  gem_path,
  skip = "geneID",
  select = c("geneID", "x", "y", "MIDCount"),
  showProgress = TRUE
)

message("GEM rows: ", nrow(tx))
message("GEM MIDCount sum: ", sum(tx$MIDCount))

if (expand_midcount) {
  message("Expanding GEM rows by MIDCount. This can require substantial memory.")
  tx <- tx[rep(seq_len(nrow(tx)), tx$MIDCount), .(geneID, x, y)]
} else {
  message("Using one GEM row as one transcript. MIDCount is reported but not expanded.")
  tx <- tx[, .(geneID, x, y)]
}

message("Running denoist()...")
result <- denoist(
  mat = mat,
  tx = tx,
  coords = coords,
  tx_x = "x",
  tx_y = "y",
  feature_label = "geneID",
  distance = distance,
  nbins = nbins,
  posterior_cutoff = posterior_cutoff,
  n_inits = n_inits,
  cl = cl,
  out_dir = out_dir,
  neighbour_mode = "fast",
  verbose = TRUE
)

adjusted_counts_path <- file.path(out_dir, "mixed_maped_adjusted_counts.rds")
saveRDS(result$adjusted_counts, adjusted_counts_path)

message("Done.")
message("Full result: ", file.path(out_dir, "denoist_results.rds"))
message("Adjusted counts: ", adjusted_counts_path)
