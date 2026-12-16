# One Seurat v5 object from the pipeline outputs: the authors' 53,049 cells (th_metadata.csv).
#   RNA assay   layers counts (Cell Ranger filtered matrices), spliced + unspliced (merged velocyto loom)
#   saGEX assay data = SANSARA splice_aware_matrix.csv, only the cells SANSARA ran on (features "<gene>-unspliced" / "<gene>-spliced")
# Cells are named like th_metadata.csv ("<BC>-<N>"), the SRR-based names of the SANSARA inputs are mapped back with library_map.csv.
# Run from the repo root on the server:  Rscript R/make_seurat.R [--data-root DIR] [--out FILE] [--sansara DIR] [--meta DIR]
# Needs R packages Seurat (v5), Matrix, data.table and rhdf5 (Bioconductor, reads the loom).
t0 <- Sys.time()
for (p in c("Seurat", "Matrix", "data.table", "rhdf5"))
  if (!requireNamespace(p, quietly = TRUE)) stop("R package '", p, "' is not installed", call. = FALSE)
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(rhdf5) })

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
root <- dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))))
data_root <- opt("data-root", Sys.getenv("DATA_ROOT", "/projects/splicing/th_multiome_GSE282266"))  # same default as config/config.yaml
meta_dir <- opt("meta", file.path(root, "data/metadata"))
sansara <- opt("sansara", file.path(root, "results/sansara_all"))
loom_file <- opt("loom", file.path(data_root, "loom/merged.loom"))
out_file <- opt("out", file.path(data_root, "seurat/th_multiome.rds"))

# --- cells and metadata
th <- read.csv(file.path(meta_dir, "th_metadata.csv"), row.names = 1, check.names = FALSE)
# keep the authors' counts under their own names: Seurat computes nCount_RNA / nFeature_RNA from our matrix
names(th)[names(th) %in% c("nCount_RNA", "nFeature_RNA")] <- paste0("author_", names(th)[names(th) %in% c("nCount_RNA", "nFeature_RNA")])
lib <- read.csv(file.path(meta_dir, "library_map.csv"))
index_of <- setNames(lib$library_index, lib$Run)
# "<SRR>_<BC>-1" (SANSARA inputs, merged loom) -> "<BC>-<N>" (th_metadata)
to_th <- function(id) paste0(sub("-1$", "", sub("^[^_]+_", "", id)), "-", index_of[sub("_.*$", "", id)])
stopifnot(!anyNA(match(sub(".*-", "", rownames(th)), lib$library_index)))

# --- counts: filtered matrix of each library, th cells only
read_lib <- function(run) {
  d <- file.path(data_root, "cellranger", run, "outs/filtered_feature_bc_matrix")
  X <- readMM(gzfile(file.path(d, "matrix.mtx.gz")))
  bc <- readLines(gzfile(file.path(d, "barcodes.tsv.gz")))
  feat <- read.delim(gzfile(file.path(d, "features.tsv.gz")), header = FALSE, stringsAsFactors = FALSE)
  want <- th_cells[sub(".*-", "", th_cells) == as.character(index_of[[run]])]
  keep <- match(paste0(sub("-\\d+$", "", want), "-1"), bc)
  if (anyNA(keep)) warning(run, ": ", sum(is.na(keep)), " of ", length(want), " th_metadata cells are not in the filtered matrix", call. = FALSE)
  X <- X[, keep[!is.na(keep)], drop = FALSE]
  colnames(X) <- want[!is.na(keep)]
  list(X = as(X, "CsparseMatrix"), ids = feat[[1]], symbols = feat[[2]])
}
th_cells <- rownames(th)
libs <- lapply(lib$Run, read_lib)
ids <- libs[[1]]$ids
stopifnot(all(vapply(libs, function(l) identical(l$ids, ids), logical(1))))  # same features in every library
counts <- do.call(cbind, lapply(libs, `[[`, "X"))
rownames(counts) <- gsub("_", "-", make.unique(libs[[1]]$symbols, sep = "-"))  # "G3", "G3-1" as in gene_names.csv; Seurat rejects "_"
cells <- colnames(counts)
message(length(cells), " of ", length(th_cells), " th_metadata cells found, ", nrow(counts), " genes")

obj <- CreateSeuratObject(counts = counts, meta.data = th[cells, , drop = FALSE])

# --- SANSARA group (NA for cells SANSARA did not run on: TCM, Donor0)
sm <- read.csv(file.path(sansara, "metadata.csv"))
obj$group <- sm$group[match(colnames(obj), to_th(sm$barcode))]

# --- spliced / unspliced layers from the merged loom (dense on disk, so read in cell blocks and keep sparse)
loom_cells <- to_th(as.character(h5read(loom_file, "/col_attrs/CellID")))
row_of <- match(ids, as.character(h5read(loom_file, "/row_attrs/Accession")))
stopifnot(!anyNA(row_of), !anyNA(match(cells, loom_cells)))
read_layer <- function(layer, block = 2000) {
  starts <- seq(1, length(loom_cells), by = block)
  m <- do.call(cbind, lapply(starts, function(s) {
    j <- s:min(s + block - 1, length(loom_cells))
    x <- h5read(loom_file, paste0("/layers/", layer), index = list(j, NULL))  # rhdf5 returns cells x genes
    as(Matrix(t(x), sparse = TRUE), "CsparseMatrix")
  }))
  m <- m[row_of, match(cells, loom_cells)]
  dimnames(m) <- list(rownames(counts), cells)
  m
}
obj[["RNA"]]$spliced <- read_layer("spliced")
obj[["RNA"]]$unspliced <- read_layer("unspliced")

# --- saGEX assay (continuous velocity x expression, not counts: stored as "data")
sa <- data.table::fread(file.path(sansara, "splice_aware_matrix.csv"))
sa_cells <- to_th(sa[[1]])
m <- t(as.matrix(sa[, -1]))  # shortcut: dense in memory (~0.7 GB for 30,845 x 2,926), chunk it if this ever outgrows the node
colnames(m) <- sa_cells
rownames(m) <- sub("_(un)?spliced$", "-\\1spliced", rownames(m))  # Seurat does not allow "_" in feature names
stopifnot(all(sa_cells %in% cells))
obj[["saGEX"]] <- CreateAssay5Object(data = as(Matrix(m, sparse = TRUE), "CsparseMatrix"))

dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
saveRDS(obj, out_file)
print(obj)
message("saved ", out_file, "\n[time] make_seurat.R finished in ", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s")
