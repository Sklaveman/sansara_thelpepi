# How much of the variation in the leading PCs is explained by donor, timepoint, library (= "dataset") and cell type?
# Done for the RNA assay (log-normalised counts) and for the saGEX assay, on the cells SANSARA ran on (group is not NA).
# The Donor0 spike-in cells are left out of those tables and used only for the technical library test at the end.
# Use in RStudio: open the repo as a project (or setwd() to the repo root), edit the settings below, then Source the file.
# Output: a table (printed and written as CSV) with the share of PC variance each variable explains.
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
})

# ---- settings
setwd("/home/adakhnovets/sansara_thelpepi")
rds_file <- "/projects/splicing/th_multiome_GSE282266/seurat/th_multiome.rds"  # output of R/make_seurat.R
out_file <- "results/batch_variance.csv"                                      # relative to the working directory
n_pcs <- 20

seurat_obj <- readRDS(rds_file)
Idents(seurat_obj) <- "celltype"
seurat_obj <- subset(seurat_obj, !is.na(group)) # subset(): keep the listed cells (same cells for both assays)
seurat_obj@meta.data <- seurat_obj@meta.data %>% 
  unite(library, donor, timepoint, sep = "_", remove = FALSE)
# seurat_obj$library <- sub(".*-", "", colnames(seurat_obj))  # barcode suffix N = one donor x timepoint = one library

# set the Donor0 TCM_rest cells aside for the technical test, then drop all Donor0 cells from the main analysis
donor0_obj <- subset(seurat_obj, cells = colnames(seurat_obj)[seurat_obj$group == "Donor0" & seurat_obj$celltype == "TCM_rest"])
seurat_obj <- subset(seurat_obj, cells = colnames(seurat_obj)[seurat_obj$group != "Donor0"])

# RNA: NormalizeData() = log(1 + counts per 10,000); FindVariableFeatures() = 2,000 most variable genes;
# ScaleData() = per gene z-score; RunPCA() = PCA on the scaled variable genes.
# saGEX: already continuous, so scale and run PCA on all of its features.
reductions <- c(RNA = "pca_rna", saGEX = "pca_sagex")
run_pca <- function(obj) {
  DefaultAssay(obj) <- "RNA"
  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
  obj <- RunPCA(ScaleData(obj, verbose = FALSE), npcs = n_pcs, reduction.name = "pca_rna", verbose = FALSE)
  sagex_features <- rownames(obj[["saGEX"]])
  obj <- ScaleData(obj, assay = "saGEX", features = sagex_features, verbose = FALSE)
  RunPCA(obj, assay = "saGEX", features = sagex_features, npcs = n_pcs, reduction.name = "pca_sagex", verbose = FALSE)
}
seurat_obj <- run_pca(seurat_obj)

# R^2 of lm(PC ~ variable) = fraction of that PC's variance the variable explains (marginal, one variable at a time).
# Weighted by each PC's own variance (Stdev()^2), so the result is the share of the variance of the top PCs.
r2_per_pc <- function(reduction, formula, obj = seurat_obj, adjusted = FALSE) {
  pcs <- Embeddings(obj, reduction)                      # Embeddings(): cells x PCs matrix
  meta <- droplevels(data.frame(lapply(obj@meta.data[, c("donor", "timepoint", "library", "celltype")], factor)))  # droplevels(): forget labels absent from these cells
  if (any(sapply(meta[all.vars(formula)[-1]], nlevels) < 2)) return(rep(NA_real_, ncol(pcs)))  # a variable with a single level explains nothing
  # adjusted R^2 subtracts what a variable with many levels (16 libraries) would explain by chance in few cells
  apply(pcs, 2, function(pc) { s <- summary(lm(formula, data = cbind(pc = pc, meta))); if (adjusted) s$adj.r.squared else s$r.squared })
}
explained <- function(reduction, formula, obj = seurat_obj, adjusted = FALSE) {
  pc_variance <- Stdev(obj, reduction = reduction)^2     # Stdev(): standard deviation of each PC
  sum(r2_per_pc(reduction, formula, obj, adjusted) * pc_variance) / sum(pc_variance)
}
# the same adjusted R^2 without the averaging: one row per PC, with the PC's share of the variance of the top PCs
per_pc <- function(obj, cells_used) {
  do.call(rbind, lapply(names(reductions), function(assay) {
    reduction <- reductions[[assay]]
    pc_variance <- Stdev(obj, reduction = reduction)^2
    r <- function(f) unname(r2_per_pc(reduction, f, obj = obj, adjusted = TRUE))
    data.frame(cells_used = cells_used, assay = assay, PC = seq_along(pc_variance), variance_share = pc_variance / sum(pc_variance),
               donor = r(pc ~ donor), timepoint = r(pc ~ timepoint), library = r(pc ~ library), celltype = r(pc ~ celltype),
               library_beyond_donor_and_timepoint = r(pc ~ donor * timepoint) - r(pc ~ donor + timepoint))
  }))
}
per_pc_list <- list(all = per_pc(seurat_obj, "all"))
variance_table <- sapply(reductions, function(reduction) c(
  donor = explained(reduction, pc ~ donor),
  timepoint = explained(reduction, pc ~ timepoint),
  library = explained(reduction, pc ~ library),
  celltype = explained(reduction, pc ~ celltype),
  # library is donor x timepoint, so what the interaction adds over donor + timepoint is the library-specific (technical) part
  library_beyond_donor_and_timepoint = explained(reduction, pc ~ donor * timepoint) - explained(reduction, pc ~ donor + timepoint)))
variance_table <- round(variance_table, 3)
print(variance_table)

# Save output table
write.csv(variance_table, out_file)

# ---- Within each cell type: the cell-type axis is gone, so what is left of donor / timepoint / library is not composition.
# PCA is re-run on each cell type separately (HVGs, scaling and PCs all from that cell type's cells), adjusted R^2 is used.
min_cells <- 300  # skip cell types with fewer cells: 16 libraries cannot be told apart in a handful of cells
within_celltype <- do.call(rbind, lapply(sort(unique(seurat_obj$celltype)), function(ct) {
  cells <- colnames(seurat_obj)[seurat_obj$celltype == ct]
  if (length(cells) < min_cells) return(NULL)
  sub_obj <- run_pca(subset(seurat_obj, cells = cells))
  per_pc_list[[ct]] <<- per_pc(sub_obj, ct)  # <<- : store in the list defined outside this function
  do.call(rbind, lapply(names(reductions), function(assay) {
    e <- function(f) explained(reductions[[assay]], f, obj = sub_obj, adjusted = TRUE)
    data.frame(celltype = ct, assay = assay, n_cells = length(cells), donor = e(pc ~ donor), timepoint = e(pc ~ timepoint), library = e(pc ~ library),
               library_beyond_donor_and_timepoint = e(pc ~ donor * timepoint) - e(pc ~ donor + timepoint))
  }))
}))
within_celltype[, 4:7] <- round(within_celltype[, 4:7], 3)
rownames(within_celltype) <- NULL
print(within_celltype)
write.csv(within_celltype, sub("\\.csv$", "_within_celltype.csv", out_file), row.names = FALSE)

# ---- Technical library effect: Donor0 TCM_rest cells are one person's resting cells, spiked into every library just before
# nuclei prep, so donor and stimulation time cannot differ between libraries. Adjusted R^2 near 0 = no technical library effect.
donor0_obj <- run_pca(donor0_obj)
cells_per_library <- table(donor0_obj$library)
donor0_table <- data.frame(assay = names(reductions), n_cells = ncol(donor0_obj), n_libraries = length(cells_per_library),
                           min_cells_per_library = min(cells_per_library),
                           library = round(sapply(reductions, explained, formula = pc ~ library, obj = donor0_obj, adjusted = TRUE), 3))
rownames(donor0_table) <- NULL
print(donor0_table)
write.csv(donor0_table, sub("\\.csv$", "_donor0.csv", out_file), row.names = FALSE)

# ---- Per-PC values of all analyses above (not printed: 40 rows per analysis)
donor0_per_pc <- per_pc(donor0_obj, "Donor0_TCM_rest")
donor0_per_pc[c("donor", "timepoint", "library_beyond_donor_and_timepoint")] <- NA  # Donor0 cells have no donor / timepoint of their own
per_pc_table <- do.call(rbind, c(per_pc_list, list(donor0_per_pc)))
per_pc_table[, 4:9] <- round(per_pc_table[, 4:9], 4)
write.csv(per_pc_table, sub("\\.csv$", "_per_pc.csv", out_file), row.names = FALSE)
