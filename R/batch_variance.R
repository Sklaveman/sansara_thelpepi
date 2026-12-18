# How much of the variation in the leading PCs is explained by donor, timepoint, library (= "dataset") and cell type?
# Done for the RNA assay (log-normalised counts) and for the saGEX assay, on the cells SANSARA ran on (group is not NA).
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
meta <- seurat_obj@meta.data[, c("donor", "timepoint", "library", "celltype")]
meta[] <- lapply(meta, factor)                              # factor(): treat the labels as categories, not numbers

# RNA: NormalizeData() = log(1 + counts per 10,000); FindVariableFeatures() = 2,000 most variable genes;
# ScaleData() = per gene z-score; RunPCA() = PCA on the scaled variable genes.
DefaultAssay(seurat_obj) <- "RNA"
seurat_obj <- NormalizeData(seurat_obj, verbose = FALSE)
seurat_obj <- FindVariableFeatures(seurat_obj, nfeatures = 2000, verbose = FALSE)
seurat_obj <- RunPCA(ScaleData(seurat_obj, verbose = FALSE), npcs = n_pcs, reduction.name = "pca_rna", verbose = FALSE)
# saGEX: already continuous, so scale and run PCA on all of its features
sagex_features <- rownames(seurat_obj[["saGEX"]])
seurat_obj <- ScaleData(seurat_obj, assay = "saGEX", features = sagex_features, verbose = FALSE)
seurat_obj <- RunPCA(seurat_obj, assay = "saGEX", features = sagex_features, npcs = n_pcs, reduction.name = "pca_sagex", verbose = FALSE)

# R^2 of lm(PC ~ variable) = fraction of that PC's variance the variable explains (marginal, one variable at a time).
# Weighted by each PC's own variance (Stdev()^2), so the result is the share of the variance of the top PCs.
explained <- function(reduction, formula) {
  pcs <- Embeddings(seurat_obj, reduction)                      # Embeddings(): cells x PCs matrix
  pc_variance <- Stdev(seurat_obj, reduction = reduction)^2     # Stdev(): standard deviation of each PC
  r2 <- apply(pcs, 2, function(pc) summary(lm(formula, data = cbind(pc = pc, meta)))$r.squared)
  sum(r2 * pc_variance) / sum(pc_variance)
}
variance_table <- sapply(c(RNA = "pca_rna", saGEX = "pca_sagex"), function(reduction) c(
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
