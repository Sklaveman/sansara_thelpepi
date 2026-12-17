# How much of the variation in the leading PCs is explained by donor, timepoint, library (= "dataset") and cell type?
# Done for the RNA assay (log-normalised counts) and for the saGEX assay, on the cells SANSARA ran on (group is not NA).
# Run on the server:  Rscript R/batch_variance.R [--rds FILE] [--out FILE] [--data-root DIR]
# Output: a table (printed and written as CSV) with the share of PC variance each variable explains.
suppressPackageStartupMessages(library(Seurat))

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
data_root <- opt("data-root", Sys.getenv("DATA_ROOT", "/projects/splicing/th_multiome_GSE282266"))
rds <- opt("rds", file.path(data_root, "seurat/th_multiome.rds"))
out <- opt("out", "results/batch_variance.csv")
n_pcs <- 20

o <- readRDS(rds)
o <- subset(o, cells = colnames(o)[!is.na(o$group)])  # subset(): keep the listed cells (same cells for both assays)
o$library <- sub(".*-", "", colnames(o))               # barcode suffix N = one donor x timepoint = one library
meta <- o@meta.data[, c("donor", "timepoint", "library", "celltype")]
meta[] <- lapply(meta, factor)                         # factor(): treat the labels as categories, not numbers

# RNA: NormalizeData() = log(1 + counts per 10,000); FindVariableFeatures() = 2,000 most variable genes;
# ScaleData() = per gene z-score; RunPCA() = PCA on the scaled variable genes.
DefaultAssay(o) <- "RNA"
o <- NormalizeData(o, verbose = FALSE)
o <- FindVariableFeatures(o, nfeatures = 2000, verbose = FALSE)
o <- RunPCA(ScaleData(o, verbose = FALSE), npcs = n_pcs, reduction.name = "pca_rna", verbose = FALSE)
# saGEX: already continuous, so scale and run PCA on all of its features
sa <- rownames(o[["saGEX"]])
o <- ScaleData(o, assay = "saGEX", features = sa, verbose = FALSE)
o <- RunPCA(o, assay = "saGEX", features = sa, npcs = n_pcs, reduction.name = "pca_sagex", verbose = FALSE)

# R^2 of lm(PC ~ variable) = fraction of that PC's variance the variable explains (marginal, one variable at a time).
# Weighted by each PC's own variance (Stdev()^2), so the result is the share of the variance of the top PCs.
explained <- function(reduction, formula) {
  pcs <- Embeddings(o, reduction)                      # Embeddings(): cells x PCs matrix
  w <- Stdev(o, reduction = reduction)^2               # Stdev(): standard deviation of each PC
  r2 <- apply(pcs, 2, function(pc) summary(lm(formula, data = cbind(pc = pc, meta)))$r.squared)
  sum(r2 * w) / sum(w)
}
tab <- sapply(c(RNA = "pca_rna", saGEX = "pca_sagex"), function(red) c(
  donor = explained(red, pc ~ donor),
  timepoint = explained(red, pc ~ timepoint),
  library = explained(red, pc ~ library),
  celltype = explained(red, pc ~ celltype),
  # library is donor x timepoint, so what the interaction adds over donor + timepoint is the library-specific (technical) part
  library_beyond_donor_and_timepoint = explained(red, pc ~ donor * timepoint) - explained(red, pc ~ donor + timepoint)))
tab <- round(tab, 3)
print(tab)
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
write.csv(tab, out)
