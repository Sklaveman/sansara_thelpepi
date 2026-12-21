# Is there a technical library effect in the leading PCs? Tested on the Donor0 spike-in cells only: one person's
# unstimulated cells, added to every library just before nuclei prep, so donor and stimulation time cannot differ
# between libraries (library = donor x timepoint of the host cells). Done for the RNA assay, its spliced and unspliced
# count layers (is an effect already in the counts SANSARA starts from?) and the saGEX assay, twice:
#   Donor0_TCM_rest - one cell type, the library term alone
#   Donor0_all      - all cell types; the mix can differ between libraries, so library is judged by what it adds to
#                     celltype: R^2(celltype + library) - R^2(celltype). Adjusted R^2 near 0 = no library effect.
# Use in RStudio: open the repo as a project (or setwd() to the repo root), edit the settings below, then Source the file.
# Also tested: each cell's unspliced fraction, unspliced / (spliced + unspliced) UMIs over all genes (row
# "unspliced_fraction"), because normalising each layer to its own total hides a difference in that balance.
# Last: does saGEX PC1 follow a cell's unspliced fraction (*_correlation.csv), and how large are the library differences
# in that fraction (*_fraction.csv, quartiles per library)?
# Output: a table (printed and written as CSV) and the same values for every PC (*_per_pc.csv).
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
})

# ---- settings
setwd("/home/adakhnovets/sansara_thelpepi")
rds_file <- "/projects/splicing/th_multiome_GSE282266/seurat/th_multiome.rds"  # output of R/make_seurat.R
out_file <- "results/batch_variance_donor0.csv"                               # relative to the working directory
n_pcs <- 20

seurat_obj <- readRDS(rds_file)
Idents(seurat_obj) <- "celltype"
seurat_obj <- subset(seurat_obj, !is.na(group)) # subset(): keep the listed cells (same cells for both assays)
seurat_obj@meta.data <- seurat_obj@meta.data %>% 
  unite(library, donor, timepoint, sep = "_", remove = FALSE)
seurat_obj <- seurat_obj[, seurat_obj$group == "Donor0"]
donor0_objs <- list(Donor0_TCM_rest = seurat_obj[, seurat_obj$celltype == "TCM_rest"], Donor0_all = seurat_obj)

# RNA, spliced, unspliced: NormalizeData() = log(1 + counts per 10,000 of that matrix); FindVariableFeatures() = 2,000 most
# variable genes; ScaleData() = per gene z-score; RunPCA() = PCA on the scaled variable genes.
# saGEX: already continuous, so scale and run PCA on all of its features.
reductions <- c(RNA = "pca_rna", spliced = "pca_spliced", unspliced = "pca_unspliced", saGEX = "pca_sagex")
run_pca <- function(obj) {
  for (layer in c("spliced", "unspliced")) obj[[layer]] <- CreateAssay5Object(counts = LayerData(obj, assay = "RNA", layer = layer))
  for (assay in c("RNA", "spliced", "unspliced")) {
    DefaultAssay(obj) <- assay
    obj <- NormalizeData(obj, verbose = FALSE)
    obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
    obj <- RunPCA(ScaleData(obj, verbose = FALSE), npcs = n_pcs, reduction.name = reductions[[assay]], verbose = FALSE)
  }
  sagex_features <- rownames(obj[["saGEX"]])
  obj <- ScaleData(obj, assay = "saGEX", features = sagex_features, verbose = FALSE)
  RunPCA(obj, assay = "saGEX", features = sagex_features, npcs = n_pcs, reduction.name = reductions[["saGEX"]], verbose = FALSE)
}

# Adjusted R^2 of lm(PC ~ variables) = share of that PC's variance they explain, minus what that many levels
# (16 libraries) would explain by chance.
r2_per_pc <- function(obj, values, formula) {   # values: cells x variables matrix (PCs, or the unspliced fraction)
  meta <- droplevels(data.frame(lapply(obj@meta.data[, c("library", "celltype")], factor)))  # droplevels(): forget labels absent from these cells
  if (any(sapply(meta[all.vars(formula)[-1]], nlevels) < 2)) return(rep(NA_real_, ncol(values))) # one level (TCM_rest has one cell type)
  unname(apply(values, 2,
               function(pc) summary(lm(formula, data = cbind(pc = pc, meta)))$adj.r.squared))
}

fraction_list <- correlation_list <- list()   # filled inside the loop below

# PCA is run separately for each of the two cell sets; one row per assay and PC (unspliced_fraction has one row, PC = 1)
per_pc_table <- do.call(rbind, lapply(names(donor0_objs), function(cells_used) {
  obj <- run_pca(donor0_objs[[cells_used]])
  values <- lapply(reductions, function(reduction) Embeddings(obj, reduction))      # Embeddings(): cells x PCs matrix
  variances <- lapply(reductions, function(reduction) Stdev(obj, reduction = reduction)^2)  # Stdev(): standard deviation of each PC
  spliced <- Matrix::colSums(LayerData(obj, assay = "RNA", layer = "spliced"))
  unspliced <- Matrix::colSums(LayerData(obj, assay = "RNA", layer = "unspliced"))
  values$unspliced_fraction <- cbind(unspliced / (spliced + unspliced))
  variances$unspliced_fraction <- 1                                                 # a single variable: its R^2 is the result
  # correlation of unspliced fraction with saGEX PC1. resid(lm()) removes group means: pooled = cell type means only,
  # within_library = cell type and library means, so only cells of the same library are compared.
  # shortcut: saGEX is derived from spliced/unspliced counts, so some correlation is expected by construction
  meta <- data.frame(library = obj$library, celltype = obj$celltype)
  base <- if (length(unique(meta$celltype)) > 1) "celltype" else "1"                  # TCM_rest has one cell type
  r_after <- function(terms) {
    res <- function(x) resid(lm(reformulate(terms, "x"), data = cbind(meta, x = x), na.action = na.exclude))
    round(cor(res(values$unspliced_fraction[, 1]), res(values$saGEX[, 1]), use = "complete.obs"), 3)
  }
  correlation_list[[cells_used]] <<- data.frame(cells_used = cells_used, n_cells = ncol(obj),   # <<- : store outside this function
                                                pooled = r_after(base), within_library = r_after(c(base, "library")))
  fraction_list[[cells_used]] <<- data.frame(library = obj$library, fraction = values$unspliced_fraction[, 1]) %>%
    group_by(library) %>%
    summarise(n_cells = n(), q25 = quantile(fraction, 0.25, na.rm = TRUE), median = median(fraction, na.rm = TRUE),
              q75 = quantile(fraction, 0.75, na.rm = TRUE), .groups = "drop") %>%
    mutate(cells_used = cells_used, .before = 1) %>%
    data.frame()
  do.call(rbind, lapply(names(values), function(assay) {
    pc_variance <- variances[[assay]]
    r <- function(f) r2_per_pc(obj, values[[assay]], f)
    data.frame(cells_used = cells_used, assay = assay, n_cells = ncol(obj), min_cells_per_library = min(table(obj$library)),
               PC = seq_along(pc_variance), variance_share = pc_variance / sum(pc_variance),
               celltype = r(pc ~ celltype), library = r(pc ~ library), celltype_and_library = r(pc ~ celltype + library))
  }))
}))
per_pc_table$library_beyond_celltype <- per_pc_table$celltype_and_library - per_pc_table$celltype

# summary: every R^2 column averaged over the PCs, weighted by each PC's share of the variance
r2_columns <- c("celltype", "library", "celltype_and_library", "library_beyond_celltype")
donor0_table <- per_pc_table %>%
  group_by(cells_used, assay, n_cells, min_cells_per_library) %>%
  summarise(across(all_of(r2_columns), ~ round(weighted.mean(.x, variance_share), 3)), .groups = "drop") %>%
  data.frame()
print(donor0_table)
write.csv(donor0_table, out_file, row.names = FALSE)

per_pc_table[, c("variance_share", r2_columns)] <- round(per_pc_table[, c("variance_share", r2_columns)], 4)
write.csv(per_pc_table, sub("\\.csv$", "_per_pc.csv", out_file), row.names = FALSE)

# sign of a PC is arbitrary: only the size of r matters
correlation_table <- do.call(rbind, c(correlation_list, make.row.names = FALSE))
print(correlation_table)
write.csv(correlation_table, sub("\\.csv$", "_correlation.csv", out_file), row.names = FALSE)

fraction_table <- do.call(rbind, c(fraction_list, make.row.names = FALSE))
fraction_table[, c("q25", "median", "q75")] <- round(fraction_table[, c("q25", "median", "q75")], 3)
print(fraction_table)
write.csv(fraction_table, sub("\\.csv$", "_fraction.csv", out_file), row.names = FALSE)
