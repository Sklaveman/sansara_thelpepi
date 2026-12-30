suppressPackageStartupMessages({
  library(SeuratObject)
  library(Seurat)        
  library(Signac)       
  library(harmony)       
  library(ggplot2)
  library(ggrepel)
  library(ggpubr)
  library(scCustomize)
  library(tidyr)
  library(stringr)
  library(glue)
  library(purrr)
  library(readr)
  library(dplyr)
  library(jsonlite)
  library(patchwork)
  library(scran)    
  library(EnsDb.Hsapiens.v86)
})

set.seed(42)

# Set working directory
setwd("/home/adakhnovets/sansara_thelpepi")

# Load full data
seurat_obj <- read_rds("/projects/splicing/th_multiome_GSE282266/seurat/th_multiome.rds")
Idents(seurat_obj) <- seurat_obj$celltype
seurat_obj$author_nCount_RNA <- NULL
seurat_obj$author_nFeature_RNA <- NULL

# Filter cells based on metadata from Barski et al.
seurat_obj <- subset(seurat_obj, subset = !is.na(group))
seurat_obj <- subset(seurat_obj, cells = colnames(seurat_obj)[seurat_obj$group != "Donor0"])
seurat_obj@meta.data <- seurat_obj@meta.data %>% 
  unite(library, donor, timepoint, sep = "_", remove = FALSE)

# Check UMI counts distribution 
VlnPlot_scCustom(
  seurat_obj,
  features = c("nCount_RNA", "nFeature_RNA", "mitoRatio"),
  group.by = "celltype",
  plot_median = T,
  median_size = 10,
  pt.size = 0
)

# Get gene annotations
annotations = GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
gene_meta <- mcols(annotations) %>% 
  as.data.frame() %>% 
  dplyr::distinct(gene_name, .keep_all = TRUE)

# ============================================================
# SECTION 1: RNA PREPROCESSING
# ============================================================

reductions <- c(RNA = "pca_rna", saGEX = "pca_sagex")
run_prepocessing <- function(obj, n_pcs=20) {
  DefaultAssay(obj) <- "RNA"
  obj <- NormalizeData(obj, verbose = FALSE)
  sce <- as.SingleCellExperiment(obj)
  dec <- scran::modelGeneVar(sce)
  hvgs_scran <- scran::getTopHVGs(dec, n = 3000)
  VariableFeatures(obj) <- hvgs_scran
  obj <- RunPCA(ScaleData(obj, verbose = FALSE), npcs = n_pcs, reduction.name = "pca_rna", verbose = FALSE)
  sagex_features <- rownames(obj[["saGEX"]])
  obj <- ScaleData(obj, assay = "saGEX", features = sagex_features, verbose = FALSE)
  RunPCA(obj, assay = "saGEX", features = sagex_features, npcs = n_pcs, reduction.name = "pca_sagex", verbose = FALSE)
}
seurat_obj <- run_prepocessing(seurat_obj)

# ------------------- Check UMAPs for RNA ---------------------------------

# Run UMAP on unintegrated RNA PCs
seurat_obj <- RunUMAP(
  seurat_obj, 
  assay='RNA', 
  reduction='pca_rna',
  dims=1:20,
  reduction.name='umap_rna_raw')

# Plot unintegrated UMAP
color_palette <- c(
  '#17becf', '#A65628', '#984ea3',
  '#E31A1C', '#1B9E77', '#f7b6d2', 
  '#8DD3C7', '#BC80A0', '#FF7F00', 
  '#33A02C', '#666666', '#7570B3', 
  '#1F78B4', '#A6D854', '#FFFF33', 
  '#FFFF99', '#FDB462', '#d6616b', 
  '#F0027F', '#a0a0a0', '#9edae5', 
  '#b8a35a', '#5b9928', '#7d6231', 
  '#c3e089', '#E6AB02', '#BEAED4'
)

p1 <- DimPlot(
  seurat_obj, 
  label = TRUE, 
  repel = TRUE, 
  reduction = "umap_rna_raw", 
  group.by="library",
  cols = color_palette,
  pt.size=0.7) + ggtitle('scRNA raw data')

p2 <- DimPlot(
  seurat_obj, 
  label = TRUE, 
  repel = TRUE, 
  reduction = "umap_rna_raw", 
  group.by="celltype",
  cols = color_palette,
  pt.size=0.7) + ggtitle('scRNA raw data')

p1 | p2

# RNA Harmony Correction
seurat_obj <- RunHarmony(
  seurat_obj,
  group.by.vars = "library",
  reduction = "pca_rna",
  reduction.save = "harmony_rna",
  dims.use = 1:20,
  max_iter = 20,
  verbose = TRUE,
  assay.use = "RNA"
)

# Run UMAP on Harmonized RNA PCs
seurat_obj <- RunUMAP(
  seurat_obj, 
  assay='RNA', 
  reduction='harmony_rna',
  dims=1:20,
  reduction.name='umap_rna'
)

# Plot Harmonized UMAP
p3 <- DimPlot(
  seurat_obj, 
  label = TRUE, 
  repel = TRUE, 
  reduction = "umap_rna", 
  group.by="library",
  cols = color_palette,
  pt.size=0.7) + NoLegend() + ggtitle('Harmonized scRNA data')

p4 <- DimPlot(
  seurat_obj, 
  label = TRUE, 
  repel = TRUE, 
  reduction = "umap_rna", 
  group.by="celltype",
  cols = color_palette,
  pt.size=0.7) + NoLegend() + ggtitle('Harmonized scRNA data')

umap.plots <- patchwork::wrap_plots( list(p1,p2,p3,p4), ncol = 2 )
umap.plots 
ggsave("fig/umap_rna_plots.png", plot = umap.plots, width = 15, height = 10, dpi = 200)

# ----------------- Check UMAPs for saGEX matrix -------------------------------

# Run UMAP on unintegrated saGEX PCs
seurat_obj <- RunUMAP(
  seurat_obj, 
  assay='RNA', 
  reduction='pca_sagex',
  dims=1:20,
  reduction.name='umap_sagex_raw')

# Plot unintegrated UMAP
p1 <- DimPlot(
  seurat_obj, 
  label = TRUE, 
  repel = TRUE, 
  reduction = "umap_sagex_raw", 
  group.by="library",
  cols = color_palette,
  pt.size=0.7) + ggtitle('saGEX raw data')

p2 <- DimPlot(
  seurat_obj, 
  label = TRUE, 
  repel = TRUE, 
  reduction = "umap_sagex_raw", 
  group.by="celltype",
  cols = color_palette,
  pt.size=0.7) + ggtitle('saGEX raw data')

# RNA Harmony Correction
seurat_obj <- RunHarmony(
  seurat_obj,
  group.by.vars = "library",
  reduction = "pca_sagex",
  reduction.save = "harmony_sagex",
  dims.use = 1:20,
  max_iter = 20,
  verbose = TRUE,
  assay.use = "RNA"
)

# Run UMAP on Harmonized RNA PCs
seurat_obj <- RunUMAP(
  seurat_obj, 
  assay='RNA', 
  reduction='harmony_sagex',
  dims=1:20,
  reduction.name='umap_sagex'
)

# Plot Harmonized UMAP
p3 <- DimPlot(
  seurat_obj, 
  label = TRUE, 
  repel = TRUE, 
  reduction = "umap_sagex", 
  group.by="library",
  cols = color_palette,
  pt.size=0.7) + NoLegend() + ggtitle('Harmonized saGEX data')

p4 <- DimPlot(
  seurat_obj, 
  label = TRUE, 
  repel = TRUE, 
  reduction = "umap_sagex", 
  group.by="celltype",
  cols = color_palette,
  pt.size=0.7) + NoLegend() + ggtitle('Harmonized saGEX data')

umap.plots <- patchwork::wrap_plots( list(p1,p2,p3,p4), ncol = 2 )
umap.plots 
ggsave("fig/umap_sagex_plots.png", plot = umap.plots, width = 15, height = 10, dpi = 200)

# Save preprocessed seurat object
saveRDS(seurat_obj, file = "/projects/splicing/th_multiome_GSE282266/seurat/th_multiome_prep.rds")

# ============================================================
# SECTION 2: EXPLORATORY DATA ANALYSIS
# ============================================================

# ------- Explore mean vs. variance relationship across splicing groups --------

md <- seurat_obj@meta.data[seurat_obj$group %in% c("naive", "effector"), ]
m <- LayerData(seurat_obj, assay = "saGEX", layer = "data")[, rownames(md)]

# mean saGEX per library x group x state
md$lib <- paste(md$donor, md$timepoint, sep = "|")
md$state <- ifelse(grepl("rest", md$celltype), "rest", "act")
pb <- sapply(split(rownames(md), paste(md$lib, md$group, md$state, sep = "|")),
             function(cells) Matrix::rowMeans(m[, cells, drop = FALSE]))

libs <- unique(md$lib)
get <- function(group, state) pb[, paste(libs, group, state, sep = "|")]
contrasts <- list(rest_naive_vs_eff = list(get("naive", "rest"), get("effector", "rest")),
                  act_naive_vs_eff  = list(get("naive", "act"),  get("effector", "act")),
                  naive_rest_vs_act = list(get("naive", "rest"), get("naive", "act")))

# variance = across the 4 per-donor differences (what limma sees); mean = expression level
donor <- sub("\\|.*", "", libs)
df <- do.call(rbind, lapply(names(contrasts), function(name) {
  a <- contrasts[[name]][[1]]
  b <- contrasts[[name]][[2]]
  per_donor <- sapply(split(seq_along(libs), donor), function(i) rowMeans((a - b)[, i]))
  data.frame(contrast = name, type = sub(".*-", "", rownames(pb)),
             mean = rowMeans(cbind(a, b)), variance = apply(per_donor, 1, var))
}))

variance.plot <- ggplot(subset(df, mean > 0 & variance > 0), aes(mean, variance, colour = type)) +
  geom_point(size = 0.5, alpha = 0.3) +
  geom_smooth(se = FALSE) +
  scale_x_log10() +
  scale_y_log10() +
  facet_wrap(~contrast) +
  theme_bw()

ggsave("fig/variance_plot.png", plot = variance.plot, width = 13, height = 5, dpi = 200)

# Correlation check for the 4 donors' expression level against their difference
per_donor_mean <- function(x) sapply(split(seq_along(libs), donor), function(i) rowMeans(x[, i]))

res <- do.call(rbind, lapply(names(contrasts), function(name) {
  a <- per_donor_mean(contrasts[[name]][[1]])            # features x 4 donors
  b <- per_donor_mean(contrasts[[name]][[2]])
  keep <- rowSums(a > 0 & b > 0) == 4                    # both groups expressed in all 4 donors
  level <- ((a + b) / 2)[keep, ]
  d <- log2(a / b)[keep, ]
  d <- d * sign(rowMeans(d))                             # positive = the feature's usual direction
  data.frame(contrast = name, feature = rownames(d),
             r = sapply(seq_len(nrow(d)), function(i) cor(level[i, ], d[i, ], method = "spearman")))
}))

res %>% group_by(contrast) %>%
  summarise(n_features = n(), median_r = median(r, na.rm = TRUE),
            share_positive = mean(r > 0, na.rm = TRUE), share_negative = mean(r < 0, na.rm = TRUE))

cor.hist.plots <- ggplot(res, aes(r)) +
  geom_histogram(binwidth = 0.2, fill="steelblue") +
  facet_wrap(~contrast) +
  theme_bw()

ggsave("fig/cor_hist_log_plot.png", plot = cor.hist.plots, width = 13, height = 5, dpi = 200)


# ============================================================
# SECTION 3: SPARSITY OF saGEX
# ============================================================

# Same cells and genes for RNA counts and saGEX. saGEX is plotted as its own features (<gene>-unspliced, <gene>-spliced): one of each pair
# is 0 by construction, so at gene level (either feature non-zero) saGEX has the same zeros as RNA and shows nothing new.
sg <- LayerData(seurat_obj, assay = "saGEX", layer = "data")
genes <- unique(sub("-(un)?spliced$", "", rownames(sg)))
genes <- genes[paste0(genes, "-unspliced") %in% rownames(sg) & paste0(genes, "-spliced") %in% rownames(sg) &
                 genes %in% rownames(seurat_obj[["RNA"]])]
cells <- colnames(seurat_obj)
features <- c(paste0(genes, "-unspliced"), paste0(genes, "-spliced"))
nz_rna <- LayerData(seurat_obj, assay = "RNA", layer = "counts")[genes, cells] != 0
nz_sagex <- sg[features, cells] != 0

zero <- rbind(data.frame(data = "RNA gene", zero_fraction = 1 - Matrix::rowMeans(nz_rna)),
              data.frame(data = sub(".*-", "saGEX ", features), zero_fraction = 1 - Matrix::rowMeans(nz_sagex)))
overall <- c("RNA" = mean(zero$zero_fraction[zero$data == "RNA gene"]), "saGEX" = mean(zero$zero_fraction[zero$data != "RNA gene"]))
message(length(genes), " genes x ", length(cells), " cells; zeros: RNA per gene ", round(100 * overall[["RNA"]], 1),
        "%, saGEX per feature ", round(100 * overall[["saGEX"]], 1), "%")

# A: non-zero pattern of a random 150 genes x 300 cells block (same genes and cells in every panel; saGEX split into its two features)
gi <- sample(length(genes), min(150, length(genes)))
ci <- sample(length(cells), min(300, length(cells)))
block <- function(m, rows) {
  x <- as.matrix(m[rows, ci])
  data.frame(row = rep(seq_along(rows), ncol(x)), cell = rep(seq_along(ci), each = nrow(x)), nonzero = as.vector(x))
}
spy <- bind_rows("RNA gene" = block(nz_rna, genes[gi]),
                 "saGEX unspliced" = block(nz_sagex, paste0(genes[gi], "-unspliced")),
                 "saGEX spliced" = block(nz_sagex, paste0(genes[gi], "-spliced")), .id = "data")
share <- tapply(zero$zero_fraction, zero$data, mean)[c("RNA gene", "saGEX unspliced", "saGEX spliced")]
spy$data <- factor(spy$data, levels = names(share), labels = sprintf("%s: %.0f%% zeros", names(share), 100 * share))

spy.plot <- ggplot(spy, aes(cell, row, fill = nonzero)) +
  geom_raster() +
  scale_fill_manual(values = c("TRUE" = "black", "FALSE" = "white"), guide = "none") +
  facet_grid(data ~ .) +
  labs(x = "cells", y = "genes") +
  theme_bw() +
  theme(axis.text = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank())

# B: zero fraction per gene (RNA) and per feature (saGEX)
zero.hist <- ggplot(zero, aes(zero_fraction, fill = data)) +
  geom_histogram(binwidth = 0.02, position = "identity", alpha = 0.6) +
  labs(x = "fraction of cells with zero", y = "genes / features") +
  theme_bw()

ggsave("fig/sagex_sparsity.png", plot = spy.plot + zero.hist + plot_layout(widths = c(1, 1)), width = 14, height = 9, dpi = 200)
