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

# Run UMAP on unintegrated RNA PCs
seurat_obj <- RunUMAP(
  seurat_obj, 
  assay='RNA', 
  reduction='pca_rna',
  dims=1:20,
  reduction.name='umap_rna_raw')

# Run UMAP on unintegrated saGEX PCs
seurat_obj <- RunUMAP(
  seurat_obj, 
  assay='RNA', 
  reduction='pca_sagex',
  dims=1:20,
  reduction.name='umap_sagex_raw')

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




