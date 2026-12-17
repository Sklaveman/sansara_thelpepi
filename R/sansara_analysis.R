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

# Normalize RNA counts
DefaultAssay(seurat_obj) <- "RNA"
seurat_obj <- NormalizeData(
  seurat_obj,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)

# Scran-based HVG selection
sce <- as.SingleCellExperiment(seurat_obj)
dec <- scran::modelGeneVar(sce)
hvgs_scran <- scran::getTopHVGs(dec, n = 3000)
VariableFeatures(seurat_obj) <- hvgs_scran
rm(sce, dec, hvgs_scran)







