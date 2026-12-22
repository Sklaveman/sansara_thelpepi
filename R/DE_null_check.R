# Null calibration of R/DE_analysis.R: shuffle the group labels and rerun the same test. With no real difference the
# number of hits should be close to 0; if it stays in the hundreds, the test (not the biology) produces the hits.
#   naive_vs_eff contrasts: naive/effector labels shuffled among the cells of one library and one state (rest or act)
#   naive_rest_vs_act:      rest/act labels shuffled among the naive cells of one library
# Cell numbers per library and group are kept; features are the ones kept in the real analysis (same filter, real labels).
# Every permutation is analysed uncentred and centred at the main pseudocount; permutation 0 = real labels.
# Use in RStudio: open the repo as a project, edit the settings below, then Source the file.
# Output: results/de_null.csv (one row per permutation x contrast x version), results/de_null_summary.csv
suppressPackageStartupMessages({
  library(Seurat)
  library(limma)
})

# ---- settings
setwd("/home/adakhnovets/sansara_thelpepi")
rds_file <- "/projects/splicing/th_multiome_GSE282266/seurat/th_multiome.rds"  # output of R/make_seurat.R
pseudocount <- 1e-6                         # same as R/DE_analysis.R
min_samples <- 16
fdr <- 0.05
n_perm <- 100
set.seed(1)

# ---- cells and the real-label filter (same as R/DE_analysis.R)
obj <- readRDS(rds_file)
md <- obj@meta.data[obj$group %in% c("naive", "effector"), ]
m <- LayerData(obj, assay = "saGEX", layer = "data")[, rownames(md)]
md$lib <- paste(md$donor, md$timepoint, sep = "|")
md$state <- ifelse(grepl("rest", md$celltype), "rest", "act")
libs <- unique(md$lib)
donor <- sub("\\|.*", "", libs)

# mean saGEX per library x label (features x 2 * libs; first half = level 1, second half = level 2)
pseudobulk <- function(cells, label, levels) {
  f <- factor(paste(md$lib[cells], label, sep = "|"), levels = c(paste(libs, levels[1], sep = "|"), paste(libs, levels[2], sep = "|")))
  ind <- Matrix::sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1, dims = c(length(f), nlevels(f)))
  pb <- as.matrix((m[, cells] %*% ind) %*% Matrix::Diagonal(x = 1 / tabulate(f, nlevels(f))))
  list(a = pb[, seq_along(libs)], b = pb[, length(libs) + seq_along(libs)])
}

specs <- list(rest_naive_vs_eff = list(cells = md$state == "rest",    label = md$group, levels = c("naive", "effector")),
              act_naive_vs_eff  = list(cells = md$state == "act",     label = md$group, levels = c("naive", "effector")),
              naive_rest_vs_act = list(cells = md$group == "naive",   label = md$state, levels = c("rest", "act")))

all_pb <- sapply(split(rownames(md), paste(md$lib, md$group, md$state, sep = "|")),
                 function(cells) Matrix::rowMeans(m[, cells, drop = FALSE]))
keep <- rowSums(all_pb > 0) >= min_samples
cat(sum(keep), "of", length(keep), "features kept\n")

# ---- one contrast, centred or not -> number of hits (same model as test_contrast in R/DE_analysis.R)
count_hits <- function(a, b, centered) {
  d <- log2(a + pseudocount) - log2(b + pseudocount)
  per_donor <- sapply(split(seq_along(libs), donor), function(i) rowMeans(d[, i]))
  if (centered) per_donor <- sweep(per_donor, 2, apply(per_donor, 2, median))
  fit <- lmFit(per_donor)
  fit$Amean <- rowMeans(log2(cbind(a, b) + pseudocount))
  fit <- eBayes(fit, trend = TRUE, robust = TRUE)
  p_adj <- p.adjust(fit$p.value[, 1], "BH")
  c(n_hits = sum(p_adj < fdr), n_hits_4of4 = sum(p_adj < fdr & rowSums(sign(per_donor) == sign(fit$coefficients[, 1])) == 4),
    min_p = min(fit$p.value[, 1]))
}

rows <- list()
for (perm in 0:n_perm) for (name in names(specs)) {
  s <- specs[[name]]
  cells <- which(s$cells)
  label <- s$label[cells]
  if (perm > 0) label <- ave(label, md$lib[cells], FUN = function(x) x[sample.int(length(x))])
  pb <- pseudobulk(cells, label, s$levels)
  for (centered in c(FALSE, TRUE))
    rows[[length(rows) + 1]] <- data.frame(permutation = perm, contrast = name, version = if (centered) "centered" else "uncentered",
                                           n_features = sum(keep), t(count_hits(pb$a[keep, ], pb$b[keep, ], centered)))
  cat("permutation", perm, name, "done\n")
}
null <- do.call(rbind, rows)
write.csv(null, "results/de_null.csv", row.names = FALSE)

# real vs shuffled: median and maximum hits over the shuffles
summary_table <- do.call(rbind, lapply(split(null, list(null$contrast, null$version), drop = TRUE), function(x) {
  shuffled <- x[x$permutation > 0, ]
  data.frame(contrast = x$contrast[1], version = x$version[1], real_hits = x$n_hits[x$permutation == 0],
             shuffled_median = median(shuffled$n_hits), shuffled_max = max(shuffled$n_hits), shuffled_min_p = min(shuffled$min_p))
}))
print(summary_table, row.names = FALSE)
write.csv(summary_table, "results/de_null_summary.csv", row.names = FALSE)
