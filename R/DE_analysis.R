# Splice-aware differential expression on saGEX: naive vs effector (resting, activated) and resting vs activated naive,
# groups = the authors' rest/act labels. Donors (4) are the replicates; library effects are removed by taking every
# difference inside the same library.
#   1. mean saGEX per library x group (naive/effector) x state (rest/act); features non-zero in too few samples dropped
#   2. log2(mean + pseudocount), difference of the two groups inside each library, averaged per donor (features x 4 donors)
#   3. limma: intercept-only fit (mean difference = 0), variance trend on mean expression, robust prior
# Run twice: uncentred, and centred (the median difference of each donor is subtracted). Resting naive cells have a lower
# overall saGEX level (see results/c_cell_totals.csv); that shift is real biology or technical, which we cannot tell,
# so features significant in both versions are the safest. Pseudocount: main value plus two sensitivity values.
# Use in RStudio: open the repo as a project, edit the settings below, then Source the file.
# Output: results/de/<contrast>_c<pseudocount>_<uncentered|centered>.csv, results/de_summary.csv, results/de_versions.csv
suppressPackageStartupMessages({
  library(Seurat)
  library(limma)
})

# ---- settings
setwd("/home/adakhnovets/sansara_thelpepi")
rds_file <- "/projects/splicing/th_multiome_GSE282266/seurat/th_multiome.rds"  # output of R/make_seurat.R
pseudocount <- 1e-6                         # main value, chosen with R/explore_c.R
sensitivity <- c(1e-7, 1e-5)                # rerun with these to see how much the hits depend on the choice
min_samples <- 16                           # keep features with a non-zero mean in at least this many of the 64 samples
fdr <- 0.05
out_dir <- "results/de"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- pseudobulk: mean saGEX per library x group x state = 16 x 4 samples
obj <- readRDS(rds_file)
md <- obj@meta.data[obj$group %in% c("naive", "effector"), ]
m <- LayerData(obj, assay = "saGEX", layer = "data")[, rownames(md)]
md$lib <- paste(md$donor, md$timepoint, sep = "|")
md$state <- ifelse(grepl("rest", md$celltype), "rest", "act")
pb <- sapply(split(rownames(md), paste(md$lib, md$group, md$state, sep = "|")),
             function(cells) Matrix::rowMeans(m[, cells, drop = FALSE]))
libs <- unique(md$lib)
donor <- sub("\\|.*", "", libs)
get <- function(group, state) pb[, paste(libs, group, state, sep = "|")]  # errors if a library lacks a group
contrasts <- list(rest_naive_vs_eff = list(get("naive", "rest"), get("effector", "rest")),
                  act_naive_vs_eff  = list(get("naive", "act"),  get("effector", "act")),
                  naive_rest_vs_act = list(get("naive", "rest"), get("naive", "act")))
keep <- rowSums(pb > 0) >= min_samples
contrasts <- lapply(contrasts, lapply, function(x) x[keep, ])
cat(sum(keep), "of", length(keep), "features kept\n")

# ---- one contrast, one pseudocount, centred or not -> table of results
test_contrast <- function(a, b, pseudo, centered) {
  d <- log2(a + pseudo) - log2(b + pseudo)                                          # features x 16 libraries
  per_donor <- sapply(split(seq_along(libs), donor), function(i) rowMeans(d[, i]))  # features x 4 donors
  if (centered) per_donor <- sweep(per_donor, 2, apply(per_donor, 2, median))       # remove each donor's overall shift
  fit <- lmFit(per_donor)                                                           # intercept only: mean difference = 0
  fit$Amean <- rowMeans(log2(cbind(a, b) + pseudo))                                 # expression level for the variance trend
  fit <- eBayes(fit, trend = TRUE, robust = TRUE)
  tt <- topTable(fit, number = Inf, sort.by = "none", confint = TRUE, adjust.method = "BH")
  data.frame(feature = rownames(per_donor), gene = sub("-(un)?spliced$", "", rownames(per_donor)),
             type = sub(".*-", "", rownames(per_donor)), log2_diff = tt$logFC, ci_low = tt$CI.L, ci_high = tt$CI.R,
             mean_log2 = tt$AveExpr, p_value = tt$P.Value, fdr = tt$adj.P.Val, round(per_donor, 3),
             donors_same_sign = rowSums(sign(per_donor) == sign(tt$logFC)))
}

results <- list()
for (pseudo in c(pseudocount, sensitivity)) for (centered in c(FALSE, TRUE)) for (name in names(contrasts)) {
  version <- if (centered) "centered" else "uncentered"
  res <- test_contrast(contrasts[[name]][[1]], contrasts[[name]][[2]], pseudo, centered)
  res <- res[order(res$p_value), ]
  results[[paste(name, pseudo, version)]] <- res
  write.csv(res, file.path(out_dir, sprintf("%s_c%g_%s.csv", name, pseudo, version)), row.names = FALSE)
}

# ---- summaries. A hit = fdr below the threshold; hits_4of4 = also all four donors move the same way
hits <- function(name, pseudo, version) results[[paste(name, pseudo, version)]]$feature[results[[paste(name, pseudo, version)]]$fdr < fdr]
summary_table <- do.call(rbind, lapply(names(results), function(key) {
  parts <- strsplit(key, " ")[[1]]
  res <- results[[key]]
  data.frame(contrast = parts[1], pseudocount = as.numeric(parts[2]), version = parts[3], n_features = nrow(res),
             n_hits = sum(res$fdr < fdr), hits_4of4 = sum(res$fdr < fdr & res$donors_same_sign == 4),
             hits_shared_with_main_c = length(intersect(hits(parts[1], parts[2], parts[3]), hits(parts[1], pseudocount, parts[3]))))
}))
print(summary_table)
write.csv(summary_table, "results/de_summary.csv", row.names = FALSE)

# uncentred vs centred at the main pseudocount: features found in both are the safest
versions_table <- do.call(rbind, lapply(names(contrasts), function(name) {
  u <- hits(name, pseudocount, "uncentered")
  ce <- hits(name, pseudocount, "centered")
  data.frame(contrast = name, hits_both = length(intersect(u, ce)), uncentered_only = length(setdiff(u, ce)),
             centered_only = length(setdiff(ce, u)))
}))
print(versions_table)
write.csv(versions_table, "results/de_versions.csv", row.names = FALSE)
