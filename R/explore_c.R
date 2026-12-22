# Which pseudocount c to use in log2(mean saGEX + c) for the DE (see the design in CLAUDE.md / the discussion)?
# For each candidate c this builds the within-library, per-donor log differences of the three contrasts, fits limma
# and shows how the variance behaves. Pick c from the trend plot (flat at the low end), NOT from the number of hits.
# Use in RStudio: open the repo as a project, edit the settings below, then Source the file.
# Output: fig/c_distribution.png, fig/c_variance_trend.png, results/c_summary.csv
suppressPackageStartupMessages({
  library(Seurat)
  library(limma)
  library(ggplot2)
})

# ---- settings
setwd("/home/adakhnovets/sansara_thelpepi")
rds_file <- "/projects/splicing/th_multiome_GSE282266/seurat/th_multiome.rds"  # output of R/make_seurat.R
c_values <- 10^(-7:-2)          # candidate pseudocounts
min_samples <- 16               # keep features with a non-zero mean in at least this many of the 64 samples
fdr <- 0.05

# ---- pseudobulk: mean saGEX per library x group (naive/effector) x state (rest/act) = 16 x 4 samples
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

# ---- filter: features that are practically zero everywhere carry no information
keep <- rowSums(pb > 0) >= min_samples
pb <- pb[keep, ]
contrasts <- lapply(contrasts, lapply, function(x) x[keep, ])
cat(sum(keep), "of", length(keep), "features kept\n")

# ---- where do the non-zero sample means lie? (candidate c values should sit inside this range)
nonzero_means <- pb[pb > 0]
hist.plot <- ggplot(data.frame(mean = nonzero_means), aes(mean)) + 
  geom_histogram(bins = 60, fill="steelblue", col = "black") + 
  scale_x_log10() +
  geom_vline(xintercept = c_values, colour = "red", linetype = "dashed") +
  theme_bw()

ggsave("fig/c_distribution.png", plot = hist.plot, width = 6, height = 4)
print(quantile(nonzero_means, c(0.01, 0.05, 0.25, 0.5, 0.75, 0.95)))

# ---- for each c and contrast: log2 differences within each library, averaged per donor, then limma
fit_contrast <- function(a, b, c) {
  d <- log2(a + c) - log2(b + c)                                       # features x 16 libraries
  per_donor <- sapply(split(seq_along(libs), donor), function(i) rowMeans(d[, i]))  # features x 4 donors
  fit <- lmFit(per_donor)                                              # intercept only: tests mean difference = 0
  fit$per_donor <- per_donor                                           # kept for the global-shift check below
  fit$Amean <- rowMeans(log2(cbind(a, b) + c))                         # expression level for the variance trend
  eBayes(fit, trend = TRUE, robust = TRUE)
}
fits <- list()
for (c in c_values) for (name in names(contrasts))
  fits[[paste(c, name)]] <- fit_contrast(contrasts[[name]][[1]], contrasts[[name]][[2]], c)

# ---- variance trend: each point = variance of a feature's 4 donor differences, line = limma's fitted trend
trend <- do.call(rbind, lapply(names(fits), function(key) {
  f <- fits[[key]]
  data.frame(c = as.numeric(sub(" .*", "", key)), contrast = sub("^\\S+ ", "", key),
             mean_log2 = f$Amean, variance = f$sigma^2, trend = f$s2.prior)
}))
trend$c <- factor(trend$c)
variance.trend.plot <- ggplot(subset(trend, variance > 0), aes(mean_log2, variance)) +
  geom_point(size = 0.3, alpha = 0.3) + 
  geom_line(aes(y = trend), colour = "red") +
  scale_y_log10() + 
  facet_grid(c ~ contrast, labeller = label_both) +
  theme_bw()

ggsave("fig/c_variance_trend.png", plot = variance.trend.plot, width = 12, height = 9)

# ---- summary per c and contrast. n_hits is for information only, do not choose c by it
top_features <- function(f, n = 50) rownames(f)[order(f$p.value)][seq_len(n)]
summary_table <- do.call(rbind, lapply(names(contrasts), function(name) {
  tops <- lapply(c_values, function(c) top_features(fits[[paste(c, name)]]))
  do.call(rbind, lapply(seq_along(c_values), function(i) {
    f <- fits[[paste(c_values[i], name)]]
    data.frame(contrast = name, c = c_values[i], n_features = nrow(f), df_prior = round(mean(f$df.prior), 1),
               n_hits = sum(p.adjust(f$p.value, "BH") < fdr),
               top50_overlap_with_next_c = if (i < length(c_values)) length(intersect(tops[[i]], tops[[i + 1]])) else NA)
  }))
}))
print(summary_table)
write.csv(summary_table, "results/c_summary.csv", row.names = FALSE)

# ---- global shift check: if most features move the same way, the groups differ in overall level (not feature by feature)
# and limma would flag a large share of features. One row per c, contrast, donor and feature type; no shift = medians near 0,
# shares near 0.5. top_half = the half of the features with the higher mean level, where c matters little.
# features = all, or only the _spliced / _unspliced ones: a shift in one type only would point at the spliced/unspliced balance.
is_unspliced <- grepl("-unspliced$", rownames(fits[[1]]$per_donor))
feature_sets <- list(all = rep(TRUE, length(is_unspliced)), spliced = !is_unspliced, unspliced = is_unspliced)
shift_table <- do.call(rbind, lapply(names(fits), function(key) {
  f <- fits[[key]]
  do.call(rbind, lapply(names(feature_sets), function(type) {
    d <- f$per_donor[feature_sets[[type]], ]
    top <- f$Amean[feature_sets[[type]]] >= median(f$Amean[feature_sets[[type]]])
    data.frame(c = as.numeric(sub(" .*", "", key)), contrast = sub("^\\S+ ", "", key), donor = colnames(d), features = type,
               median_log2_diff = apply(d, 2, median), share_positive = colMeans(d > 0),
               median_log2_diff_top_half = apply(d[top, ], 2, median), share_positive_top_half = colMeans(d[top, ] > 0))
  }))
}))
shift_table[, 5:8] <- round(shift_table[, 5:8], 3)
rownames(shift_table) <- NULL
print(subset(shift_table, c == c_values[2]))   # the second candidate (1e-6 by default); the CSV has all of them
write.csv(shift_table, "results/c_global_shift.csv", row.names = FALSE)

# ---- per-cell totals by donor and group (naive/effector x rest/act): is one group simply lower overall?
# total = sum of saGEX over all features of a cell, detected = number of features with a non-zero value,
# unspliced_share = unspliced part of the total. Medians over the cells of that donor and group.
cell_stats <- data.frame(donor = md$donor, group = paste(md$group, md$state, sep = "_"),
                         total = Matrix::colSums(m), detected = Matrix::colSums(m != 0))
cell_stats$unspliced_share <- Matrix::colSums(m[grepl("-unspliced$", rownames(m)), ]) / cell_stats$total
cell_totals <- aggregate(cbind(total, detected, unspliced_share) ~ donor + group, data = cell_stats, FUN = median)
cell_totals[, 3:5] <- signif(cell_totals[, 3:5], 4)
print(cell_totals)
write.csv(cell_totals, "results/c_cell_totals.csv", row.names = FALSE)
