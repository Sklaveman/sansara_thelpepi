# Direction check of the DE hits against known T-cell biology: for gene sets with an expected direction, are the
# significant saGEX features (spliced and unspliced alike) moving the way the literature says?
# Gene lists were written from memory (not from a database) and are meant to be edited. Expectation is for the gene's
# expression level; the saGEX feature type (spliced/unspliced = velocity sign) is not interpreted, both are counted.
# Sign convention of log2_diff: positive = higher in the first group (naive, or resting naive for naive_rest_vs_act).
# Only reads results/de/*.csv, no Seurat needed. Output: results/de_marker_check.csv (one row per gene x contrast x
# version x feature), results/de_marker_summary.csv (one row per gene set x contrast x version).
setwd("/Users/artux/Documents/sansara_thelpepi")   # server: /home/adakhnovets/sansara_thelpepi
pseudocount <- 1e-6
fdr <- 0.05

# expected direction: +1 = higher in naive (naive_vs_eff) or in resting (naive_rest_vs_act); -1 = the opposite
naive_genes    <- c("CCR7", "SELL", "LEF1", "TCF7", "BACH2", "SATB1", "CD27", "TXK", "LRRN3", "PECAM1", "FOXP1", "S1PR1", "KLF2")
effector_genes <- c("IFNG", "TBX21", "CCL5", "CCL4", "GZMB", "PRF1", "NKG7", "CXCR3", "CCR5", "IL12RB2", "IL18RAP",
                    "RORC", "CCR6", "IL23R", "IL17A", "IL17F", "IL26", "CCL20", "AHR", "CCR4", "IL4", "IL5", "IL13", "MAF")
activation_genes <- c("CD69", "IL2RA", "IRF4", "NR4A1", "NR4A2", "NR4A3", "TNFRSF9", "TNFRSF4", "SLC7A5", "MIR155HG",
                      "EZH2", "MYC", "CDK6", "CCND2", "TNFRSF18", "NFKBIA")
resting_genes  <- c("KLF2", "SELL", "S1PR1", "TCF7", "LEF1", "CCR7", "FOXP1", "IL7R")
sets <- list(
  rest_naive_vs_eff = list(naive = list(naive_genes, +1), effector = list(effector_genes, -1)),
  act_naive_vs_eff  = list(naive = list(naive_genes, +1), effector = list(effector_genes, -1)),
  naive_rest_vs_act = list(resting = list(resting_genes, +1), activation = list(activation_genes, -1)))

rows <- list()
for (contrast in names(sets)) for (version in c("uncentered", "centered")) {
  d <- read.csv(sprintf("results/de/%s_c%g_%s.csv", contrast, pseudocount, version))
  for (set in names(sets[[contrast]])) {
    genes <- sets[[contrast]][[set]][[1]]; expected <- sets[[contrast]][[set]][[2]]
    x <- d[d$gene %in% genes, c("feature", "gene", "log2_diff", "fdr", "donors_same_sign")]
    x$gene_set <- set; x$contrast <- contrast; x$version <- version; x$expected <- expected
    x$significant <- x$fdr < fdr
    x$concordant <- sign(x$log2_diff) == expected
    rows[[length(rows) + 1]] <- x
    # genes of the set that are absent (filtered out) are listed in the summary
    rows[[length(rows)]]$absent_genes <- paste(setdiff(genes, d$gene), collapse = ",")
  }
}
long <- do.call(rbind, rows)
write.csv(long[, setdiff(names(long), "absent_genes")], "results/de_marker_check.csv", row.names = FALSE)

summary_table <- do.call(rbind, lapply(split(long, list(long$contrast, long$gene_set, long$version), drop = TRUE), function(x) {
  s <- x[x$significant, ]
  data.frame(contrast = x$contrast[1], gene_set = x$gene_set[1], version = x$version[1],
             genes_in_set = length(unique(x$gene)), features_tested = nrow(x), features_significant = nrow(s),
             significant_concordant = sum(s$concordant), significant_discordant = sum(!s$concordant),
             sign_test_p = if (nrow(s) > 0) binom.test(sum(s$concordant), nrow(s), 0.5)$p.value else NA,
             absent_genes = x$absent_genes[1])
}))
rownames(summary_table) <- NULL
print(summary_table[summary_table$version == "uncentered", ], row.names = FALSE)
write.csv(summary_table, "results/de_marker_summary.csv", row.names = FALSE)

# the discordant significant features, to be looked at one by one
print(long[long$significant & !long$concordant & long$version == "uncentered",
           c("contrast", "gene_set", "feature", "log2_diff", "fdr")], row.names = FALSE)
