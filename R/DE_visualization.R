# Plots of selected genes for the three DE contrasts, in the style of the SANSARA article (Fig. 3f dot-heatmap, 3h violins):
#   violin: rows = splicing-unaware (RNA counts), unspliced, spliced; columns = genes; red bar = median (VlnPlot_scCustom, plot_median)
#   dot-heatmap: left = unaware, right = aware (unspliced and spliced row per gene); dot size = % of cells expressing the gene,
#   colour = average expression centred on the mean of the groups (red: unaware and spliced, blue: unspliced)
# Expression = log(1 + counts per 10,000) of the RNA counts / spliced / unspliced layers (not saGEX). The article figures were most
# likely made in R (ggplot2: Seurat VlnPlot / DotPlot), but its Methods do not name the plotting code.
# Colour is centred, not z-scored: with two groups a z-score is +-0.71 for every gene and hides the size of the difference.
# Gene lists are written from memory (as in R/DE_marker_check.R); genes missing from the object are dropped with a message.
# Use in RStudio: open the repo as a project, edit the settings below, then Source the file.
# Output: fig/DE_violin_<contrast>[_saGEX].png, fig/DE_heatmap_<contrast>.png
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(scCustomize)
  library(patchwork)
  library(ComplexHeatmap)
  library(circlize)
  library(EnhancedVolcano)
  library(dplyr)
})

# ---- settings
setwd("/home/adakhnovets/sansara_thelpepi")
rds_file <- "/projects/splicing/th_multiome_GSE282266/seurat/th_multiome.rds"  # output of R/make_seurat.R
out_dir <- "fig"

# ---- data: naive and effector cells only (no Donor0, Treg); grp = group + rest/act state of the authors' label
obj <- readRDS(rds_file)
obj <- obj[, obj$group %in% c("naive", "effector")]
obj$grp <- paste(obj$group, ifelse(grepl("rest", obj$celltype), "rest", "act"))
for (layer in c("spliced", "unspliced")) obj[[layer]] <- CreateAssay5Object(counts = LayerData(obj, assay = "RNA", layer = layer))
for (assay in c("RNA", "spliced", "unspliced")) obj <- NormalizeData(obj, assay = assay, verbose = FALSE)

rows <- c(unaware = "RNA", unspliced = "unspliced", spliced = "spliced")
fills <- c(RNA = "lightgreen", unspliced = "lightblue", spliced = "orange")

present <- function(genes) {
  if (length(setdiff(genes, rownames(obj[["RNA"]]))) > 0) message("dropped (not in the object): ", paste(setdiff(genes, rownames(obj[["RNA"]])), collapse = ", "))
  intersect(genes, rownames(obj[["RNA"]]))
}

# ---- violin: 3 rows (unaware, unspliced, spliced) x genes
# data = "RNA": normalised RNA / spliced / unspliced layers; "saGEX": unaware row from RNA, aware rows are the <gene>-unspliced / <gene>-spliced features of the saGEX assay
plot_violin <- function(name, groups, genes, data = c("RNA", "saGEX")) {
  data <- match.arg(data)
  genes <- present(genes)
  if (data == "saGEX") {
    miss <- setdiff(paste0(rep(genes, 2), c("-unspliced", "-spliced")), rownames(obj[["saGEX"]]))
    if (length(miss) > 0) message("dropped (not in saGEX): ", paste(miss, collapse = ", "))
    genes <- genes[!genes %in% sub("-(un)?spliced$", "", miss)]
  }
  o <- obj[, obj$grp %in% groups]
  o$grp <- factor(o$grp, levels = groups)
  plots <- list()
  for (r in names(rows)) for (g in genes)
    plots[[paste(r, g)]] <- VlnPlot_scCustom(o, features = if (data == "saGEX" && r != "unaware") paste0(g, "-", r) else g,
                                             assay = if (data == "saGEX" && r != "unaware") "saGEX" else rows[[r]], layer = "data", group.by = "grp", pt.size = 0,
                                             colors_use = rep(fills[[rows[[r]]]], length(groups)), plot_median = TRUE, median_size = 15) +
      stat_summary(fun = median, geom = "point", size = 15, colour = "red", shape = 95) +   # scCustomize draws the median in white only
      labs(title = if (r == "unaware") g, y = if (g == genes[1]) r, x = NULL) + NoLegend() +
      theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), plot.title = element_text(hjust = 0.5, face = "plain"),
            axis.text.x = if (r == "spliced") element_text(angle = 90, hjust = 1, vjust = 0.5) else element_blank(),
            axis.ticks.x = if (r == "spliced") element_line() else element_blank())
  ggsave(file.path(out_dir, paste0("DE_violin_", name, if (data == "saGEX") "_saGEX", ".png")), wrap_plots(plots, ncol = length(genes)),
         width = 2 * length(genes) + 0.8, height = 6, dpi = 200)
}

# ---- dot-heatmap: average expression (centred) and percent expressed from DotPlot()
plot_heatmap <- function(name, groups, genes) {
  genes <- present(genes)
  o <- obj[, obj$grp %in% groups]
  stats <- lapply(rows, function(assay) {
    d <- DotPlot(o, assay = assay, features = genes, group.by = "grp", scale = FALSE)$data
    pick <- function(v) tapply(v, list(as.character(d$features.plot), as.character(d$id)), sum)[genes, groups]
    avg <- log1p(pick(d$avg.exp))                    # log of the mean normalised expression of the group
    list(avg = avg - rowMeans(avg), pct = pick(d$pct.exp))
  })
  aware <- list(avg = NULL, pct = NULL)              # interleave: gene unspliced, gene spliced
  for (k in names(aware)) {
    m <- rbind(stats$unspliced[[k]], stats$spliced[[k]])
    aware[[k]] <- m[as.vector(rbind(seq_along(genes), seq_along(genes) + length(genes))), ]
    rownames(aware[[k]]) <- rep(c("unspliced", "spliced"), length(genes))
  }
  lim_red <- max(abs(c(stats$unaware$avg, stats$spliced$avg)))
  lim_blue <- max(abs(stats$unspliced$avg))
  red <- colorRamp2(c(-lim_red, lim_red), c("grey88", "red3"))
  blue <- colorRamp2(c(-lim_blue, lim_blue), c("grey88", "blue3"))
  is_unspliced <- rownames(aware$avg) == "unspliced"
  # tile (pale) + dot (full colour, radius ~ sqrt of the percent expressed) + dashed line below the gene's last row
  cell <- function(avg, pct, colour, last_row) function(j, i, x, y, w, h, fill) {
    col <- colour(i, avg[i, j])
    grid.rect(x, y, w, h, gp = gpar(fill = col, col = NA, alpha = 0.5))
    grid.circle(x, y, r = unit(2.2, "mm") * sqrt(pct[i, j] / 100), gp = gpar(fill = col, col = NA))
    if (last_row(i)) grid.lines(unit.c(x - w / 2, x + w / 2), unit.c(y - h / 2, y - h / 2), gp = gpar(lty = 2, lwd = 0.6))
  }
  common <- list(
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_heatmap_legend = FALSE,
    rect_gp = gpar(type = "none"),
    column_names_side = "bottom",
    column_names_rot = 0,
    column_names_centered = TRUE,
    column_names_gp = gpar(fontsize = 9)
  )
  h <- unit(10 * length(genes), "mm")
  ht_unaware <- do.call(Heatmap, c(
    list(
      stats$unaware$avg,
      column_title = "splicing-unaware",
      row_names_side = "left",
      row_names_gp = gpar(fontsize = 9),
      height = h,
      cell_fun = cell(stats$unaware$avg, stats$unaware$pct, function(i, v) red(v), function(i) TRUE)
    ),
    common
  ))
  
  ht_aware <- do.call(Heatmap, c(
    list(
      aware$avg,
      column_title = "splicing-aware",
      row_names_side = "left",
      row_names_gp = gpar(fontsize = 8),
      height = h,
      cell_fun = cell(
        aware$avg, aware$pct,
        function(i, v) if (is_unspliced[i]) blue(v) else red(v),
        function(i) !is_unspliced[i]
      )
    ),
    common
  ))
  legends <- packLegend(
    Legend(title = "Average expression,\nspliced / unaware", col_fun = red, direction = "vertical"),
    Legend(title = "Average expression,\nunspliced", col_fun = blue, direction = "vertical"),
    Legend(title = "Percent\nexpressed", labels = c(25, 50, 75, 100), type = "points", pch = 16, background = NA,
           size = unit(4.4 * sqrt(c(0.25, 0.5, 0.75, 1)), "mm"), legend_gp = gpar(col = "black")))
  png(file.path(out_dir, paste0("DE_heatmap_", name, ".png")), width = 160, height = 20 + 10 * length(genes), units = "mm", res = 200)
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(1, 2, widths = unit(c(0.38, 0.62), "npc"))))
  pushViewport(viewport(layout.pos.col = 1)); draw(ht_unaware, newpage = FALSE); popViewport()
  pushViewport(viewport(layout.pos.col = 2)); draw(ht_aware, newpage = FALSE, annotation_legend_list = legends, annotation_legend_side = "right"); popViewport()
  invisible(dev.off())
}

# ---- 1. resting naive vs resting effector (rest_naive_vs_eff)
genes1 <- c("LEF1", "TCF7", "CCR7", "CD27", "PECAM1", "SELL", "CCL5", "IFNG", "TBX21", "CCR4", "IL12RB2")
plot_violin("rest_naive_vs_eff", c("naive rest", "effector rest"), c("LEF1", "TCF7", "IFNG", "TBX21", "SELL"), data = "saGEX")
plot_heatmap("rest_naive_vs_eff", c("naive rest", "effector rest"), genes1)

# ---- 2. activated naive vs activated effector (act_naive_vs_eff)
plot_violin("act_naive_vs_eff", c("naive act", "effector act"), c("LEF1", "TCF7", "IFNG", "TBX21", "SELL"), data = "saGEX")
plot_heatmap("act_naive_vs_eff", c("naive act", "effector act"), genes1)

# ---- 3. resting vs activated naive (naive_rest_vs_act)
genes2 <- c("CCR7", "IL7R", "SELL", "TCF7", "CD69", "IL2RA", "IRF4", "NR4A3", "TNFRSF4", "CDK6", "CCND2")
plot_violin("naive_rest_vs_act", c("naive rest", "naive act"), c("SELL", "CCR7", "IL7R", "CD69", "IRF4"), data = "saGEX")
plot_heatmap("naive_rest_vs_act", c("naive rest", "naive act"), genes2)

# ---- 4. Volcano plot
postfixes <- c("-unspliced", "-spliced")
volc_gene_lbls1 <- paste0(c("LEF1", "TCF7", "IFNG", "TBX21", "SELL"), rep(postfixes, each = length(c("LEF1", "TCF7", "IFNG", "TBX21", "SELL"))))
volc_gene_lbls2 <- paste0(c("SELL", "CCR7", "IL7R", "CD69", "IRF4"), rep(postfixes, each = length(c("SELL", "CCR7", "IL7R", "CD69", "IRF4"))))

make_volcano <- function(file, labels, subtitle, first = FALSE) {
  res <- read.csv(file)
  EnhancedVolcano(
    res,
    lab = res$feature,
    selectLab = labels,
    x = "log2_diff",
    y = "p_value",
    FCcutoff = 1.0,
    pCutoff = 0.05,
    title = if (first) "Splicing-aware" else NULL,
    subtitle = subtitle,
    ylab = if (first) bquote(~-Log[10]~italic(P)) else NULL,
    caption = NULL,
    legendPosition = if (first) "top" else "none",
    boxedLabels = TRUE,
    drawConnectors = TRUE,
    widthConnectors = 0.5,
    colConnectors = "grey30",
    arrowheads = FALSE,
    maxoverlapsConnectors = Inf,
    labSize = 4.0,
    colAlpha = 1/5
  )
}

specs <- list(
  list("results/de/rest_naive_vs_eff_c1e-06_uncentered.csv", volc_gene_lbls1, "Rest Effector Vs. Rest Naive", TRUE),
  list("results/de/act_naive_vs_eff_c1e-06_uncentered.csv",  volc_gene_lbls1, "Act Effector Vs. Act Naive",   FALSE),
  list("results/de/naive_rest_vs_act_c1e-06_uncentered.csv",  volc_gene_lbls2, "Act Naive Vs. Rest Naive",     FALSE)
)

volc.plots <- wrap_plots(lapply(specs, \(s) do.call(make_volcano, s)), ncol = 3)
ggsave("fig/volcano_plots.png", plot = volc.plots, width = 15, height = 7, dpi = 300)


