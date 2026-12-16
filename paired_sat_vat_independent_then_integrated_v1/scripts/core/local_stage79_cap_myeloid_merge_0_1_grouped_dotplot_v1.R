#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(svglite)
  library(ragg)
})

ROOT <- "./paired_sat_vat_independent_then_integrated_v1"
OUT_DIR <- file.path(ROOT, "analysis/58_CAP_myeloid_merge_0_1_grouped_review_v1")
FIG_DIR <- file.path(OUT_DIR, "figures")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

META_FILE <- file.path(
  ROOT, "analysis/02_CAP_independent_discovery/Myeloid_DC",
  "stage22_umap_coordinates_and_metadata_v1.csv.gz"
)
RAW_SUMMARY_FILE <- file.path(
  ROOT, "analysis/09_independent_raw_count_annotation_validation_v1",
  "stage29_raw_count_marker_summary_by_cluster_v1.csv.gz"
)

# Original Cluster 2 is excluded. Original Clusters 0 and 1 are merged after
# the Stage 77 donor-aware pairwise marker audit.
state_map <- data.table(
  original_cluster = as.character(c(0, 1, 3:15)),
  display_cluster = as.character(c(0, 0, 1:13))
)
state_map[, action := fifelse(
  original_cluster %chin% c("0", "1"), "merge_original_0_1", "retain"
)]
fwrite(state_map, file.path(OUT_DIR, "stage79_original_to_display_cluster_map_v1.csv"))

umap <- fread(META_FILE)
umap[, original_cluster := as.character(stage22_cluster)]
umap <- umap[original_cluster %chin% state_map$original_cluster]
umap <- merge(umap, state_map, by = "original_cluster", all.x = TRUE, sort = FALSE)
display_levels <- as.character(0:13)
umap[, display_cluster := factor(display_cluster, levels = display_levels)]
set.seed(20260731)
umap <- umap[sample.int(.N)]
centroids <- umap[, .(
  UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), n_cells = .N
), by = display_cluster]
fwrite(umap, file.path(OUT_DIR, "stage79_merged_umap_source_data_v1.csv.gz"),
  compress = "gzip")
fwrite(centroids, file.path(OUT_DIR, "stage79_merged_umap_centroids_v1.csv"))

palette <- c(
  "#4E79A7", "#B07AA1", "#F28E2B", "#59A14F", "#76B7B2",
  "#EDC948", "#9C755F", "#AF7AA1", "#86BCB6", "#D37295",
  "#7A9E9F", "#A0CBE8", "#FF9D9A", "#8CD17D"
)
names(palette) <- display_levels

p_umap <- ggplot(umap, aes(UMAP_1, UMAP_2, colour = display_cluster)) +
  geom_point(size = 0.32, alpha = 0.88, stroke = 0) +
  geom_point(
    data = centroids, aes(UMAP_1, UMAP_2), inherit.aes = FALSE,
    shape = 21, size = 5.0, stroke = 0.55, fill = "white", colour = "black"
  ) +
  geom_text(
    data = centroids, aes(UMAP_1, UMAP_2, label = display_cluster),
    inherit.aes = FALSE, family = "Arial", fontface = "bold", size = 3.8
  ) +
  scale_colour_manual(values = palette, drop = FALSE) +
  coord_equal() +
  labs(title = "Myeloid/DC clusters", x = "UMAP 1", y = "UMAP 2") +
  theme_classic(base_size = 11, base_family = "Arial") +
  theme(
    legend.position = "none",
    axis.title = element_text(size = 12, face = "bold"),
    axis.text = element_blank(), axis.ticks = element_blank(),
    plot.title = element_text(size = 13, face = "bold")
  )

umap_stem <- file.path(FIG_DIR, "stage79_CAP_myeloid_merged_0_1_numbered_umap_v1")
svglite(paste0(umap_stem, ".svg"), width = 145 / 25.4, height = 112 / 25.4)
print(p_umap)
dev.off()
agg_png(paste0(umap_stem, ".png"), width = 145 / 25.4, height = 112 / 25.4,
  units = "in", res = 600)
print(p_umap)
dev.off()

raw <- fread(RAW_SUMMARY_FILE)
raw <- raw[dataset == "CAP" & lineage == "Myeloid_DC"]
raw[, original_cluster := as.character(cluster)]
raw <- raw[original_cluster %chin% state_map$original_cluster]
raw <- merge(raw, state_map, by = "original_cluster", all.x = TRUE, sort = FALSE)
cluster_n <- umap[, .N, by = original_cluster]
setnames(cluster_n, "N", "cluster_n")
raw <- merge(raw, cluster_n, by = "original_cluster", all.x = TRUE)

marker_panel <- list(
  `Identity/core` = c("PTPRC", "LST1", "TYROBP", "FCER1G", "C1QC"),
  Resident = c("F13A1", "MRC1", "TIMD4", "MARCO"),
  `Mac states` = c(
    "ADAMTS2", "VCAM1", "PLA2G7", "GPNMB", "MSR1", "HLA-DRA", "CD74", "CREB5",
    "APOC1", "LPL"
  ),
  Monocyte = c("VCAN", "FCN1", "S100A8", "S100A9", "IL1B"),
  `NR4A/inflammation` = c("NR4A1", "NR4A2", "NR4A3", "NAMPT", "OLR1", "NLRP3"),
  `cDC2` = c("CD1C", "FCER1A", "CLEC10A", "HLA-DQA1"),
  `cDC1` = c("CLEC9A", "XCR1", "CADM1", "DNASE1L3"),
  `Mig. DC` = c("LAMP3", "CCR7", "CCL22"),
  `IFN/cycling` = c("IFI44L", "MX1", "ISG15", "MKI67", "TOP2A"),
  Exclusion = c("PDGFRA", "COL1A1", "LUM", "MSLN", "KRT8", "KRT18", "KRT19")
)
available <- unique(raw$gene)
marker_panel <- lapply(marker_panel, function(z) z[z %in% available])
marker_panel <- marker_panel[lengths(marker_panel) > 0]
genes <- unlist(marker_panel, use.names = FALSE)
stopifnot(!anyDuplicated(genes))
gene_group <- setNames(rep(names(marker_panel), lengths(marker_panel)), genes)

raw <- raw[gene %chin% genes]
agg <- raw[, .(
  pct_expr = weighted.mean(pct_expr, cluster_n, na.rm = TRUE),
  avg_log1p_cpm = weighted.mean(avg_log1p_cpm, cluster_n, na.rm = TRUE),
  n_cells = sum(unique(cluster_n))
), by = .(display_cluster, gene)]
grid <- CJ(display_cluster = display_levels, gene = genes, unique = TRUE)
dot <- merge(grid, agg, by = c("display_cluster", "gene"), all.x = TRUE, sort = FALSE)
dot[is.na(pct_expr), `:=`(pct_expr = 0, avg_log1p_cpm = 0)]
dot[, scaled_expression := {
  s <- sd(avg_log1p_cpm)
  if (!is.finite(s) || s == 0) rep(0, .N) else (avg_log1p_cpm - mean(avg_log1p_cpm)) / s
}, by = gene]
dot[, marker_group := unname(gene_group[gene])]
dot[, marker_group := factor(marker_group, levels = names(marker_panel))]
dot[, gene := factor(gene, levels = genes)]
dot[, display_cluster := factor(display_cluster, levels = rev(display_levels))]
fwrite(dot, file.path(OUT_DIR, "stage79_grouped_marker_dotplot_source_v1.csv"))

p_dot <- ggplot(dot, aes(gene, display_cluster)) +
  geom_point(aes(size = pct_expr, colour = scaled_expression), alpha = 0.96) +
  facet_grid(. ~ marker_group, scales = "free_x", space = "free_x") +
  scale_size_continuous(
    name = "Percent expressed", range = c(1.0, 8.2),
    breaks = c(25, 50, 75, 100), limits = c(0, 100)
  ) +
  scale_colour_gradient2(
    name = "Scaled expression", low = "#2B6CB0", mid = "#F4F4F4",
    high = "#B33A3A", midpoint = 0, limits = c(-2.5, 2.5), oob = scales::squish
  ) +
  labs(
    title = "Raw-count marker support across Myeloid/DC clusters",
    x = NULL, y = "Cluster"
  ) +
  theme_bw(base_size = 11.5, base_family = "Arial") +
  theme(
    panel.spacing.x = grid::unit(1.0, "mm"),
    panel.grid.major = element_line(linewidth = 0.25, colour = "#E3E3E3"),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1, size = 10,
      face = "bold"),
    axis.text.y = element_text(size = 11.5, face = "bold"),
    axis.title.y = element_text(size = 12.5, face = "bold"),
    strip.background = element_rect(fill = "#E8EDF2", colour = "#8A8A8A",
      linewidth = 0.35),
    strip.text.x = element_text(size = 10.5, face = "bold", margin = margin(4, 3, 4, 3)),
    plot.title = element_text(size = 14, face = "bold"),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 10),
    legend.key.height = grid::unit(7, "mm"),
    plot.margin = margin(16, 14, 8, 8)
  )

dot_stem <- file.path(FIG_DIR, "stage79_CAP_myeloid_grouped_raw_count_marker_dotplot_v1")
svglite(paste0(dot_stem, ".svg"), width = 365 / 25.4, height = 175 / 25.4)
print(p_dot)
dev.off()
agg_png(paste0(dot_stem, ".png"), width = 365 / 25.4, height = 175 / 25.4,
  units = "in", res = 600)
print(p_dot)
dev.off()

writeLines(c(
  "# Stage 79 CAP Myeloid/DC merge and grouped marker review",
  "",
  "- Original Stage 22 Cluster 2 remains excluded as low-feature/ambient-risk.",
  "- Original Clusters 0 and 1 were merged because Cluster 1 had no direction-concordant strong marker versus Cluster 0 in the paired edgeR audit.",
  "- Original Cluster 3 remains separate because GPNMB/MSR1/HLA-II/CD74/CREB5 markers distinguish it from original Clusters 0 and 1.",
  "- UMAP coordinates are unchanged Stage 22 coordinates; only display labels were merged and renumbered.",
  "- Merged-cluster dot-plot summaries are weighted by original cluster cell counts.",
  "- Marker genes are grouped by annotation role for manual review."
), file.path(OUT_DIR, "stage79_methods_and_decision_v1.md"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "stage79_sessionInfo_v1.txt"))
cat("Stage 79 complete\n")
