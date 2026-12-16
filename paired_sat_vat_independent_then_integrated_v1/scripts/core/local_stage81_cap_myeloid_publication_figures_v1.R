#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(svglite)
  library(ragg)
})

ROOT <- "./paired_sat_vat_independent_then_integrated_v1"
OUT_DIR <- file.path(ROOT, "analysis/60_CAP_myeloid_publication_figures_v1")
FIG_DIR <- file.path(OUT_DIR, "figures")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

UMAP_FILE <- file.path(
  ROOT, "analysis/58_CAP_myeloid_merge_0_1_grouped_review_v1",
  "stage79_merged_umap_source_data_v1.csv.gz"
)
EXPRESSION_FILE <- file.path(
  ROOT, "analysis/59_CAP_myeloid_merged0_vs5_diagonal_marker_audit_v1",
  "stage80_all_candidate_marker_expression_v1.csv.gz"
)

annotation <- data.table(
  display_cluster = as.character(0:13),
  state_label = c(
    "MAMDC2/ABCA6 resident macrophage",
    "GPNMB/HLA-II activated macrophage",
    "NR4A-responsive macrophage",
    "TIMD4/MARCO resident macrophage",
    "FCN1/VCAN monocyte",
    "ACSL1/NAMPT activated resident macrophage",
    "APOC1/TPRG1 lipid-associated macrophage",
    "SERPINA1/PLAC8 monocyte",
    "CD1C/FCER1A cDC2",
    "IFI44L/MX1 interferon-responsive macrophage",
    "OLR1/NLRP3 inflammatory macrophage",
    "Cycling myeloid/DC",
    "CLEC9A/XCR1 cDC1",
    "LAMP3/CCR7 migratory DC"
  ),
  marker_block = c(
    "MAMDC2/\nABCA6", "GPNMB/\nHLA-II", "NR4A", "TIMD4/\nMARCO",
    "FCN1/\nVCAN", "ACSL1/\nNAMPT", "APOC1/\nTPRG1", "SERPINA1/\nPLAC8",
    "cDC2", "IFN", "OLR1/\nNLRP3", "Cycling", "cDC1", "Migratory\nDC"
  )
)
fwrite(annotation, file.path(OUT_DIR, "stage81_myeloid_state_annotation_v1.csv"))

state_colours <- c(
  "#E66B82", "#D58B19", "#8E9B00", "#20A867", "#12A5A0", "#1696C5",
  "#7C72D9", "#C85ACB", "#D65EA6", "#4E79A7", "#F28E2B", "#59A14F",
  "#B07AA1", "#76B7B2"
)
names(state_colours) <- annotation$state_label

umap <- fread(UMAP_FILE)
umap[, display_cluster := as.character(display_cluster)]
umap <- merge(umap, annotation, by = "display_cluster", all.x = TRUE, sort = FALSE)
umap[, state_label := factor(state_label, levels = annotation$state_label)]
set.seed(20260731)
umap <- umap[sample.int(.N)]
centroids <- umap[, .(
  UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), n_cells = .N
), by = .(display_cluster, state_label)]
fwrite(umap, file.path(OUT_DIR, "stage81_myeloid_umap_source_v1.csv.gz"),
  compress = "gzip")
fwrite(centroids, file.path(OUT_DIR, "stage81_myeloid_umap_centroids_v1.csv"))

p_umap <- ggplot(umap, aes(UMAP_1, UMAP_2, colour = state_label)) +
  geom_point(size = 0.31, alpha = 0.9, stroke = 0) +
  geom_label(
    data = centroids,
    aes(UMAP_1, UMAP_2, label = display_cluster),
    inherit.aes = FALSE, family = "Arial", fontface = "bold", size = 3.7,
    linewidth = 0.35, label.padding = grid::unit(0.17, "lines"),
    fill = "white", colour = "black"
  ) +
  scale_colour_manual(values = state_colours, drop = FALSE) +
  coord_equal() +
  labs(
    title = "Discovery cohort 1 myeloid/DC states",
    subtitle = paste0(
      "Independent clustering; low-feature nuclei excluded and related resident ",
      "states merged after specificity audit"
    ),
    x = "UMAP 1", y = "UMAP 2", colour = "Myeloid/DC state"
  ) +
  theme_classic(base_size = 11, base_family = "Arial") +
  theme(
    axis.title = element_text(size = 12.5, face = "bold"),
    axis.text = element_blank(), axis.ticks = element_blank(),
    plot.title = element_text(size = 15, face = "bold", hjust = 0),
    plot.subtitle = element_text(size = 10.5, colour = "#4D4D4D", hjust = 0,
      margin = margin(2, 0, 7, 0)),
    legend.position = "right",
    legend.title = element_text(size = 11.5, face = "bold"),
    legend.text = element_text(size = 9.8),
    legend.key.height = grid::unit(5.2, "mm"),
    legend.key.width = grid::unit(4.0, "mm"),
    plot.margin = margin(12, 12, 10, 10)
  ) +
  guides(colour = guide_legend(override.aes = list(size = 3.3, alpha = 1)))

umap_stem <- file.path(FIG_DIR, "stage81_myeloid_annotated_state_umap_v1")
svglite(paste0(umap_stem, ".svg"), width = 220 / 25.4, height = 145 / 25.4)
print(p_umap)
dev.off()
agg_png(paste0(umap_stem, ".png"), width = 220 / 25.4, height = 145 / 25.4,
  units = "in", res = 600)
print(p_umap)
dev.off()

marker_panel <- list(
  `MAMDC2/\nABCA6` = c("MAMDC2", "ABCA6", "CPM", "P2RY14"),
  `GPNMB/\nHLA-II` = c("GPNMB", "HLA-DRA", "CD74", "CREB5"),
  NR4A = c("NR4A1", "NR4A2", "NR4A3", "VEGFA"),
  `TIMD4/\nMARCO` = c("TIMD4", "MARCO", "CYP27A1", "CXADR"),
  `FCN1/\nVCAN` = c("VCAN", "FCN1", "CD300E", "GLT1D1"),
  `ACSL1/\nNAMPT` = c("ACSL1", "NAMPT", "IL7", "SH3RF3"),
  `APOC1/\nTPRG1` = c("APOC1", "TPRG1", "ALDH1A2", "CD9"),
  `SERPINA1/\nPLAC8` = c("SERPINA1", "PLAC8", "ITGAL", "P2RX1"),
  cDC2 = c("CD1C", "FCER1A", "HLA-DQA1", "IL1R2"),
  IFN = c("IFI44L", "MX1", "IFIT1", "EPSTI1"),
  `OLR1/\nNLRP3` = c("OLR1", "NLRP3", "TREM1", "RGS1"),
  Cycling = c("MKI67", "TOP2A", "CDK1", "RRM2"),
  cDC1 = c("CLEC9A", "XCR1", "CLNK", "CADM1"),
  `Migratory\nDC` = c("LAMP3", "CCR7", "CCL22", "BIRC3")
)
genes <- unlist(marker_panel, use.names = FALSE)
stopifnot(!anyDuplicated(genes))
gene_block <- setNames(rep(names(marker_panel), lengths(marker_panel)), genes)

expr <- fread(EXPRESSION_FILE)
expr[, display_cluster := as.character(display_cluster)]
missing_genes <- setdiff(genes, unique(expr$gene))
if (length(missing_genes)) {
  stop("Missing publication markers: ", paste(missing_genes, collapse = ", "))
}
dot <- expr[gene %chin% genes]
dot <- merge(dot, annotation, by = "display_cluster", all.x = TRUE, sort = FALSE)
dot[, scaled_expression := {
  s <- sd(avg_log1p_cpm)
  if (!is.finite(s) || s == 0) rep(0, .N) else (avg_log1p_cpm - mean(avg_log1p_cpm)) / s
}, by = gene]
dot[, marker_block := unname(gene_block[gene])]
dot[, marker_block := factor(marker_block, levels = names(marker_panel))]
dot[, gene := factor(gene, levels = genes)]
dot[, state_label := factor(state_label, levels = rev(annotation$state_label))]
fwrite(dot, file.path(OUT_DIR, "stage81_myeloid_marker_dotplot_source_v1.csv"))

p_dot <- ggplot(dot, aes(gene, state_label)) +
  geom_point(aes(size = pct_expr, colour = scaled_expression), alpha = 0.97) +
  facet_grid(. ~ marker_block, scales = "free_x", space = "free_x") +
  scale_size_continuous(
    name = "Nuclei expressed", range = c(0.7, 7.0),
    breaks = c(10, 25, 50, 75), labels = c("10%", "25%", "50%", "75%"),
    limits = c(0, 100)
  ) +
  scale_colour_gradientn(
    name = "Scaled expression",
    colours = c("#EFEFEF", "#E8B46A", "#D97937", "#A9342A"),
    values = scales::rescale(c(-1.5, 0, 1, 2.5)),
    limits = c(-1.5, 2.5), oob = scales::squish,
    breaks = c(-1, 0, 1, 2)
  ) +
  labs(
    title = "Myeloid/DC marker expression across annotated states",
    subtitle = "Original count assay; raw UMI > 0 defines detection; per-nucleus CPM scaling",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 10.5, base_family = "Arial") +
  theme(
    panel.grid.major = element_line(linewidth = 0.24, colour = "#E4E4E4"),
    panel.grid.minor = element_blank(),
    panel.spacing.x = grid::unit(0.8, "mm"),
    axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1, size = 9.2,
      face = "bold", colour = "black"),
    axis.text.y = element_text(size = 10.2, face = "bold", colour = "#222222"),
    strip.background = element_rect(fill = "#F0F0F0", colour = "#B0B0B0",
      linewidth = 0.3),
    strip.text.x = element_text(size = 9.4, face = "bold", margin = margin(3, 2, 3, 2)),
    plot.title = element_text(size = 14, face = "bold", hjust = 0,
      margin = margin(0, 0, 3, 0)),
    plot.subtitle = element_text(size = 9.5, colour = "#555555", hjust = 0,
      margin = margin(2, 0, 8, 0)),
    legend.title = element_text(size = 10.5, face = "bold"),
    legend.text = element_text(size = 9.5),
    legend.position = "right",
    plot.title.position = "plot",
    plot.margin = margin(22, 14, 9, 8)
  )

dot_stem <- file.path(FIG_DIR, "stage81_myeloid_publication_marker_dotplot_v1")
svglite(paste0(dot_stem, ".svg"), width = 450 / 25.4, height = 198 / 25.4)
print(p_dot)
dev.off()
agg_png(paste0(dot_stem, ".png"), width = 450 / 25.4, height = 198 / 25.4,
  units = "in", res = 600)
print(p_dot)
dev.off()

writeLines(c(
  "# Stage 81 CAP Myeloid/DC publication figures",
  "",
  "- UMAP source: Stage 79 display coordinates after exclusion of original Cluster 2 and merge of original Clusters 0 and 1.",
  "- UMAP coordinates were not recomputed at Stage 81; state labels and publication styling were added to the locked display coordinates.",
  "- Annotation names are conservative marker-first labels supported by raw-count expression and donor-aware pairwise pseudobulk audits.",
  "- DotPlot source: Stage 80 raw-count candidate-marker expression across all retained display states.",
  "- Dot size represents the percentage of nuclei with raw UMI > 0; colour represents gene-wise scaled mean log1p CPM.",
  "- Marker blocks and state rows share the same order to make cluster-specific expression visually diagonal.",
  "- Output backend: R/ggplot2; Arial; editable SVG and 600-dpi PNG."
), file.path(OUT_DIR, "stage81_methods_and_figure_record_v1.md"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "stage81_sessionInfo_v1.txt"))
cat("Stage 81 complete\n")
