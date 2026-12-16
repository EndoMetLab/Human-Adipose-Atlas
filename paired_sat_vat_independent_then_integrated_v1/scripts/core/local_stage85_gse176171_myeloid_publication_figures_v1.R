#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(svglite)
  library(ragg)
})

ROOT <- "./paired_sat_vat_independent_then_integrated_v1"
INPUT_DIR <- file.path(ROOT, "analysis/63_GSE176171_myeloid_final_marker_export_v1")
OUT_DIR <- file.path(ROOT, "analysis/64_GSE176171_myeloid_publication_figures_v1")
FIG_DIR <- file.path(OUT_DIR, "figures")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

annotation <- data.table(
  display_cluster = as.character(0:12),
  state_label = c(
    "MAMDC2/F13A1 resident macrophage",
    "NR4A-responsive macrophage",
    "TIMD4/MARCO resident macrophage",
    "DCSTAMP/PLA2G7 lipid-associated macrophage",
    "CD1C/FCER1A cDC2",
    "FCN1/VCAN monocyte",
    "FCGR3A/PLAC8 monocyte",
    "ERG/THSD7A vascular-associated macrophage",
    "Cycling myeloid/DC",
    "S100A8/S100A9 inflammatory macrophage",
    "CSF3R/FCGR3B neutrophil",
    "CLEC9A/XCR1 cDC1",
    "LAMP3/CCR7 migratory DC"
  ),
  marker_block = c(
    "MAMDC2/\nF13A1", "NR4A\nresponse", "TIMD4/\nMARCO",
    "DCSTAMP/\nPLA2G7", "cDC2", "FCN1/\nVCAN", "FCGR3A/\nPLAC8",
    "ERG/\nTHSD7A", "Cycling", "S100A8/\nS100A9", "Neutrophil",
    "cDC1", "Migratory\nDC"
  )
)
fwrite(annotation, file.path(OUT_DIR, "stage85_myeloid_state_annotation_v1.csv"))

state_colours <- c(
  "#E66B82", "#D58B19", "#8E9B00", "#20A867", "#12A5A0",
  "#1696C5", "#7C72D9", "#C85ACB", "#D65EA6", "#4E79A7",
  "#F28E2B", "#59A14F", "#B07AA1"
)
names(state_colours) <- annotation$state_label

umap <- fread(file.path(INPUT_DIR, "stage84_final_umap_metadata_v1.csv.gz"))
umap[, display_cluster := as.character(display_cluster)]
umap <- merge(umap, annotation, by = "display_cluster", all.x = TRUE, sort = FALSE)
umap[, state_label := factor(state_label, levels = annotation$state_label)]
set.seed(20260801)
umap <- umap[sample.int(.N)]
centroids <- umap[, .(
  UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), n_nuclei = .N
), by = .(display_cluster, state_label)]
fwrite(umap, file.path(OUT_DIR, "stage85_myeloid_umap_source_v1.csv.gz"),
  compress = "gzip")
fwrite(centroids, file.path(OUT_DIR, "stage85_myeloid_umap_centroids_v1.csv"))

p_umap <- ggplot(umap, aes(UMAP_1, UMAP_2, colour = state_label)) +
  geom_point(size = 0.31, alpha = 0.9, stroke = 0) +
  geom_label(
    data = centroids, aes(UMAP_1, UMAP_2, label = display_cluster),
    inherit.aes = FALSE, family = "Arial", fontface = "bold", size = 3.7,
    linewidth = 0.35, label.padding = grid::unit(0.17, "lines"),
    fill = "white", colour = "black"
  ) +
  scale_colour_manual(values = state_colours, drop = FALSE) +
  coord_equal() +
  labs(
    title = "Discovery cohort 2 myeloid/DC states",
    subtitle = "Independent clustering; related resident macrophage clusters merged after donor-aware specificity audit",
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

umap_stem <- file.path(FIG_DIR, "stage85_GSE176171_myeloid_annotated_state_umap_v1")
svglite(paste0(umap_stem, ".svg"), width = 225 / 25.4, height = 148 / 25.4)
print(p_umap)
dev.off()
agg_png(paste0(umap_stem, ".png"), width = 225 / 25.4, height = 148 / 25.4,
  units = "in", res = 600)
print(p_umap)
dev.off()

marker_panel <- list(
  `MAMDC2/\nF13A1` = c("MAMDC2", "F13A1", "MRC1", "SLC40A1"),
  `NR4A\nresponse` = c("NR4A2", "CD83", "NAMPT", "FOSB"),
  `TIMD4/\nMARCO` = c("TIMD4", "MARCO", "CXADR", "CYP27A1"),
  `DCSTAMP/\nPLA2G7` = c("DCSTAMP", "PLA2G7", "TPRG1", "APOC1"),
  cDC2 = c("CD1C", "FCER1A", "HLA-DQA1", "CIITA"),
  `FCN1/\nVCAN` = c("FCN1", "VCAN", "CD300E", "GLT1D1"),
  `FCGR3A/\nPLAC8` = c("FCGR3A", "PLAC8", "ITGAL", "TCF7L2"),
  `ERG/\nTHSD7A` = c("ERG", "THSD7A", "MECOM", "LDB2"),
  Cycling = c("MKI67", "TOP2A", "DTL", "ASPM"),
  `S100A8/\nS100A9` = c("S100A8", "S100A9", "AIF1", "SH3BGRL3"),
  Neutrophil = c("CSF3R", "FCGR3B", "KCNJ15", "PADI4"),
  cDC1 = c("CLEC9A", "XCR1", "CLNK", "CADM1"),
  `Migratory\nDC` = c("LAMP3", "CCR7", "CCL22", "SLCO5A1")
)
genes <- unlist(marker_panel, use.names = FALSE)
gene_block <- setNames(rep(names(marker_panel), lengths(marker_panel)), genes)

dot <- fread(file.path(INPUT_DIR, "stage84_final_marker_expression_v1.csv.gz"))
dot[, display_cluster := as.character(display_cluster)]
dot <- merge(dot, annotation, by = "display_cluster", all.x = TRUE, sort = FALSE)
dot[, scaled_expression := {
  s <- sd(avg_log1p_cpm)
  if (!is.finite(s) || s == 0) rep(0, .N) else
    (avg_log1p_cpm - mean(avg_log1p_cpm)) / s
}, by = gene]
dot[, marker_block := unname(gene_block[gene])]
dot[, marker_block := factor(marker_block, levels = names(marker_panel))]
dot[, gene := factor(gene, levels = genes)]
dot[, state_label := factor(state_label, levels = rev(annotation$state_label))]
fwrite(dot, file.path(OUT_DIR, "stage85_myeloid_marker_dotplot_source_v1.csv"))

p_dot <- ggplot(dot, aes(gene, state_label)) +
  geom_point(aes(size = pct_expr, colour = scaled_expression), alpha = 0.97) +
  facet_grid(. ~ marker_block, scales = "free_x", space = "free_x") +
  scale_size_continuous(
    name = "Nuclei expressed", range = c(0.7, 7.0), limits = c(0, 100),
    breaks = c(10, 25, 50, 75), labels = c("10%", "25%", "50%", "75%")
  ) +
  scale_colour_gradientn(
    name = "Scaled expression",
    colours = c("#EFEFEF", "#E8B46A", "#D97937", "#A9342A"),
    values = scales::rescale(c(-1.5, 0, 1, 2.5)), limits = c(-1.5, 2.5),
    oob = scales::squish, breaks = c(-1, 0, 1, 2)
  ) +
  labs(
    title = "Myeloid/DC marker expression across annotated states",
    subtitle = "Original count matrix; raw UMI > 0 defines detection; per-nucleus CPM scaling",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 10.5, base_family = "Arial") +
  theme(
    panel.grid.major = element_line(linewidth = 0.24, colour = "#E4E4E4"),
    panel.grid.minor = element_blank(), panel.spacing.x = grid::unit(0.8, "mm"),
    axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1, size = 9.5,
      face = "bold", colour = "black"),
    axis.text.y = element_text(size = 10.2, face = "bold", colour = "#222222"),
    strip.background = element_rect(fill = "#F0F0F0", colour = "#B0B0B0",
      linewidth = 0.3),
    strip.text.x = element_text(size = 9.6, face = "bold",
      margin = margin(3, 2, 3, 2)),
    plot.title = element_text(size = 14, face = "bold", hjust = 0),
    plot.subtitle = element_text(size = 9.5, colour = "#555555", hjust = 0,
      margin = margin(2, 0, 8, 0)),
    legend.title = element_text(size = 10.5, face = "bold"),
    legend.text = element_text(size = 9.5), legend.position = "right",
    plot.title.position = "plot", plot.margin = margin(22, 14, 9, 8)
  )

dot_stem <- file.path(FIG_DIR, "stage85_GSE176171_myeloid_publication_marker_dotplot_v1")
svglite(paste0(dot_stem, ".svg"), width = 450 / 25.4, height = 195 / 25.4)
print(p_dot)
dev.off()
agg_png(paste0(dot_stem, ".png"), width = 450 / 25.4, height = 195 / 25.4,
  units = "in", res = 600)
print(p_dot)
dev.off()

writeLines(c(
  "# Stage 85 GSE176171 Myeloid/DC publication figures",
  "",
  "- Discovery and clustering were performed independently from CAP.",
  "- Original clusters 0+1 and 3+8 were merged after donor-blocked edgeR specificity audits.",
  "- No cluster was excluded: the low-feature Cluster 12 retained coherent granulocyte markers.",
  "- UMAP uses the locked Stage 21 within-cohort Harmony coordinates; coordinates were not recomputed after label merging.",
  "- DotPlot was recomputed from original integer UMI counts.",
  "- Dot size is raw UMI detection percentage; colour is gene-wise scaled mean log1p CPM.",
  "- Output: R/ggplot2, Arial, editable SVG and 600-dpi PNG."
), file.path(OUT_DIR, "stage85_methods_and_figure_record_v1.md"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "stage85_sessionInfo_v1.txt"))
cat("Stage 85 complete\n")
