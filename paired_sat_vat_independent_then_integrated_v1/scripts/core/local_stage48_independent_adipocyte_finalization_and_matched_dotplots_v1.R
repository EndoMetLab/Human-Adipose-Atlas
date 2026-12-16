suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})

ROOT <- "./paired_sat_vat_independent_then_integrated_v1"
OUT_DIR <- file.path(
  ROOT, "analysis/27_independent_adipocyte_annotation_finalization_v1"
)
FIG_DIR <- file.path(OUT_DIR, "figures")
SOURCE_DIR <- file.path(OUT_DIR, "source_data")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(SOURCE_DIR, recursive = TRUE, showWarnings = FALSE)

STAGE21_DIR <- file.path(
  ROOT, "analysis/01_GSE176171_independent_discovery/Adipocyte"
)
STAGE29_DIR <- file.path(
  ROOT, "analysis/09_independent_raw_count_annotation_validation_v1"
)
STAGE42_DIR <- file.path(
  ROOT, "analysis/21_CAP_adipocyte_annotation_specificity_audit_v1"
)
STAGE43_DIR <- file.path(
  ROOT, "analysis/22_CAP_adipocyte_raw_count_discriminative_dotplot_v1"
)
STAGE46_DIR <- file.path(
  ROOT, "analysis/25_GSE176171_adipocyte_specificity_merge_audit_v1"
)
STAGE47_DIR <- file.path(
  ROOT, "analysis/26_GSE176171_cluster2_leave_dominant_donor_out_v1"
)

theme_set(
  theme_classic(base_size = 9, base_family = "Arial") +
    theme(
      axis.title = element_text(size = 10.5, face = "bold"),
      axis.text = element_text(size = 9, face = "bold", colour = "black"),
      axis.line = element_line(linewidth = 0.45, colour = "black"),
      axis.ticks = element_line(linewidth = 0.45, colour = "black"),
      legend.title = element_text(size = 9, face = "bold"),
      legend.text = element_text(size = 8.5, face = "bold"),
      strip.text = element_text(size = 8.5, face = "bold"),
      plot.title = element_text(size = 11, face = "bold"),
      plot.subtitle = element_text(size = 8.5),
      panel.grid = element_blank()
    )
)

save_plot <- function(plot, stem, width_mm, height_mm, dpi = 600) {
  width_in <- width_mm / 25.4
  height_in <- height_mm / 25.4
  if (requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite(
      paste0(stem, ".svg"), width = width_in, height = height_in,
      system_fonts = list(Arial = "Arial")
    )
    print(plot)
    dev.off()
  } else {
    ggsave(
      paste0(stem, ".svg"), plot, width = width_in, height = height_in,
      device = "svg"
    )
  }
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(
      paste0(stem, ".png"), width = width_in, height = height_in,
      units = "in", res = dpi, background = "white"
    )
    print(plot)
    dev.off()
  } else {
    ggsave(
      paste0(stem, ".png"), plot, width = width_in, height = height_in,
      dpi = dpi, bg = "white"
    )
  }
}

gse_final <- data.table(
  original_cluster = 0:6,
  final_state = c(
    "NRCAM/TBX15 neural-adhesion adipocyte",
    "VAT-enriched adipocyte continuum",
    "G0S2/PCK1 metabolic-stress continuum",
    "EBF2/ALDH1A1 adipocyte",
    "NRCAM/TBX15 neural-adhesion adipocyte",
    "ATP1B3/CIDEA oxidative adipocyte",
    "DDB2/CDKN1A DNA-damage adipocyte"
  ),
  final_action = c(
    "retain",
    "retain_as_low_specificity_continuum",
    "retain_as_program_level_continuum",
    "retain",
    "merge_into_cluster_0",
    "retain",
    "retain_as_stress_state"
  ),
  confidence = c(
    "high", "low", "moderate", "high", "low", "high", "high"
  ),
  primary_claim_eligibility = c(
    "eligible",
    "sensitivity_only",
    "program_level_only",
    "eligible",
    "merged_boundary",
    "eligible",
    "stress_program_only"
  ),
  rationale = c(
    "NRCAM/GRIA4/TBX15/PCDH7 raw-count and donor support; SAT-enriched.",
    "VAT-enriched and adipocyte-identity positive, but lacks strict specific markers.",
    "After dominant_donor exclusion, 86.2% of remaining cells co-localize, but the receiving cluster is only 49.6% pure; G0S2/PCK1 persist whereas SAA1 is not consistently significant across neighbor pseudobulk contrasts.",
    "EBF2/ALDH1A1/VEGFC program has raw-count, neighbor-pair and donor support.",
    "Lower-feature boundary adjacent to cluster 0 with weaker neural-adhesion signal and no strict specific marker.",
    "ATP1B3/CIDEA/GPT2 oxidative program is specific and detected across donors.",
    "DDB2/CDKN1A DNA-damage program is specific and detected across donors."
  )
)
fwrite(
  gse_final,
  file.path(SOURCE_DIR, "stage48_GSE176171_adipocyte_final_annotation_v1.csv")
)

stage29 <- fread(file.path(
  STAGE29_DIR, "stage29_raw_count_marker_summary_by_cluster_v1.csv.gz"
))

gse_coords <- fread(file.path(
  STAGE21_DIR, "stage21_umap_coordinates_and_metadata_v1.csv.gz"
))
gse_coords[, original_cluster := as.integer(stage21_cluster)]
gse_coords <- merge(
  gse_coords,
  gse_final[, .(original_cluster, final_state)],
  by = "original_cluster", all.x = TRUE, sort = FALSE
)
gse_state_order <- c(
  "NRCAM/TBX15 neural-adhesion adipocyte",
  "VAT-enriched adipocyte continuum",
  "G0S2/PCK1 metabolic-stress continuum",
  "EBF2/ALDH1A1 adipocyte",
  "ATP1B3/CIDEA oxidative adipocyte",
  "DDB2/CDKN1A DNA-damage adipocyte"
)
gse_coords[, final_state := factor(final_state, levels = gse_state_order)]
fwrite(
  gse_coords,
  file.path(SOURCE_DIR, "stage48_GSE176171_final_state_umap_source_v1.csv.gz"),
  compress = "gzip"
)

gse_palette <- c(
  "NRCAM/TBX15 neural-adhesion adipocyte" = "#4477AA",
  "VAT-enriched adipocyte continuum" = "#CC6677",
  "G0S2/PCK1 metabolic-stress continuum" = "#AA3377",
  "EBF2/ALDH1A1 adipocyte" = "#228833",
  "ATP1B3/CIDEA oxidative adipocyte" = "#EE9933",
  "DDB2/CDKN1A DNA-damage adipocyte" = "#777777"
)
p_gse_umap <- ggplot(
  gse_coords, aes(UMAP_1, UMAP_2, colour = final_state)
) +
  geom_point(size = 0.28, alpha = 0.82, stroke = 0) +
  scale_colour_manual(values = gse_palette, drop = FALSE) +
  coord_equal() +
  labs(
    title = "Independent adipocyte states",
    subtitle = "Paired abdominal adipose cohort 2",
    x = "UMAP 1", y = "UMAP 2", colour = "Adipocyte state"
  ) +
  guides(colour = guide_legend(
    override.aes = list(size = 3.2, alpha = 1),
    title.position = "top"
  )) +
  theme(
    legend.position = "right",
    legend.key.height = unit(4.5, "mm"),
    plot.margin = margin(5.5, 7, 5.5, 5.5)
  )
save_plot(
  p_gse_umap,
  file.path(FIG_DIR, "stage48_cohort2_adipocyte_final_state_umap_v1"),
  185, 120
)

loo_coord <- fread(file.path(
  STAGE47_DIR, "stage47_LOO_umap_coordinates_v1.csv.gz"
))
loo_coord[, cluster2_status := ifelse(
  original_cluster == 2,
  "Original Cluster 2 nuclei",
  "Other adipocyte nuclei"
)]
loo_coord[, cluster2_status := factor(
  cluster2_status,
  levels = c("Other adipocyte nuclei", "Original Cluster 2 nuclei")
)]
fwrite(
  loo_coord,
  file.path(SOURCE_DIR, "stage48_cluster2_LOO_umap_source_v1.csv.gz"),
  compress = "gzip"
)
p_loo <- ggplot(
  loo_coord, aes(UMAP_1, UMAP_2, colour = cluster2_status)
) +
  geom_point(size = 0.26, alpha = 0.82, stroke = 0) +
  scale_colour_manual(values = c(
    "Other adipocyte nuclei" = "#D5D5D5",
    "Original Cluster 2 nuclei" = "#B2182B"
  )) +
  coord_equal() +
  labs(
    title = "Cluster 2 after dominant-donor exclusion",
    subtitle = "dominant_donor removed before HVG selection, Harmony and graph reconstruction",
    x = "UMAP 1", y = "UMAP 2", colour = NULL
  ) +
  guides(colour = guide_legend(
    override.aes = list(size = 3.2, alpha = 1)
  )) +
  theme(
    legend.position = "right",
    plot.margin = margin(5.5, 7, 5.5, 5.5)
  )
save_plot(
  p_loo,
  file.path(FIG_DIR, "stage48_cluster2_leave_dominant_donor_out_umap_v1"),
  175, 115
)

prepare_dotplot <- function(
    dot, state_order, marker_groups, subtitle, output_stem,
    height_mm) {
  marker_order <- unlist(marker_groups, use.names = FALSE)
  marker_map <- rbindlist(lapply(names(marker_groups), function(group) {
    data.table(marker_group = group, gene = marker_groups[[group]])
  }))
  dot <- merge(
    dot[gene %chin% marker_order], marker_map,
    by = "gene", all.x = TRUE
  )
  dot[, `:=`(
    state = factor(state, levels = rev(state_order)),
    gene = factor(gene, levels = marker_order),
    marker_group = factor(marker_group, levels = names(marker_groups))
  )]
  dot[, scaled_mean := as.numeric(scale(mean_log1p_cpm)), by = gene]
  dot[!is.finite(scaled_mean), scaled_mean := 0]
  fwrite(
    dot,
    file.path(SOURCE_DIR, paste0(output_stem, "_source_v1.csv"))
  )
  p <- ggplot(dot, aes(gene, state)) +
    geom_point(aes(size = pct_expr, colour = scaled_mean)) +
    facet_grid(
      cols = vars(marker_group), scales = "free_x", space = "free_x"
    ) +
    scale_size_continuous(
      name = "Percent expressed", range = c(0.6, 6.2),
      breaks = c(25, 50, 75, 100), limits = c(0, 100)
    ) +
    scale_colour_gradient2(
      name = "Scaled mean\nexpression",
      low = "#D9E6F2", mid = "#F7F7F7", high = "#B2182B",
      midpoint = 0, oob = squish
    ) +
    labs(
      title = "Adipocyte state marker support",
      subtitle = subtitle,
      x = NULL, y = NULL
    ) +
    theme(
      axis.text.x = element_text(
        angle = 45, hjust = 1, vjust = 1,
        size = 9.3, face = "bold"
      ),
      axis.text.y = element_text(size = 8.7, face = "bold"),
      strip.background = element_rect(
        fill = "#F2F2F2", colour = "#777777", linewidth = 0.35
      ),
      strip.text = element_text(size = 8.3, face = "bold"),
      legend.position = "right",
      panel.grid.major = element_line(
        colour = "#E5E5E5", linewidth = 0.25
      ),
      panel.grid.minor = element_blank(),
      plot.margin = margin(5.5, 7, 8, 5.5)
    )
  save_plot(
    p, file.path(FIG_DIR, paste0(output_stem, "_v1")),
    250, height_mm
  )
}

cap_review <- fread(file.path(
  STAGE42_DIR, "source_data",
  "stage42_CAP_adipocyte_conservative_annotation_review_v1.csv"
))
cap_stage43 <- fread(file.path(
  STAGE43_DIR, "source_data",
  "stage43_CAP_adipocyte_raw_count_discriminative_dotplot_source_v1.csv"
))
cap_state_genes <- unique(cap_stage43$gene)
cap_state_raw <- unique(cap_stage43[, .(
  cluster = as.integer(cluster), gene,
  n_cells = as.integer(n_cells),
  pct_expr = as.numeric(pct_expr),
  mean_log1p_cpm = as.numeric(mean_log1p_cpm)
)])
cap_identity_raw <- stage29[
  dataset == "CAP" & lineage == "Adipocyte" &
  gene %chin% c("ADIPOQ", "PLIN1", "PPARG", "FABP4"),
  .(
    cluster = as.integer(cluster), gene,
    n_cells = as.integer(n_cells),
    pct_expr = as.numeric(pct_expr),
    mean_log1p_cpm = as.numeric(avg_log1p_cpm)
  )
]
cap_dot <- rbindlist(
  list(cap_identity_raw, cap_state_raw), use.names = TRUE
)
cap_dot <- unique(cap_dot, by = c("cluster", "gene"))
cap_dot <- merge(
  cap_dot,
  cap_review[, .(cluster, state = conservative_label)],
  by = "cluster", all.x = TRUE, sort = FALSE
)
cap_state_order <- cap_review[order(cluster), conservative_label]
cap_marker_groups <- list(
  "Identity" = c("ADIPOQ", "PLIN1", "PPARG", "FABP4"),
  "BTNL9" = c("BTNL9", "SLC27A2"),
  "ACOT11" = c("ACOT11", "SORL1"),
  "Neural" = c("NRCAM", "TBX15", "PCDH7"),
  "IGF1" = c("IGF1", "CEACAM1", "C1QTNF7"),
  "DNA" = c("DDB2", "ZMAT3"),
  "Oxidative" = c("ATP1B3", "PGAP1", "CTH"),
  "Stress" = c("OSMR", "MT1A", "MT2A")
)
prepare_dotplot(
  cap_dot, cap_state_order, cap_marker_groups,
  "Paired abdominal adipose cohort 1",
  "stage48_cohort1_adipocyte_matched_style_dotplot",
  125
)

gse_identity <- stage29[
  dataset == "GSE176171" & lineage == "Adipocyte" &
  gene %chin% c(
    "ADIPOQ", "PLIN1", "PPARG", "FABP4",
    "NRCAM", "GRIA4", "TBX15", "PCDH7",
    "G0S2", "PCK1", "SAA1",
    "EBF2", "ALDH1A1", "VEGFC",
    "ATP1B3", "CIDEA", "GPT2",
    "DDB2", "CDKN1A"
  ),
  .(
    cluster = as.integer(cluster), gene,
    n_cells = as.integer(n_cells),
    pct_expr = as.numeric(pct_expr),
    mean_log1p_cpm = as.numeric(avg_log1p_cpm)
  )
]
gse_stage46 <- fread(file.path(
  STAGE46_DIR, "stage46_raw_count_expression_by_cluster_v1.csv.gz"
))[
  gene == "DDIT4",
  .(
    cluster = as.integer(cluster), gene,
    n_cells = as.integer(n_cells),
    pct_expr = as.numeric(pct_expr),
    mean_log1p_cpm = as.numeric(mean_log1p_cpm)
  )
]
gse_dot <- rbindlist(
  list(gse_identity, gse_stage46), use.names = TRUE
)
gse_dot <- merge(
  gse_dot,
  gse_final[, .(cluster = original_cluster, state = final_state)],
  by = "cluster", all.x = TRUE, sort = FALSE
)
gse_dot <- gse_dot[, .(
  n_cells = sum(n_cells),
  pct_expr = weighted.mean(pct_expr, n_cells),
  mean_log1p_cpm = weighted.mean(mean_log1p_cpm, n_cells)
), by = .(state, gene)]
gse_marker_groups <- list(
  "Identity" = c("ADIPOQ", "PLIN1", "PPARG", "FABP4"),
  "Neural" = c("NRCAM", "GRIA4", "TBX15", "PCDH7"),
  "Metabolic stress" = c("G0S2", "PCK1", "DDIT4", "SAA1"),
  "EBF2" = c("EBF2", "ALDH1A1", "VEGFC"),
  "Oxidative" = c("ATP1B3", "CIDEA", "GPT2"),
  "DNA" = c("DDB2", "CDKN1A")
)
prepare_dotplot(
  gse_dot, gse_state_order, gse_marker_groups,
  "Paired abdominal adipose cohort 2",
  "stage48_cohort2_adipocyte_matched_style_dotplot",
  110
)

loo_persistence <- fread(file.path(
  STAGE47_DIR, "stage47_cluster2_reclustering_persistence_v1.csv"
))
loo_markers <- fread(file.path(
  STAGE47_DIR, "stage47_cluster2_neighbor_marker_consensus_v1.csv"
))
loo_pb <- fread(file.path(
  STAGE47_DIR, "stage47_cluster2_neighbor_pseudobulk_edgeR_v1.csv.gz"
))
key_pb <- loo_pb[
  gene %chin% c("G0S2", "PCK1", "DDIT4", "SAA1")
]
fwrite(
  key_pb,
  file.path(SOURCE_DIR, "stage48_cluster2_LOO_key_pseudobulk_results_v1.csv")
)

report <- c(
  "# Adipocyte annotation: cohort 2",
  "## Cluster 2 sensitivity analysis",
  "The largest contributor accounted for 2,612 of 4,746 nuclei. We repeated feature selection, PCA, Harmony, graph clustering and UMAP after excluding this donor.",
  paste0("Fraction of the 2,134 remaining nuclei recovered together: ",
         sprintf("%.1f%%", 100 * loo_persistence$fraction_remaining_cluster2_captured),
         "; purity of the corresponding cluster: ",
         sprintf("%.1f%%", 100 * loo_persistence$fraction_best_LOO_cluster_from_original_cluster2)),
  paste0("Markers supported against all four neighbors (n = ",
         sum(loo_markers$strict_marker), "): ",
         paste(loo_markers[strict_marker == TRUE, gene], collapse = ", ")),
  "G0S2, PCK1 and DDIT4 persisted after exclusion. SAA1 was inconsistent across donor-blocked neighbor comparisons.",
  "At this stage, cluster 2 represents a metabolic-stress continuum rather than a discrete SAA1 state.",
  "Cluster 4 was merged with NRCAM/TBX15. Cluster 1 retained a provisional VAT-enriched label.",
  "Clusters 3, 5 and 6 correspond to EBF2/ALDH1A1, ATP1B3/CIDEA and DDB2/CDKN1A."
)
writeLines(
  report,
  file.path(OUT_DIR, "stage48_annotation_summary.md")
)
writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "stage48_sessionInfo_v1.txt")
)

cat("Stage 48 finalization and matched dotplots complete\n")
