ROOT <- "./paired_sat_vat_independent_then_integrated_v1"
QC_FILE <- file.path(
  ROOT,
  "analysis/41_CAP_stromal_cluster9_quality_audit_v1",
  "stage62_cap_stromal_cell_level_qc_mask_v1.csv.gz"
)
MARKER_SUMMARY_FILE <- file.path(
  ROOT,
  "analysis/38_CAP_stromal_marker_specificity_audit_v1",
  "stage59_pairwise_marker_summary_v1.csv"
)
DOT_SOURCE_FILE <- file.path(
  ROOT,
  "analysis/42_CAP_stromal_marker_dotplot_without_cluster9_v1",
  "stage63_filtered_dotplot_source_v1.csv"
)
MARKER_PANEL_FILE <- file.path(
  ROOT,
  "analysis/42_CAP_stromal_marker_dotplot_without_cluster9_v1",
  "stage63_marker_panel_v1.csv"
)
MASK_DIR <- file.path(
  ROOT, "analysis/43_CAP_stromal_final_low_complexity_mask_v1"
)
PLOT_DIR <- file.path(
  ROOT, "analysis/44_CAP_stromal_publication_dotplot_v1"
)
FIG_DIR <- file.path(PLOT_DIR, "figures")
dir.create(MASK_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

qc <- read.csv(gzfile(QC_FILE), stringsAsFactors = FALSE)
marker_summary <- read.csv(MARKER_SUMMARY_FILE, stringsAsFactors = FALSE)

donor_medians <- aggregate(
  cbind(nCount, nFeature) ~ donor + cluster,
  data = qc[qc$cluster %in% c(1, 3), ],
  FUN = median
)
cluster1 <- donor_medians[donor_medians$cluster == 1, ]
cluster3 <- donor_medians[donor_medians$cluster == 3, ]
donor_audit <- merge(
  cluster1[, c("donor", "nCount", "nFeature")],
  cluster3[, c("donor", "nCount", "nFeature")],
  by = "donor",
  suffixes = c("_cluster1", "_cluster3")
)
donor_audit$nCount_difference_3_minus_1 <-
  donor_audit$nCount_cluster3 - donor_audit$nCount_cluster1
donor_audit$nFeature_difference_3_minus_1 <-
  donor_audit$nFeature_cluster3 - donor_audit$nFeature_cluster1

pair_1_3 <- marker_summary[
  (marker_summary$cluster_a == 1 & marker_summary$cluster_b == 3) |
    (marker_summary$cluster_a == 3 & marker_summary$cluster_b == 1),
]
cluster3_strong_markers <- if (pair_1_3$cluster_a == 3) {
  pair_1_3$n_strong_a
} else {
  pair_1_3$n_strong_b
}
criteria <- data.frame(
  criterion = c(
    "No strong exclusive marker versus Cluster 1",
    "Median nFeature lower than Cluster 1 in all donors",
    "Median nCount lower than Cluster 1 in all donors"
  ),
  passed = c(
    cluster3_strong_markers == 0,
    all(donor_audit$nFeature_difference_3_minus_1 < 0),
    all(donor_audit$nCount_difference_3_minus_1 < 0)
  )
)
exclude_cluster3 <- all(criteria$passed)
excluded_clusters <- c(9, if (exclude_cluster3) 3)

qc$downstream_keep_final <- !qc$cluster %in% excluded_clusters
qc$final_exclusion_reason <- ""
qc$final_exclusion_reason[qc$cluster == 3] <-
  "Non-exclusive low-complexity QC cluster (original Cluster 3)"
qc$final_exclusion_reason[qc$cluster == 9] <-
  "Non-exclusive low-complexity QC cluster (original Cluster 9)"

write.csv(
  criteria,
  file.path(MASK_DIR, "stage64_cluster3_exclusion_criteria_v1.csv"),
  row.names = FALSE
)
write.csv(
  donor_audit,
  file.path(MASK_DIR, "stage64_cluster3_minus_cluster1_donor_qc_v1.csv"),
  row.names = FALSE
)
mask_con <- gzfile(
  file.path(MASK_DIR, "stage64_cap_stromal_final_cell_mask_v1.csv.gz"),
  open = "wt"
)
write.csv(qc, mask_con, row.names = FALSE)
close(mask_con)
excluded_con <- gzfile(
  file.path(MASK_DIR, "stage64_excluded_barcodes_clusters3_9_v1.csv.gz"),
  open = "wt"
)
write.csv(
  qc[!qc$downstream_keep_final, c(
    "cell_id", "cluster", "final_exclusion_reason"
  )],
  excluded_con,
  row.names = FALSE
)
close(excluded_con)

writeLines(
  c(
    "# Stage 64 final CAP Stromal/ASC low-complexity mask",
    "",
    paste0("- Cluster 3 exclusion criteria passed: ", exclude_cluster3, "."),
    paste0("- Cluster 3 nuclei excluded: ", sum(qc$cluster == 3), "."),
    paste0("- Cluster 9 nuclei excluded: ", sum(qc$cluster == 9), "."),
    paste0("- Total excluded: ", sum(!qc$downstream_keep_final), "."),
    paste0("- Retained for subtype analysis: ", sum(qc$downstream_keep_final), "."),
    "- The retained count matrix contains no mitochondrial genes; percent.mt was not used.",
    "- Original cluster IDs remain in source tables and were not renumbered.",
    "- Publication figures omit numeric cluster IDs."
  ),
  file.path(MASK_DIR, "stage64_final_low_complexity_decision_v1.md")
)

dot <- read.csv(DOT_SOURCE_FILE, stringsAsFactors = FALSE)
panel <- read.csv(MARKER_PANEL_FILE, stringsAsFactors = FALSE)
dot$original_cluster <- as.integer(sub(" \\|.*$", "", dot$id))

retained_clusters <- c(0, 1, 2, 4, 5, 6, 7, 8, 10, 11, 12, 13)
state_labels <- c(
  `0` = "BMPER/IGF1-enriched stromal state",
  `1` = "SFRP2/RORA ECM ASC",
  `2` = "CD36/CXCL14 adipogenic ASC",
  `4` = "EBF2/ADAMTS16 ASC",
  `5` = "NTN1/ITGA11 ECM ASC",
  `6` = "FMO2/ABCA9 adipogenic ASC",
  `7` = "KIF21A/SOX6 stromal state",
  `8` = "Immediate-early activated ASC",
  `10` = "PLXNA4/VEGFC guidance-associated stromal",
  `11` = "EPHA3/PTCH2 ASC",
  `12` = "HAS1/UGDH activated ASC (donor-skewed)",
  `13` = "CNTN4/NTM neural-associated stromal (donor-skewed)"
)
group_labels <- c(
  `0` = "BMPER/\nIGF1",
  `1` = "ECM ASC 1",
  `2` = "Adipogenic ASC 1",
  `4` = "EBF2/ADAMTS16",
  `5` = "ECM ASC 2",
  `6` = "Adipogenic ASC 2",
  `7` = "KIF21A/SOX6",
  `8` = "Activated",
  `10` = "Guidance",
  `11` = "EPHA3/PTCH2",
  `12` = "HAS1/UGDH*",
  `13` = "CNTN4/NTM*"
)

panel <- panel[panel$cluster %in% retained_clusters, ]
panel$cluster <- factor(panel$cluster, levels = retained_clusters)
panel <- panel[order(panel$cluster), ]
gene_order <- panel$gene
gene_owner <- as.character(panel$cluster)

dot <- dot[
  dot$original_cluster %in% retained_clusters &
    dot$features.plot %in% gene_order,
]
dot$plot_x <- match(dot$features.plot, gene_order)
dot$plot_y <- match(
  dot$original_cluster,
  rev(retained_clusters)
)

pal <- grDevices::colorRampPalette(
  c("#EEEEEE", "#E7B27E", "#D77C32", "#A43B2F")
)(101)
colour_min <- -1.5
colour_max <- 2.5
colour_index <- round(
  100 * (
    pmin(colour_max, pmax(colour_min, dot$avg.exp.scaled)) - colour_min
  ) / (colour_max - colour_min)
) + 1

draw_plot <- function() {
  nr <- length(retained_clusters)
  ng <- length(gene_order)
  par(
    family = "Arial",
    mar = c(8.6, 24.0, 4.1, 2.0),
    xaxs = "i",
    yaxs = "i"
  )
  plot(
    NA,
    xlim = c(0.3, ng + 8.2),
    ylim = c(0.3, nr + 1.65),
    axes = FALSE,
    xlab = "",
    ylab = "",
    bty = "n"
  )
  axis(
    2,
    at = seq_len(nr),
    labels = unname(state_labels[rev(as.character(retained_clusters))]),
    las = 1,
    tick = FALSE,
    cex.axis = 0.83,
    font.axis = 2
  )
  text(
    seq_len(ng),
    rep(0.08, ng),
    labels = gene_order,
    srt = 55,
    adj = c(1, 1),
    xpd = NA,
    cex = 0.70,
    font = 2
  )

  runs <- rle(gene_owner)
  ends <- cumsum(runs$lengths)
  starts <- c(1, head(ends, -1) + 1)
  for (j in seq_along(starts)) {
    if (j > 1) {
      abline(v = starts[j] - 0.5, col = "#D2D2D2", lwd = 0.8)
    }
    rect(
      starts[j] - 0.45,
      nr + 0.55,
      ends[j] + 0.45,
      nr + 1.17,
      col = "#F3F3F3",
      border = "#BDBDBD"
    )
    text(
      mean(c(starts[j], ends[j])),
      nr + 0.86,
      labels = unname(group_labels[runs$values[j]]),
      cex = 0.59,
      font = 2
    )
  }

  points(
    dot$plot_x,
    dot$plot_y,
    pch = 16,
    cex = 0.08 + 1.35 * sqrt(pmax(0, dot$pct.exp) / 100),
    col = pal[colour_index]
  )
  title(
    "Stromal/ASC marker expression across annotated states",
    adj = 0,
    cex.main = 1.18,
    font.main = 2,
    line = 2.55
  )

  lx <- ng + 1.25
  ly <- nr * 0.76
  pct_breaks <- c(10, 25, 50, 75)
  text(
    lx, ly + 0.55, "Nuclei expressed",
    adj = 0, cex = 0.72, font = 2
  )
  points(
    rep(lx + 0.25, length(pct_breaks)),
    ly - seq_along(pct_breaks) * 0.66,
    pch = 16,
    cex = 0.08 + 1.35 * sqrt(pct_breaks / 100),
    col = "#303030"
  )
  text(
    rep(lx + 1.1, length(pct_breaks)),
    ly - seq_along(pct_breaks) * 0.66,
    paste0(pct_breaks, "%"),
    adj = 0,
    cex = 0.66
  )

  colour_breaks <- c(-1, 0, 1, 2)
  colour_break_index <- round(
    100 * (colour_breaks - colour_min) / (colour_max - colour_min)
  ) + 1
  cy <- ly - 3.45
  text(
    lx, cy + 0.42, "Scaled expression",
    adj = 0, cex = 0.72, font = 2
  )
  points(
    rep(lx + 0.25, length(colour_breaks)),
    cy - seq_along(colour_breaks) * 0.60,
    pch = 16,
    cex = 1.03,
    col = pal[colour_break_index]
  )
  text(
    rep(lx + 1.1, length(colour_breaks)),
    cy - seq_along(colour_breaks) * 0.60,
    colour_breaks,
    adj = 0,
    cex = 0.66
  )
  text(
    ng + 7.7,
    0.60,
    "* donor-skewed sensitivity state",
    adj = 1,
    cex = 0.62,
    col = "#555555"
  )
}

stem <- file.path(
  FIG_DIR,
  "stage65_CAP_stromal_publication_marker_dotplot_v1"
)
svg(
  paste0(stem, ".svg"),
  width = 20,
  height = 7.1,
  family = "Arial",
  bg = "white"
)
draw_plot()
dev.off()
png(
  paste0(stem, ".png"),
  width = 20,
  height = 7.1,
  units = "in",
  res = 600,
  type = "cairo",
  family = "Arial",
  bg = "white"
)
draw_plot()
dev.off()

write.csv(
  dot,
  file.path(PLOT_DIR, "stage65_publication_dotplot_source_v1.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(
    original_cluster = retained_clusters,
    publication_label = unname(state_labels[as.character(retained_clusters)])
  ),
  file.path(PLOT_DIR, "stage65_original_cluster_to_publication_label_v1.csv"),
  row.names = FALSE
)
writeLines(
  c(
    "# Stage 65 publication marker DotPlot",
    "",
    "- Original clusters 3 and 9 were excluded as non-exclusive low-complexity QC groups.",
    "- Cluster numbers were not reassigned.",
    "- Numeric IDs are omitted from the publication figure.",
    "- Original IDs remain in the source-data mapping table.",
    "- Asterisks denote donor-skewed sensitivity states."
  ),
  file.path(PLOT_DIR, "stage65_figure_methods_v1.md")
)
writeLines(
  capture.output(sessionInfo()),
  file.path(PLOT_DIR, "sessionInfo.txt")
)

cat("Stage 64/65 local R workflow complete\n")
