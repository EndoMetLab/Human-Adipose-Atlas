ROOT <- "./paired_sat_vat_independent_then_integrated_v1"
COORD_FILE <- file.path(
  ROOT,
  paste0(
    "analysis/20_independent_subtype_annotation_refresh_v1/source_data/",
    "stage40_gse176171_stromal_asc_refreshed_subtype_umap_v1_coordinates_v1.csv.gz"
  )
)
EXCLUSION_FILE <- file.path(
  ROOT,
  paste0(
    "analysis/31_gse176171_stromal_cluster9_audit_v1/source_data/",
    "stage52_cluster9_primary_exclusion_barcodes_v1.csv"
  )
)
OUT_DIR <- file.path(
  ROOT,
  "analysis/32_gse176171_stromal_primary_exclusion_v1"
)
FIG_DIR <- file.path(OUT_DIR, "figures")
SOURCE_DIR <- file.path(OUT_DIR, "source_data")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(SOURCE_DIR, recursive = TRUE, showWarnings = FALSE)

coords <- read.csv(gzfile(COORD_FILE), stringsAsFactors = FALSE)
exclude <- read.csv(EXCLUSION_FILE, stringsAsFactors = FALSE)

coords$cluster <- as.character(coords$cluster)
coords$primary_analysis_include <- !(
  coords$cell_id_stage37 %in% exclude$cell_id
)
coords$primary_exclusion_reason <- ifelse(
  coords$primary_analysis_include,
  "",
  "cluster9_mixed_stromal_immune_endothelial_signal"
)

stopifnot(
  sum(!coords$primary_analysis_include) == 611L,
  all(coords$cluster[!coords$primary_analysis_include] == "9")
)

filtered <- coords[
  coords$primary_analysis_include,
  ,
  drop = FALSE
]
stopifnot(
  nrow(filtered) == 29959L,
  !"9" %in% filtered$cluster
)

mask_con <- gzfile(
  file.path(
    SOURCE_DIR,
    "stage53_gse176171_stromal_primary_analysis_mask_v1.csv.gz"
  ),
  open = "wt"
)
write.csv(
  coords[, c(
    "cell_id_stage37",
    "cluster",
    "primary_analysis_include",
    "primary_exclusion_reason"
  )],
  mask_con,
  row.names = FALSE
)
close(mask_con)

filtered_con <- gzfile(
  file.path(
    SOURCE_DIR,
    "stage53_gse176171_stromal_primary_metadata_filtered_v1.csv.gz"
  ),
  open = "wt"
)
write.csv(filtered, filtered_con, row.names = FALSE)
close(filtered_con)

write.csv(
  data.frame(
    metric = c(
      "input_nuclei",
      "excluded_cluster9_nuclei",
      "retained_primary_nuclei",
      "excluded_fraction"
    ),
    value = c(
      nrow(coords),
      sum(!coords$primary_analysis_include),
      nrow(filtered),
      mean(!coords$primary_analysis_include)
    )
  ),
  file.path(
    SOURCE_DIR,
    "stage53_exclusion_summary_v1.csv"
  ),
  row.names = FALSE
)

cluster_counts <- as.data.frame(
  table(filtered$cluster),
  stringsAsFactors = FALSE
)
names(cluster_counts) <- c("original_cluster", "n_nuclei_retained")
cluster_counts <- cluster_counts[
  order(as.integer(cluster_counts$original_cluster)),
  ,
  drop = FALSE
]
write.csv(
  cluster_counts,
  file.path(
    SOURCE_DIR,
    "stage53_retained_cluster_counts_v1.csv"
  ),
  row.names = FALSE
)

centroid_x <- aggregate(
  UMAP_1 ~ cluster,
  data = filtered,
  FUN = median
)
centroid_y <- aggregate(
  UMAP_2 ~ cluster,
  data = filtered,
  FUN = median
)
centroids <- merge(
  centroid_x,
  centroid_y,
  by = "cluster",
  sort = FALSE
)
centroids <- centroids[
  order(as.integer(centroids$cluster)),
  ,
  drop = FALSE
]

cluster_levels <- centroids$cluster
cluster_colours <- setNames(
  grDevices::hcl.colors(
    length(cluster_levels),
    palette = "Dark 3"
  ),
  cluster_levels
)

draw_filtered_umap <- function() {
  par(
    family = "Arial",
    mar = c(4.2, 4.4, 5.3, 1.0),
    xaxs = "i",
    yaxs = "i"
  )
  x_range <- range(filtered$UMAP_1, finite = TRUE)
  y_range <- range(filtered$UMAP_2, finite = TRUE)
  x_pad <- diff(x_range) * 0.055
  y_pad <- diff(y_range) * 0.065
  plot(
    NA,
    xlim = x_range + c(-x_pad, x_pad),
    ylim = y_range + c(-y_pad, y_pad),
    asp = 1,
    axes = FALSE,
    xlab = "",
    ylab = "",
    bty = "n"
  )
  points(
    filtered$UMAP_1,
    filtered$UMAP_2,
    pch = 16,
    cex = 0.24,
    col = grDevices::adjustcolor(
      cluster_colours[filtered$cluster],
      alpha.f = 0.90
    )
  )
  axis(1, labels = FALSE, tick = FALSE, lwd = 1.05)
  axis(2, labels = FALSE, tick = FALSE, lwd = 1.05)
  mtext("UMAP 1", side = 1, line = 2.0, font = 2)
  mtext("UMAP 2", side = 2, line = 2.1, font = 2)
  mtext(
    "Discovery cohort 2 Stromal/ASC clusters",
    side = 3,
    line = 3.15,
    adj = 0,
    cex = 1.20,
    font = 2
  )
  mtext(
    "Primary-analysis view after exclusion of mixed-lineage cluster 9",
    side = 3,
    line = 1.65,
    adj = 0,
    cex = 0.84,
    col = "#444444"
  )

  x_span <- diff(x_range)
  y_span <- diff(y_range)
  for (i in seq_len(nrow(centroids))) {
    label <- centroids$cluster[i]
    x <- centroids$UMAP_1[i]
    y <- centroids$UMAP_2[i]
    box_w <- strwidth(label, cex = 0.92, font = 2) +
      x_span * 0.024
    box_h <- strheight(label, cex = 0.92, font = 2) +
      y_span * 0.032
    rect(
      x - box_w / 2,
      y - box_h / 2,
      x + box_w / 2,
      y + box_h / 2,
      col = "white",
      border = "#202020",
      lwd = 0.85
    )
    text(
      x,
      y,
      labels = label,
      cex = 0.92,
      font = 2,
      col = "#202020"
    )
  }
}

stem <- file.path(
  FIG_DIR,
  "stage53_gse176171_stromal_primary_filtered_umap_v1"
)
grDevices::svg(
  paste0(stem, ".svg"),
  width = 145 / 25.4,
  height = 112 / 25.4,
  family = "Arial",
  bg = "white"
)
draw_filtered_umap()
dev.off()

grDevices::png(
  paste0(stem, ".png"),
  width = 145 / 25.4,
  height = 112 / 25.4,
  units = "in",
  res = 600,
  type = "cairo",
  family = "Arial",
  bg = "white"
)
draw_filtered_umap()
dev.off()

writeLines(
  c(
    "# Stage 53 GSE176171 Stromal/ASC primary exclusion",
    "",
    "## Locked action",
    "",
    "- Excluded all 611 nuclei assigned to original independent cluster 9.",
    "- Retained 29,959 nuclei for primary Stromal/ASC analyses.",
    "- The raw matrix and original cluster assignments remain unchanged.",
    "- Exclusion is implemented through a barcode-level primary-analysis mask.",
    "- Original cluster numbers are preserved at this review stage; clusters are not renumbered.",
    "",
    "## Required downstream use",
    "",
    "Use only rows with `primary_analysis_include == TRUE` for annotation, composition, differential expression, pathway analysis, integration, trajectory analysis, and cell-cell communication.",
    "",
    "## Reason",
    "",
    "Cluster 9 showed coherent mixed Stromal, immune, and endothelial raw-UMI programs and was classified as a contamination/doublet-risk cluster rather than a biological Stromal/ASC subtype."
  ),
  file.path(
    OUT_DIR,
    "stage53_exclusion_decision_and_methods_v1.md"
  )
)
writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "stage53_sessionInfo_v1.txt")
)

cat("Stage 53 exclusion complete\n")
cat("Input:", nrow(coords), "\n")
cat("Excluded:", sum(!coords$primary_analysis_include), "\n")
cat("Retained:", nrow(filtered), "\n")
