ROOT <- Sys.getenv(
  "SCRNA_ADIPOSE_PROJECT",
  unset = "./paired_sat_vat_independent_then_integrated_v1"
)
WITH_AXES <- "--with-axes" %in% commandArgs(trailingOnly = TRUE)
INPUT_FILE <- file.path(
  ROOT,
  paste0(
    "analysis/27_independent_adipocyte_annotation_finalization_v1/",
    "source_data/stage48_GSE176171_final_state_umap_source_v1.csv.gz"
  )
)
OUT_DIR <- file.path(
  ROOT, "analysis/29_cohort2_adipocyte_cluster_merge_finalization_v1"
)
FIG_DIR <- file.path(OUT_DIR, "figures")
SOURCE_DIR <- file.path(OUT_DIR, "source_data")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(SOURCE_DIR, recursive = TRUE, showWarnings = FALSE)

coords <- read.csv(gzfile(INPUT_FILE), stringsAsFactors = FALSE)
coords$original_cluster <- as.character(coords$original_cluster)

crosswalk <- data.frame(
  original_cluster = as.character(0:6),
  merged_cluster = c("0", "1", "2", "3", "0", "4", "5"),
  merged_state = c(
    "NRCAM/TBX15 neural-adhesion adipocyte continuum",
    "VAT-enriched adipocyte continuum",
    "G0S2/PCK1 metabolic-stress continuum",
    "EBF2/ALDH1A1 adipocyte",
    "NRCAM/TBX15 neural-adhesion adipocyte continuum",
    "ATP1B3/CIDEA oxidative adipocyte",
    "DDB2/CDKN1A DNA-damage program"
  ),
  interpretation_level = c(
    "adipocyte_state",
    "continuum_low_specificity",
    "program_level_continuum",
    "adipocyte_state",
    "merged_boundary",
    "adipocyte_state",
    "stress_program"
  ),
  stringsAsFactors = FALSE
)

idx <- match(coords$original_cluster, crosswalk$original_cluster)
stopifnot(!anyNA(idx))
coords$merged_cluster <- crosswalk$merged_cluster[idx]
coords$merged_state <- crosswalk$merged_state[idx]
coords$interpretation_level <- crosswalk$interpretation_level[idx]

state_levels <- unique(crosswalk$merged_state)
state_palette <- setNames(
  grDevices::hcl.colors(length(state_levels), palette = "Dark 3"),
  state_levels
)

centroid_x <- aggregate(
  UMAP_1 ~ merged_cluster + merged_state,
  data = coords, FUN = median
)
centroid_y <- aggregate(
  UMAP_2 ~ merged_cluster + merged_state,
  data = coords, FUN = median
)
centroids <- merge(
  centroid_x, centroid_y,
  by = c("merged_cluster", "merged_state"),
  sort = FALSE
)
centroids <- centroids[
  order(as.integer(centroids$merged_cluster)),
  ,
  drop = FALSE
]

centroids$label_x <- centroids$UMAP_1
centroids$label_y <- centroids$UMAP_2
stress_row <- centroids$merged_cluster == "5"
centroids$label_x[stress_row] <- centroids$UMAP_1[stress_row] + 1.15
centroids$label_y[stress_row] <- centroids$UMAP_2[stress_row] + 1.15

if (WITH_AXES) {
  coords <- read.csv(gzfile(file.path(
    SOURCE_DIR, "stage50_cohort2_adipocyte_merged_metadata_v1.csv.gz"
  )), stringsAsFactors = FALSE)
  centroids <- read.csv(file.path(SOURCE_DIR, "stage50_merged_cluster_centroids_v1.csv"))
  stopifnot(all(coords$merged_state %in% state_levels))
}

draw_label_box <- function(label, anchor_x, anchor_y, label_x, label_y,
                           x_range, y_range) {
  moved <- abs(anchor_x - label_x) > 0.01 || abs(anchor_y - label_y) > 0.01
  if (moved) {
    segments(
      anchor_x, anchor_y, label_x, label_y,
      col = "#555555", lwd = 0.8
    )
  }
  width <- strwidth(label, cex = 0.92, font = 2) + diff(x_range) * 0.025
  height <- strheight(label, cex = 0.92, font = 2) + diff(y_range) * 0.035
  rect(
    label_x - width / 2, label_y - height / 2,
    label_x + width / 2, label_y + height / 2,
    col = "white", border = "#202020", lwd = 0.85
  )
  text(
    label_x, label_y, labels = label,
    cex = 0.92, font = 2, col = "#202020"
  )
}

draw_umap <- function() {
  layout(matrix(c(1, 2), nrow = 1), widths = c(1.50, 1.30))

  par(
    family = "Arial",
    mar = c(4.2, 4.3, 5.4, 0.6),
    xaxs = "i", yaxs = "i"
  )
  x_range <- range(coords$UMAP_1, finite = TRUE)
  y_range <- range(coords$UMAP_2, finite = TRUE)
  x_pad <- diff(x_range) * 0.06
  y_pad <- diff(y_range) * 0.08
  plot(
    NA,
    xlim = x_range + c(-x_pad, x_pad),
    ylim = y_range + c(-y_pad, y_pad),
    asp = 1,
    axes = FALSE,
    xlab = "", ylab = "",
    bty = "n"
  )
  points(
    coords$UMAP_1, coords$UMAP_2,
    pch = 16,
    cex = 0.24,
    col = grDevices::adjustcolor(
      state_palette[coords$merged_state],
      alpha.f = 0.92
    )
  )
  if (WITH_AXES) {
    box(bty = "l", lwd = 1.05, col = "#202020")
    limits <- par("usr")
    for (side in 1:2) {
      lim <- limits[2 * side + c(-1, 0)]
      ticks <- pretty(lim, n = 5)
      axis(side, at = ticks[ticks >= lim[1] & ticks <= lim[2]], las = 1,
           lwd = 0, lwd.ticks = 0.9, tcl = -0.25, mgp = c(3, 0.55, 0),
           cex.axis = 0.86, col = "#202020", col.axis = "#202020")
    }
  } else {
    axis(1, labels = FALSE, tick = FALSE, lwd = 1.05, col = "#202020")
    axis(2, labels = FALSE, tick = FALSE, lwd = 1.05, col = "#202020")
  }
  mtext("UMAP 1", side = 1, line = 2.1, cex = 1.08, font = 2)
  mtext("UMAP 2", side = 2, line = 2.15, cex = 1.08, font = 2)
  mtext(
    "Discovery cohort 2 adipocyte states",
    side = 3, line = 3.25, adj = 0,
    cex = 1.25, font = 2
  )
  mtext(
    "Clusters 0 and 4 merged after specificity and neighborhood audit",
    side = 3, line = 1.75, adj = 0,
    cex = 0.86, col = "#444444"
  )

  for (i in seq_len(nrow(centroids))) {
    draw_label_box(
      centroids$merged_cluster[i],
      centroids$UMAP_1[i],
      centroids$UMAP_2[i],
      centroids$label_x[i],
      centroids$label_y[i],
      x_range,
      y_range
    )
  }

  par(family = "Arial", mar = c(4.2, 0.8, 5.4, 0.5))
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1))
  text(
    0.02, 0.82, labels = "Candidate state/program",
    adj = c(0, 0.5), cex = 1.1, font = 2
  )
  legend(
    x = 0.02, y = 0.76,
    legend = c(
      "NRCAM/TBX15 neural-adhesion continuum",
      "VAT-enriched continuum",
      "G0S2/PCK1 metabolic-stress continuum",
      "EBF2/ALDH1A1 adipocyte",
      "ATP1B3/CIDEA oxidative adipocyte",
      "DDB2/CDKN1A DNA-damage program"
    ),
    col = state_palette[state_levels],
    pch = 16,
    pt.cex = 1.05,
    cex = 0.79,
    y.intersp = 1.25,
    x.intersp = 0.75,
    bty = "n",
    xpd = NA
  )
}

stem <- file.path(
  FIG_DIR, if (WITH_AXES) "stage50_cohort2_adipocyte_umap_with_axes_v1"
  else "stage50_cohort2_adipocyte_merged_cluster_umap_v1"
)
if (WITH_AXES) {
  svglite::svglite(paste0(stem, ".svg"), width = 190 / 25.4, height = 112 / 25.4,
                   system_fonts = list(sans = "Arial"), bg = "white")
} else {
  grDevices::svg(paste0(stem, ".svg"), width = 190 / 25.4, height = 112 / 25.4,
                 family = "Arial", bg = "white")
}
draw_umap()
dev.off()

grDevices::png(
  paste0(stem, ".png"),
  width = 190 / 25.4,
  height = 112 / 25.4,
  units = "in",
  res = 600,
  type = "cairo",
  family = "Arial",
  bg = "white"
)
draw_umap()
dev.off()

if (!WITH_AXES) {
  write.csv(
    crosswalk,
    file.path(SOURCE_DIR, "stage50_original_to_merged_cluster_crosswalk_v1.csv"),
    row.names = FALSE
  )
  write.csv(
    centroids,
    file.path(SOURCE_DIR, "stage50_merged_cluster_centroids_v1.csv"),
    row.names = FALSE
  )
  con <- gzfile(
    file.path(SOURCE_DIR, "stage50_cohort2_adipocyte_merged_metadata_v1.csv.gz"),
    open = "wt"
  )
  write.csv(coords, con, row.names = FALSE)
  close(con)
}

cluster_counts <- aggregate(
  UMAP_1 ~ merged_cluster + merged_state,
  data = coords,
  FUN = length
)
names(cluster_counts)[names(cluster_counts) == "UMAP_1"] <- "n_nuclei"
write.csv(
  cluster_counts,
  file.path(SOURCE_DIR, "stage50_merged_cluster_counts_v1.csv"),
  row.names = FALSE
)

writeLines(
  c(
    "# Stage 50 cohort 2 adipocyte cluster merge finalization",
    "",
    "## Locked decision",
    "",
    "- Original clusters 0 and 4 are merged into merged cluster 0.",
    "- Remaining original clusters are consecutively renumbered:",
    "  original 1->1, 2->2, 3->3, 5->4, and 6->5.",
    "- Original cluster identifiers remain in the metadata for auditability.",
    "- Merged cluster 5 is interpreted as a DNA-damage program rather than a fully discrete adipocyte type.",
    "",
    "## Downstream rule",
    "",
    "Use `merged_cluster` and `merged_state` for composition, differential expression, pathway, and integration analyses. Retain `original_cluster` only for sensitivity analyses."
  ),
  file.path(OUT_DIR, "stage50_merge_decision_and_methods_v1.md")
)

cat("Stage 50 cohort 2 cluster merge finalization complete\n")
