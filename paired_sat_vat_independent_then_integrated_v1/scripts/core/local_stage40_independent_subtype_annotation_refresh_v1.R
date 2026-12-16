#!/usr/bin/env Rscript

.libPaths(c(
  "./work/r_libs",
  .libPaths()
))

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scattermore)
  library(svglite)
  library(ragg)
})

ROOT <- "./paired_sat_vat_independent_then_integrated_v1"
ANALYSIS_ROOT <- file.path(ROOT, "analysis")
OUT_DIR <- file.path(
  ANALYSIS_ROOT,
  "20_independent_subtype_annotation_refresh_v1"
)
FIG_DIR <- file.path(OUT_DIR, "figures")
SOURCE_DIR <- file.path(OUT_DIR, "source_data")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(SOURCE_DIR, recursive = TRUE, showWarnings = FALSE)

OLD_MAP_FILE <- file.path(
  ANALYSIS_ROOT,
  "08_independent_subtype_annotation_v1",
  "independent_subtype_annotation_map_v1.tsv"
)
OLD_EVIDENCE_FILE <- file.path(
  ANALYSIS_ROOT,
  "08_independent_subtype_annotation_v1",
  "source_data",
  "stage28_independent_subtype_annotation_evidence_table_v1.csv"
)
DECISION_FILE <- file.path(
  ANALYSIS_ROOT,
  "09_independent_raw_count_annotation_validation_v1",
  "stage29_annotation_validation_decision_table_v1.tsv"
)

specs <- data.table(
  dataset = c("CAP", "GSE176171"),
  cohort_display = c("Discovery cohort 1", "Discovery cohort 2"),
  stage_dir = c(
    "02_CAP_independent_discovery",
    "01_GSE176171_independent_discovery"
  ),
  prefix = c("stage22", "stage21"),
  cluster_col = c("stage22_cluster", "stage21_cluster"),
  mask_file = c(
    "stage37_CAP_harmonized_umap_coordinates_v1.csv.gz",
    "stage37_GSE176171_harmonized_umap_coordinates_v1.csv.gz"
  ),
  mask_id_col = c("cell", "cell_id")
)

lineages <- c("Adipocyte", "Stromal_ASC", "Myeloid_DC")
lineage_display <- c(
  "Adipocyte" = "Adipocyte",
  "Stromal_ASC" = "Stromal/ASC",
  "Myeloid_DC" = "Myeloid/DC"
)
lineage_target <- c(
  "Adipocyte" = "Adipocyte",
  "Stromal_ASC" = "Stromal/ASC",
  "Myeloid_DC" = "Myeloid/DC"
)

annotation_map <- fread(OLD_MAP_FILE)
annotation_map[, cluster := as.character(cluster)]
annotation_map[, original_provisional_label := provisional_label]
annotation_map[
  provisional_label == "Neural-adhesion adipocyte",
  `:=`(
    provisional_label = "GRIA4/NRCAM-high adipocyte",
    rationale = paste0(
      "Marker-first label: GRIA4;NRCAM;ABLIM3;TBX15;PCDH7. ",
      "Neural-adhesion-associated interpretation remains provisional."
    )
  )
]

decisions <- fread(DECISION_FILE)
decisions[, cluster := as.character(cluster)]
decisions[
  provisional_label == "Neural-adhesion adipocyte",
  provisional_label := "GRIA4/NRCAM-high adipocyte"
]
decisions <- decisions[, .(
  dataset,
  lineage,
  cluster,
  stage29_decision,
  downstream_eligibility,
  objective_basis
)]

annotation_map <- merge(
  annotation_map,
  decisions,
  by = c("dataset", "lineage", "cluster"),
  all.x = TRUE,
  sort = FALSE
)
annotation_map[
  is.na(stage29_decision) & confidence == "high",
  `:=`(
    stage29_decision = "retain_provisional",
    downstream_eligibility = "eligible_pending_cross_cohort_review"
  )
]
annotation_map[
  is.na(stage29_decision) & confidence == "moderate",
  `:=`(
    stage29_decision = "retain_review",
    downstream_eligibility = "sensitivity_only"
  )
]
annotation_map[
  is.na(stage29_decision) & confidence == "low",
  `:=`(
    stage29_decision = "exclude_from_primary_claims",
    downstream_eligibility = "exclude_from_claims"
  )
]
annotation_map[
  is.na(objective_basis),
  objective_basis := rationale
]
annotation_map[, label_present_in_both_cohorts := uniqueN(dataset) == 2L,
  by = .(lineage, provisional_label)
]

old_evidence <- fread(OLD_EVIDENCE_FILE)
old_evidence[, cluster := as.character(cluster)]
evidence_keep <- intersect(
  c(
    "dataset", "lineage", "cluster", "top_markers", "marker_count",
    "paired_logFC_vat_minus_sat", "paired_edgeR_FDR",
    "paired_direction", "n_pairs", "dominant_library_fraction",
    "dominant_donor_fraction", "interpretation_support_pass"
  ),
  names(old_evidence)
)
old_evidence <- old_evidence[, ..evidence_keep]

audit_list <- list()
coordinate_list <- list()
cluster_count_list <- list()

for (i in seq_len(nrow(specs))) {
  sp <- specs[i]
  mask_path <- file.path(
    ANALYSIS_ROOT,
    "17_harmonized_broad_annotation_v1",
    "source_data",
    sp$mask_file
  )
  mask <- fread(
    mask_path,
    select = c(sp$mask_id_col, "analysis_broad_cell_type")
  )
  setnames(mask, sp$mask_id_col, "cell_id_stage37")

  for (lin in lineages) {
    coord_path <- file.path(
      ANALYSIS_ROOT,
      sp$stage_dir,
      lin,
      paste0(
        sp$prefix,
        "_umap_coordinates_and_metadata_v1.csv.gz"
      )
    )
    coords <- fread(coord_path)
    coord_id_col <- if ("cell_id" %in% names(coords)) {
      "cell_id"
    } else if ("cell" %in% names(coords)) {
      "cell"
    } else {
      stop("No cell ID column in ", coord_path)
    }
    setnames(coords, coord_id_col, "cell_id_stage37")
    setnames(coords, sp$cluster_col, "cluster")
    coords[, cluster := as.character(cluster)]

    target_ids <- mask[
      analysis_broad_cell_type == lineage_target[[lin]],
      cell_id_stage37
    ]
    overlap_n <- sum(coords$cell_id_stage37 %chin% target_ids)
    overlap_fraction <- overlap_n / nrow(coords)
    mask_recovery_fraction <- overlap_n / length(target_ids)

    audit_list[[paste(sp$dataset, lin, sep = "_")]] <- data.table(
      dataset = sp$dataset,
      cohort_display = sp$cohort_display,
      lineage = lin,
      independent_coordinate_cells = nrow(coords),
      stage37_target_cells = length(target_ids),
      overlapping_cells = overlap_n,
      coordinate_overlap_fraction = overlap_fraction,
      stage37_mask_recovery_fraction = mask_recovery_fraction,
      coordinate_id_column = coord_id_col
    )

    if (overlap_n == 0L) {
      stop(
        "No barcode overlap between independent coordinates and Stage 37 mask: ",
        sp$dataset, " ", lin
      )
    }

    coords <- coords[cell_id_stage37 %chin% target_ids]
    coords[, `:=`(
      dataset = sp$dataset,
      cohort_display = sp$cohort_display,
      lineage = lin
    )]
    amap <- annotation_map[dataset == sp$dataset & lineage == lin]
    coords <- merge(
      coords,
      amap,
      by = c("dataset", "lineage", "cluster"),
      all.x = TRUE,
      sort = FALSE
    )
    if (anyNA(coords$provisional_label)) {
      stop("Missing refreshed annotation: ", sp$dataset, " ", lin)
    }

    coordinate_list[[paste(sp$dataset, lin, sep = "_")]] <- coords
    cluster_count_list[[paste(sp$dataset, lin, sep = "_")]] <- coords[, .(
      n_cells_after_stage37_mask = .N,
      n_donors_after_stage37_mask = if (
        "donor_id_curated" %in% names(coords)
      ) uniqueN(donor_id_curated) else NA_integer_,
      n_libraries_after_stage37_mask = if (
        "library_id" %in% names(coords)
      ) uniqueN(library_id) else NA_integer_
    ), by = .(
      dataset, cohort_display, lineage, cluster,
      provisional_label, original_provisional_label,
      confidence, interpretation_class,
      stage29_decision, downstream_eligibility
    )]
  }
}

audit <- rbindlist(audit_list, fill = TRUE)
fwrite(
  audit,
  file.path(
    SOURCE_DIR,
    "stage40_stage37_mask_overlap_audit_v1.csv"
  )
)

counts <- rbindlist(cluster_count_list, fill = TRUE)
updated_table <- merge(
  annotation_map,
  counts,
  by = c(
    "dataset", "lineage", "cluster", "provisional_label",
    "original_provisional_label", "confidence",
    "interpretation_class", "stage29_decision",
    "downstream_eligibility"
  ),
  all.x = TRUE,
  sort = FALSE
)
updated_table <- merge(
  updated_table,
  old_evidence,
  by = c("dataset", "lineage", "cluster"),
  all.x = TRUE,
  sort = FALSE
)
updated_table[, dataset_order := match(dataset, c("CAP", "GSE176171"))]
updated_table[, lineage_order := match(lineage, lineages)]
updated_table[, cluster_order := as.integer(cluster)]
setorder(updated_table, dataset_order, lineage_order, cluster_order)
updated_table[, c(
  "dataset_order", "lineage_order", "cluster_order"
) := NULL]

fwrite(
  updated_table,
  file.path(
    SOURCE_DIR,
    "stage40_independent_subtype_annotation_table_v1.csv"
  )
)
fwrite(
  annotation_map,
  file.path(
    SOURCE_DIR,
    "stage40_independent_subtype_annotation_map_v1.tsv"
  ),
  sep = "\t"
)

status_summary <- updated_table[, .(
  clusters = .N,
  nuclei = sum(n_cells_after_stage37_mask, na.rm = TRUE),
  high_confidence = sum(confidence == "high"),
  moderate_confidence = sum(confidence == "moderate"),
  low_confidence = sum(confidence == "low"),
  primary_eligible = sum(
    downstream_eligibility %chin% c(
      "eligible",
      "eligible_with_sensitivity",
      "eligible_pending_cross_cohort_review"
    )
  ),
  review_or_sensitivity = sum(
    downstream_eligibility == "sensitivity_only"
  ),
  excluded_from_claims = sum(
    downstream_eligibility == "exclude_from_claims"
  )
), by = .(dataset, cohort_display, lineage)]
fwrite(
  status_summary,
  file.path(OUT_DIR, "stage40_annotation_status_summary_v1.csv")
)

palette <- grDevices::hcl.colors(
  max(updated_table[, uniqueN(provisional_label), by = lineage]$V1),
  palette = "Dark 3"
)

save_plot <- function(plot, stem, width_mm = 178, height_mm = 108) {
  svglite::svglite(
    file.path(FIG_DIR, paste0(stem, ".svg")),
    width = width_mm / 25.4,
    height = height_mm / 25.4,
    bg = "white"
  )
  print(plot)
  dev.off()
  ragg::agg_png(
    file.path(FIG_DIR, paste0(stem, ".png")),
    width = width_mm / 25.4,
    height = height_mm / 25.4,
    units = "in",
    res = 600,
    background = "white"
  )
  print(plot)
  dev.off()
}

for (key in names(coordinate_list)) {
  coords <- coordinate_list[[key]]
  ds <- unique(coords$dataset)
  lin <- unique(coords$lineage)
  cohort_name <- unique(coords$cohort_display)
  label_levels <- annotation_map[
    dataset == ds & lineage == lin
  ][order(as.integer(cluster)), unique(provisional_label)]
  coords[, provisional_label := factor(
    provisional_label,
    levels = label_levels
  )]
  label_palette <- setNames(
    palette[seq_along(label_levels)],
    label_levels
  )
  centroids <- coords[, .(
    UMAP_1 = median(UMAP_1),
    UMAP_2 = median(UMAP_2)
  ), by = .(cluster, provisional_label)]

  p <- ggplot(
    coords,
    aes(UMAP_1, UMAP_2, colour = provisional_label)
  ) +
    scattermore::geom_scattermore(
      pointsize = 4.0,
      pixels = c(2600, 2000),
      alpha = 0.92
    ) +
    geom_label(
      data = centroids,
      aes(UMAP_1, UMAP_2, label = cluster),
      inherit.aes = FALSE,
      family = "Arial",
      size = 3.0,
      fontface = "bold",
      linewidth = 0.22,
      label.padding = grid::unit(0.9, "mm"),
      fill = "white",
      colour = "#202020"
    ) +
    scale_colour_manual(values = label_palette, drop = TRUE) +
    coord_equal() +
    labs(
      title = paste(cohort_name, lineage_display[[lin]], "subtypes"),
      subtitle = paste0(
        "Independent clustering; Stage 37 broad-cell mask; ",
        "marker-first annotation"
      ),
      x = "UMAP 1",
      y = "UMAP 2",
      colour = "Candidate subtype"
    ) +
    theme_classic(base_size = 9.2, base_family = "Arial") +
    theme(
      axis.line = element_line(linewidth = 0.45, colour = "#202020"),
      axis.ticks = element_blank(),
      axis.text = element_blank(),
      axis.title = element_text(size = 10.0, face = "bold"),
      plot.title = element_text(size = 11.2, face = "bold"),
      plot.subtitle = element_text(size = 8.4, colour = "#444444"),
      legend.title = element_text(size = 9.2, face = "bold"),
      legend.text = element_text(
        size = if (length(label_levels) > 12) 7.0 else 7.7
      ),
      legend.key.height = grid::unit(
        if (length(label_levels) > 12) 3.1 else 3.7,
        "mm"
      ),
      panel.grid = element_blank(),
      plot.margin = margin(5, 7, 5, 5)
    )

  stem <- paste0(
    "stage40_",
    tolower(ds),
    "_",
    tolower(lin),
    "_refreshed_subtype_umap_v1"
  )
  save_plot(p, stem)

  fwrite(
    coords[, .(
      cell_id_stage37, UMAP_1, UMAP_2, cluster,
      provisional_label, confidence, interpretation_class,
      stage29_decision, downstream_eligibility
    )],
    file.path(
      SOURCE_DIR,
      paste0(stem, "_coordinates_v1.csv.gz")
    )
  )
}

capture.output(
  sessionInfo(),
  file = file.path(OUT_DIR, "stage40_sessionInfo_v1.txt")
)

cat("Stage 40 complete\n")
print(audit)
print(status_summary)
