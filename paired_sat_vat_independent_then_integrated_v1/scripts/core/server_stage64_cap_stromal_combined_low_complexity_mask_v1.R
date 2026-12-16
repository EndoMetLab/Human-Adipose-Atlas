ROOT <- Sys.getenv("SCRNA_ROOT", unset = "./work/server")
suppressPackageStartupMessages(library(data.table))

IN_QC <- file.path(
  ROOT,
  "results/stage62_cap_stromal_cluster9_quality_audit_v1",
  "stage62_cap_stromal_cell_level_qc_mask_v1.csv.gz"
)
MARKER_SUMMARY <- file.path(
  ROOT,
  "results/stage59_cap_stromal_marker_specificity_audit_v1",
  "stage59_pairwise_marker_summary_v1.csv"
)
OUT_DIR <- file.path(
  ROOT,
  "results/stage64_cap_stromal_combined_low_complexity_mask_v1"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

qc <- fread(IN_QC)
marker_summary <- fread(MARKER_SUMMARY)

donor_summary <- qc[cluster %chin% c("1", "3"), .(
  n_nuclei = .N,
  median_nCount = median(nCount),
  median_nFeature = median(nFeature)
), by = .(donor, cluster)]
wide <- dcast(
  donor_summary,
  donor ~ cluster,
  value.var = c("n_nuclei", "median_nCount", "median_nFeature")
)
wide[, nCount_difference_3_minus_1 := median_nCount_3 - median_nCount_1]
wide[, nFeature_difference_3_minus_1 :=
  median_nFeature_3 - median_nFeature_1]

pair_1_3 <- marker_summary[
  (cluster_a == "1" & cluster_b == "3") |
    (cluster_a == "3" & cluster_b == "1")
]
cluster3_no_exclusive_marker <- nrow(pair_1_3) == 1L &&
  if (pair_1_3$cluster_a == "3") {
    pair_1_3$n_strong_a == 0
  } else {
    pair_1_3$n_strong_b == 0
  }

criteria <- data.table(
  criterion = c(
    "Cluster 3 has no strong exclusive marker versus Cluster 1",
    "Cluster 3 median nFeature is lower in every donor",
    "Cluster 3 median nCount is lower in every donor"
  ),
  passed = c(
    cluster3_no_exclusive_marker,
    all(wide$nFeature_difference_3_minus_1 < 0),
    all(wide$nCount_difference_3_minus_1 < 0)
  )
)
exclude_cluster3 <- all(criteria$passed)
excluded_clusters <- c("9", if (exclude_cluster3) "3")

qc[, downstream_keep_stage64 := !cluster %chin% excluded_clusters]
qc[, stage64_exclusion_reason := fifelse(
  cluster == "3",
  paste0(
    "CAP Stromal/ASC Cluster 3: non-exclusive low-complexity QC cluster; ",
    "mitochondrial fraction unavailable in retained count matrix"
  ),
  fifelse(
    cluster == "9",
    paste0(
      "CAP Stromal/ASC Cluster 9: non-exclusive low-complexity QC cluster; ",
      "mitochondrial fraction unavailable in retained count matrix"
    ),
    ""
  )
)]

fwrite(
  criteria,
  file.path(OUT_DIR, "stage64_cluster3_exclusion_criteria_v1.csv")
)
fwrite(
  wide,
  file.path(OUT_DIR, "stage64_cluster3_minus_cluster1_donor_qc_v1.csv")
)
fwrite(
  qc[, .(
    cell_id, cluster, donor, depot, nCount, nFeature, percent_mt,
    downstream_keep_stage64, stage64_exclusion_reason
  )],
  file.path(OUT_DIR, "stage64_cap_stromal_final_cell_mask_v1.csv.gz")
)
fwrite(
  qc[!downstream_keep_stage64, .(
    cell_id, original_cluster = cluster, exclusion_reason = stage64_exclusion_reason
  )],
  file.path(OUT_DIR, "stage64_excluded_barcodes_clusters3_9_v1.csv.gz")
)

writeLines(
  c(
    "# Stage 64 final CAP Stromal/ASC low-complexity mask",
    "",
    paste0("- Cluster 3 exclusion criteria passed: ", exclude_cluster3, "."),
    paste0("- Cluster 3 nuclei excluded: ", sum(qc$cluster == "3"), "."),
    paste0("- Cluster 9 nuclei excluded: ", sum(qc$cluster == "9"), "."),
    paste0("- Total nuclei excluded: ", sum(!qc$downstream_keep_stage64), "."),
    paste0("- Nuclei retained for subtype analysis: ", sum(qc$downstream_keep_stage64), "."),
    "- Original cluster IDs are retained in source tables and are not renumbered.",
    "- Publication figures omit numeric cluster IDs and display biological state labels."
  ),
  file.path(OUT_DIR, "stage64_final_low_complexity_decision_v1.md")
)
writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "sessionInfo.txt")
)
cat("Stage 64 complete\n")
print(criteria)
