suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

root <- "./paired_sat_vat_independent_then_integrated_v1"
in_dir <- file.path(root, "analysis/68_final_lineage_harmony_integration_v1")
out_dir <- file.path(root, "analysis/71_stage96_postintegration_annotation_v1")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

lineages <- c("Adipocyte", "Stromal_ASC", "Myeloid_DC")
mapping <- fread(file.path(in_dir, "stage90_unified_state_mapping_v1.csv"))

scaled_entropy <- function(x) {
  p <- x[x > 0] / sum(x)
  if (length(p) <= 1L) return(0)
  -sum(p * log(p)) / log(length(p))
}

all_audit <- list()
for (lineage_id in lineages) {
  message("Auditing ", lineage_id)
  x <- fread(file.path(
    in_dir, lineage_id,
    paste0("stage89_", lineage_id, "_harmony_umap_source_v1.csv.gz")
  ))
  map_l <- mapping[lineage == lineage_id]
  setnames(map_l, "dataset", "dataset_map")
  x <- merge(
    x,
    map_l[, .(dataset_map, independent_state, unified_state)],
    by.x = c("dataset", "independent_state"),
    by.y = c("dataset_map", "independent_state"),
    all.x = TRUE,
    sort = FALSE
  )
  if (anyNA(x$unified_state)) {
    stop(lineage_id, ": missing unified-state mapping for ",
      paste(unique(x[is.na(unified_state), independent_state]), collapse = "; "))
  }

  donor_counts <- x[, .N, by = .(integrated_cluster, dataset, donor_id)]
  donor_stats <- donor_counts[, .(
    n_donors = .N,
    max_donor_fraction = max(N / sum(N)),
    median_nuclei_per_donor = as.numeric(median(N))
  ), by = integrated_cluster]

  ds_counts <- x[, .N, by = .(integrated_cluster, dataset)]
  ds_stats <- ds_counts[, .(
    n_datasets = .N,
    n_CAP = sum(N[dataset == "CAP"]),
    n_GSE176171 = sum(N[dataset == "GSE176171"]),
    dataset_entropy = scaled_entropy(N),
    max_dataset_fraction = max(N / sum(N))
  ), by = integrated_cluster]

  independent_counts <- x[, .N, by = .(integrated_cluster, dataset, independent_state)]
  setorder(independent_counts, integrated_cluster, -N, dataset, independent_state)
  independent_dom <- independent_counts[, .SD[1], by = integrated_cluster]
  independent_total <- independent_counts[, .(independent_total = sum(N)), by = integrated_cluster]
  independent_dom <- merge(independent_dom, independent_total, by = "integrated_cluster")
  independent_dom[, dominant_independent_fraction := N / independent_total]
  setnames(independent_dom,
    c("dataset", "independent_state", "N"),
    c("dominant_independent_dataset", "dominant_independent_state", "dominant_independent_n")
  )

  unified_counts <- x[, .N, by = .(integrated_cluster, unified_state)]
  setorder(unified_counts, integrated_cluster, -N, unified_state)
  unified_dom <- unified_counts[, .SD[1], by = integrated_cluster]
  unified_total <- unified_counts[, .(unified_total = sum(N)), by = integrated_cluster]
  unified_dom <- merge(unified_dom, unified_total, by = "integrated_cluster")
  unified_dom[, dominant_unified_fraction := N / unified_total]
  setnames(unified_dom,
    c("unified_state", "N"),
    c("dominant_unified_state", "dominant_unified_n")
  )

  cohort_dom <- x[, .N, by = .(integrated_cluster, dataset, unified_state)]
  cohort_total <- cohort_dom[, .(cohort_total = sum(N)), by = .(integrated_cluster, dataset)]
  setorder(cohort_dom, integrated_cluster, dataset, -N, unified_state)
  cohort_dom <- cohort_dom[, .SD[1], by = .(integrated_cluster, dataset)]
  cohort_dom <- merge(cohort_dom, cohort_total,
    by = c("integrated_cluster", "dataset"), sort = FALSE)
  cohort_dom[, cohort_dominant_fraction := N / cohort_total]
  cohort_wide <- dcast(
    cohort_dom,
    integrated_cluster ~ dataset,
    value.var = c("unified_state", "cohort_dominant_fraction", "cohort_total")
  )

  audit <- Reduce(function(a, b) merge(a, b, by = "integrated_cluster", all = TRUE),
    list(ds_stats, donor_stats, independent_dom, unified_dom, cohort_wide))
  audit[, n_nuclei := n_CAP + n_GSE176171]
  audit[, cross_cohort_same_state :=
    !is.na(unified_state_CAP) & !is.na(unified_state_GSE176171) &
    unified_state_CAP == unified_state_GSE176171]
  audit[, structural_flag := fifelse(
    max_donor_fraction > 0.50 | n_donors < 3, "donor_dominated_review",
    fifelse(max_dataset_fraction > 0.90, "single_cohort_dominant",
      fifelse(dominant_unified_fraction < 0.50, "mixed_state_review",
        fifelse(cross_cohort_same_state, "cross_cohort_concordant", "cross_cohort_discordant_review")
      )
    )
  )]
  audit[, lineage := lineage_id]
  setcolorder(audit, c(
    "lineage", "integrated_cluster", "n_nuclei", "n_CAP", "n_GSE176171",
    "n_donors", "max_donor_fraction", "dataset_entropy", "max_dataset_fraction",
    "dominant_unified_state", "dominant_unified_fraction",
    "unified_state_CAP", "cohort_dominant_fraction_CAP",
    "unified_state_GSE176171", "cohort_dominant_fraction_GSE176171",
    "cross_cohort_same_state", "structural_flag"
  ))
  audit[, cluster_order__ := as.integer(as.character(integrated_cluster))]
  setorder(audit, cluster_order__)
  audit[, cluster_order__ := NULL]
  fwrite(audit, file.path(out_dir, paste0("stage96_", lineage_id, "_integrated_cluster_audit_v1.csv")))

  plot_dt <- copy(audit)
  plot_dt[, integrated_cluster := factor(integrated_cluster,
    levels = rev(as.character(sort(as.integer(unique(integrated_cluster))))))]
  long <- melt(
    plot_dt,
    id.vars = c("integrated_cluster", "structural_flag"),
    measure.vars = c("cohort_dominant_fraction_CAP", "cohort_dominant_fraction_GSE176171"),
    variable.name = "dataset", value.name = "dominant_state_fraction"
  )
  long[, dataset := fifelse(grepl("CAP$", dataset), "CAP", "GSE176171")]
  p <- ggplot(long, aes(dataset, integrated_cluster, fill = dominant_state_fraction)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = ifelse(is.na(dominant_state_fraction), "-",
      sprintf("%.2f", dominant_state_fraction))), size = 3.3, family = "Arial") +
    scale_fill_gradient(limits = c(0, 1), low = "#F2F2F2", high = "#2166AC",
      na.value = "#FFFFFF", name = "Dominant-state\nfraction") +
    labs(x = NULL, y = "Integrated cluster",
      title = paste(gsub("_", "/", lineage_id), "post-integration state concordance")) +
    theme_classic(base_size = 12, base_family = "Arial") +
    theme(
      axis.text = element_text(size = 11, face = "bold"),
      axis.title.y = element_text(size = 12, face = "bold"),
      plot.title = element_text(size = 14, face = "bold"),
      legend.title = element_text(size = 10, face = "bold"),
      legend.text = element_text(size = 10)
    )
  ggsave(file.path(out_dir, paste0("stage96_", lineage_id, "_state_concordance_heatmap_v1.png")),
    p, width = 145, height = max(95, 7.5 * nrow(audit)), units = "mm", dpi = 600, bg = "white")
  ggsave(file.path(out_dir, paste0("stage96_", lineage_id, "_state_concordance_heatmap_v1.svg")),
    p, width = 145, height = max(95, 7.5 * nrow(audit)), units = "mm", bg = "white")
  all_audit[[lineage_id]] <- audit
}

combined <- rbindlist(all_audit, fill = TRUE)
fwrite(combined, file.path(out_dir, "stage96_all_lineages_integrated_cluster_audit_v1.csv"))
fwrite(combined[, .N, by = .(lineage, structural_flag)][order(lineage, structural_flag)],
  file.path(out_dir, "stage96_structural_flag_summary_v1.csv"))

writeLines(c(
  "# Stage 96 post-integration cluster audit", "",
  "- Harmony coordinates and integrated clusters are inherited unchanged from Stage 89.",
  "- This audit does not use corrected expression values for marker inference.",
  "- Dataset balance, donor dominance, and agreement with independently discovered states are evaluated per integrated cluster.",
  "- Raw-count marker validation is the next locked step; structural flags are diagnostic and not final subtype labels."
), file.path(out_dir, "stage96_methods_record_v1.md"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "stage96_local_sessionInfo_v1.txt"))
