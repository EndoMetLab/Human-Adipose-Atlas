#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

ROOT <- "./paired_sat_vat_independent_then_integrated_v1"
OUT_DIR <- file.path(ROOT, "analysis/65_clean_all_cell_atlas_manifest_v1")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

stage37_dir <- file.path(ROOT, "analysis/17_harmonized_broad_annotation_v1/source_data")
cap <- fread(file.path(stage37_dir, "stage37_CAP_harmonized_umap_coordinates_v1.csv.gz"))
gse <- fread(file.path(stage37_dir, "stage37_GSE176171_harmonized_umap_coordinates_v1.csv.gz"))

cap <- cap[, .(
  cell_id = as.character(cell), dataset = "CAP",
  broad_cell_type = as.character(analysis_broad_cell_type),
  sample_id = as.character(sample_id),
  original_broad_cell_type = as.character(original_broad_cell_type),
  analysis_subtype = as.character(analysis_subtype)
)]
gse <- gse[, .(
  cell_id = as.character(cell_id), dataset = "GSE176171",
  broad_cell_type = as.character(analysis_broad_cell_type),
  sample_id = as.character(library_id),
  original_broad_cell_type = as.character(original_broad_cell_type),
  analysis_subtype = as.character(analysis_subtype)
)]

read_cells <- function(path, column = "cell_id") {
  x <- fread(path, select = column)
  unique(as.character(x[[column]]))
}

read_cap_adipocyte_clean_cells <- function(path) {
  x <- fread(path, select = c("cell_id", "stage22_cluster"))
  unique(as.character(x[as.character(stage22_cluster) != "4", cell_id]))
}

clean_sets <- list(
  CAP = list(
    Adipocyte = read_cap_adipocyte_clean_cells(file.path(
      ROOT, "analysis/02_CAP_independent_discovery/Adipocyte",
      "stage22_umap_coordinates_and_metadata_v1.csv.gz"
    )),
    `Stromal/ASC` = read_cells(file.path(
      ROOT, "analysis/46_CAP_stromal_clean_reembedding_v1",
      "stage67_clean_umap_coordinates_and_metadata_v1.csv.gz"
    )),
    `Myeloid/DC` = read_cells(file.path(
      ROOT, "analysis/58_CAP_myeloid_merge_0_1_grouped_review_v1",
      "stage79_merged_umap_source_data_v1.csv.gz"
    ))
  ),
  GSE176171 = list(
    Adipocyte = read_cells(file.path(
      ROOT, "analysis/29_cohort2_adipocyte_cluster_merge_finalization_v1/source_data",
      "stage50_cohort2_adipocyte_merged_metadata_v1.csv.gz"
    )),
    `Stromal/ASC` = read_cells(file.path(
      ROOT, "analysis/47_GSE176171_stromal_clean_reembedding_v1",
      "stage68_clean_umap_coordinates_and_metadata_v1.csv.gz"
    )),
    `Myeloid/DC` = read_cells(file.path(
      ROOT, "analysis/64_GSE176171_myeloid_publication_figures_v1",
      "stage85_myeloid_umap_source_v1.csv.gz"
    ))
  )
)

apply_clean_sets <- function(x, dataset_name) {
  x[, keep_for_clean_atlas := TRUE]
  x[, selection_source := "harmonized broad annotation"]
  audit <- vector("list", 3L)
  target_types <- c("Adipocyte", "Stromal/ASC", "Myeloid/DC")
  for (i in seq_along(target_types)) {
    ct <- target_types[i]
    final_cells <- clean_sets[[dataset_name]][[ct]]
    broad_cells <- x[broad_cell_type == ct, cell_id]
    outside <- setdiff(final_cells, broad_cells)
    if (length(outside)) {
      stop(dataset_name, " ", ct, ": ", length(outside),
        " final cells are outside the harmonized broad label")
    }
    x[broad_cell_type == ct, `:=`(
      keep_for_clean_atlas = cell_id %chin% final_cells,
      selection_source = "final lineage-specific clean mask"
    )]
    audit[[i]] <- data.table(
      dataset = dataset_name, broad_cell_type = ct,
      harmonized_broad_n = length(broad_cells),
      final_clean_n = length(final_cells),
      additionally_excluded_n = length(broad_cells) - length(final_cells)
    )
  }
  list(data = x, audit = rbindlist(audit))
}

cap_result <- apply_clean_sets(cap, "CAP")
gse_result <- apply_clean_sets(gse, "GSE176171")
manifest_all <- rbindlist(list(cap_result$data, gse_result$data), use.names = TRUE)
audit <- rbindlist(list(cap_result$audit, gse_result$audit))

if (anyDuplicated(manifest_all[, paste(dataset, cell_id, sep = "__")])) {
  stop("Duplicated dataset-prefixed cell IDs in all-cell manifest")
}

manifest <- manifest_all[keep_for_clean_atlas == TRUE]
manifest[, cell_key := paste0(dataset, "__", cell_id)]
setcolorder(manifest, c(
  "cell_key", "cell_id", "dataset", "broad_cell_type", "sample_id",
  "selection_source", "original_broad_cell_type", "analysis_subtype"
))
fwrite(manifest, file.path(OUT_DIR, "stage86_clean_all_cell_manifest_v1.csv.gz"),
  compress = "gzip")
fwrite(audit, file.path(OUT_DIR, "stage86_lineage_clean_mask_audit_v1.csv"))

summary <- manifest[, .(n_nuclei = .N), by = .(dataset, broad_cell_type)]
summary[, dataset_total := sum(n_nuclei), by = dataset]
summary[, fraction := n_nuclei / dataset_total]
setorder(summary, dataset, -n_nuclei)
fwrite(summary, file.path(OUT_DIR, "stage86_clean_all_cell_composition_v1.csv"))

overall <- data.table(
  metric = c(
    "Stage 37 retained nuclei", "Final clean atlas nuclei",
    "Additional lineage-QC exclusions"
  ),
  CAP = c(nrow(cap), manifest[dataset == "CAP", .N],
    nrow(cap) - manifest[dataset == "CAP", .N]),
  GSE176171 = c(nrow(gse), manifest[dataset == "GSE176171", .N],
    nrow(gse) - manifest[dataset == "GSE176171", .N])
)
overall[, combined := CAP + GSE176171]
fwrite(overall, file.path(OUT_DIR, "stage86_clean_all_cell_overall_audit_v1.csv"))

writeLines(c(
  "# Stage 86 clean all-cell atlas manifest",
  "",
  "- Broad labels originate from the harmonized Stage 37 annotation.",
  "- Adipocyte, Stromal/ASC and Myeloid/DC cells are restricted to their final lineage-specific clean sets.",
  "- CAP adipocyte Cluster 4 (low-feature nuclei) is physically excluded from the clean atlas, as specified by the Stage 42 annotation audit.",
  "- Other broad cell types retain the Stage 37 harmonized cell set.",
  "- Cell identifiers are dataset-prefixed before cross-cohort merging.",
  "- This manifest controls cell inclusion only; raw integer counts remain the expression source."
), file.path(OUT_DIR, "stage86_methods_and_manifest_record_v1.md"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "stage86_sessionInfo_v1.txt"))
cat("Stage 86 complete: ", nrow(manifest), " nuclei\n", sep = "")
