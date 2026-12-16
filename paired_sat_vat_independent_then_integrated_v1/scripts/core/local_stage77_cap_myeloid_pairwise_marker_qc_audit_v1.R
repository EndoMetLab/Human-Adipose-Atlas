#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(SeuratObject)
  library(edgeR)
})

ROOT <- "."
PROJECT_ROOT <- file.path(ROOT, "paired_sat_vat_independent_then_integrated_v1")
OUT_DIR <- file.path(
  PROJECT_ROOT, "analysis/56_CAP_myeloid_pairwise_marker_qc_audit_v1"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

OBJECT_FILE <- file.path(
  ROOT, "CAP_Jalkanen_2026_2725",
  "public-anndata-project_830_1_mkRO5PryuL5WVlBmn2_ti_2725.rds"
)
META_FILE <- file.path(
  PROJECT_ROOT, "analysis/02_CAP_independent_discovery/Myeloid_DC",
  "stage22_umap_coordinates_and_metadata_v1.csv.gz"
)
GENE_MAP_FILE <- file.path(
  ROOT, "analysis_local_v1/server_logs/snRNA_gene_id_harmonization_v1",
  "cap_feature_mapping_v1.csv"
)

comparisons <- data.table(
  comparison = c(
    "0_vs_1", "0_vs_3", "1_vs_3",
    "2_vs_7", "1_vs_7", "5_vs_12", "4_vs_12"
  ),
  ident_1 = c("0", "0", "1", "2", "1", "5", "4"),
  ident_2 = c("1", "3", "3", "7", "7", "12", "12")
)
target_clusters <- unique(c(comparisons$ident_1, comparisons$ident_2))

canonicalize_cap_id <- function(x) {
  sub("^.*__(Jalkanen_unpubl_[^_]+_.*)$", "\\1", as.character(x))
}

cat("Reading CAP object\n")
obj <- readRDS(OBJECT_FILE)
if (!inherits(obj, "Seurat")) {
  stop("Expected a Seurat object; found ", paste(class(obj), collapse = ";"))
}
meta <- fread(META_FILE)
meta[, cluster := as.character(stage22_cluster)]
meta <- meta[cluster %chin% target_clusters]

object_cells <- colnames(obj)
object_canonical <- canonicalize_cap_id(object_cells)
meta[, canonical_id := canonicalize_cap_id(cell_id)]
meta[, object_index := match(canonical_id, object_canonical)]
match_audit <- data.table(
  stage22_target_cells = nrow(meta),
  matched_cells = sum(!is.na(meta$object_index)),
  match_fraction = mean(!is.na(meta$object_index)),
  duplicated_object_canonical_ids = sum(duplicated(object_canonical)),
  duplicated_stage22_canonical_ids = sum(duplicated(meta$canonical_id))
)
fwrite(match_audit, file.path(OUT_DIR, "stage77_cell_id_match_audit_v1.csv"))
if (match_audit$match_fraction < 0.99) {
  stop("CAP cell-ID match below 99%: ", match_audit$match_fraction)
}
meta <- meta[!is.na(object_index)]
meta[, object_cell := object_cells[object_index]]

assay_name <- if ("RNA" %in% Assays(obj)) "RNA" else DefaultAssay(obj)
cat("Extracting raw counts from assay ", assay_name, "\n", sep = "")
counts <- LayerData(
  obj, assay = assay_name, layer = "counts", cells = meta$object_cell,
  fast = FALSE
)
counts <- counts[, meta$object_cell, drop = FALSE]
rm(obj)
gc(verbose = FALSE)

raw_ncount <- Matrix::colSums(counts)
raw_nfeature <- Matrix::colSums(counts > 0)
meta[, `:=`(
  raw_nCount = as.numeric(raw_ncount[object_cell]),
  raw_nFeature = as.numeric(raw_nfeature[object_cell])
)]
qc_by_cluster <- meta[, .(
  n_cells = .N,
  median_nCount = median(raw_nCount),
  median_nFeature = median(raw_nFeature),
  q10_nFeature = as.numeric(quantile(raw_nFeature, 0.10)),
  q90_nFeature = as.numeric(quantile(raw_nFeature, 0.90)),
  n_libraries = uniqueN(library_id),
  min_cells_per_library = min(tabulate(factor(library_id)))
), by = cluster][order(as.integer(cluster))]
fwrite(qc_by_cluster, file.path(OUT_DIR, "stage77_cluster_qc_summary_v1.csv"))

gene_map <- fread(GENE_MAP_FILE)
feature_lookup <- data.table(
  assay_feature = rownames(counts),
  ensembl_stripped = sub("\\..*$", "", rownames(counts))
)
feature_lookup <- merge(
  feature_lookup,
  unique(gene_map[, .(ensembl_stripped, gene_symbol = feature_name)]),
  by = "ensembl_stripped", all.x = TRUE, sort = FALSE
)
feature_lookup[is.na(gene_symbol) | !nzchar(gene_symbol), gene_symbol := assay_feature]
feature_lookup <- feature_lookup[!duplicated(assay_feature)]
symbol_by_feature <- setNames(feature_lookup$gene_symbol, feature_lookup$assay_feature)

# Aggregate raw UMI counts within each library and cluster. Each library is then
# a biological block in the paired cluster-expression comparison.
meta[, pseudobulk_id := paste(library_id, cluster, sep = "__cluster_")]
pb_levels <- unique(meta$pseudobulk_id)
group_factor <- factor(meta$pseudobulk_id, levels = pb_levels)
group_matrix <- sparse.model.matrix(~ 0 + group_factor)
colnames(group_matrix) <- pb_levels
pseudobulk_counts <- counts %*% group_matrix
pb_meta <- unique(meta[, .(pseudobulk_id, library_id, cluster)])
pb_meta <- pb_meta[match(colnames(pseudobulk_counts), pseudobulk_id)]

# Sparse log-normalized values are used only for descriptive average-expression
# and detection-fraction summaries; edgeR is fitted on integer pseudobulk counts.
cell_libsize <- Matrix::colSums(counts)
cell_libsize[cell_libsize == 0] <- 1
lognorm <- counts %*% Diagonal(x = 10000 / cell_libsize)
lognorm@x <- log1p(lognorm@x)

marker_results <- vector("list", nrow(comparisons))
for (i in seq_len(nrow(comparisons))) {
  cmp <- comparisons[i]
  cat("Paired pseudobulk edgeR ", cmp$comparison, "\n", sep = "")

  keep_pb <- pb_meta$cluster %in% c(cmp$ident_1, cmp$ident_2)
  cmp_meta <- copy(pb_meta[keep_pb])
  both <- cmp_meta[, uniqueN(cluster), by = library_id][V1 == 2, library_id]
  cmp_meta <- cmp_meta[library_id %chin% both]
  cmp_counts <- pseudobulk_counts[, cmp_meta$pseudobulk_id, drop = FALSE]
  cmp_meta[, cluster_factor := factor(
    cluster, levels = c(cmp$ident_2, cmp$ident_1)
  )]
  cmp_meta[, library_factor := factor(library_id)]

  y <- DGEList(counts = cmp_counts)
  keep_gene <- filterByExpr(y, group = cmp_meta$cluster_factor)
  y <- y[keep_gene, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  design <- model.matrix(~ library_factor + cluster_factor, data = cmp_meta)
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  qlf <- glmQLFTest(fit, coef = ncol(design))
  edge <- as.data.table(topTags(qlf, n = Inf, sort.by = "none")$table,
    keep.rownames = "assay_feature")

  idx_1 <- which(meta$cluster == cmp$ident_1)
  idx_2 <- which(meta$cluster == cmp$ident_2)
  pct_1 <- Matrix::rowMeans(counts[, idx_1, drop = FALSE] > 0)
  pct_2 <- Matrix::rowMeans(counts[, idx_2, drop = FALSE] > 0)
  mean_1 <- Matrix::rowMeans(lognorm[, idx_1, drop = FALSE])
  mean_2 <- Matrix::rowMeans(lognorm[, idx_2, drop = FALSE])
  descriptive <- data.table(
    assay_feature = rownames(counts),
    pct.1 = as.numeric(pct_1),
    pct.2 = as.numeric(pct_2),
    mean_logexpr_1 = as.numeric(mean_1),
    mean_logexpr_2 = as.numeric(mean_2)
  )
  res <- merge(descriptive, edge, by = "assay_feature", all.x = TRUE, sort = FALSE)
  res[, gene := unname(symbol_by_feature[assay_feature])]
  res[, `:=`(
    comparison = cmp$comparison,
    ident_1 = cmp$ident_1,
    ident_2 = cmp$ident_2,
    detection_delta = pct.1 - pct.2,
    mean_logexpr_delta = mean_logexpr_1 - mean_logexpr_2,
    enriched_cluster = fifelse(logFC > 0, cmp$ident_1, cmp$ident_2),
    strong_marker = !is.na(FDR) & FDR < 0.05 & abs(logFC) >= 0.25 &
      abs(pct.1 - pct.2) >= 0.10 & logFC * (pct.1 - pct.2) > 0,
    n_paired_libraries = length(both)
  )]
  setcolorder(res, c(
    "comparison", "ident_1", "ident_2", "enriched_cluster", "gene",
    "assay_feature", "logFC", "pct.1", "pct.2", "detection_delta",
    "mean_logexpr_1", "mean_logexpr_2", "mean_logexpr_delta", "logCPM",
    "F", "PValue", "FDR", "strong_marker", "n_paired_libraries"
  ))
  marker_results[[i]] <- res
  fwrite(res, file.path(
    OUT_DIR, paste0("stage77_", cmp$comparison, "_paired_edgeR_v1.csv.gz")
  ), compress = "gzip")
}

all_markers <- rbindlist(marker_results, fill = TRUE)
fwrite(all_markers, file.path(
  OUT_DIR, "stage77_all_pairwise_paired_edgeR_v1.csv.gz"
), compress = "gzip")

top_markers <- all_markers[strong_marker == TRUE]
top_markers[, rank_score := abs(logFC) * abs(detection_delta)]
setorder(top_markers, comparison, enriched_cluster, -rank_score, FDR)
top_markers <- top_markers[, head(.SD, 30), by = .(comparison, enriched_cluster)]
fwrite(top_markers, file.path(
  OUT_DIR, "stage77_top30_strong_markers_by_direction_v1.csv"
))

summary <- all_markers[, {
  pos <- strong_marker & !is.na(logFC) & logFC > 0
  neg <- strong_marker & !is.na(logFC) & logFC < 0
  pos_rank <- order(-(abs(logFC[pos]) * abs(detection_delta[pos])))
  neg_rank <- order(-(abs(logFC[neg]) * abs(detection_delta[neg])))
  .(
    n_tested_genes = sum(!is.na(FDR)),
    n_strong_ident_1 = sum(pos, na.rm = TRUE),
    n_strong_ident_2 = sum(neg, na.rm = TRUE),
    top_ident_1 = paste(head(gene[pos][pos_rank], 10), collapse = ";"),
    top_ident_2 = paste(head(gene[neg][neg_rank], 10), collapse = ";"),
    n_paired_libraries = max(n_paired_libraries)
  )
}, by = .(comparison, ident_1, ident_2)]
fwrite(summary, file.path(OUT_DIR, "stage77_pairwise_marker_summary_v1.csv"))

writeLines(c(
  "# Stage 77 CAP Myeloid/DC pairwise marker and QC audit",
  "",
  "- Input: CAP original raw-count assay and Stage 22 independent Myeloid/DC cluster assignments.",
  "- Comparisons: 0 vs 1, 0 vs 3, 1 vs 3, 2 vs 7, 1 vs 7, 5 vs 12, and 4 vs 12.",
  "- Raw counts were aggregated by library and cluster without integration or downsampling.",
  "- Differential expression: paired edgeR quasi-likelihood GLM with library as a blocking factor.",
  "- Detection fractions and mean log-normalized expression were calculated at cell level for descriptive support.",
  "- Strong marker rule: FDR < 0.05, absolute paired-pseudobulk log2 fold change >= 0.25, absolute detection difference >= 0.10, and concordant fold-change/detection directions.",
  "- This donor-aware audit replaces the planned cell-level Seurat Wilcoxon test because the local Seurat binary is ABI-incompatible with the current R/Matrix versions."
), file.path(OUT_DIR, "stage77_methods_and_decision_rules_v1.md"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "stage77_sessionInfo_v1.txt"))
cat("Stage 77 complete\n")
