ROOT <- Sys.getenv("SCRNA_ROOT", unset = "./work/server")
PROJECT_LIB <- file.path(ROOT, "r_libs/stage1_stage2_v1")
if (dir.exists(PROJECT_LIB)) .libPaths(c(PROJECT_LIB, .libPaths()))

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(data.table)
  library(ggplot2)
  library(harmony)
  library(RANN)
})
if (requireNamespace("future", quietly = TRUE)) future::plan("sequential")
options(future.globals.maxSize = 200 * 1024^3)

LINEAGE <- Sys.getenv("LINEAGE", unset = "Adipocyte")
VALID_LINEAGES <- c("Adipocyte", "Stromal_ASC", "Myeloid_DC")
if (!LINEAGE %chin% VALID_LINEAGES) {
  stop("LINEAGE must be one of: ", paste(VALID_LINEAGES, collapse = ", "))
}

SEED <- 3333L
set.seed(SEED)
NFEATURES <- 3000L
N_PCS <- 50L
DIMS_USE <- 1:30
GRAPH_K <- 50L
UMAP_K <- 150L
UMAP_MIN_DIST <- 0.1

CAP_OBJECT <- file.path(
  ROOT, "objects/stage18_independent_discovery_v1/CAP_Jalkanen_2026_2725",
  "stage18_CAP_Jalkanen_2026_2725_independent_discovery_v1.seurat.rds"
)
CAP_COORD <- file.path(
  ROOT, "results/stage22_cap_independent_paired_discovery_harmony_v1",
  LINEAGE, "stage22_umap_coordinates_and_metadata_v1.csv.gz"
)
GSE_MATRIX <- file.path(ROOT, "data/GSE176171/GSE176171_Hs10X.counts.mtx.gz")
GSE_FEATURES <- file.path(
  ROOT, "data/GSE176171/GSE176171_Hs10X.counts.features.tsv.gz"
)
GSE_BARCODES <- file.path(
  ROOT, "data/GSE176171/GSE176171_Hs10X.counts.barcodes.tsv.gz"
)
GSE_COORD <- file.path(
  ROOT, "results/stage21_gse176171_independent_paired_discovery_harmony_v2",
  LINEAGE, "stage21_umap_coordinates_and_metadata_v1.csv.gz"
)
ANNOTATION_FILE <- file.path(ROOT, "scripts/independent_subtype_annotation_map_v1.tsv")
DECISION_FILE <- file.path(ROOT, "scripts/stage29_annotation_validation_decision_table_v1.tsv")
MARKER_FILE <- file.path(ROOT, "scripts/stage33_shared_state_marker_modules_v1.tsv")

OUT_ROOT <- file.path(ROOT, "results/stage33_harmony_bbknn_integration_validation_v1")
OUT_DIR <- file.path(OUT_ROOT, LINEAGE)
FIG_DIR <- file.path(OUT_DIR, "figures")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
LOG_FILE <- file.path(OUT_DIR, paste0("stage33_", LINEAGE, "_harmony_prepare_v1.log"))
sink(LOG_FILE, split = TRUE)
on.exit(sink(), add = TRUE)

save_plot <- function(p, stem, width, height) {
  ggsave(
    file.path(FIG_DIR, paste0(stem, ".svg")), p,
    width = width, height = height, bg = "white"
  )
  ggsave(
    file.path(FIG_DIR, paste0(stem, ".png")), p,
    width = width, height = height, dpi = 400, bg = "white"
  )
}

aggregate_duplicate_symbols <- function(counts, symbols) {
  symbols <- trimws(as.character(symbols))
  keep <- !is.na(symbols) & nzchar(symbols)
  counts <- counts[keep, , drop = FALSE]
  symbols <- symbols[keep]
  unique_symbols <- unique(symbols)
  mapper <- sparseMatrix(
    i = match(symbols, unique_symbols),
    j = seq_along(symbols),
    x = 1,
    dims = c(length(unique_symbols), length(symbols))
  )
  out <- mapper %*% counts
  rownames(out) <- unique_symbols
  out
}

rank_auc <- function(score, target) {
  ok <- is.finite(score) & !is.na(target)
  score <- score[ok]
  target <- target[ok]
  n1 <- sum(target)
  n0 <- sum(!target)
  if (n1 < 2L || n0 < 2L) return(NA_real_)
  r <- rank(score, ties.method = "average")
  (sum(r[target]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

drop_self_neighbor <- function(nn_idx, nn_dist, k) {
  n <- nrow(nn_idx)
  out_i <- matrix(NA_integer_, nrow = n, ncol = k)
  out_d <- matrix(NA_real_, nrow = n, ncol = k)
  for (i in seq_len(n)) {
    keep <- nn_idx[i, ] != i
    ii <- nn_idx[i, keep]
    dd <- nn_dist[i, keep]
    take <- seq_len(min(k, length(ii)))
    out_i[i, take] <- ii[take]
    out_d[i, take] <- dd[take]
  }
  if (anyNA(out_i)) stop("Failed to construct complete self-excluded kNN.")
  list(idx = out_i, dist = out_d)
}

knn_metrics <- function(idx, meta, method) {
  n <- nrow(idx)
  k <- ncol(idx)
  dataset_code <- as.integer(factor(meta$dataset, levels = c("CAP", "GSE176171")))
  label_factor <- factor(meta$provisional_label)
  label_code <- as.integer(label_factor)
  neigh_dataset <- matrix(dataset_code[idx], nrow = n, ncol = k)
  neigh_label <- matrix(label_code[idx], nrow = n, ncol = k)
  own_dataset <- matrix(dataset_code, nrow = n, ncol = k)
  own_label <- matrix(label_code, nrow = n, ncol = k)
  cross <- neigh_dataset != own_dataset
  same <- neigh_label == own_label
  cross_n <- rowSums(cross)
  cross_fraction <- cross_n / k
  same_label_fraction <- rowMeans(same)
  cross_same_fraction <- ifelse(
    cross_n > 0,
    rowSums(cross & same) / cross_n,
    NA_real_
  )
  p_cap <- rowMeans(neigh_dataset == 1L)
  dataset_ilisi <- 1 / (p_cap^2 + (1 - p_cap)^2)

  common_eligible <- meta$common_eligible
  transfer_correct <- rep(NA, n)
  eligible_index <- which(common_eligible & cross_n > 0)
  for (i in eligible_index) {
    z <- neigh_label[i, cross[i, ]]
    z <- z[!is.na(z)]
    if (length(z)) {
      tab <- tabulate(z, nbins = nlevels(label_factor))
      transfer_correct[i] <- which.max(tab) == label_code[i]
    }
  }

  cell_metrics <- data.table(
    cell_key = meta$cell_key,
    method = method,
    cross_dataset_fraction = cross_fraction,
    dataset_iLISI = dataset_ilisi,
    same_label_neighbor_fraction = same_label_fraction,
    cross_dataset_same_label_fraction = cross_same_fraction,
    cross_dataset_label_transfer_correct = transfer_correct
  )
  state_metrics <- cbind(
    as.data.table(meta[, c(
      "dataset", "provisional_label", "common_eligible"
    ), drop = FALSE]),
    cell_metrics[, -c("cell_key", "method")]
  )[
    common_eligible == TRUE,
    .(
      n_cells = .N,
      median_cross_dataset_fraction = median(
        cross_dataset_fraction, na.rm = TRUE
      ),
      median_dataset_iLISI = median(dataset_iLISI, na.rm = TRUE),
      median_same_label_neighbor_fraction = median(
        same_label_neighbor_fraction, na.rm = TRUE
      ),
      median_cross_dataset_same_label_fraction = median(
        cross_dataset_same_label_fraction, na.rm = TRUE
      ),
      cross_dataset_label_transfer_accuracy = mean(
        cross_dataset_label_transfer_correct, na.rm = TRUE
      )
    ),
    by = .(dataset, state = provisional_label)
  ]
  state_metrics[, method := method]

  overall <- cell_metrics[
    meta$common_eligible,
    .(
      n_cells = .N,
      median_cross_dataset_fraction = median(
        cross_dataset_fraction, na.rm = TRUE
      ),
      median_dataset_iLISI = median(dataset_iLISI, na.rm = TRUE),
      median_same_label_neighbor_fraction = median(
        same_label_neighbor_fraction, na.rm = TRUE
      ),
      median_cross_dataset_same_label_fraction = median(
        cross_dataset_same_label_fraction, na.rm = TRUE
      ),
      cross_dataset_label_transfer_accuracy = mean(
        cross_dataset_label_transfer_correct, na.rm = TRUE
      )
    )
  ]
  overall[, method := method]
  list(cell = cell_metrics, state = state_metrics, overall = overall)
}

cat("Stage 33 Harmony/BBKNN preparation\n")
cat("Lineage:", LINEAGE, "\n")
cat("Independent labels are locked; depot is not corrected.\n")

required <- c(
  CAP_OBJECT, CAP_COORD, GSE_MATRIX, GSE_FEATURES, GSE_BARCODES,
  GSE_COORD, ANNOTATION_FILE, DECISION_FILE, MARKER_FILE
)
missing <- required[!file.exists(required)]
if (length(missing)) stop("Missing files: ", paste(missing, collapse = "; "))

annotation <- fread(ANNOTATION_FILE)
annotation[, cluster := as.character(cluster)]
decision <- fread(DECISION_FILE)
decision[, cluster := as.character(cluster)]
annotation <- merge(
  annotation,
  decision[, .(
    dataset, lineage, cluster, stage29_decision, downstream_eligibility
  )],
  by = c("dataset", "lineage", "cluster"),
  all.x = TRUE,
  sort = FALSE
)
annotation[
  is.na(downstream_eligibility),
  downstream_eligibility := fifelse(confidence == "low", "sensitivity_only", "eligible")
]
annotation <- annotation[lineage == LINEAGE]
label_counts <- annotation[, uniqueN(dataset), by = provisional_label]
common_labels <- label_counts[V1 == 2L, provisional_label]

cat("Reading retained-cell metadata\n")
cap_meta <- fread(CAP_COORD)
gse_meta <- fread(GSE_COORD)
cap_meta <- cap_meta[, .(
  original_cell_id = as.character(cell_id),
  dataset = "CAP",
  library_id = as.character(library_id),
  donor_id = as.character(donor_id_curated),
  depot = fifelse(depot == "visceral", "VAT", "SAT"),
  independent_cluster = as.character(stage22_cluster)
)]
gse_meta <- gse_meta[, .(
  original_cell_id = as.character(cell_id),
  dataset = "GSE176171",
  library_id = as.character(library_id),
  donor_id = as.character(donor_id_curated),
  depot = fifelse(
    depot %chin% c("omental_visceral", "visceral"), "VAT", "SAT"
  ),
  independent_cluster = as.character(stage21_cluster)
)]
cap_meta[, `:=`(
  cell_key = paste0("CAP__", original_cell_id),
  batch_id = paste0("CAP__", donor_id)
)]
gse_meta[, `:=`(
  cell_key = paste0("GSE176171__", original_cell_id),
  batch_id = paste0("GSE176171__", donor_id)
)]
meta <- rbindlist(list(cap_meta, gse_meta), use.names = TRUE)
meta <- merge(
  meta,
  annotation[, .(
    dataset, independent_cluster = cluster, provisional_label,
    confidence, downstream_eligibility
  )],
  by = c("dataset", "independent_cluster"),
  all.x = TRUE,
  sort = FALSE
)
if (anyNA(meta$provisional_label)) stop("Annotation join failed.")
meta[, common_eligible := (
  provisional_label %chin% common_labels &
    downstream_eligibility == "eligible"
)]
setorder(meta, dataset, original_cell_id)

cat("Reading CAP expression matrix\n")
cap_source <- readRDS(CAP_OBJECT)
DefaultAssay(cap_source) <- "RNA"
cap_rows <- meta[dataset == "CAP"]
if (length(setdiff(cap_rows$original_cell_id, colnames(cap_source)))) {
  stop("CAP retained cells missing from source object.")
}
cap_counts <- LayerData(cap_source[["RNA"]], layer = "counts")[
  , cap_rows$original_cell_id, drop = FALSE
]
colnames(cap_counts) <- cap_rows$cell_key
rm(cap_source)
gc()

cat("Reading GSE176171 expression matrix\n")
gse_rows <- meta[dataset == "GSE176171"]
gse_barcodes <- fread(GSE_BARCODES, header = FALSE)[[1]]
gse_features <- fread(GSE_FEATURES, header = FALSE)
gse_index <- match(gse_rows$original_cell_id, gse_barcodes)
if (anyNA(gse_index)) stop("GSE176171 retained cells missing from matrix.")
gse_full <- readMM(gzfile(GSE_MATRIX))
gse_counts <- gse_full[, gse_index, drop = FALSE]
rm(gse_full, gse_barcodes, gse_index)
gc()
gse_counts <- aggregate_duplicate_symbols(gse_counts, gse_features[[2]])
colnames(gse_counts) <- gse_rows$cell_key

common_genes <- sort(intersect(rownames(cap_counts), rownames(gse_counts)))
if (length(common_genes) < 10000L) stop("Too few common genes.")
cap_counts <- cap_counts[common_genes, , drop = FALSE]
gse_counts <- gse_counts[common_genes, , drop = FALSE]
counts <- cbind(cap_counts, gse_counts)
counts <- counts[, meta$cell_key, drop = FALSE]
rm(cap_counts, gse_counts)
gc()

cat("Computing raw-expression marker module audit\n")
marker_cfg <- fread(MARKER_FILE)[lineage == LINEAGE]
library_size <- Matrix::colSums(counts)
marker_rows <- list()
for (i in seq_len(nrow(marker_cfg))) {
  state <- marker_cfg$state[i]
  genes_requested <- strsplit(marker_cfg$markers[i], ";", fixed = TRUE)[[1]]
  genes_used <- intersect(genes_requested, rownames(counts))
  if (!length(genes_used)) next
  x <- as.matrix(counts[genes_used, , drop = FALSE])
  x <- log1p(sweep(x, 2, library_size / 1e4, "/"))
  score <- colMeans(x)
  for (dataset_value in c("CAP", "GSE176171")) {
    use <- meta$dataset == dataset_value & meta$downstream_eligibility == "eligible"
    target <- meta$provisional_label[use] == state
    marker_rows[[length(marker_rows) + 1L]] <- data.table(
      lineage = LINEAGE,
      state = state,
      dataset = dataset_value,
      genes_requested = paste(genes_requested, collapse = ";"),
      genes_used = paste(genes_used, collapse = ";"),
      n_target = sum(target),
      n_reference = sum(!target),
      marker_module_auc = rank_auc(score[use], target),
      median_target = median(score[use][target], na.rm = TRUE),
      median_reference = median(score[use][!target], na.rm = TRUE),
      median_difference = median(score[use][target], na.rm = TRUE) -
        median(score[use][!target], na.rm = TRUE)
    )
  }
}
marker_audit <- rbindlist(marker_rows, fill = TRUE)
fwrite(
  marker_audit,
  file.path(OUT_DIR, "stage33_raw_expression_marker_module_audit_v1.csv")
)

cat("Selecting cohort-wise HVGs and constructing pooled PCA\n")
cap_obj <- CreateSeuratObject(
  counts = counts[, meta$dataset == "CAP", drop = FALSE],
  min.cells = 0, min.features = 0
)
cap_obj <- NormalizeData(cap_obj, verbose = FALSE)
cap_obj <- FindVariableFeatures(
  cap_obj, selection.method = "vst", nfeatures = NFEATURES, verbose = FALSE
)
cap_hvgs <- VariableFeatures(cap_obj)
rm(cap_obj)
gc()

gse_obj <- CreateSeuratObject(
  counts = counts[, meta$dataset == "GSE176171", drop = FALSE],
  min.cells = 0, min.features = 0
)
gse_obj <- NormalizeData(gse_obj, verbose = FALSE)
gse_obj <- FindVariableFeatures(
  gse_obj, selection.method = "vst", nfeatures = NFEATURES, verbose = FALSE
)
gse_hvgs <- VariableFeatures(gse_obj)
rm(gse_obj)
gc()

features_use <- sort(unique(c(cap_hvgs, gse_hvgs)))
feature_audit <- data.table(
  gene = features_use,
  CAP_HVG = features_use %chin% cap_hvgs,
  GSE176171_HVG = features_use %chin% gse_hvgs
)
fwrite(feature_audit, file.path(OUT_DIR, "stage33_independent_hvg_union_v1.csv"))

obj <- CreateSeuratObject(counts = counts, min.cells = 0, min.features = 0)
meta_df <- as.data.frame(meta)[
  match(colnames(obj), meta$cell_key),
  setdiff(names(meta), "cell_key"),
  drop = FALSE
]
rownames(meta_df) <- colnames(obj)
obj <- AddMetaData(obj, metadata = meta_df)
rm(meta_df)
rm(counts)
gc()
obj <- NormalizeData(obj, verbose = FALSE)
obj <- ScaleData(obj, features = features_use, verbose = FALSE)
obj <- RunPCA(
  obj, features = features_use, npcs = N_PCS,
  seed.use = SEED, verbose = FALSE
)
pca <- Embeddings(obj, "pca")[, DIMS_USE, drop = FALSE]

cat("Exporting PCA input for official Python BBKNN\n")
pca_export <- as.data.table(pca, keep.rownames = "cell_key")
setnames(pca_export, old = names(pca_export)[-1], new = paste0("PC", DIMS_USE))
pca_export <- merge(
  as.data.table(meta), pca_export, by = "cell_key", all.x = TRUE, sort = FALSE
)
fwrite(
  pca_export,
  file.path(OUT_DIR, "stage33_pca_metadata_for_bbknn_v1.csv.gz"),
  compress = "gzip"
)

cat("Running Harmony benchmark arm\n")
obj <- RunHarmony(
  object = obj,
  group.by.vars = "batch_id",
  reduction.use = "pca",
  dims.use = seq_len(N_PCS),
  reduction.save = "harmony",
  assay.use = "RNA",
  verbose = TRUE
)
harmony_embedding <- Embeddings(obj, "harmony")[, DIMS_USE, drop = FALSE]
harmony_nn_raw <- RANN::nn2(
  data = harmony_embedding,
  query = harmony_embedding,
  k = GRAPH_K + 1L,
  searchtype = "standard"
)
harmony_nn <- drop_self_neighbor(
  harmony_nn_raw$nn.idx, harmony_nn_raw$nn.dists, GRAPH_K
)
rm(harmony_nn_raw)
metric_result <- knn_metrics(harmony_nn$idx, as.data.frame(meta), "Harmony")
fwrite(
  metric_result$cell,
  file.path(OUT_DIR, "stage33_harmony_cell_level_knn_metrics_v1.csv.gz"),
  compress = "gzip"
)
fwrite(
  metric_result$state,
  file.path(OUT_DIR, "stage33_harmony_state_level_knn_metrics_v1.csv")
)
fwrite(
  metric_result$overall,
  file.path(OUT_DIR, "stage33_harmony_overall_knn_metrics_v1.csv")
)

obj <- FindNeighbors(
  obj, reduction = "harmony", dims = DIMS_USE,
  k.param = GRAPH_K, verbose = FALSE
)
obj <- FindClusters(
  obj, resolution = 0.6, random.seed = SEED, verbose = FALSE
)
cluster_col <- grep("_snn_res\\.0\\.6$", colnames(obj[[]]), value = TRUE)
if (!length(cluster_col)) stop("Harmony diagnostic cluster column not found.")
obj$harmony_diagnostic_cluster <- as.character(obj[[tail(cluster_col, 1)]][, 1])
obj <- RunUMAP(
  obj, reduction = "harmony", dims = DIMS_USE,
  n.neighbors = UMAP_K, min.dist = UMAP_MIN_DIST,
  seed.use = SEED, return.model = FALSE, verbose = FALSE
)
umap <- as.data.table(Embeddings(obj, "umap"), keep.rownames = "cell_key")
setnames(umap, old = names(umap)[2:3], new = c("UMAP_1", "UMAP_2"))
harmony_export <- merge(
  as.data.table(meta),
  umap,
  by = "cell_key",
  all.x = TRUE,
  sort = FALSE
)
harmony_export[, diagnostic_cluster := obj$harmony_diagnostic_cluster[
  match(cell_key, colnames(obj))
]]
fwrite(
  harmony_export,
  file.path(OUT_DIR, "stage33_harmony_coordinates_and_metadata_v1.csv.gz"),
  compress = "gzip"
)

plot_dt <- copy(harmony_export)
plot_dt[, state_display := fifelse(
  common_eligible, provisional_label, "Other eligible/unsupported"
)]
point_size <- if (nrow(plot_dt) > 70000) 0.18 else 0.24
p_dataset <- ggplot(plot_dt, aes(UMAP_1, UMAP_2, color = dataset)) +
  geom_point(size = point_size, alpha = 0.65) +
  scale_color_manual(values = c(CAP = "#3975B8", GSE176171 = "#D45A45")) +
  coord_equal() +
  theme_classic(base_family = "Arial", base_size = 11) +
  theme(legend.position = "right") +
  labs(title = paste0(LINEAGE, ": Harmony"), color = "Cohort")
save_plot(p_dataset, "stage33_harmony_umap_by_cohort_v1", 8.2, 6.2)

p_state <- ggplot(plot_dt, aes(UMAP_1, UMAP_2, color = state_display)) +
  geom_point(size = point_size, alpha = 0.65) +
  coord_equal() +
  theme_classic(base_family = "Arial", base_size = 10) +
  theme(
    legend.position = "right",
    legend.text = element_text(size = 8)
  ) +
  labs(title = paste0(LINEAGE, ": locked states in Harmony space"), color = "State")
save_plot(p_state, "stage33_harmony_umap_by_locked_state_v1", 11.0, 6.5)

summary_dt <- data.table(
  lineage = LINEAGE,
  CAP_cells = sum(meta$dataset == "CAP"),
  GSE176171_cells = sum(meta$dataset == "GSE176171"),
  common_genes = length(common_genes),
  hvg_union = length(features_use),
  pca_dims = paste0(min(DIMS_USE), ":", max(DIMS_USE)),
  harmony_batch_key = "dataset_nested_donor",
  harmony_graph_k = GRAPH_K,
  bbknn_planned_batch_key = "dataset_nested_donor",
  bbknn_planned_neighbors_within_batch = 3L,
  depot_used_as_batch_covariate = FALSE,
  independent_labels_locked = TRUE
)
fwrite(summary_dt, file.path(OUT_DIR, "stage33_harmony_prepare_summary_v1.csv"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "stage33_R_sessionInfo_v1.txt"))
cat("Stage 33 Harmony preparation completed successfully\n")
