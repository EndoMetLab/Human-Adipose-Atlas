ROOT <- Sys.getenv("SCRNA_ROOT", unset = "./work/server")
PROJECT_LIB <- file.path(ROOT, "r_libs/stage1_stage2_v1")
if (dir.exists(PROJECT_LIB)) .libPaths(c(PROJECT_LIB, .libPaths()))

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(data.table)
  library(edgeR)
  library(harmony)
})
if (requireNamespace("future", quietly = TRUE)) future::plan("sequential")
options(future.globals.maxSize = 200 * 1024^3)

SEED <- 2222L
set.seed(SEED)
NFEATURES <- 3000L
N_PCS <- 50L
DIMS_USE <- 1:30
GRAPH_K <- 50L
PAIR_CLUSTERS <- c("2", "5", "6", "7")
LOW_RESOLUTIONS <- c(0.1, 0.2, 0.3, 0.4)

IN_OBJ <- file.path(
  ROOT, "objects/stage18_independent_discovery_v1/CAP_Jalkanen_2026_2725",
  "stage18_CAP_Jalkanen_2026_2725_independent_discovery_v1.seurat.rds"
)
STAGE22_DIR <- file.path(
  ROOT, "results/stage22_cap_independent_paired_discovery_harmony_v1",
  "Adipocyte"
)
ORIGINAL_COORD <- file.path(
  STAGE22_DIR, "stage22_umap_coordinates_and_metadata_v1.csv.gz"
)
ORIGINAL_MARKERS <- file.path(
  STAGE22_DIR, "stage22_cluster_markers_all_v1.csv.gz"
)
OUT_DIR <- file.path(
  ROOT, "results/stage45_cap_adipocyte_cluster1_pairwise_merge_audit_v1"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
LOG_FILE <- file.path(OUT_DIR, "stage45_run_v1.log")
sink(LOG_FILE, split = TRUE)
on.exit(sink(), add = TRUE)

cat("Stage 45 CAP adipocyte Cluster 1 pairwise and merge audit\n")
cat("Loading:", IN_OBJ, "\n")
source_obj <- readRDS(IN_OBJ)
DefaultAssay(source_obj) <- "RNA"
md <- as.data.table(source_obj[[]], keep.rownames = "cell_id")

target_parent_clusters <- c("2", "5", "6", "14", "22")
cells <- md[
  as.character(stage18_cluster) %chin% target_parent_clusters,
  cell_id
]
counts <- LayerData(source_obj[["RNA"]], layer = "counts")[
  , cells, drop = FALSE
]
counts <- counts[Matrix::rowSums(counts) > 0, , drop = FALSE]
lineage_meta <- md[match(cells, cell_id)]
lineage_meta[, `:=`(
  library_id = as.character(stage18_sample_id),
  donor_id_curated = as.character(donor_id),
  depot = fifelse(
    grepl("subcutaneous", as.character(tissue), ignore.case = TRUE),
    "subcutaneous",
    fifelse(
      grepl("visceral", as.character(tissue), ignore.case = TRUE),
      "visceral", NA_character_
    )
  )
)]
if (anyNA(lineage_meta$depot)) stop("Unresolved depot labels")

meta_df <- as.data.frame(lineage_meta)
rownames(meta_df) <- meta_df$cell_id
obj <- CreateSeuratObject(
  counts = counts, meta.data = meta_df,
  min.cells = 0, min.features = 0, project = "CAP_Adipocyte_stage45"
)
rm(source_obj, meta_df, md)
gc(verbose = FALSE)
DefaultAssay(obj) <- "RNA"

cat("Rebuilding Stage 22 normalization, PCA, Harmony and graph\n")
obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(
  obj, selection.method = "vst",
  nfeatures = min(NFEATURES, nrow(obj)), verbose = FALSE
)
obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
obj <- RunPCA(
  obj, features = VariableFeatures(obj), npcs = N_PCS,
  seed.use = SEED, verbose = FALSE
)
dims_use <- DIMS_USE[DIMS_USE <= ncol(Embeddings(obj, "pca"))]
obj <- RunHarmony(
  obj, group.by.vars = "donor_id_curated",
  reduction.use = "pca", dims.use = dims_use,
  reduction.save = "harmony", project.dim = FALSE,
  plot_convergence = FALSE, verbose = TRUE
)
dims_use <- DIMS_USE[DIMS_USE <= ncol(Embeddings(obj, "harmony"))]
obj <- FindNeighbors(
  obj, reduction = "harmony", dims = dims_use,
  k.param = min(GRAPH_K, ncol(obj) - 1L), verbose = FALSE
)

cat("Restoring original Stage 22 cluster labels\n")
original <- fread(ORIGINAL_COORD)
original[, stage22_cluster := as.character(stage22_cluster)]
label_map <- setNames(original$stage22_cluster, original$cell_id)
obj$stage22_cluster <- unname(label_map[colnames(obj)])
if (anyNA(obj$stage22_cluster)) stop("Original Stage 22 labels did not match")
Idents(obj) <- obj$stage22_cluster
fwrite(
  as.data.table(table(cluster = obj$stage22_cluster)),
  file.path(OUT_DIR, "stage45_original_cluster_size_audit_v1.csv")
)

cat("Running pairwise FindMarkers\n")
original_markers <- fread(ORIGINAL_MARKERS)
cluster1_candidates <- original_markers[
  as.character(cluster) == "1"
][order(-avg_log2FC), head(gene, 100)]
pairwise_features <- unique(c(
  VariableFeatures(obj),
  cluster1_candidates
))
pairwise_features <- pairwise_features[
  pairwise_features %chin% rownames(obj)
]
fwrite(
  data.table(gene = pairwise_features),
  file.path(OUT_DIR, "stage45_pairwise_FindMarkers_feature_set_v1.csv")
)
PAIRWISE_FILE <- file.path(
  OUT_DIR, "stage45_cluster1_pairwise_FindMarkers_all_v1.csv.gz"
)
if (file.exists(PAIRWISE_FILE) && file.info(PAIRWISE_FILE)$size > 1000) {
  cat("Reusing completed pairwise FindMarkers output\n")
  pairwise_markers <- fread(PAIRWISE_FILE)
} else {
  pairwise_markers <- rbindlist(lapply(PAIR_CLUSTERS, function(ref) {
    x <- as.data.table(FindMarkers(
      obj, ident.1 = "1", ident.2 = ref,
      features = pairwise_features,
      assay = "RNA", slot = "data",
      test.use = "wilcox", only.pos = FALSE,
      min.pct = 0.05, logfc.threshold = 0,
      max.cells.per.ident = 5000, random.seed = SEED,
      verbose = FALSE
    ), keep.rownames = "gene")
    x[, `:=`(
      target_cluster = "1",
      reference_cluster = ref,
      pct_gap = pct.1 - pct.2
    )]
    x
  }), fill = TRUE)
  fwrite(pairwise_markers, PAIRWISE_FILE, compress = "gzip")
}

positive_pairwise <- pairwise_markers[
  avg_log2FC > 0 & pct_gap > 0
]
single_cell_consensus <- positive_pairwise[, .(
  comparisons_present = uniqueN(reference_cluster),
  minimum_avg_log2FC = min(avg_log2FC),
  minimum_pct_gap = min(pct_gap),
  maximum_FDR = max(p_val_adj),
  limiting_reference_by_logFC =
    reference_cluster[which.min(avg_log2FC)][1],
  limiting_reference_by_pct_gap =
    reference_cluster[which.min(pct_gap)][1]
), by = gene]
single_cell_consensus[, strict_pairwise_pass :=
  comparisons_present == length(PAIR_CLUSTERS) &
  minimum_avg_log2FC >= 0.5 &
  minimum_pct_gap >= 0.10 &
  maximum_FDR < 0.05
]
setorder(
  single_cell_consensus, -strict_pairwise_pass,
  -minimum_pct_gap, -minimum_avg_log2FC
)
fwrite(
  single_cell_consensus,
  file.path(OUT_DIR, "stage45_cluster1_pairwise_consensus_v1.csv")
)

cat("Running donor-depot blocked pseudobulk edgeR\n")
pb_meta <- as.data.table(obj[[]], keep.rownames = "cell_id")
pb_meta[, cluster := as.character(stage22_cluster)]
pb_meta[, donor_depot := paste(donor_id_curated, depot, sep = "__")]
pb_meta[, pb_group := paste(donor_depot, cluster, sep = "___")]
group_factor <- factor(pb_meta$pb_group)
membership <- sparseMatrix(
  i = seq_along(group_factor),
  j = as.integer(group_factor),
  x = 1,
  dims = c(length(group_factor), nlevels(group_factor)),
  dimnames = list(NULL, levels(group_factor))
)
pb_counts <- counts %*% membership
colnames(pb_counts) <- levels(group_factor)
cat(
  "Pseudobulk matrix:", nrow(pb_counts), "genes x",
  ncol(pb_counts), "groups; total UMI =", sum(pb_counts), "\n"
)
pb_cell_counts <- as.data.table(table(pb_group = pb_meta$pb_group))
setnames(pb_cell_counts, "N", "n_cells")
pb_group_meta <- unique(pb_meta[, .(
  pb_group, donor_depot, donor_id_curated, depot, cluster
)])
pb_group_meta <- merge(
  pb_group_meta, pb_cell_counts,
  by = "pb_group", all.x = TRUE, sort = FALSE
)
pb_group_meta[, pb_order := match(pb_group, colnames(pb_counts))]
setorder(pb_group_meta, pb_order)
pb_group_meta[, pb_order := NULL]
fwrite(
  pb_group_meta,
  file.path(OUT_DIR, "stage45_pseudobulk_group_audit_v1.csv")
)

PSEUDOBULK_FILE <- file.path(
  OUT_DIR, "stage45_cluster1_pairwise_pseudobulk_edgeR_all_v1.csv.gz"
)
pseudobulk_results <- rbindlist(lapply(PAIR_CLUSTERS, function(ref) {
  eligible_blocks <- pb_group_meta[
    cluster %chin% c("1", ref) & n_cells >= 30,
    .(n_clusters = uniqueN(cluster)),
    by = donor_depot
  ][n_clusters == 2, donor_depot]
  keep_meta <- pb_group_meta[
    donor_depot %chin% eligible_blocks &
    cluster %chin% c(ref, "1")
  ]
  keep_idx <- match(keep_meta$pb_group, colnames(pb_counts))
  cat(
    "Pseudobulk 1 vs", ref,
    ": blocks =", length(eligible_blocks),
    "; groups =", nrow(keep_meta),
    "; unmatched =", sum(is.na(keep_idx)),
    "; total UMI =",
    if (length(keep_idx) && !anyNA(keep_idx)) {
      sum(pb_counts[, keep_idx, drop = FALSE])
    } else {
      NA_real_
    },
    "\n"
  )
  if (
    length(eligible_blocks) < 3 ||
    !length(keep_idx) ||
    anyNA(keep_idx)
  ) {
    return(data.table())
  }
  y <- DGEList(
    counts = pb_counts[, keep_idx, drop = FALSE],
    samples = as.data.frame(keep_meta)
  )
  y$samples$cluster <- factor(y$samples$cluster, levels = c(ref, "1"))
  y$samples$donor_depot <- factor(y$samples$donor_depot)
  design <- model.matrix(~ donor_depot + cluster, data = y$samples)
  keep_gene <- filterByExpr(y, design = design)
  y <- y[keep_gene, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  coef_name <- grep("^cluster", colnames(design), value = TRUE)
  qlf <- glmQLFTest(fit, coef = match(coef_name, colnames(design)))
  tab <- as.data.table(topTags(qlf, n = Inf, sort.by = "none")$table,
                       keep.rownames = "gene")
  tab[, `:=`(
    target_cluster = "1",
    reference_cluster = ref,
    eligible_donor_depot_blocks = length(eligible_blocks)
  )]
  tab
}), fill = TRUE)
fwrite(
  pseudobulk_results, PSEUDOBULK_FILE,
  compress = "gzip"
)

pb_positive <- pseudobulk_results[logFC > 0]
pb_eligible_references <- unique(pseudobulk_results$reference_cluster)
pb_consensus <- pb_positive[, .(
  comparisons_present = uniqueN(reference_cluster),
  minimum_logFC = min(logFC),
  maximum_FDR = max(FDR),
  minimum_blocks = min(eligible_donor_depot_blocks),
  limiting_reference = reference_cluster[which.min(logFC)][1]
), by = gene]
pb_consensus[, strict_pseudobulk_pass :=
  comparisons_present == length(pb_eligible_references) &
  minimum_logFC >= 0.5 &
  maximum_FDR < 0.05 &
  minimum_blocks >= 6
]
setorder(
  pb_consensus, -strict_pseudobulk_pass, -minimum_logFC, maximum_FDR
)
fwrite(
  pb_consensus,
  file.path(OUT_DIR, "stage45_cluster1_pseudobulk_consensus_v1.csv")
)

combined <- merge(
  single_cell_consensus,
  pb_consensus,
  by = "gene", all = TRUE,
  suffixes = c("_single_cell", "_pseudobulk")
)
combined[, combined_strict_pass :=
  fifelse(is.na(strict_pairwise_pass), FALSE, strict_pairwise_pass) &
  fifelse(is.na(strict_pseudobulk_pass), FALSE, strict_pseudobulk_pass)
]
setorder(
  combined, -combined_strict_pass,
  -minimum_pct_gap, -minimum_logFC
)
fwrite(
  combined,
  file.path(OUT_DIR, "stage45_cluster1_combined_marker_evidence_v1.csv")
)

cat("Computing graph adjacency\n")
graph_name <- Graphs(obj)[grepl("snn", Graphs(obj), ignore.case = TRUE)][1]
if (is.na(graph_name)) stop("No SNN graph found")
snn <- obj[[graph_name]]
edges <- as.data.table(summary(snn))
clusters <- obj$stage22_cluster
edges[, `:=`(
  source_cluster = clusters[i],
  target_cluster = clusters[j]
)]
adjacency <- edges[source_cluster == "1", .(
  edge_weight = sum(x),
  edges = .N
), by = target_cluster]
adjacency[, `:=`(
  weight_fraction = edge_weight / sum(edge_weight),
  edge_fraction = edges / sum(edges)
)]
setorder(adjacency, -weight_fraction)
fwrite(
  adjacency,
  file.path(OUT_DIR, "stage45_cluster1_snn_adjacency_v1.csv")
)

cat("Running lower-resolution merge sensitivity\n")
main_cluster <- obj$stage22_cluster
resolution_crosswalk <- rbindlist(lapply(LOW_RESOLUTIONS, function(res) {
  nm <- paste0("stage45_clusters_res", gsub("\\.", "p", res))
  obj <<- FindClusters(
    obj, resolution = res, cluster.name = nm,
    random.seed = SEED, verbose = FALSE
  )
    low <- as.character(obj[[nm]][, 1])
    tab <- as.data.table(table(
      resolution = rep(res, length(main_cluster)),
      main_cluster = main_cluster,
      lower_resolution_cluster = low
  ))
  setnames(tab, "N", "n_cells")
  tab
}))
resolution_crosswalk[, fraction_of_main_cluster :=
  n_cells / sum(n_cells), by = .(resolution, main_cluster)
]
resolution_crosswalk[, fraction_of_lower_cluster :=
  n_cells / sum(n_cells), by = .(resolution, lower_resolution_cluster)
]
fwrite(
  resolution_crosswalk,
  file.path(OUT_DIR, "stage45_resolution_merge_crosswalk_v1.csv")
)

cluster1_low <- resolution_crosswalk[
  main_cluster == "1"
][order(resolution, -n_cells), .SD[1], by = resolution]
merge_composition <- merge(
  cluster1_low[, .(
    resolution, lower_resolution_cluster,
    cluster1_cells = n_cells
  )],
  resolution_crosswalk,
  by = c("resolution", "lower_resolution_cluster"),
  all.x = TRUE
)
setorder(merge_composition, resolution, -n_cells)
fwrite(
  merge_composition,
  file.path(OUT_DIR, "stage45_cluster1_lower_resolution_merge_composition_v1.csv")
)

summary_lines <- c(
  "# Stage 45 CAP adipocyte Cluster 1 pairwise/merge audit",
  "",
  paste0(
    "- Strict single-cell pairwise markers shared against Clusters 2/5/6/7: ",
    sum(single_cell_consensus$strict_pairwise_pass), "."
  ),
  paste0(
    "- Strict donor-depot blocked pseudobulk markers shared across eligible comparisons (",
    paste(sort(pb_eligible_references), collapse = "/"), "): ",
    sum(pb_consensus$strict_pseudobulk_pass), "."
  ),
  paste0(
    "- Markers passing both evidence layers: ",
    sum(combined$combined_strict_pass), "."
  ),
  "",
  "Merge decisions must consider pairwise markers, donor-blocked pseudobulk evidence, SNN adjacency and lower-resolution coalescence together."
)
writeLines(
  summary_lines,
  file.path(OUT_DIR, "stage45_summary_v1.md")
)
writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "stage45_sessionInfo_v1.txt")
)

cat("Stage 45 complete\n")
cat(paste(summary_lines, collapse = "\n"), "\n")
