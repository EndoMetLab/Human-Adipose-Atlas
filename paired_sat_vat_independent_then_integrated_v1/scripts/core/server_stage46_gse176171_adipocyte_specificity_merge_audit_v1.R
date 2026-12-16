ROOT <- Sys.getenv("SCRNA_ROOT", unset = "./work/server")
PROJECT_LIB <- file.path(ROOT, "r_libs/stage1_stage2_v1")
if (dir.exists(PROJECT_LIB)) .libPaths(c(PROJECT_LIB, .libPaths()))

Sys.setenv(
  SCRNA_ROOT = ROOT,
  LINEAGE = "Adipocyte",
  USE_HARMONY = "true",
  SKIP_MARKERS = "true"
)
source(file.path(
  ROOT, "scripts",
  "server_stage21_gse176171_independent_paired_discovery_v1.R"
))
while (sink.number() > 0) sink()

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(data.table)
  library(edgeR)
})
if (requireNamespace("future", quietly = TRUE)) future::plan("sequential")

SEED <- 4646L
set.seed(SEED)
OUT_DIR <- file.path(
  ROOT,
  "results/stage46_gse176171_adipocyte_specificity_merge_audit_v1"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
LOG_FILE <- file.path(OUT_DIR, "stage46_run_v1.log")
sink(LOG_FILE, split = TRUE)
on.exit(sink(), add = TRUE)

cat("Stage 46 GSE176171 adipocyte specificity and merge audit\n")
cat("Cells:", ncol(obj), "; genes:", nrow(obj), "\n")
clusters <- as.character(obj$stage21_cluster)
cluster_levels <- sort(unique(clusters))
Idents(obj) <- clusters

cluster_qc <- as.data.table(obj[[]], keep.rownames = "cell_id")[
  , .(
    n_cells = .N,
    donors = uniqueN(donor_id_curated),
    libraries = uniqueN(library_id),
    dominant_donor_fraction = max(table(donor_id_curated)) / .N,
    dominant_library_fraction = max(table(library_id)) / .N,
    median_nFeature = as.numeric(median(nFeature_RNA)),
    median_nCount = as.numeric(median(nCount_RNA)),
    median_mito_percent = as.numeric(median(mitochondrial_percent)),
    subcutaneous_cells = sum(depot == "subcutaneous"),
    visceral_cells = sum(depot == "omental_visceral")
  ),
  by = .(cluster = stage21_cluster)
]
cluster_qc[, visceral_fraction :=
  visceral_cells / (subcutaneous_cells + visceral_cells)
]
cluster_qc[, cluster_order := as.integer(cluster)]
setorder(cluster_qc, cluster_order)
cluster_qc[, cluster_order := NULL]
fwrite(
  cluster_qc,
  file.path(OUT_DIR, "stage46_cluster_qc_donor_depot_audit_v1.csv")
)

cat("Computing SNN adjacency and selecting neighboring pairs\n")
graph_name <- Graphs(obj)[grepl("snn", Graphs(obj), ignore.case = TRUE)][1]
if (is.na(graph_name)) stop("No SNN graph found")
snn <- obj[[graph_name]]
edges <- as.data.table(summary(snn))
edges[, `:=`(
  source_cluster = clusters[i],
  target_cluster = clusters[j]
)]
adjacency <- edges[, .(
  edge_weight = sum(x),
  edges = .N
), by = .(source_cluster, target_cluster)]
adjacency[, `:=`(
  weight_fraction = edge_weight / sum(edge_weight),
  edge_fraction = edges / sum(edges)
), by = source_cluster]
setorder(adjacency, source_cluster, -weight_fraction)
fwrite(
  adjacency,
  file.path(OUT_DIR, "stage46_snn_cluster_adjacency_v1.csv")
)

top_neighbors <- adjacency[
  source_cluster != target_cluster
][order(source_cluster, -weight_fraction), head(.SD, 2), by = source_cluster]
top_neighbors[, pair_a := pmin(source_cluster, target_cluster)]
top_neighbors[, pair_b := pmax(source_cluster, target_cluster)]
pair_table <- unique(top_neighbors[, .(
  pair_a, pair_b
)])
pair_table[, pair_id := paste(pair_a, pair_b, sep = "_vs_")]
pair_table[, `:=`(
  pair_a_order = as.integer(pair_a),
  pair_b_order = as.integer(pair_b)
)]
setorder(pair_table, pair_a_order, pair_b_order)
pair_table[, c("pair_a_order", "pair_b_order") := NULL]
fwrite(
  pair_table,
  file.path(OUT_DIR, "stage46_selected_neighbor_pairs_v1.csv")
)
cat("Selected pairs:", paste(pair_table$pair_id, collapse = ", "), "\n")

cat("Preparing pairwise feature set\n")
marker_dt <- as.data.table(markers)
marker_dt[, cluster := as.character(cluster)]
top_candidates <- marker_dt[
  order(cluster, -avg_log2FC),
  .(gene = head(gene, 75)),
  by = cluster
]$gene
pairwise_features <- unique(c(VariableFeatures(obj), top_candidates))
pairwise_features <- pairwise_features[
  pairwise_features %chin% rownames(obj)
]
fwrite(
  data.table(gene = pairwise_features),
  file.path(OUT_DIR, "stage46_pairwise_feature_set_v1.csv")
)

cat("Running neighbor-pair FindMarkers\n")
pairwise_results <- rbindlist(lapply(seq_len(nrow(pair_table)), function(k) {
  a <- pair_table$pair_a[k]
  b <- pair_table$pair_b[k]
  x <- as.data.table(FindMarkers(
    obj,
    ident.1 = a,
    ident.2 = b,
    features = pairwise_features,
    assay = "RNA",
    slot = "data",
    test.use = "wilcox",
    only.pos = FALSE,
    min.pct = 0.05,
    logfc.threshold = 0,
    max.cells.per.ident = 3000,
    random.seed = SEED,
    verbose = FALSE
  ), keep.rownames = "gene")
  x[, `:=`(
    pair_id = pair_table$pair_id[k],
    cluster_1 = a,
    cluster_2 = b,
    pct_gap = pct.1 - pct.2
  )]
  x
}), fill = TRUE)
fwrite(
  pairwise_results,
  file.path(OUT_DIR, "stage46_neighbor_pair_FindMarkers_all_v1.csv.gz"),
  compress = "gzip"
)

directed_pairwise <- rbindlist(list(
  pairwise_results[, .(
    gene,
    target_cluster = cluster_1,
    reference_cluster = cluster_2,
    avg_log2FC,
    pct_target = pct.1,
    pct_reference = pct.2,
    pct_gap,
    FDR = p_val_adj,
    pair_id
  )],
  pairwise_results[, .(
    gene,
    target_cluster = cluster_2,
    reference_cluster = cluster_1,
    avg_log2FC = -avg_log2FC,
    pct_target = pct.2,
    pct_reference = pct.1,
    pct_gap = -pct_gap,
    FDR = p_val_adj,
    pair_id
  )]
))
fwrite(
  directed_pairwise,
  file.path(OUT_DIR, "stage46_neighbor_pair_FindMarkers_directed_v1.csv.gz"),
  compress = "gzip"
)

neighbor_counts <- unique(directed_pairwise[, .(
  target_cluster, reference_cluster
)])[, .(neighbor_comparisons = .N), by = target_cluster]
pairwise_consensus <- directed_pairwise[
  avg_log2FC > 0 & pct_gap > 0
][, .(
  comparisons_present = uniqueN(reference_cluster),
  minimum_avg_log2FC = min(avg_log2FC),
  minimum_pct_gap = min(pct_gap),
  maximum_FDR = max(FDR),
  limiting_reference_by_logFC =
    reference_cluster[which.min(avg_log2FC)][1],
  limiting_reference_by_pct_gap =
    reference_cluster[which.min(pct_gap)][1]
), by = .(target_cluster, gene)]
pairwise_consensus <- merge(
  pairwise_consensus, neighbor_counts,
  by = "target_cluster", all.x = TRUE
)
pairwise_consensus[, strict_neighbor_marker :=
  comparisons_present == neighbor_comparisons &
  minimum_avg_log2FC >= 0.5 &
  minimum_pct_gap >= 0.10 &
  maximum_FDR < 0.05
]
setorder(
  pairwise_consensus, target_cluster, -strict_neighbor_marker,
  -minimum_pct_gap, -minimum_avg_log2FC
)
fwrite(
  pairwise_consensus,
  file.path(OUT_DIR, "stage46_neighbor_pair_marker_consensus_v1.csv")
)

cat("Computing raw-count expression specificity\n")
target_genes <- pairwise_features
counts_subset <- counts[
  target_genes[target_genes %chin% rownames(counts)],
  ,
  drop = FALSE
]
library_size <- Matrix::colSums(counts)
raw_summary <- rbindlist(lapply(cluster_levels, function(cl) {
  idx <- which(clusters == cl)
  x <- counts_subset[, idx, drop = FALSE]
  log1p_cpm <- log1p(
    sweep(as.matrix(x), 2, library_size[idx], "/") * 10000
  )
  data.table(
    cluster = cl,
    gene = rownames(x),
    n_cells = length(idx),
    pct_expr = as.numeric(Matrix::rowMeans(x > 0) * 100),
    mean_log1p_cpm = rowMeans(log1p_cpm)
  )
}))
fwrite(
  raw_summary,
  file.path(OUT_DIR, "stage46_raw_count_expression_by_cluster_v1.csv.gz"),
  compress = "gzip"
)

raw_specificity <- rbindlist(lapply(cluster_levels, function(cl) {
  target <- raw_summary[cluster == cl]
  other <- raw_summary[cluster != cl][
    order(gene, -pct_expr, -mean_log1p_cpm),
    .SD[1],
    by = gene
  ][, .(
    gene,
    max_other_cluster = cluster,
    max_other_pct = pct_expr,
    max_other_mean_log1p_cpm = mean_log1p_cpm
  )]
  z <- merge(
    target[, .(
      gene,
      target_pct = pct_expr,
      target_mean_log1p_cpm = mean_log1p_cpm
    )],
    other,
    by = "gene"
  )
  z[, `:=`(
    target_cluster = cl,
    pct_gap_vs_max_other = target_pct - max_other_pct,
    pct_ratio_vs_max_other =
      target_pct / pmax(max_other_pct, 0.01),
    mean_ratio_vs_max_other =
      target_mean_log1p_cpm /
      pmax(max_other_mean_log1p_cpm, 1e-6)
  )]
  z[, strict_raw_specificity :=
    target_pct >= 10 &
    pct_gap_vs_max_other >= 10 &
    pct_ratio_vs_max_other >= 1.5 &
    mean_ratio_vs_max_other >= 1.25
  ]
  z
}))
setorder(
  raw_specificity, target_cluster, -strict_raw_specificity,
  -pct_gap_vs_max_other, -mean_ratio_vs_max_other
)
fwrite(
  raw_specificity,
  file.path(OUT_DIR, "stage46_raw_count_marker_specificity_v1.csv.gz"),
  compress = "gzip"
)

cat("Running donor-depot blocked pseudobulk for selected pairs\n")
pb_meta <- as.data.table(obj[[]], keep.rownames = "cell_id")
pb_meta[, cluster := as.character(stage21_cluster)]
pb_meta[, donor_depot := paste(donor_id_curated, depot, sep = "__")]
pb_meta[, pb_group := paste(donor_depot, cluster, sep = "___")]
group_factor <- factor(pb_meta$pb_group)
membership <- sparseMatrix(
  i = seq_along(group_factor),
  j = as.integer(group_factor),
  x = 1,
  dims = c(length(group_factor), nlevels(group_factor))
)
pb_counts <- counts %*% membership
colnames(pb_counts) <- levels(group_factor)
pb_cell_counts <- as.data.table(table(pb_group = pb_meta$pb_group))
setnames(pb_cell_counts, "N", "n_cells")
pb_group_meta <- unique(pb_meta[, .(
  pb_group, donor_depot, donor_id_curated, depot, cluster
)])
pb_group_meta <- merge(
  pb_group_meta, pb_cell_counts,
  by = "pb_group", all.x = TRUE, sort = FALSE
)
fwrite(
  pb_group_meta,
  file.path(OUT_DIR, "stage46_pseudobulk_group_audit_v1.csv")
)

pb_pair_audit <- list()
pb_results <- rbindlist(lapply(seq_len(nrow(pair_table)), function(k) {
  a <- pair_table$pair_a[k]
  b <- pair_table$pair_b[k]
  eligible_blocks <- pb_group_meta[
    cluster %chin% c(a, b) & n_cells >= 30,
    .(n_clusters = uniqueN(cluster)),
    by = donor_depot
  ][n_clusters == 2, donor_depot]
  pb_pair_audit[[k]] <<- data.table(
    pair_id = pair_table$pair_id[k],
    cluster_1 = a,
    cluster_2 = b,
    eligible_blocks = length(eligible_blocks)
  )
  if (length(eligible_blocks) < 3) return(data.table())
  keep_meta <- pb_group_meta[
    donor_depot %chin% eligible_blocks &
    cluster %chin% c(a, b)
  ]
  keep_idx <- match(keep_meta$pb_group, colnames(pb_counts))
  if (!length(keep_idx) || anyNA(keep_idx)) return(data.table())
  y <- DGEList(
    counts = pb_counts[, keep_idx, drop = FALSE],
    samples = as.data.frame(keep_meta)
  )
  y$samples$cluster <- factor(y$samples$cluster, levels = c(a, b))
  y$samples$donor_depot <- factor(y$samples$donor_depot)
  design <- model.matrix(~ donor_depot + cluster, data = y$samples)
  keep_gene <- filterByExpr(y, design = design)
  y <- y[keep_gene, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  coef_name <- grep("^cluster", colnames(design), value = TRUE)
  qlf <- glmQLFTest(fit, coef = match(coef_name, colnames(design)))
  tab <- as.data.table(
    topTags(qlf, n = Inf, sort.by = "none")$table,
    keep.rownames = "gene"
  )
  tab[, `:=`(
    pair_id = pair_table$pair_id[k],
    cluster_1 = a,
    cluster_2 = b,
    logFC_cluster2_vs_cluster1 = logFC,
    eligible_blocks = length(eligible_blocks)
  )]
  tab[, logFC := NULL]
  tab
}), fill = TRUE)
fwrite(
  rbindlist(pb_pair_audit),
  file.path(OUT_DIR, "stage46_pseudobulk_pair_audit_v1.csv")
)
fwrite(
  pb_results,
  file.path(OUT_DIR, "stage46_neighbor_pair_pseudobulk_edgeR_v1.csv.gz"),
  compress = "gzip"
)

cat("Running resolution merge sensitivity\n")
resolution_values <- c(0.1, 0.2, 0.3, 0.4)
main_cluster <- clusters
resolution_crosswalk <- rbindlist(lapply(resolution_values, function(res) {
  nm <- paste0("stage46_clusters_res", gsub("\\.", "p", res))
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
  file.path(OUT_DIR, "stage46_resolution_merge_crosswalk_v1.csv")
)

strict_counts <- pairwise_consensus[
  strict_neighbor_marker == TRUE,
  .(strict_neighbor_markers = .N),
  by = target_cluster
]
summary_table <- merge(
  cluster_qc,
  strict_counts,
  by.x = "cluster",
  by.y = "target_cluster",
  all.x = TRUE
)
summary_table[is.na(strict_neighbor_markers), strict_neighbor_markers := 0L]
fwrite(
  summary_table,
  file.path(OUT_DIR, "stage46_cluster_evidence_summary_v1.csv")
)

summary_lines <- c(
  "# Stage 46 GSE176171 adipocyte specificity/merge audit",
  "",
  paste0("- Cells: ", ncol(obj), "."),
  paste0("- Clusters: ", length(cluster_levels), "."),
  paste0("- Selected SNN-neighbor pairs: ",
         paste(pair_table$pair_id, collapse = ", "), "."),
  "- Cluster labels were restored from the original independent Stage 21 run.",
  "- No CAP cells, markers or labels entered clustering or marker discovery.",
  "- Merge decisions require joint review of raw specificity, neighbor-pair markers, donor support and resolution sensitivity."
)
writeLines(
  summary_lines,
  file.path(OUT_DIR, "stage46_summary_v1.md")
)
writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "stage46_sessionInfo_v1.txt")
)
cat("Stage 46 complete\n")
