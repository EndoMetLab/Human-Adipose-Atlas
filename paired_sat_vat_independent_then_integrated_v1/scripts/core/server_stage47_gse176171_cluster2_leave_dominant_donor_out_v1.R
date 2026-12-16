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
  library(harmony)
})
if (requireNamespace("future", quietly = TRUE)) future::plan("sequential")

SEED_LOO <- 4747L
set.seed(SEED_LOO)
OUT_DIR <- file.path(
  ROOT,
  "results/stage47_gse176171_cluster2_leave_dominant_donor_out_v1"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
LOG_FILE <- file.path(OUT_DIR, "stage47_run_v1.log")
sink(LOG_FILE, split = TRUE)
on.exit(sink(), add = TRUE)

cat("Stage 47 GSE176171 cluster 2 leave-dominant-donor-out audit\n")
original_cluster <- as.character(obj$stage21_cluster)
cluster2_donor <- data.table(
  donor_id = obj$donor_id_curated[original_cluster == "2"]
)[, .N, by = donor_id][order(-N)]
dominant_donor <- cluster2_donor$donor_id[1]
dominant_nuclei <- cluster2_donor$N[1]
cluster2_total <- sum(original_cluster == "2")
cat(
  "Dominant donor:", dominant_donor, "; cluster 2 nuclei:",
  dominant_nuclei, "/", cluster2_total, "\n"
)
fwrite(
  cluster2_donor,
  file.path(OUT_DIR, "stage47_cluster2_donor_contribution_v1.csv")
)

keep_cells <- colnames(obj)[obj$donor_id_curated != dominant_donor]
counts_loo <- counts[, keep_cells, drop = FALSE]
meta_loo <- obj[[]][keep_cells, , drop = FALSE]
meta_loo$original_cluster <- as.character(meta_loo$stage21_cluster)
meta_loo$stage21_cluster <- NULL
meta_loo$seurat_clusters <- NULL

cat(
  "Rebuilding after donor removal; cells:", length(keep_cells),
  "; remaining original cluster 2:", sum(meta_loo$original_cluster == "2"),
  "\n"
)
obj_loo <- CreateSeuratObject(
  counts = counts_loo,
  meta.data = meta_loo,
  min.cells = 0,
  min.features = 0,
  project = "GSE176171_Adipocyte_LOO_dominant_donor"
)
DefaultAssay(obj_loo) <- "RNA"
obj_loo <- NormalizeData(obj_loo, verbose = FALSE)
obj_loo <- FindVariableFeatures(
  obj_loo, selection.method = "vst", nfeatures = 3000,
  verbose = FALSE
)
obj_loo <- ScaleData(
  obj_loo, features = VariableFeatures(obj_loo), verbose = FALSE
)
obj_loo <- RunPCA(
  obj_loo, features = VariableFeatures(obj_loo), npcs = 50,
  seed.use = SEED_LOO, verbose = FALSE
)
obj_loo <- RunHarmony(
  obj_loo,
  group.by.vars = "donor_id_curated",
  reduction.use = "pca",
  dims.use = 1:30,
  reduction.save = "harmony",
  project.dim = FALSE,
  plot_convergence = FALSE,
  verbose = TRUE
)
obj_loo <- FindNeighbors(
  obj_loo, reduction = "harmony", dims = 1:30,
  k.param = 50, verbose = FALSE
)
for (res in c(0.2, 0.4, 0.6, 0.8)) {
  nm <- paste0("stage47_clusters_res", gsub("\\.", "p", res))
  obj_loo <- FindClusters(
    obj_loo, resolution = res, cluster.name = nm,
    random.seed = SEED_LOO, verbose = FALSE
  )
}
obj_loo$stage47_cluster <- as.character(
  obj_loo$stage47_clusters_res0p4
)
obj_loo <- RunUMAP(
  obj_loo, reduction = "harmony", dims = 1:30,
  n.neighbors = 150, min.dist = 0.1,
  seed.use = SEED_LOO, reduction.name = "umap",
  verbose = FALSE
)

crosswalk <- as.data.table(table(
  original_cluster = obj_loo$original_cluster,
  stage47_cluster = obj_loo$stage47_cluster
))
setnames(crosswalk, "N", "n_cells")
crosswalk[, fraction_of_original_cluster :=
  n_cells / sum(n_cells), by = original_cluster
]
crosswalk[, fraction_of_stage47_cluster :=
  n_cells / sum(n_cells), by = stage47_cluster
]
fwrite(
  crosswalk,
  file.path(OUT_DIR, "stage47_original_to_LOO_cluster_crosswalk_v1.csv")
)

cluster2_cross <- crosswalk[
  original_cluster == "2"
][order(-n_cells)]
best_loo_cluster <- cluster2_cross$stage47_cluster[1]
best_capture <- cluster2_cross$fraction_of_original_cluster[1]
best_purity <- cluster2_cross$fraction_of_stage47_cluster[1]
cluster2_persistence <- data.table(
  dominant_donor_removed = dominant_donor,
  original_cluster2_total = cluster2_total,
  original_cluster2_removed = dominant_nuclei,
  original_cluster2_remaining = sum(obj_loo$original_cluster == "2"),
  best_LOO_cluster = best_loo_cluster,
  fraction_remaining_cluster2_captured = best_capture,
  fraction_best_LOO_cluster_from_original_cluster2 = best_purity
)
fwrite(
  cluster2_persistence,
  file.path(OUT_DIR, "stage47_cluster2_reclustering_persistence_v1.csv")
)

emb <- as.data.table(
  Embeddings(obj_loo, "umap"), keep.rownames = "cell_id"
)
setnames(emb, names(emb)[2:3], c("UMAP_1", "UMAP_2"))
meta_out <- as.data.table(obj_loo[[]], keep.rownames = "cell_id")
coord <- merge(
  emb,
  meta_out[, .(
    cell_id, original_cluster, stage47_cluster,
    donor_id_curated, library_id, depot,
    nCount_RNA, nFeature_RNA, mitochondrial_percent
  )],
  by = "cell_id", all.x = TRUE, sort = FALSE
)
fwrite(
  coord,
  file.path(OUT_DIR, "stage47_LOO_umap_coordinates_v1.csv.gz"),
  compress = "gzip"
)

cat("Testing original cluster 2 markers after donor removal\n")
Idents(obj_loo) <- obj_loo$original_cluster
prior_markers <- as.data.table(markers)
prior_markers[, cluster := as.character(cluster)]
candidate_genes <- unique(c(
  VariableFeatures(obj_loo),
  prior_markers[cluster == "2"][order(-avg_log2FC), head(gene, 100)],
  c(
    "ADIPOQ", "PLIN1", "PPARG", "FABP4",
    "SAA1", "G0S2", "DDIT4", "PRSS23",
    "COL1A1", "COL3A1", "DCN", "LUM"
  )
))
candidate_genes <- candidate_genes[candidate_genes %chin% rownames(obj_loo)]

cluster2_vs_all <- as.data.table(FindMarkers(
  obj_loo,
  ident.1 = "2",
  features = candidate_genes,
  assay = "RNA",
  slot = "data",
  test.use = "wilcox",
  only.pos = FALSE,
  min.pct = 0.05,
  logfc.threshold = 0,
  max.cells.per.ident = 4000,
  random.seed = SEED_LOO,
  verbose = FALSE
), keep.rownames = "gene")
cluster2_vs_all[, `:=`(
  comparison = "cluster2_vs_all",
  pct_gap = pct.1 - pct.2
)]
fwrite(
  cluster2_vs_all,
  file.path(OUT_DIR, "stage47_cluster2_vs_all_FindMarkers_v1.csv.gz"),
  compress = "gzip"
)

neighbor_clusters <- c("0", "1", "3", "4")
pairwise <- rbindlist(lapply(neighbor_clusters, function(nb) {
  z <- as.data.table(FindMarkers(
    obj_loo,
    ident.1 = "2",
    ident.2 = nb,
    features = candidate_genes,
    assay = "RNA",
    slot = "data",
    test.use = "wilcox",
    only.pos = FALSE,
    min.pct = 0.05,
    logfc.threshold = 0,
    max.cells.per.ident = 3000,
    random.seed = SEED_LOO,
    verbose = FALSE
  ), keep.rownames = "gene")
  z[, `:=`(
    target_cluster = "2",
    reference_cluster = nb,
    comparison = paste0("2_vs_", nb),
    pct_gap = pct.1 - pct.2
  )]
  z
}), fill = TRUE)
fwrite(
  pairwise,
  file.path(OUT_DIR, "stage47_cluster2_neighbor_FindMarkers_v1.csv.gz"),
  compress = "gzip"
)

neighbor_consensus <- pairwise[
  avg_log2FC > 0 & pct_gap > 0
][, .(
  comparisons_present = uniqueN(reference_cluster),
  minimum_avg_log2FC = min(avg_log2FC),
  minimum_pct_gap = min(pct_gap),
  maximum_FDR = max(p_val_adj),
  limiting_reference = reference_cluster[which.min(avg_log2FC)][1]
), by = gene]
neighbor_consensus[, strict_marker :=
  comparisons_present == length(neighbor_clusters) &
  minimum_avg_log2FC >= 0.5 &
  minimum_pct_gap >= 0.10 &
  maximum_FDR < 0.05
]
setorder(
  neighbor_consensus, -strict_marker,
  -minimum_pct_gap, -minimum_avg_log2FC
)
fwrite(
  neighbor_consensus,
  file.path(OUT_DIR, "stage47_cluster2_neighbor_marker_consensus_v1.csv")
)

cat("Computing raw-count donor support after donor removal\n")
raw_genes <- unique(c(
  candidate_genes,
  "ADIPOQ", "PLIN1", "PPARG", "FABP4",
  "SAA1", "G0S2", "DDIT4", "PRSS23",
  "COL1A1", "COL3A1", "DCN", "LUM"
))
raw_genes <- raw_genes[raw_genes %chin% rownames(counts_loo)]
cluster2_cells <- colnames(obj_loo)[obj_loo$original_cluster == "2"]
cluster2_counts <- counts_loo[raw_genes, cluster2_cells, drop = FALSE]
cluster2_meta <- as.data.table(
  obj_loo[[]][cluster2_cells, , drop = FALSE],
  keep.rownames = "cell_id"
)
cluster2_meta[, donor_depot := paste(
  donor_id_curated, depot, sep = "__"
)]
raw_donor_support <- rbindlist(lapply(
  unique(cluster2_meta$donor_depot),
  function(group_id) {
    cells <- cluster2_meta[donor_depot == group_id, cell_id]
    x <- cluster2_counts[, cells, drop = FALSE]
    parts <- strsplit(group_id, "__", fixed = TRUE)[[1]]
    data.table(
      donor_depot = group_id,
      donor_id_curated = parts[1],
      depot = paste(parts[-1], collapse = "__"),
      gene = rownames(x),
      n_cells = ncol(x),
      pct_expr = as.numeric(Matrix::rowMeans(x > 0) * 100),
      mean_umi = as.numeric(Matrix::rowMeans(x))
    )
  }
))
fwrite(
  raw_donor_support,
  file.path(OUT_DIR, "stage47_cluster2_raw_count_donor_support_v1.csv.gz"),
  compress = "gzip"
)

raw_gene_summary <- raw_donor_support[, .(
  donor_depot_groups = .N,
  groups_ge_10_cells = sum(n_cells >= 10),
  groups_pct_expr_ge_10 = sum(n_cells >= 10 & pct_expr >= 10),
  median_pct_expr_ge_10_cells = if (any(n_cells >= 10)) {
    median(pct_expr[n_cells >= 10])
  } else {
    NA_real_
  },
  min_pct_expr_ge_10_cells = if (any(n_cells >= 10)) {
    min(pct_expr[n_cells >= 10])
  } else {
    NA_real_
  }
), by = gene]
raw_gene_summary <- merge(
  raw_gene_summary,
  cluster2_vs_all[, .(
    gene, avg_log2FC_vs_all = avg_log2FC,
    pct_cluster2 = pct.1, pct_other = pct.2,
    FDR_vs_all = p_val_adj
  )],
  by = "gene", all.x = TRUE
)
setorder(
  raw_gene_summary, -groups_pct_expr_ge_10,
  -median_pct_expr_ge_10_cells
)
fwrite(
  raw_gene_summary,
  file.path(OUT_DIR, "stage47_cluster2_marker_donor_support_summary_v1.csv")
)

cat("Running donor-depot blocked pseudobulk after donor removal\n")
pb_meta <- as.data.table(obj_loo[[]], keep.rownames = "cell_id")
pb_meta[, donor_depot := paste(donor_id_curated, depot, sep = "__")]
pb_meta[, pb_group := paste(
  donor_depot, original_cluster, sep = "___"
)]
group_factor <- factor(pb_meta$pb_group)
membership <- sparseMatrix(
  i = seq_along(group_factor),
  j = as.integer(group_factor),
  x = 1,
  dims = c(length(group_factor), nlevels(group_factor))
)
pb_counts <- counts_loo %*% membership
colnames(pb_counts) <- levels(group_factor)
pb_cell_counts <- as.data.table(table(pb_group = pb_meta$pb_group))
setnames(pb_cell_counts, "N", "n_cells")
pb_group_meta <- unique(pb_meta[, .(
  pb_group, donor_depot, donor_id_curated, depot, original_cluster
)])
pb_group_meta <- merge(
  pb_group_meta, pb_cell_counts,
  by = "pb_group", all.x = TRUE, sort = FALSE
)

pb_audit <- vector("list", length(neighbor_clusters))
pb_results_list <- vector("list", length(neighbor_clusters))
for (k in seq_along(neighbor_clusters)) {
  nb <- neighbor_clusters[k]
  eligible <- pb_group_meta[
    original_cluster %chin% c(nb, "2") & n_cells >= 30,
    .(n_clusters = uniqueN(original_cluster)),
    by = donor_depot
  ][n_clusters == 2, donor_depot]
  pb_audit[[k]] <- data.table(
    comparison = paste0("2_vs_", nb),
    reference_cluster = nb,
    eligible_blocks = length(eligible)
  )
  if (length(eligible) < 3) next
  keep_meta <- pb_group_meta[
    donor_depot %chin% eligible &
    original_cluster %chin% c(nb, "2")
  ]
  keep_idx <- match(keep_meta$pb_group, colnames(pb_counts))
  y <- DGEList(
    counts = pb_counts[, keep_idx, drop = FALSE],
    samples = as.data.frame(keep_meta)
  )
  y$samples$original_cluster <- factor(
    y$samples$original_cluster, levels = c(nb, "2")
  )
  y$samples$donor_depot <- factor(y$samples$donor_depot)
  design <- model.matrix(
    ~ donor_depot + original_cluster, data = y$samples
  )
  keep_gene <- filterByExpr(y, design = design)
  y <- y[keep_gene, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  coef_name <- grep(
    "^original_cluster", colnames(design), value = TRUE
  )[1]
  qlf <- glmQLFTest(
    fit, coef = match(coef_name, colnames(design))
  )
  tab <- as.data.table(
    topTags(qlf, n = Inf, sort.by = "none")$table,
    keep.rownames = "gene"
  )
  tab[, `:=`(
    comparison = paste0("2_vs_", nb),
    reference_cluster = nb,
    logFC_cluster2_vs_reference = logFC,
    eligible_blocks = length(eligible)
  )]
  tab[, logFC := NULL]
  pb_results_list[[k]] <- tab
}
fwrite(
  rbindlist(pb_audit),
  file.path(OUT_DIR, "stage47_pseudobulk_pair_audit_v1.csv")
)
fwrite(
  rbindlist(pb_results_list, fill = TRUE),
  file.path(OUT_DIR, "stage47_cluster2_neighbor_pseudobulk_edgeR_v1.csv.gz"),
  compress = "gzip"
)

summary_lines <- c(
  "# Stage 47 GSE176171 cluster 2 leave-dominant-donor-out audit",
  "",
  paste0("- Dominant donor removed: ", dominant_donor, "."),
  paste0(
    "- Original cluster 2 nuclei removed: ",
    dominant_nuclei, "/", cluster2_total, "."
  ),
  paste0(
    "- Remaining original cluster 2 nuclei: ",
    sum(obj_loo$original_cluster == "2"), "."
  ),
  paste0(
    "- Best LOO reclustered cluster: ", best_loo_cluster,
    "; capture=", signif(best_capture, 4),
    "; purity=", signif(best_purity, 4), "."
  ),
  paste0(
    "- Strict neighbor-consensus markers after donor removal: ",
    sum(neighbor_consensus$strict_marker), "."
  ),
  "- The entire donor was removed before HVG selection, PCA, Harmony, graph construction and clustering."
)
writeLines(
  summary_lines,
  file.path(OUT_DIR, "stage47_summary_v1.md")
)
writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "stage47_sessionInfo_v1.txt")
)
cat("Stage 47 complete\n")
