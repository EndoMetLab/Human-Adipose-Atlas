ROOT <- Sys.getenv("SCRNA_ROOT", unset = "./work/server")
PROJECT_LIB <- file.path(ROOT, "r_libs/stage1_stage2_v1")
if (dir.exists(PROJECT_LIB)) .libPaths(c(PROJECT_LIB, .libPaths()))
suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(data.table)
  library(ggplot2)
  library(msigdbr)
})
if (requireNamespace("future", quietly = TRUE)) future::plan("sequential")
options(future.globals.maxSize = 200 * 1024^3)

DATASET <- Sys.getenv("DATASET", unset = "")
if (!DATASET %chin% c("CAP_Jalkanen_2026_2725", "GSE184687")) {
  stop("DATASET must be CAP_Jalkanen_2026_2725 or GSE184687")
}
SEED <- as.integer(Sys.getenv("SEED", unset = "20260719"))
NFEATURES <- 3000L
N_DIMS <- 50L
DIMS_USE <- 1:30
RESOLUTIONS <- c(0.2, 0.4, 0.6, 0.8)
MAIN_RES <- 0.6
K_GRAPH <- if (DATASET == "CAP_Jalkanen_2026_2725") 50L else 30L
UMAP_K <- if (DATASET == "CAP_Jalkanen_2026_2725") 150L else 75L
POINT_SIZE <- if (DATASET == "CAP_Jalkanen_2026_2725") 0.04 else 0.18
set.seed(SEED)

RUN_TAG <- paste0("stage18_", DATASET, "_independent_discovery_v1")
OUT_DIR <- file.path(ROOT, "results", "stage18_independent_discovery_v1", DATASET)
OBJ_DIR <- file.path(ROOT, "objects", "stage18_independent_discovery_v1", DATASET)
FIG_DIR <- file.path(OUT_DIR, "figures")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OBJ_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
sink(file.path(OUT_DIR, paste0(RUN_TAG, ".log")), split = TRUE)
on.exit(sink(), add = TRUE)

safe_name <- function(x) {
  x <- gsub("[^A-Za-z0-9_.-]+", "_", as.character(x))
  gsub("^_|_$", "", gsub("_+", "_", x))
}
strip_ensembl_version <- function(x) sub("\\.[0-9]+$", "", as.character(x))
as_dgC <- function(x) if (inherits(x, "dgCMatrix")) x else as(x, "dgCMatrix")

aggregate_by_symbol <- function(mat, symbols) {
  symbols <- trimws(as.character(symbols))
  keep <- !is.na(symbols) & nzchar(symbols) & !grepl("^ENSG[0-9]+(\\.[0-9]+)?$", symbols)
  mat <- mat[keep, , drop = FALSE]
  symbols <- symbols[keep]
  groups <- factor(symbols, levels = unique(symbols))
  mapper <- sparseMatrix(
    i = as.integer(groups), j = seq_along(groups), x = 1,
    dims = c(nlevels(groups), length(groups)),
    dimnames = list(levels(groups), NULL)
  )
  out <- as(mapper %*% mat, "dgCMatrix")
  rownames(out) <- levels(groups)
  colnames(out) <- colnames(mat)
  out
}

cap_map <- NULL
if (DATASET == "CAP_Jalkanen_2026_2725") {
  mp <- fread(file.path(ROOT, "results/snRNA_gene_id_harmonization_v1/cap_feature_mapping_v1.csv"))
  mp <- mp[!is.na(ensembl_stripped) & !is.na(feature_name) & nzchar(feature_name)]
  mp <- mp[!duplicated(ensembl_stripped)]
  cap_map <- setNames(mp$feature_name, mp$ensembl_stripped)
}

harmonize <- function(mat) {
  if (DATASET == "CAP_Jalkanen_2026_2725") {
    symbols <- unname(cap_map[strip_ensembl_version(rownames(mat))])
  } else {
    symbols <- rownames(mat)
  }
  aggregate_by_symbol(mat, symbols)
}

manifest <- fread(file.path(
  ROOT, "results/stage2_5_strategy_lock_v1",
  "stage2_5_recommended_stage3_input_manifest_v1.csv"
))
manifest <- manifest[accession_safe == DATASET][order(split_id)]
policy <- fread(file.path(
  ROOT, "results/stage2_5_strategy_lock_v1",
  "stage2_5_stage3_filter_policy_v1.csv"
))

mats <- list()
metas <- list()
input_rows <- list()
for (i in seq_len(nrow(manifest))) {
  sid <- manifest$split_id[i]
  cat(sprintf("[%d/%d] Loading %s\n", i, nrow(manifest), sid))
  sce <- readRDS(manifest$stage3_sce_path[i])
  assay_used <- if ("decontXcounts" %in% assayNames(sce)) "decontXcounts" else "counts"
  mat <- as_dgC(assay(sce, assay_used))
  md <- as.data.table(colData(sce), keep.rownames = "original_cell")
  keep <- rep(TRUE, ncol(mat))
  if ("scDblFinder.class" %in% names(md)) {
    keep <- keep & (is.na(md$scDblFinder.class) | md$scDblFinder.class != "doublet")
  }
  high_contam_removed <- 0L
  q90 <- policy[
    policy_id == "cap_22L012135_high_contam_q90" &
      mainline == TRUE & accession_safe == DATASET & split_id == sid
  ]
  if (nrow(q90) == 1 && "decontX_contamination" %in% names(md)) {
    high <- as.numeric(md$decontX_contamination) >= as.numeric(q90$threshold[1])
    high[is.na(high)] <- FALSE
    high_contam_removed <- sum(keep & high)
    keep <- keep & !high
  }
  mat <- mat[, keep, drop = FALSE]
  md <- md[keep]
  mat <- harmonize(mat)
  prefix <- paste(DATASET, safe_name(sid), sep = "__")
  new_cells <- paste(prefix, make.unique(md$original_cell), sep = "__")
  colnames(mat) <- new_cells
  md[, `:=`(
    cell = new_cells,
    stage18_dataset = DATASET,
    stage18_sample_id = sid,
    stage18_source_assay = assay_used
  )]
  mats[[sid]] <- mat
  metas[[sid]] <- md
  input_rows[[sid]] <- data.table(
    dataset = DATASET, sample_id = sid, input_cells = ncol(sce),
    retained_cells = ncol(mat), doublets_removed = ncol(sce) - sum(keep) - high_contam_removed,
    high_contam_removed = high_contam_removed, genes_after_harmonization = nrow(mat),
    source_object = manifest$stage3_sce_path[i]
  )
  rm(sce, mat, md)
  gc(verbose = FALSE)
}

common_genes <- Reduce(intersect, lapply(mats, rownames))
if (length(common_genes) < 10000) stop("Unexpectedly small within-dataset gene intersection: ", length(common_genes))
mats <- lapply(mats, function(x) x[common_genes, , drop = FALSE])
counts <- do.call(cbind, mats)
counts <- counts[Matrix::rowSums(counts) > 0, , drop = FALSE]
meta <- rbindlist(metas, fill = TRUE)
meta_df <- as.data.frame(meta[match(colnames(counts), cell)])
rownames(meta_df) <- meta_df$cell
input_summary <- rbindlist(input_rows)
fwrite(input_summary, file.path(OUT_DIR, "stage18_input_sample_summary_v1.csv"))
fwrite(data.table(gene = rownames(counts)), file.path(OUT_DIR, "stage18_within_dataset_gene_universe_v1.csv"))

obj <- CreateSeuratObject(counts = counts, meta.data = meta_df, min.cells = 0, min.features = 0, project = DATASET)
rm(counts, mats, metas, meta, meta_df)
gc(verbose = FALSE)
DefaultAssay(obj) <- "RNA"
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = NFEATURES, verbose = FALSE)
obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = N_DIMS, seed.use = SEED, verbose = FALSE)
obj <- FindNeighbors(obj, reduction = "pca", dims = DIMS_USE, k.param = K_GRAPH, verbose = FALSE)
cluster_cols <- character()
for (res in RESOLUTIONS) {
  nm <- paste0("stage18_clusters_res", gsub("\\.", "p", as.character(res)))
  obj <- FindClusters(obj, resolution = res, cluster.name = nm, random.seed = SEED, verbose = FALSE)
  cluster_cols <- c(cluster_cols, nm)
}
main_col <- paste0("stage18_clusters_res", gsub("\\.", "p", as.character(MAIN_RES)))
obj$stage18_cluster <- as.character(obj[[main_col]][, 1])
Idents(obj) <- obj$stage18_cluster
obj <- RunUMAP(
  obj, reduction = "pca", dims = DIMS_USE, n.neighbors = UMAP_K,
  min.dist = 0.1, seed.use = SEED, reduction.name = "umap", verbose = FALSE
)

cluster_sizes <- as.data.table(table(cluster = obj$stage18_cluster))
setnames(cluster_sizes, "N", "cells")
sample_cluster <- as.data.table(table(
  sample_id = obj$stage18_sample_id,
  cluster = obj$stage18_cluster
))
setnames(sample_cluster, "N", "cells")
sample_cluster[, sample_total := sum(cells), by = sample_id]
sample_cluster[, cluster_total := sum(cells), by = cluster]
sample_cluster[, `:=`(
  fraction_within_sample = cells / sample_total,
  fraction_of_cluster = cells / cluster_total
)]
cluster_support <- sample_cluster[, .(
  samples_with_cells = sum(cells > 0),
  samples_ge_1pct_cluster = sum(fraction_of_cluster >= 0.01),
  dominant_sample_fraction = max(fraction_of_cluster),
  entropy = {
    p <- fraction_of_cluster[fraction_of_cluster > 0]
    -sum(p * log(p))
  }
), by = cluster]
fwrite(cluster_sizes, file.path(OUT_DIR, "stage18_cluster_sizes_v1.csv"))
fwrite(sample_cluster, file.path(OUT_DIR, "stage18_cluster_sample_composition_v1.csv"))
fwrite(cluster_support, file.path(OUT_DIR, "stage18_cluster_sample_support_v1.csv"))

cat("Running data-driven marker discovery...\n")
markers <- FindAllMarkers(
  obj, assay = "RNA", slot = "data", only.pos = TRUE,
  test.use = "wilcox", min.pct = 0.10, logfc.threshold = 0.25,
  max.cells.per.ident = 5000, random.seed = SEED, verbose = TRUE
)
markers <- as.data.table(markers)
gene_col <- intersect(c("gene", "features"), names(markers))[1]
if (is.na(gene_col)) stop("Marker table lacks gene column")
if (gene_col != "gene") setnames(markers, gene_col, "gene")
fwrite(markers, file.path(OUT_DIR, "stage18_data_driven_cluster_markers_all_v1.csv"))
top_markers <- markers[order(cluster, p_val_adj, -avg_log2FC), head(.SD, 50), by = cluster]
fwrite(top_markers, file.path(OUT_DIR, "stage18_data_driven_cluster_markers_top50_v1.csv"))

ora <- function(markers_dt, msig, collection_name, universe) {
  set_dt <- unique(as.data.table(msig)[gene_symbol %chin% universe, .(gs_name, gene = gene_symbol)])
  set_size <- set_dt[, .(set_size = uniqueN(gene)), by = gs_name][set_size >= 10 & set_size <= 500]
  set_dt <- set_dt[gs_name %chin% set_size$gs_name]
  mk <- markers_dt[
    p_val_adj < 0.05 & avg_log2FC > 0.25,
    head(.SD[order(-avg_log2FC)], 300), by = cluster
  ][, .(cluster, gene)]
  mk <- unique(mk[gene %chin% universe])
  marker_n <- mk[, .(marker_n = uniqueN(gene)), by = cluster]
  hits <- merge(mk, set_dt, by = "gene", allow.cartesian = TRUE)
  out <- hits[, .(overlap = uniqueN(gene), overlap_genes = paste(sort(unique(gene)), collapse = ";")), by = .(cluster, gs_name)]
  out <- merge(out, set_size, by = "gs_name")
  out <- merge(out, marker_n, by = "cluster")
  out[, p_value := phyper(overlap - 1, set_size, length(universe) - set_size, marker_n, lower.tail = FALSE)]
  out[, FDR := p.adjust(p_value, "BH"), by = cluster]
  out[, collection := collection_name]
  setorder(out, cluster, FDR, -overlap)
  out
}

cat("Loading MSigDB 2026.1 collections...\n")
universe <- rownames(obj)
c8 <- msigdbr(species = "Homo sapiens", collection = "C8")
hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
cp <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP")
gobp <- msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")
enrich <- rbindlist(list(
  ora(markers, c8, "C8_cell_type_signatures", universe),
  ora(markers, hallmark, "H_hallmark", universe),
  ora(markers, cp, "C2_CP_canonical_pathways", universe),
  ora(markers, gobp, "C5_GO_BP", universe)
), fill = TRUE)
fwrite(enrich, file.path(OUT_DIR, "stage18_msigdb_cluster_enrichment_all_v1.csv"))
fwrite(enrich[FDR < 0.05, head(.SD, 20), by = .(collection, cluster)],
       file.path(OUT_DIR, "stage18_msigdb_cluster_enrichment_top20_v1.csv"))

emb <- as.data.table(Embeddings(obj, "umap"), keep.rownames = "cell")
coord_cols <- setdiff(names(emb), "cell")
setnames(emb, coord_cols[1:2], c("UMAP_1", "UMAP_2"))
emb[, `:=`(
  cluster = obj$stage18_cluster[cell],
  sample_id = obj$stage18_sample_id[cell]
)]
fwrite(emb, file.path(OUT_DIR, "stage18_umap_coordinates_v1.csv"))

base_theme <- theme_classic(base_size = 10, base_family = "Arial") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
p_cluster <- ggplot(emb, aes(UMAP_1, UMAP_2, color = cluster)) +
  geom_point(size = POINT_SIZE, alpha = 0.75) +
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  labs(title = paste(DATASET, "independent discovery"), x = "UMAP 1", y = "UMAP 2", color = "Cluster") +
  base_theme
p_sample <- ggplot(emb, aes(UMAP_1, UMAP_2, color = sample_id)) +
  geom_point(size = POINT_SIZE, alpha = 0.65) +
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  labs(title = paste(DATASET, "by sample"), x = "UMAP 1", y = "UMAP 2", color = "Sample") +
  base_theme

save_plot <- function(p, stem, width, height) {
  ggsave(file.path(FIG_DIR, paste0(stem, ".png")), p, width = width, height = height, dpi = 450, bg = "white")
  ggsave(file.path(FIG_DIR, paste0(stem, ".svg")), p, width = width, height = height, bg = "white")
}
save_plot(p_cluster, "stage18_independent_umap_by_cluster_v1", 9.5, 7.2)
save_plot(p_sample, "stage18_independent_umap_by_sample_v1", 11.5, 7.2)

top3 <- markers[p_val_adj < 0.05][order(cluster, -avg_log2FC), head(.SD, 3), by = cluster]
features_plot <- unique(top3$gene)
if (length(features_plot) > 0) {
  dp <- DotPlot(obj, features = features_plot, group.by = "stage18_cluster", assay = "RNA") +
    RotatedAxis() +
    labs(title = paste(DATASET, "data-driven cluster markers"), x = "Marker", y = "Cluster") +
    theme_bw(base_size = 8, base_family = "Arial") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  save_plot(dp, "stage18_top3_marker_dotplot_v1", max(10, length(features_plot) * 0.22), 6.5)
}

obj[["RNA"]] <- tryCatch({
  assay_obj <- obj[["RNA"]]
  LayerData(assay_obj, layer = "scale.data") <- NULL
  assay_obj
}, error = function(e) {
  cat("Warning: scale.data layer was retained:", conditionMessage(e), "\n")
  obj[["RNA"]]
})
obj@misc$stage18_independent_discovery <- list(
  dataset = DATASET, no_cross_dataset_integration = TRUE,
  no_previous_atlas_labels_used = TRUE, full_post_qc_cells = TRUE,
  variable_features = NFEATURES, pca_dims = DIMS_USE,
  graph_k = K_GRAPH, umap_neighbors = UMAP_K, umap_min_dist = 0.1,
  main_resolution = MAIN_RES, msigdb_version = as.character(packageVersion("msigdbr"))
)
saveRDS(obj, file.path(OBJ_DIR, paste0(RUN_TAG, ".seurat.rds")), compress = FALSE)

writeLines(c(
  paste0("# ", DATASET, " independent discovery v1"), "",
  paste0("- Input samples: ", nrow(manifest)),
  paste0("- Retained full post-QC nuclei: ", ncol(obj)),
  paste0("- Within-dataset gene universe: ", nrow(obj)),
  "- No cross-dataset integration, Harmony, BBKNN, RPCA labels, or previous atlas labels were used.",
  "- Clustering used LogNormalize, 3,000 dataset-specific HVGs, PCA 1:30 and a dataset-specific kNN graph.",
  paste0("- Main clustering resolution: ", MAIN_RES, "; graph k: ", K_GRAPH, "."),
  "- Markers are data-driven FindAllMarkers results; MSigDB C8 is annotation support, while H/C2:CP/C5:GO:BP support pathway interpretation.",
  "- Differential expression and biological claims must be tested at sample/donor level after annotation; this discovery run does not treat cells as biological replicates."
), file.path(OUT_DIR, "stage18_independent_discovery_report_v1.md"))
cat("Completed", DATASET, "with", ncol(obj), "nuclei and", length(unique(obj$stage18_cluster)), "clusters.\n")
