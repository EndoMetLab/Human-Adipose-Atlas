#!/usr/bin/env Rscript

ROOT <- Sys.getenv("SCRNA_ROOT", unset = "./work/server")
PROJECT_LIB <- file.path(ROOT, "r_libs/stage1_stage2_v1")
if (dir.exists(PROJECT_LIB)) .libPaths(c(PROJECT_LIB, .libPaths()))
suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(data.table)
  library(harmony)
  library(ggplot2)
  library(ggrastr)
  library(ragg)
  library(svglite)
})
if (requireNamespace("future", quietly = TRUE)) future::plan("sequential")
options(future.globals.maxSize = 220 * 1024^3)

LINEAGE <- Sys.getenv("LINEAGE", unset = "Adipocyte")
VALID <- c("Adipocyte", "Stromal_ASC", "Myeloid_DC")
if (!LINEAGE %chin% VALID) stop("LINEAGE must be one of: ", paste(VALID, collapse = ", "))
SEED <- 8901L + match(LINEAGE, VALID)
set.seed(SEED)
N_HVG_DATASET <- 3000L
N_FEATURES_MAX <- 4000L
N_PCS <- 50L
DIMS_USE <- 1:30
GRAPH_K <- 50L
UMAP_K <- 150L
UMAP_MIN_DIST <- 0.1
CLUSTER_RESOLUTION <- 0.6

MANIFEST_FILE <- file.path(
  ROOT, "manifests",
  paste0("stage88_", LINEAGE, "_final_integration_manifest_v1.csv.gz")
)
CAP_OBJECT <- file.path(
  ROOT, "objects/stage18_independent_discovery_v1/CAP_Jalkanen_2026_2725",
  "stage18_CAP_Jalkanen_2026_2725_independent_discovery_v1.seurat.rds"
)
GSE_MATRIX <- file.path(ROOT, "data/GSE176171/GSE176171_Hs10X.counts.mtx.gz")
GSE_FEATURES <- file.path(ROOT, "data/GSE176171/GSE176171_Hs10X.counts.features.tsv.gz")
GSE_BARCODES <- file.path(ROOT, "data/GSE176171/GSE176171_Hs10X.counts.barcodes.tsv.gz")
OUT_DIR <- file.path(ROOT, "results/stage89_final_lineage_harmony_integration_v1", LINEAGE)
FIG_DIR <- file.path(OUT_DIR, "figures")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
sink(file.path(OUT_DIR, paste0("stage89_", LINEAGE, "_v1.log")), split = TRUE)
on.exit(sink(), add = TRUE)

aggregate_duplicate_symbols <- function(counts, symbols) {
  symbols <- trimws(as.character(symbols))
  keep <- !is.na(symbols) & nzchar(symbols)
  counts <- counts[keep, , drop = FALSE]
  symbols <- symbols[keep]
  lev <- unique(symbols)
  mapper <- sparseMatrix(
    i = match(symbols, lev), j = seq_along(symbols), x = 1,
    dims = c(length(lev), length(symbols))
  )
  out <- as(mapper %*% counts, "dgCMatrix")
  rownames(out) <- lev
  out
}

save_svg_png <- function(plot, stem, width_mm = 230, height_mm = 155) {
  svglite::svglite(file.path(FIG_DIR, paste0(stem, ".svg")),
    width = width_mm / 25.4, height = height_mm / 25.4, bg = "white")
  print(plot)
  dev.off()
  ragg::agg_png(file.path(FIG_DIR, paste0(stem, ".png")),
    width = width_mm / 25.4, height = height_mm / 25.4,
    units = "in", res = 600, background = "white")
  print(plot)
  dev.off()
}

cat("Stage 89 final lineage Harmony integration: ", LINEAGE, "\n", sep = "")
manifest <- fread(MANIFEST_FILE)
if (!all(manifest$lineage == LINEAGE)) stop("Manifest lineage mismatch")
cap_meta <- manifest[dataset == "CAP"]
gse_meta <- manifest[dataset == "GSE176171"]

cat("Reading CAP DecontX-adjusted counts and GSE176171 deposited integer counts\n")
cap_source <- readRDS(CAP_OBJECT)
DefaultAssay(cap_source) <- "RNA"
cap_idx <- match(cap_meta$cell_id, colnames(cap_source))
if (anyNA(cap_idx)) stop("CAP lineage cells missing from source object")
cap_counts <- LayerData(cap_source[["RNA"]], layer = "counts")[, cap_idx, drop = FALSE]
colnames(cap_counts) <- cap_meta$cell_key
rm(cap_source)
gc(verbose = FALSE)

gse_barcodes <- fread(cmd = paste("gzip -dc", shQuote(GSE_BARCODES)),
  header = FALSE, col.names = "cell_id")$cell_id
gse_features <- fread(cmd = paste("gzip -dc", shQuote(GSE_FEATURES)),
  header = FALSE, col.names = c("ensembl_id", "gene_symbol", "feature_type"))
gse_idx <- match(gse_meta$cell_id, gse_barcodes)
if (anyNA(gse_idx)) stop("GSE lineage cells missing from matrix")
gse_full <- as(readMM(gzfile(GSE_MATRIX)), "dgCMatrix")
gse_counts <- gse_full[, gse_idx, drop = FALSE]
rm(gse_full, gse_barcodes, gse_idx)
gc(verbose = FALSE)
gse_counts <- aggregate_duplicate_symbols(gse_counts, gse_features$gene_symbol)
colnames(gse_counts) <- gse_meta$cell_key

common_genes <- sort(intersect(rownames(cap_counts), rownames(gse_counts)))
if (length(common_genes) < 15000L) stop("Too few common genes")
cap_counts <- cap_counts[common_genes, , drop = FALSE]
gse_counts <- gse_counts[common_genes, , drop = FALSE]

get_hvgs <- function(counts) {
  x <- CreateSeuratObject(counts = counts, min.cells = 0, min.features = 0)
  x <- NormalizeData(x, verbose = FALSE)
  x <- FindVariableFeatures(x, selection.method = "vst",
    nfeatures = min(N_HVG_DATASET, nrow(x)), verbose = FALSE)
  h <- VariableFeatures(x)
  rm(x)
  gc(verbose = FALSE)
  h
}
cap_hvgs <- get_hvgs(cap_counts)
gse_hvgs <- get_hvgs(gse_counts)
hvg_rank <- rbindlist(list(
  data.table(feature = cap_hvgs, dataset = "CAP", rank = seq_along(cap_hvgs)),
  data.table(feature = gse_hvgs, dataset = "GSE176171", rank = seq_along(gse_hvgs))
))
hvg_summary <- hvg_rank[, .(
  n_datasets = uniqueN(dataset), best_rank = min(rank), mean_rank = mean(rank)
), by = feature]
setorder(hvg_summary, -n_datasets, best_rank, mean_rank, feature)
features_use <- head(hvg_summary$feature, N_FEATURES_MAX)
fwrite(hvg_summary, file.path(OUT_DIR, "stage89_hvg_ranking_v1.csv.gz"), compress = "gzip")

combined <- cbind(cap_counts, gse_counts)
rm(cap_counts, gse_counts)
gc(verbose = FALSE)
meta <- rbindlist(list(cap_meta, gse_meta), use.names = TRUE)
meta <- meta[match(colnames(combined), cell_key)]
meta_df <- as.data.frame(meta)
rownames(meta_df) <- meta_df$cell_key
obj <- CreateSeuratObject(counts = combined, meta.data = meta_df,
  min.cells = 0, min.features = 0, project = paste0("final_", LINEAGE))
rm(combined, meta_df)
gc(verbose = FALSE)
obj <- NormalizeData(obj, verbose = FALSE)
VariableFeatures(obj) <- features_use
obj <- ScaleData(obj, features = features_use, verbose = FALSE)
obj <- RunPCA(obj, features = features_use, npcs = N_PCS,
  seed.use = SEED, verbose = FALSE)
obj <- RunHarmony(obj, group.by.vars = "batch_id", reduction.use = "pca",
  dims.use = seq_len(N_PCS), reduction.save = "harmony", assay.use = "RNA",
  project.dim = FALSE, plot_convergence = FALSE, verbose = TRUE)
dims_use <- DIMS_USE[DIMS_USE <= ncol(Embeddings(obj, "harmony"))]
obj <- FindNeighbors(obj, reduction = "harmony", dims = dims_use,
  k.param = GRAPH_K, verbose = FALSE)
obj <- FindClusters(obj, resolution = CLUSTER_RESOLUTION,
  cluster.name = "integrated_cluster", random.seed = SEED, verbose = FALSE)
obj <- RunUMAP(obj, reduction = "harmony", dims = dims_use,
  n.neighbors = UMAP_K, min.dist = UMAP_MIN_DIST, seed.use = SEED,
  reduction.name = "umap", verbose = FALSE)

coords <- as.data.table(Embeddings(obj, "umap"), keep.rownames = "cell_key")
setnames(coords, names(coords)[2:3], c("UMAP_1", "UMAP_2"))
meta_export <- as.data.table(obj[[]], keep.rownames = "cell_key")
coords <- merge(coords, meta_export[, .(
  cell_key, cell_id, dataset, lineage, independent_cluster,
  independent_state, library_id, donor_id, depot, batch_id,
  integrated_cluster, nCount_RNA, nFeature_RNA
)], by = "cell_key", all.x = TRUE, sort = FALSE)
coords[, dataset_state := paste(dataset, independent_state, sep = " | ")]
fwrite(coords, file.path(OUT_DIR,
  paste0("stage89_", LINEAGE, "_harmony_umap_source_v1.csv.gz")), compress = "gzip")

emb <- as.data.table(Embeddings(obj, "harmony")[, dims_use, drop = FALSE],
  keep.rownames = "cell_key")
emb <- merge(emb, coords[, .(cell_key, dataset, independent_cluster,
  independent_state, dataset_state)], by = "cell_key", all.x = TRUE, sort = FALSE)
hcols <- grep("^harmony_", names(emb), value = TRUE)
centroids <- emb[, lapply(.SD, mean), by = .(
  dataset, independent_cluster, independent_state, dataset_state
), .SDcols = hcols]
fwrite(centroids, file.path(OUT_DIR, "stage89_state_harmony_centroids_v1.csv"))

cap_cent <- centroids[dataset == "CAP"]
gse_cent <- centroids[dataset == "GSE176171"]
dist_rows <- vector("list", nrow(cap_cent) * nrow(gse_cent))
z <- 0L
for (i in seq_len(nrow(cap_cent))) for (j in seq_len(nrow(gse_cent))) {
  z <- z + 1L
  dist_rows[[z]] <- data.table(
    cap_cluster = cap_cent$independent_cluster[i],
    cap_state = cap_cent$independent_state[i],
    gse_cluster = gse_cent$independent_cluster[j],
    gse_state = gse_cent$independent_state[j],
    harmony_centroid_distance = sqrt(sum(
      (as.numeric(cap_cent[i, ..hcols]) - as.numeric(gse_cent[j, ..hcols]))^2
    ))
  )
}
distances <- rbindlist(dist_rows)
distances[, rank_within_cap := frank(harmony_centroid_distance), by = cap_cluster]
distances[, rank_within_gse := frank(harmony_centroid_distance), by = gse_cluster]
distances[, reciprocal_nearest := rank_within_cap == 1 & rank_within_gse == 1]
fwrite(distances, file.path(OUT_DIR, "stage89_cross_cohort_state_centroid_distances_v1.csv"))

cluster_cross <- dcast(coords, integrated_cluster ~ dataset_state,
  value.var = "cell_key", fun.aggregate = length)
fwrite(cluster_cross, file.path(OUT_DIR, "stage89_integrated_cluster_by_independent_state_v1.csv"))

nn_idx <- tryCatch(Indices(obj[["RNA_nn"]]), error = function(e) NULL)
if (!is.null(nn_idx)) {
  ds <- as.character(obj$dataset)
  state <- as.character(obj$dataset_state <- paste(obj$dataset, obj$independent_state, sep = " | "))
  neighbor_ds <- matrix(ds[nn_idx], nrow = nrow(nn_idx))
  neighbor_state <- matrix(state[nn_idx], nrow = nrow(nn_idx))
  knn_metrics <- data.table(
    cell_key = colnames(obj), dataset = ds,
    independent_state = as.character(obj$independent_state),
    cross_dataset_neighbor_fraction = rowMeans(neighbor_ds != ds),
    same_independent_state_neighbor_fraction = rowMeans(neighbor_state == state)
  )
  knn_summary <- knn_metrics[, .(
    n_nuclei = .N,
    median_cross_dataset_neighbor_fraction = median(cross_dataset_neighbor_fraction),
    median_same_independent_state_neighbor_fraction = median(same_independent_state_neighbor_fraction)
  ), by = .(dataset, independent_state)]
  fwrite(knn_summary, file.path(OUT_DIR, "stage89_state_neighbor_summary_v1.csv"))
}

parameter_manifest <- data.table(
  parameter = c("lineage", "seed", "n_nuclei", "common_genes", "features_use",
    "n_pcs", "dims", "harmony_group", "graph_k", "cluster_resolution",
    "umap_neighbors", "umap_min_dist"),
  value = c(LINEAGE, SEED, ncol(obj), length(common_genes), length(features_use),
    N_PCS, "1:30", "dataset__donor", GRAPH_K, CLUSTER_RESOLUTION,
    UMAP_K, UMAP_MIN_DIST)
)
fwrite(parameter_manifest, file.path(OUT_DIR, "stage89_parameter_manifest_v1.csv"))

theme_atlas <- theme_classic(base_size = 11, base_family = "Arial") + theme(
  axis.title = element_text(size = 12.5, face = "bold"),
  axis.text = element_blank(), axis.ticks = element_blank(),
  plot.title = element_text(size = 15, face = "bold"),
  legend.title = element_text(size = 11, face = "bold"),
  legend.text = element_text(size = 9.2),
  legend.key.height = grid::unit(4.2, "mm"), panel.grid = element_blank()
)
set.seed(SEED)
plot_dt <- coords[sample.int(.N)]
dataset_palette <- c("CAP" = "#2B6CB0", "GSE176171" = "#D1495B")
p_dataset <- ggplot(plot_dt, aes(UMAP_1, UMAP_2, colour = dataset)) +
  ggrastr::rasterise(geom_point(size = 0.35, alpha = 0.78, stroke = 0), dpi = 600) +
  scale_colour_manual(values = dataset_palette) + coord_equal() +
  labs(title = paste(gsub("_", "/", LINEAGE), "cross-cohort Harmony integration"),
    x = "UMAP 1", y = "UMAP 2", colour = "Dataset") + theme_atlas +
  guides(colour = guide_legend(override.aes = list(size = 3.3, alpha = 1)))
save_svg_png(p_dataset, paste0("stage89_", LINEAGE, "_umap_by_dataset_v1"))

depot_palette <- c("SAT" = "#3B82B8", "VAT" = "#C54A3D")
p_depot <- ggplot(plot_dt, aes(UMAP_1, UMAP_2, colour = depot)) +
  ggrastr::rasterise(geom_point(size = 0.35, alpha = 0.78, stroke = 0), dpi = 600) +
  scale_colour_manual(values = depot_palette) + coord_equal() +
  labs(title = paste(gsub("_", "/", LINEAGE), "states by adipose depot"),
    x = "UMAP 1", y = "UMAP 2", colour = "Depot") + theme_atlas +
  guides(colour = guide_legend(override.aes = list(size = 3.3, alpha = 1)))
save_svg_png(p_depot, paste0("stage89_", LINEAGE, "_umap_by_depot_v1"))

state_levels <- unique(coords$dataset_state)
state_colours <- setNames(scales::hue_pal(l = 62, c = 80)(length(state_levels)), state_levels)
p_state <- ggplot(plot_dt, aes(UMAP_1, UMAP_2, colour = dataset_state)) +
  ggrastr::rasterise(geom_point(size = 0.34, alpha = 0.84, stroke = 0), dpi = 600) +
  scale_colour_manual(values = state_colours) + coord_equal() +
  labs(title = paste(gsub("_", "/", LINEAGE), "independent states in the integrated space"),
    x = "UMAP 1", y = "UMAP 2", colour = "Independent state") + theme_atlas +
  theme(legend.text = element_text(size = 7.8), legend.key.height = grid::unit(3.5, "mm")) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1)))
save_svg_png(p_state, paste0("stage89_", LINEAGE, "_umap_by_independent_state_v1"), 285, 170)

saveRDS(Embeddings(obj, "harmony")[, dims_use, drop = FALSE],
  file.path(OUT_DIR, "stage89_harmony_embedding_dims1_30_v1.rds"), compress = TRUE)
writeLines(c(
  paste0("# Stage 89 ", LINEAGE, " final lineage Harmony integration"), "",
  "- Input: final Stage 88 lineage manifest; CAP geometry uses Stage 18 DecontX-adjusted counts and GSE176171 geometry uses deposited integer UMI counts.",
  "- HVGs were selected independently in each dataset; the cross-dataset ranked union defined PCA features.",
  "- Harmony corrected dataset-nested donor ID; SAT/VAT depot and independent state labels were not integration covariates.",
  "- Main UMAP parameters: dimensions 1:30, 150 neighbors, min.dist 0.1.",
  "- Independent labels were retained for centroid matching and post-integration validation.",
  "- Integrated clusters are diagnostic only and do not overwrite independent annotations.",
  "- Differential expression must reconstruct CAP raw integer counts from count-extraction objects and use deposited GSE176171 integer counts; Harmony values and CAP DecontX-adjusted counts are not count-model inputs.",
  "- Figures are R-generated Arial SVG and 600-dpi PNG."
), file.path(OUT_DIR, "stage89_methods_and_reproducibility_record_v1.md"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "stage89_sessionInfo_v1.txt"))
writeLines(c(
  paste0("Stage 89 complete: ", LINEAGE),
  paste0("n_nuclei=", ncol(obj)),
  "Harmony batch variable: dataset-nested donor; depot was not corrected."
), file.path(OUT_DIR, paste0("stage89_", LINEAGE, "_complete_v1.txt")))
cat("Stage 89 complete: ", LINEAGE, "\n", sep = "")
