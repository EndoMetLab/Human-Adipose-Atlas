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
options(future.globals.maxSize = 300 * 1024^3)

SEED <- 8701L
set.seed(SEED)
N_HVG_DATASET <- 3000L
N_FEATURES_MAX <- 4000L
N_PCS <- 50L
DIMS_USE <- 1:40
HVG_SKETCH_PER_TYPE <- 5000L
GRAPH_K <- 50L
UMAP_K <- 150L
UMAP_MIN_DIST <- 0.1

MANIFEST_FILE <- file.path(
  ROOT, "manifests/stage86_clean_all_cell_manifest_v1.csv.gz"
)
CAP_OBJECT <- file.path(
  ROOT, "objects/stage18_independent_discovery_v1/CAP_Jalkanen_2026_2725",
  "stage18_CAP_Jalkanen_2026_2725_independent_discovery_v1.seurat.rds"
)
GSE_MATRIX <- file.path(ROOT, "data/GSE176171/GSE176171_Hs10X.counts.mtx.gz")
GSE_FEATURES <- file.path(ROOT, "data/GSE176171/GSE176171_Hs10X.counts.features.tsv.gz")
GSE_BARCODES <- file.path(ROOT, "data/GSE176171/GSE176171_Hs10X.counts.barcodes.tsv.gz")
GSE_META <- file.path(
  ROOT, "results/stage21_gse176171_independent_paired_discovery_v1/inventory",
  "stage21_gse176171_human10x_curated_cell_metadata_v1.csv.gz"
)
OUT_DIR <- file.path(ROOT, "results/stage87_clean_all_cell_harmony_atlas_v1")
FIG_DIR <- file.path(OUT_DIR, "figures")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
LOG_FILE <- file.path(OUT_DIR, "stage87_clean_all_cell_harmony_atlas_v1.log")
sink(LOG_FILE, split = TRUE)
on.exit(sink(), add = TRUE)

required <- c(MANIFEST_FILE, CAP_OBJECT, GSE_MATRIX, GSE_FEATURES, GSE_BARCODES, GSE_META)
missing <- required[!file.exists(required)]
if (length(missing)) stop("Missing required files: ", paste(missing, collapse = "; "))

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

select_balanced_cells <- function(meta, max_per_type) {
  setDT(meta)
  meta[, .SD[sample.int(.N, min(.N, max_per_type))], by = broad_cell_type]$cell_key
}

get_ranked_hvgs <- function(counts, meta, nfeatures, max_per_type) {
  cells <- select_balanced_cells(copy(meta), max_per_type)
  x <- CreateSeuratObject(
    counts = counts[, cells, drop = FALSE], min.cells = 0, min.features = 0
  )
  x <- NormalizeData(x, verbose = FALSE)
  x <- FindVariableFeatures(
    x, selection.method = "vst", nfeatures = min(nfeatures, nrow(x)),
    verbose = FALSE
  )
  out <- VariableFeatures(x)
  rm(x)
  gc(verbose = FALSE)
  out
}

save_svg_png <- function(plot, stem, width_mm, height_mm) {
  svglite::svglite(
    file.path(FIG_DIR, paste0(stem, ".svg")),
    width = width_mm / 25.4, height = height_mm / 25.4, bg = "white"
  )
  print(plot)
  dev.off()
  ragg::agg_png(
    file.path(FIG_DIR, paste0(stem, ".png")),
    width = width_mm / 25.4, height = height_mm / 25.4,
    units = "in", res = 600, background = "white"
  )
  print(plot)
  dev.off()
}

cat("Stage 87 clean all-cell Harmony atlas\n")
manifest <- fread(MANIFEST_FILE)
if (nrow(manifest) != 347839L) stop("Unexpected manifest size: ", nrow(manifest))
if (anyDuplicated(manifest$cell_key)) stop("Duplicated cell_key in manifest")
cap_manifest <- manifest[dataset == "CAP"]
gse_manifest <- manifest[dataset == "GSE176171"]
cat("Manifest cells CAP/GSE: ", nrow(cap_manifest), "/", nrow(gse_manifest), "\n", sep = "")

cat("Reading CAP clean counts and metadata\n")
cap_source <- readRDS(CAP_OBJECT)
DefaultAssay(cap_source) <- "RNA"
cap_md <- as.data.table(cap_source[[]], keep.rownames = "cell_id")
cap_idx <- match(cap_manifest$cell_id, colnames(cap_source))
if (anyNA(cap_idx)) stop("CAP manifest cells missing from source object")
cap_counts <- LayerData(cap_source[["RNA"]], layer = "counts")[, cap_idx, drop = FALSE]
colnames(cap_counts) <- cap_manifest$cell_key
cap_meta <- merge(
  cap_manifest,
  cap_md[, .(
    cell_id, library_id = as.character(stage18_sample_id),
    donor_id = as.character(donor_id), tissue = as.character(tissue)
  )], by = "cell_id", all.x = TRUE, sort = FALSE
)
cap_meta[, depot := fifelse(
  grepl("subcutaneous", tissue, ignore.case = TRUE), "SAT",
  fifelse(grepl("visceral", tissue, ignore.case = TRUE), "VAT", NA_character_)
)]
if (anyNA(cap_meta$donor_id) || anyNA(cap_meta$depot)) stop("Incomplete CAP donor/depot metadata")
cap_meta[, cell_key := paste0("CAP__", cell_id)]
cap_meta <- cap_meta[match(colnames(cap_counts), cell_key)]
rm(cap_source, cap_md)
gc(verbose = FALSE)

cat("Reading GSE176171 clean counts and metadata\n")
gse_barcodes <- fread(
  cmd = paste("gzip -dc", shQuote(GSE_BARCODES)), header = FALSE,
  col.names = "cell_id"
)$cell_id
gse_features <- fread(
  cmd = paste("gzip -dc", shQuote(GSE_FEATURES)), header = FALSE,
  col.names = c("ensembl_id", "gene_symbol", "feature_type")
)
gse_idx <- match(gse_manifest$cell_id, gse_barcodes)
if (anyNA(gse_idx)) stop("GSE manifest cells missing from count matrix")
gse_full <- as(readMM(gzfile(GSE_MATRIX)), "dgCMatrix")
if (nrow(gse_full) != nrow(gse_features) || ncol(gse_full) != length(gse_barcodes)) {
  stop("GSE matrix dimensions do not match feature/barcode files")
}
gse_counts <- gse_full[, gse_idx, drop = FALSE]
rm(gse_full)
gc(verbose = FALSE)
gse_counts <- aggregate_duplicate_symbols(gse_counts, gse_features$gene_symbol)
colnames(gse_counts) <- gse_manifest$cell_key
gse_md <- fread(GSE_META)
gse_meta <- merge(
  gse_manifest,
  gse_md[, .(
    cell_id, library_id = as.character(library_id),
    donor_id = as.character(donor_id_curated), depot_raw = as.character(depot)
  )], by = "cell_id", all.x = TRUE, sort = FALSE
)
gse_meta[, depot := fifelse(
  depot_raw %chin% c("subcutaneous", "SAT"), "SAT",
  fifelse(depot_raw %chin% c("omental_visceral", "visceral", "VAT"), "VAT", NA_character_)
)]
if (anyNA(gse_meta$donor_id) || anyNA(gse_meta$depot)) stop("Incomplete GSE donor/depot metadata")
gse_meta[, cell_key := paste0("GSE176171__", cell_id)]
gse_meta <- gse_meta[match(colnames(gse_counts), cell_key)]
rm(gse_md, gse_barcodes, gse_idx)
gc(verbose = FALSE)

common_genes <- sort(intersect(rownames(cap_counts), rownames(gse_counts)))
if (length(common_genes) < 15000L) stop("Too few common genes: ", length(common_genes))
cap_counts <- cap_counts[common_genes, , drop = FALSE]
gse_counts <- gse_counts[common_genes, , drop = FALSE]
cat("Common genes: ", length(common_genes), "\n", sep = "")

cap_meta[, dataset := "CAP"]
gse_meta[, dataset := "GSE176171"]
meta <- rbindlist(list(
  cap_meta[, .(cell_key, cell_id, dataset, broad_cell_type, sample_id,
    library_id, donor_id, depot, selection_source)],
  gse_meta[, .(cell_key, cell_id, dataset, broad_cell_type, sample_id,
    library_id, donor_id, depot, selection_source)]
), use.names = TRUE)
meta[, batch_id := paste(dataset, donor_id, sep = "__")]
meta <- meta[match(c(colnames(cap_counts), colnames(gse_counts)), cell_key)]
if (anyNA(meta$cell_key)) stop("Metadata ordering failed")

cat("Selecting balanced independent HVGs\n")
cap_hvgs <- get_ranked_hvgs(cap_counts, meta[dataset == "CAP"],
  N_HVG_DATASET, HVG_SKETCH_PER_TYPE)
gse_hvgs <- get_ranked_hvgs(gse_counts, meta[dataset == "GSE176171"],
  N_HVG_DATASET, HVG_SKETCH_PER_TYPE)
hvg_rank <- rbindlist(list(
  data.table(feature = cap_hvgs, dataset = "CAP", rank = seq_along(cap_hvgs)),
  data.table(feature = gse_hvgs, dataset = "GSE176171", rank = seq_along(gse_hvgs))
))
hvg_summary <- hvg_rank[, .(
  n_datasets = uniqueN(dataset), best_rank = min(rank), mean_rank = mean(rank)
), by = feature]
setorder(hvg_summary, -n_datasets, best_rank, mean_rank, feature)
features_use <- head(hvg_summary$feature, N_FEATURES_MAX)

broad_markers <- unique(c(
  "ADIPOQ", "PLIN1", "LPL", "LEP", "COL1A1", "DCN", "PDGFRA", "COL3A1",
  "PTPRC", "LST1", "TYROBP", "FCER1G", "PECAM1", "VWF", "EMCN", "KDR",
  "FLT4", "CCL21", "PDPN", "LYVE1", "MSLN", "KRT19", "KRT8", "WT1",
  "UPK3B", "RGS5", "CSPG4", "ACTA2", "MCAM", "CD3D", "CD247", "NKG7",
  "MS4A1", "TPSAB1", "KIT", "CPA3", "HDC", "S100B", "SOX10", "PLP1", "MPZ"
))
features_use <- unique(c(features_use, intersect(broad_markers, common_genes)))
fwrite(hvg_summary, file.path(OUT_DIR, "stage87_balanced_hvg_ranking_v1.csv.gz"),
  compress = "gzip")
fwrite(data.table(feature = features_use),
  file.path(OUT_DIR, "stage87_features_used_v1.csv"))

cat("Constructing full clean atlas: ", nrow(meta), " nuclei and ",
  length(features_use), " PCA features\n", sep = "")
combined_counts <- cbind(cap_counts, gse_counts)
rm(cap_counts, gse_counts)
gc(verbose = FALSE)
meta_df <- as.data.frame(meta)
rownames(meta_df) <- meta_df$cell_key
obj <- CreateSeuratObject(
  counts = combined_counts, meta.data = meta_df,
  min.cells = 0, min.features = 0, project = "clean_all_cell_atlas"
)
rm(combined_counts, meta_df)
gc(verbose = FALSE)
obj <- NormalizeData(obj, verbose = FALSE)
VariableFeatures(obj) <- features_use
obj <- ScaleData(obj, features = features_use, verbose = FALSE)
obj <- RunPCA(obj, features = features_use, npcs = N_PCS,
  seed.use = SEED, verbose = FALSE)

cat("Running Harmony on dataset-nested donor labels; depot is not corrected\n")
obj <- RunHarmony(
  obj, group.by.vars = "batch_id", reduction.use = "pca",
  dims.use = seq_len(N_PCS), reduction.save = "harmony",
  assay.use = "RNA", project.dim = FALSE,
  plot_convergence = FALSE, verbose = TRUE
)
dims_use <- DIMS_USE[DIMS_USE <= ncol(Embeddings(obj, "harmony"))]

cat("Building Harmony kNN and UMAP\n")
nn <- FindNeighbors(
  Embeddings(obj, "harmony")[, dims_use, drop = FALSE],
  k.param = GRAPH_K, compute.SNN = FALSE, return.neighbor = TRUE,
  nn.method = "annoy", annoy.metric = "euclidean", verbose = FALSE
)
nn_idx <- tryCatch(Indices(nn), error = function(e) nn@nn.idx)
if (nrow(nn_idx) != ncol(obj)) stop("Neighbor index row count mismatch")
obj <- RunUMAP(
  obj, reduction = "harmony", dims = dims_use,
  n.neighbors = UMAP_K, min.dist = UMAP_MIN_DIST,
  seed.use = SEED, reduction.name = "umap", verbose = FALSE
)

coords <- as.data.table(Embeddings(obj, "umap"), keep.rownames = "cell_key")
setnames(coords, names(coords)[2:3], c("UMAP_1", "UMAP_2"))
meta_export <- as.data.table(obj[[]], keep.rownames = "cell_key")
coords <- merge(
  coords,
  meta_export[, .(cell_key, cell_id, dataset, broad_cell_type, sample_id,
    library_id, donor_id, depot, batch_id, nCount_RNA, nFeature_RNA)],
  by = "cell_key", all.x = TRUE, sort = FALSE
)
fwrite(coords, file.path(OUT_DIR, "stage87_clean_all_cell_harmony_umap_source_v1.csv.gz"),
  compress = "gzip")

cat("Calculating neighbor mixing and broad-label purity\n")
broad <- as.character(obj$broad_cell_type)
dataset <- as.character(obj$dataset)
depot <- as.character(obj$depot)
donor <- as.character(obj$donor_id)
neighbor_broad <- matrix(broad[nn_idx], nrow = nrow(nn_idx))
neighbor_dataset <- matrix(dataset[nn_idx], nrow = nrow(nn_idx))
neighbor_depot <- matrix(depot[nn_idx], nrow = nrow(nn_idx))
neighbor_donor <- matrix(donor[nn_idx], nrow = nrow(nn_idx))
cell_metrics <- data.table(
  cell_key = colnames(obj), dataset = dataset, broad_cell_type = broad,
  depot = depot,
  broad_neighbor_purity = rowMeans(neighbor_broad == broad),
  cross_dataset_neighbor_fraction = rowMeans(neighbor_dataset != dataset),
  same_depot_neighbor_fraction = rowMeans(neighbor_depot == depot),
  same_donor_neighbor_fraction = rowMeans(neighbor_donor == donor)
)
dataset_props <- cell_metrics[, .N, by = .(broad_cell_type, dataset)]
dataset_props[, broad_total := sum(N), by = broad_cell_type]
dataset_props[, expected_cross_dataset_fraction := (broad_total - N) / broad_total]
cell_metrics <- merge(
  cell_metrics, dataset_props[, .(broad_cell_type, dataset,
    expected_cross_dataset_fraction)],
  by = c("broad_cell_type", "dataset"), all.x = TRUE, sort = FALSE
)
cell_metrics[, normalized_cross_dataset_mixing := fifelse(
  expected_cross_dataset_fraction > 0,
  pmin(1, cross_dataset_neighbor_fraction / expected_cross_dataset_fraction),
  NA_real_
)]
mixing_summary <- cell_metrics[, .(
  n_nuclei = .N,
  median_broad_neighbor_purity = median(broad_neighbor_purity),
  median_cross_dataset_neighbor_fraction = median(cross_dataset_neighbor_fraction),
  median_expected_cross_dataset_fraction = median(expected_cross_dataset_fraction),
  median_normalized_cross_dataset_mixing = median(normalized_cross_dataset_mixing,
    na.rm = TRUE),
  median_same_depot_neighbor_fraction = median(same_depot_neighbor_fraction),
  median_same_donor_neighbor_fraction = median(same_donor_neighbor_fraction)
), by = .(broad_cell_type, dataset)]
fwrite(mixing_summary, file.path(OUT_DIR, "stage87_neighbor_mixing_summary_v1.csv"))
fwrite(cell_metrics, file.path(OUT_DIR, "stage87_cell_level_neighbor_metrics_v1.csv.gz"),
  compress = "gzip")

cat("Calculating broad marker support from raw counts\n")
available_markers <- intersect(broad_markers, rownames(obj))
raw <- LayerData(obj[["RNA"]], layer = "counts", features = available_markers,
  fast = FALSE)
raw <- raw[, colnames(obj), drop = FALSE]
if (!identical(colnames(raw), colnames(obj))) stop("Marker count columns are not aligned to object metadata")
libsize <- obj$nCount_RNA[colnames(raw)]
libsize[libsize == 0] <- 1
lognorm_markers <- raw %*% Diagonal(x = 10000 / libsize)
lognorm_markers@x <- log1p(lognorm_markers@x)
marker_source <- rbindlist(lapply(unique(broad), function(ct) {
  idx <- which(broad == ct)
  data.table(
    broad_cell_type = ct, gene = available_markers,
    pct_expr = 100 * as.numeric(Matrix::rowMeans(raw[, idx, drop = FALSE] > 0)),
    avg_log1p_cpm = as.numeric(Matrix::rowMeans(lognorm_markers[, idx, drop = FALSE]))
  )
}))
marker_source[, scaled_expression := {
  s <- sd(avg_log1p_cpm)
  if (!is.finite(s) || s == 0) rep(0, .N) else
    (avg_log1p_cpm - mean(avg_log1p_cpm)) / s
}, by = gene]
fwrite(marker_source, file.path(OUT_DIR, "stage87_broad_marker_dotplot_source_v1.csv"))

parameter_manifest <- data.table(
  parameter = c(
    "seed", "n_nuclei", "common_genes", "hvg_per_dataset",
    "max_pca_features", "actual_pca_features", "n_pcs", "dims",
    "harmony_group", "graph_k", "umap_neighbors", "umap_min_dist"
  ),
  value = c(
    SEED, ncol(obj), length(common_genes), N_HVG_DATASET,
    N_FEATURES_MAX, length(features_use), N_PCS,
    paste0(min(dims_use), ":", max(dims_use)), "dataset__donor",
    GRAPH_K, UMAP_K, UMAP_MIN_DIST
  )
)
fwrite(parameter_manifest, file.path(OUT_DIR, "stage87_parameter_manifest_v1.csv"))

cat("Rendering publication figures in R\n")
broad_levels <- c(
  "Adipocyte", "Stromal/ASC", "Myeloid/DC", "Endothelial",
  "Lymphatic endothelial", "Mesothelial", "Mesothelial/stromal",
  "Pericyte/SMC", "Lymphoid", "Mast", "Neural-like"
)
broad_palette <- c(
  "Adipocyte" = "#E69F00", "Stromal/ASC" = "#009E73",
  "Myeloid/DC" = "#3C78D8", "Endothelial" = "#56B4E9",
  "Lymphatic endothelial" = "#B79F00", "Mesothelial" = "#CC79A7",
  "Mesothelial/stromal" = "#B07AA1", "Pericyte/SMC" = "#8C6D31",
  "Lymphoid" = "#7B61A8", "Mast" = "#D55E00", "Neural-like" = "#8C564B"
)
coords[, broad_cell_type := factor(broad_cell_type, levels = broad_levels)]
set.seed(SEED)
coords_plot <- coords[sample.int(.N)]
theme_atlas <- theme_classic(base_size = 11, base_family = "Arial") +
  theme(
    axis.title = element_text(size = 12.5, face = "bold"),
    axis.text = element_blank(), axis.ticks = element_blank(),
    plot.title = element_text(size = 15, face = "bold"),
    plot.subtitle = element_text(size = 10, colour = "#555555",
      margin = margin(2, 0, 7, 0)),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 9.5),
    legend.key.height = grid::unit(4.5, "mm"), panel.grid = element_blank()
  )
p_broad <- ggplot(coords_plot, aes(UMAP_1, UMAP_2, colour = broad_cell_type)) +
  ggrastr::rasterise(geom_point(size = 0.28, alpha = 0.86, stroke = 0), dpi = 600) +
  scale_colour_manual(values = broad_palette, drop = TRUE) + coord_equal() +
  labs(
    title = "Integrated human adipose all-cell atlas",
    subtitle = paste0(format(nrow(coords), big.mark = ","),
      " nuclei from two independently processed cohorts"),
    x = "UMAP 1", y = "UMAP 2", colour = "Broad cell type"
  ) + theme_atlas +
  guides(colour = guide_legend(override.aes = list(size = 3.2, alpha = 1)))
save_svg_png(p_broad, "stage87_all_cell_harmony_umap_by_broad_cell_type_v1", 245, 160)

dataset_palette <- c("CAP" = "#2B6CB0", "GSE176171" = "#D1495B")
p_dataset <- ggplot(coords_plot, aes(UMAP_1, UMAP_2, colour = dataset)) +
  ggrastr::rasterise(geom_point(size = 0.25, alpha = 0.72, stroke = 0), dpi = 600) +
  scale_colour_manual(values = dataset_palette) + coord_equal() +
  labs(title = "Dataset distribution in the integrated atlas",
    x = "UMAP 1", y = "UMAP 2", colour = "Dataset") + theme_atlas +
  guides(colour = guide_legend(override.aes = list(size = 3.4, alpha = 1)))
save_svg_png(p_dataset, "stage87_all_cell_harmony_umap_by_dataset_v1", 220, 150)

depot_palette <- c("SAT" = "#3B82B8", "VAT" = "#C54A3D")
p_depot <- ggplot(coords_plot, aes(UMAP_1, UMAP_2, colour = depot)) +
  ggrastr::rasterise(geom_point(size = 0.25, alpha = 0.72, stroke = 0), dpi = 600) +
  scale_colour_manual(values = depot_palette) + coord_equal() +
  labs(title = "Adipose depot distribution in the integrated atlas",
    x = "UMAP 1", y = "UMAP 2", colour = "Depot") + theme_atlas +
  guides(colour = guide_legend(override.aes = list(size = 3.4, alpha = 1)))
save_svg_png(p_depot, "stage87_all_cell_harmony_umap_by_depot_v1", 220, 150)

marker_source[, broad_cell_type := factor(broad_cell_type, levels = rev(broad_levels))]
marker_source[, gene := factor(gene, levels = available_markers)]
p_dot <- ggplot(marker_source, aes(gene, broad_cell_type)) +
  geom_point(aes(size = pct_expr, colour = scaled_expression), alpha = 0.97) +
  scale_size_continuous(
    name = "Nuclei expressed", range = c(0.7, 7), limits = c(0, 100),
    breaks = c(10, 25, 50, 75), labels = c("10%", "25%", "50%", "75%")
  ) +
  scale_colour_gradientn(
    name = "Scaled expression",
    colours = c("#EFEFEF", "#E8B46A", "#D97937", "#A9342A"),
    values = scales::rescale(c(-1.5, 0, 1, 2.5)), limits = c(-1.5, 2.5),
    oob = scales::squish, breaks = c(-1, 0, 1, 2)
  ) +
  labs(title = "Broad-lineage marker support in the integrated atlas",
    subtitle = "Original integer counts; raw UMI > 0 defines detection",
    x = NULL, y = NULL) +
  theme_minimal(base_size = 10.5, base_family = "Arial") +
  theme(
    panel.grid.major = element_line(linewidth = 0.24, colour = "#E4E4E4"),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 55, hjust = 1, size = 9.5,
      face = "bold", colour = "black"),
    axis.text.y = element_text(size = 10.2, face = "bold", colour = "#222222"),
    plot.title = element_text(size = 14, face = "bold"),
    plot.subtitle = element_text(size = 9.5, colour = "#555555",
      margin = margin(2, 0, 8, 0)),
    legend.title = element_text(size = 10.5, face = "bold"),
    legend.text = element_text(size = 9.5), legend.position = "right",
    plot.margin = margin(15, 12, 10, 8)
  )
save_svg_png(p_dot, "stage87_all_cell_broad_marker_dotplot_v1", 330, 150)

harmony_embedding <- Embeddings(obj, "harmony")[, dims_use, drop = FALSE]
saveRDS(harmony_embedding,
  file.path(OUT_DIR, "stage87_harmony_embedding_dims1_40_v1.rds"), compress = TRUE)

writeLines(c(
  "# Stage 87 clean all-cell Harmony atlas",
  "",
  "- Input: Stage 86 final clean cell manifest and original integer UMI counts.",
  "- HVGs were selected independently on broad-lineage-balanced sketches and ranked across datasets.",
  "- PCA and Harmony used all retained nuclei; no downsampling was applied to the atlas embedding.",
  "- Harmony batch variable: dataset-nested donor ID. SAT/VAT depot was never supplied as a correction variable.",
  "- UMAP: Harmony dimensions 1:40, 150 neighbors, min.dist 0.1.",
  "- Integration quality: k=50 neighbor broad-label purity and dataset mixing normalized to broad-type dataset availability.",
  "- Differential expression is not performed on Harmony values; downstream inference must use original counts at donor level.",
  "- Figures were generated in R with Arial text and exported as SVG plus 600-dpi PNG."
), file.path(OUT_DIR, "stage87_methods_and_reproducibility_record_v1.md"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "stage87_sessionInfo_v1.txt"))
cat("Stage 87 complete\n")
