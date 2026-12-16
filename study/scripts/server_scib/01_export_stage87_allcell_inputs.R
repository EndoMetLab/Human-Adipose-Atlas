#!/usr/bin/env Rscript
# Read-only extraction of exact Stage 87 clean all-cell atlas (347,839 nuclei x 3,804 HVGs),
# full-library log1p(CP10K) normalized HVG matrix, raw integer-rounded HVG counts,
# exact Stage 87 Baseline PCA (1:40) and R Harmony (1:40) embeddings.

ROOT <- "./work/server"
PROJECT_LIB <- file.path(ROOT, "r_libs/stage1_stage2_v1")
if (dir.exists(PROJECT_LIB)) .libPaths(c(PROJECT_LIB, .libPaths()))

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(data.table)
  library(harmony)
})
if (requireNamespace("future", quietly = TRUE)) future::plan("sequential")
options(future.globals.maxSize = 300 * 1024^3)

SEED <- 8701L
set.seed(SEED)
N_PCS <- 50L
DIMS_USE <- 1:40

WORK_IN <- "./work/benchmark/inputs"
WORK_EMB <- "./work/benchmark/embeddings"
HOME_OUT <- "./study/scib_allcell_v1"
dir.create(WORK_IN, recursive = TRUE, showWarnings = FALSE)
dir.create(WORK_EMB, recursive = TRUE, showWarnings = FALSE)
dir.create(HOME_OUT, recursive = TRUE, showWarnings = FALSE)

MANIFEST_FILE <- file.path(ROOT, "manifests/stage86_clean_all_cell_manifest_v1.csv.gz")
FEATURES_FILE <- file.path(ROOT, "results/stage87_clean_all_cell_harmony_atlas_v1/stage87_features_used_v1.csv")
STAGE87_NEIGH_SUMMARY <- file.path(ROOT, "results/stage87_clean_all_cell_harmony_atlas_v1/stage87_neighbor_mixing_summary_v1.csv")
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

cat("[1/6] Loading Stage 86 manifest and locked 3,804 Stage 87 features...\n")
manifest <- fread(MANIFEST_FILE)
stopifnot(nrow(manifest) == 347839L, !anyDuplicated(manifest$cell_key))
features_use <- fread(FEATURES_FILE)$feature
cat("Features count:", length(features_use), "\n")

cap_manifest <- manifest[dataset == "CAP"]
gse_manifest <- manifest[dataset == "GSE176171"]

cat("[2/6] Reading CAP clean counts (read-only)...\n")
cap_source <- readRDS(CAP_OBJECT)
DefaultAssay(cap_source) <- "RNA"
cap_md <- as.data.table(cap_source[[]], keep.rownames = "cell_id")
cap_idx <- match(cap_manifest$cell_id, colnames(cap_source))
stopifnot(!anyNA(cap_idx))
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
stopifnot(!anyNA(cap_meta$donor_id), !anyNA(cap_meta$depot))
cap_meta[, cell_key := paste0("CAP__", cell_id)]
cap_meta <- cap_meta[match(colnames(cap_counts), cell_key)]
rm(cap_source, cap_md); gc(verbose = FALSE)

cat("[3/6] Reading GSE176171 integer UMI counts (read-only)...\n")
gse_barcodes <- fread(cmd = paste("gzip -dc", shQuote(GSE_BARCODES)), header = FALSE, col.names = "cell_id")$cell_id
gse_features <- fread(cmd = paste("gzip -dc", shQuote(GSE_FEATURES)), header = FALSE,
                      col.names = c("ensembl_id", "gene_symbol", "feature_type"))
gse_idx <- match(gse_manifest$cell_id, gse_barcodes)
stopifnot(!anyNA(gse_idx))
gse_full <- as(readMM(gzfile(GSE_MATRIX)), "dgCMatrix")
gse_counts <- gse_full[, gse_idx, drop = FALSE]
rm(gse_full); gc(verbose = FALSE)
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
stopifnot(!anyNA(gse_meta$donor_id), !anyNA(gse_meta$depot))
gse_meta[, cell_key := paste0("GSE176171__", cell_id)]
gse_meta <- gse_meta[match(colnames(gse_counts), cell_key)]
rm(gse_md, gse_barcodes, gse_idx); gc(verbose = FALSE)

common_genes <- sort(intersect(rownames(cap_counts), rownames(gse_counts)))
stopifnot(all(features_use %in% common_genes))
cap_counts <- cap_counts[common_genes, , drop = FALSE]
gse_counts <- gse_counts[common_genes, , drop = FALSE]

cap_meta[, dataset := "CAP"]
gse_meta[, dataset := "GSE176171"]
meta <- rbindlist(list(
  cap_meta[, .(cell_key, cell_id, dataset, broad_cell_type, sample_id, library_id, donor_id, depot, analysis_subtype)],
  gse_meta[, .(cell_key, cell_id, dataset, broad_cell_type, sample_id, library_id, donor_id, depot, analysis_subtype)]
), use.names = TRUE)
meta[, batch_id := paste(dataset, donor_id, sep = "__")]
meta <- meta[match(c(colnames(cap_counts), colnames(gse_counts)), cell_key)]
stopifnot(!anyNA(meta$cell_key))

cat("[4/6] Building Seurat object on 26,958 shared genes, computing exact PCA (1:50) & R Harmony (1:40)...\n")
combined_counts <- cbind(cap_counts, gse_counts)
rm(cap_counts, gse_counts); gc(verbose = FALSE)

# Full-gene library size before subsetting to 3,804 HVGs
lib_sizes <- Matrix::colSums(combined_counts)
meta[, total_counts_shared := lib_sizes]

meta_df <- as.data.frame(meta)
rownames(meta_df) <- meta_df$cell_key
obj <- CreateSeuratObject(counts = combined_counts, meta.data = meta_df, min.cells = 0, min.features = 0)
rm(combined_counts, meta_df); gc(verbose = FALSE)

obj <- NormalizeData(obj, verbose = FALSE)
VariableFeatures(obj) <- features_use
obj <- ScaleData(obj, features = features_use, verbose = FALSE)
obj <- RunPCA(obj, features = features_use, npcs = N_PCS, seed.use = SEED, verbose = FALSE)

set.seed(SEED)
obj <- RunHarmony(
  obj, group.by.vars = "batch_id", reduction.use = "pca",
  dims.use = seq_len(N_PCS), reduction.save = "harmony",
  assay.use = "RNA", project.dim = FALSE, plot_convergence = FALSE, verbose = TRUE
)

pca_40 <- Embeddings(obj, "pca")[, DIMS_USE, drop = FALSE]
pca_50 <- Embeddings(obj, "pca")
harm_40 <- Embeddings(obj, "harmony")[, DIMS_USE, drop = FALSE]

cat("[5/6] Exporting HVG counts (rounded integer for NB models) & full-lib log1p(CP10K) HVG matrix...\n")
hvg_counts <- LayerData(obj[["RNA"]], layer = "counts")[features_use, , drop = FALSE]
hvg_counts@x <- round(pmax(hvg_counts@x, 0))
hvg_counts <- drop0(hvg_counts)

hvg_lognorm <- LayerData(obj[["RNA"]], layer = "data")[features_use, , drop = FALSE]

writeMM(hvg_counts, file.path(WORK_IN, "hvg_counts_int.mtx"))
writeMM(hvg_lognorm, file.path(WORK_IN, "hvg_lognorm.mtx"))
writeLines(features_use, file.path(WORK_IN, "features_3804.txt"))
fwrite(meta, file.path(WORK_IN, "cell_metadata_347839.csv.gz"))

fwrite(as.data.table(pca_50), file.path(WORK_EMB, "X_pca_50.csv.gz"))
fwrite(as.data.table(pca_40), file.path(WORK_EMB, "Unintegrated_PCA_40.csv.gz"))
fwrite(as.data.table(harm_40), file.path(WORK_EMB, "Harmony_R_40.csv.gz"))

cat("[6/6] Export complete.\n")
writeLines("EXPORT_OK", file.path(HOME_OUT, "r_export_status.txt"))
