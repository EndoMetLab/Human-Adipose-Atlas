#!/usr/bin/env Rscript

ROOT <- Sys.getenv("SCRNA_ROOT", "./work/server")
PROJECT_LIB <- file.path(ROOT, "r_libs/stage1_stage2_v1")
if (dir.exists(PROJECT_LIB)) .libPaths(c(PROJECT_LIB, .libPaths()))

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(data.table)
})

MANIFEST_FILE <- file.path(ROOT, "manifests/stage86_clean_all_cell_manifest_v1.csv.gz")
CAP_OBJECT <- file.path(
  ROOT, "objects/stage18_independent_discovery_v1/CAP_Jalkanen_2026_2725",
  "stage18_CAP_Jalkanen_2026_2725_independent_discovery_v1.seurat.rds"
)
GSE_MATRIX <- file.path(ROOT, "data/GSE176171/GSE176171_Hs10X.counts.mtx.gz")
GSE_FEATURES <- file.path(ROOT, "data/GSE176171/GSE176171_Hs10X.counts.features.tsv.gz")
GSE_BARCODES <- file.path(ROOT, "data/GSE176171/GSE176171_Hs10X.counts.barcodes.tsv.gz")
OUT_DIR <- file.path(ROOT, "results/stage87_clean_all_cell_harmony_atlas_v1")

markers_by_type <- list(
  Adipocyte = c("ADIPOQ", "PLIN1", "LPL", "LEP"),
  `Stromal/ASC` = c("COL1A1", "DCN", "PDGFRA", "COL3A1"),
  Mesothelial = c("MSLN", "KRT19", "KRT8", "WT1", "UPK3B"),
  `Pericyte/SMC` = c("RGS5", "CSPG4", "ACTA2", "MCAM"),
  Endothelial = c("PECAM1", "VWF", "EMCN", "KDR"),
  `Lymphatic endothelial` = c("FLT4", "CCL21", "PDPN", "LYVE1"),
  `Myeloid/DC` = c("PTPRC", "LST1", "TYROBP", "FCER1G"),
  Lymphoid = c("CD3D", "CD247", "NKG7", "MS4A1"),
  Mast = c("TPSAB1", "KIT", "CPA3", "HDC"),
  `Neural-like` = c("S100B", "SOX10", "PLP1", "MPZ")
)
markers <- unlist(markers_by_type, use.names = FALSE)
expected_type <- setNames(rep(names(markers_by_type), lengths(markers_by_type)), markers)

manifest <- fread(MANIFEST_FILE)
stopifnot(nrow(manifest) == 347839L, !anyDuplicated(manifest$cell_key))
cap_manifest <- manifest[dataset == "CAP"]
gse_manifest <- manifest[dataset == "GSE176171"]

cat("Reading CAP integer counts\n")
cap <- readRDS(CAP_OBJECT)
DefaultAssay(cap) <- "RNA"
cap_idx <- match(cap_manifest$cell_id, colnames(cap))
if (anyNA(cap_idx)) stop("CAP manifest mismatch")
cap_all <- LayerData(cap[["RNA"]], layer = "counts", fast = FALSE)[, cap_idx, drop = FALSE]
colnames(cap_all) <- cap_manifest$cell_key
if (!identical(colnames(cap_all), cap_manifest$cell_key)) stop("CAP order mismatch")
cap_lib <- Matrix::colSums(cap_all)
cap_rows <- match(markers, rownames(cap_all))
if (anyNA(cap_rows)) stop("CAP missing markers: ", paste(markers[is.na(cap_rows)], collapse = ", "))
cap_marker <- cap_all[cap_rows, , drop = FALSE]
rownames(cap_marker) <- markers
rm(cap, cap_all)
gc(verbose = FALSE)

cat("Reading GSE176171 integer counts\n")
gse_barcodes <- fread(cmd = paste("gzip -dc", shQuote(GSE_BARCODES)),
  header = FALSE, col.names = "cell_id")$cell_id
gse_features <- fread(cmd = paste("gzip -dc", shQuote(GSE_FEATURES)),
  header = FALSE, col.names = c("ensembl_id", "gene_symbol", "feature_type"))
gse_idx <- match(gse_manifest$cell_id, gse_barcodes)
if (anyNA(gse_idx)) stop("GSE manifest mismatch")
gse_full <- as(readMM(gzfile(GSE_MATRIX)), "dgCMatrix")
if (nrow(gse_full) != nrow(gse_features) || ncol(gse_full) != length(gse_barcodes)) {
  stop("GSE matrix dimensions mismatch")
}
gse_all <- gse_full[, gse_idx, drop = FALSE]
gse_lib <- Matrix::colSums(gse_all)
keep_rows <- which(gse_features$gene_symbol %chin% markers)
if (!length(keep_rows)) stop("No GSE marker rows found")
gse_selected <- gse_all[keep_rows, , drop = FALSE]
symbol_index <- match(gse_features$gene_symbol[keep_rows], markers)
mapper <- sparseMatrix(
  i = symbol_index, j = seq_along(symbol_index), x = 1,
  dims = c(length(markers), length(symbol_index))
)
gse_marker <- as(mapper %*% gse_selected, "dgCMatrix")
rownames(gse_marker) <- markers
colnames(gse_marker) <- gse_manifest$cell_key
if (!identical(colnames(gse_marker), gse_manifest$cell_key)) stop("GSE order mismatch")
rm(gse_full, gse_all, gse_selected)
gc(verbose = FALSE)

raw <- cbind(cap_marker, gse_marker)
cell_keys <- c(cap_manifest$cell_key, gse_manifest$cell_key)
broad <- c(cap_manifest$broad_cell_type, gse_manifest$broad_cell_type)
libsize <- c(cap_lib, gse_lib)
if (!identical(colnames(raw), cell_keys)) stop("Combined count/metadata order mismatch")
if (any(libsize <= 0)) stop("Non-positive library size")

lognorm <- raw %*% Diagonal(x = 10000 / libsize)
lognorm@x <- log1p(lognorm@x)
broad_order <- c(
  "Adipocyte", "Stromal/ASC", "Mesothelial/stromal", "Mesothelial",
  "Pericyte/SMC", "Endothelial", "Lymphatic endothelial", "Myeloid/DC",
  "Lymphoid", "Mast", "Neural-like"
)
marker_source <- rbindlist(lapply(broad_order, function(ct) {
  idx <- which(broad == ct)
  if (!length(idx)) stop("No nuclei for ", ct)
  data.table(
    broad_cell_type = ct,
    gene = markers,
    pct_expr = 100 * as.numeric(Matrix::rowMeans(raw[, idx, drop = FALSE] > 0)),
    avg_log1p_cpm = as.numeric(Matrix::rowMeans(lognorm[, idx, drop = FALSE]))
  )
}))
marker_source[, scaled_expression := {
  s <- sd(avg_log1p_cpm)
  if (!is.finite(s) || s == 0) rep(0, .N) else (avg_log1p_cpm - mean(avg_log1p_cpm)) / s
}, by = gene]

source_file <- file.path(OUT_DIR, "stage87_broad_marker_dotplot_source_v3_corrected.csv")
fwrite(marker_source, source_file)
audit <- marker_source[, .SD[which.max(scaled_expression)], by = gene]
audit[, expected_broad_cell_type := unname(expected_type[gene])]
audit[, expected_match := broad_cell_type == expected_broad_cell_type]
setcolorder(audit, c("gene", "expected_broad_cell_type", "broad_cell_type",
  "expected_match", "pct_expr", "avg_log1p_cpm", "scaled_expression"))
fwrite(audit, file.path(OUT_DIR, "stage90_broad_marker_alignment_audit_v1.csv"))

writeLines(c(
  "Stage 90 marker-only recomputation complete.",
  paste0("n_nuclei=", ncol(raw)),
  "CAP and GSE176171 original integer counts were extracted in manifest cell-key order.",
  "Count-matrix columns and metadata cell keys were required to be identical before aggregation.",
  "The Stage 87 Harmony embedding and UMAP were not recomputed."
), file.path(OUT_DIR, "stage90_broad_marker_recompute_complete_v1.txt"))
cat("STAGE90_MARKER_RECOMPUTE_COMPLETE\n")
