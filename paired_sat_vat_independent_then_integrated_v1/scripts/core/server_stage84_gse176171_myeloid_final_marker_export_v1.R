#!/usr/bin/env Rscript

ROOT <- Sys.getenv("SCRNA_ROOT", unset = "./work/server")
PROJECT_LIB <- file.path(ROOT, "r_libs/stage1_stage2_v1")
if (dir.exists(PROJECT_LIB)) .libPaths(c(PROJECT_LIB, .libPaths()))
suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
})

DATA_DIR <- file.path(ROOT, "data/GSE176171")
META_FILE <- file.path(
  ROOT, "results/stage21_gse176171_independent_paired_discovery_harmony_v2",
  "Myeloid_DC/stage21_umap_coordinates_and_metadata_v1.csv.gz"
)
OUT_DIR <- file.path(ROOT, "results/stage84_gse176171_myeloid_final_marker_export_v1")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

MATRIX_FILE <- file.path(DATA_DIR, "GSE176171_Hs10X.counts.mtx.gz")
FEATURE_FILE <- file.path(DATA_DIR, "GSE176171_Hs10X.counts.features.tsv.gz")
BARCODE_FILE <- file.path(DATA_DIR, "GSE176171_Hs10X.counts.barcodes.tsv.gz")

cluster_map <- c(
  `0` = "0", `1` = "0", `2` = "1", `3` = "2", `8` = "2",
  `4` = "3", `5` = "4", `6` = "5", `7` = "6", `9` = "7",
  `10` = "8", `11` = "9", `12` = "10", `13` = "11", `14` = "12"
)
marker_panel <- list(
  `MAMDC2/F13A1` = c("MAMDC2", "F13A1", "MRC1", "SLC40A1"),
  `NR4A response` = c("NR4A2", "CD83", "NAMPT", "FOSB"),
  `TIMD4/MARCO` = c("TIMD4", "MARCO", "CXADR", "CYP27A1"),
  `DCSTAMP/PLA2G7` = c("DCSTAMP", "PLA2G7", "TPRG1", "APOC1"),
  cDC2 = c("CD1C", "FCER1A", "HLA-DQA1", "CIITA"),
  `FCN1/VCAN` = c("FCN1", "VCAN", "CD300E", "GLT1D1"),
  `FCGR3A/PLAC8` = c("FCGR3A", "PLAC8", "ITGAL", "TCF7L2"),
  `ERG/THSD7A` = c("ERG", "THSD7A", "MECOM", "LDB2"),
  Cycling = c("MKI67", "TOP2A", "DTL", "ASPM"),
  `S100A8/S100A9` = c("S100A8", "S100A9", "AIF1", "SH3BGRL3"),
  Neutrophil = c("CSF3R", "FCGR3B", "KCNJ15", "PADI4"),
  cDC1 = c("CLEC9A", "XCR1", "CLNK", "CADM1"),
  `Migratory DC` = c("LAMP3", "CCR7", "CCL22", "SLCO5A1")
)
genes <- unlist(marker_panel, use.names = FALSE)
stopifnot(!anyDuplicated(genes))

meta <- fread(META_FILE)
meta[, original_cluster := as.character(stage21_cluster)]
meta[, display_cluster := unname(cluster_map[original_cluster])]
if (anyNA(meta$display_cluster)) stop("Unmapped Stage 21 clusters")
meta[, display_cluster := as.character(display_cluster)]

features <- fread(
  cmd = paste("gzip -dc", shQuote(FEATURE_FILE)), header = FALSE,
  col.names = c("ensembl_id", "gene_symbol", "feature_type")
)
barcodes <- fread(
  cmd = paste("gzip -dc", shQuote(BARCODE_FILE)), header = FALSE,
  col.names = "cell_id"
)$cell_id
cell_idx <- match(meta$cell_id, barcodes)
if (anyNA(cell_idx)) stop("Metadata cell IDs do not match matrix barcodes")
gene_idx <- match(genes, features$gene_symbol)
if (anyNA(gene_idx)) stop("Missing marker genes: ", paste(genes[is.na(gene_idx)], collapse = ", "))

cat("Reading original integer UMI matrix\n")
counts_all <- as(readMM(gzfile(MATRIX_FILE)), "dgCMatrix")
libsize <- Matrix::colSums(counts_all[, cell_idx, drop = FALSE])
counts <- counts_all[gene_idx, cell_idx, drop = FALSE]
rownames(counts) <- genes
rm(counts_all)
gc(verbose = FALSE)

libsize[libsize == 0] <- 1
lognorm <- counts %*% Diagonal(x = 10000 / libsize)
lognorm@x <- log1p(lognorm@x)

out <- rbindlist(lapply(sort(unique(as.integer(meta$display_cluster))), function(k) {
  idx <- which(meta$display_cluster == as.character(k))
  data.table(
    display_cluster = as.character(k),
    gene = genes,
    pct_expr = 100 * as.numeric(Matrix::rowMeans(counts[, idx, drop = FALSE] > 0)),
    avg_log1p_cpm = as.numeric(Matrix::rowMeans(lognorm[, idx, drop = FALSE]))
  )
}))
fwrite(out, file.path(OUT_DIR, "stage84_final_marker_expression_v1.csv.gz"),
  compress = "gzip")
fwrite(meta[, .(
  cell_id, UMAP_1, UMAP_2, original_cluster, display_cluster, library_id,
  pair_id, donor_id_curated, depot, nCount_RNA, nFeature_RNA,
  mitochondrial_percent
)], file.path(OUT_DIR, "stage84_final_umap_metadata_v1.csv.gz"), compress = "gzip")
fwrite(data.table(
  original_cluster = names(cluster_map),
  display_cluster = unname(cluster_map)
), file.path(OUT_DIR, "stage84_cluster_merge_map_v1.csv"))

writeLines(c(
  "# Stage 84 GSE176171 Myeloid/DC final marker export",
  "",
  "- Original clusters 0 and 1 were merged after donor-blocked pairwise testing.",
  "- Original clusters 3 and 8 were merged after donor-blocked pairwise testing.",
  "- All other clusters were retained; no cluster was excluded at this stage.",
  "- Marker summaries were recomputed from original integer UMI counts.",
  "- Dot size source is raw UMI detection fraction; colour source is mean per-nucleus log1p CPM."
), file.path(OUT_DIR, "stage84_methods_and_merge_record_v1.md"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "stage84_sessionInfo_v1.txt"))
cat("Stage 84 complete\n")
