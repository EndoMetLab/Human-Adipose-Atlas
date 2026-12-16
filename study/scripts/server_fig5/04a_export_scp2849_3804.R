#!/usr/bin/env Rscript
# Read-only extraction of SCP2849 (130,672 nuclei) aligned to the exact 3,804 Stage 87 features
# using full-transcriptome library-size log1p(CP10K) normalization.
# Writes to ./work/benchmark/inputs/.

ROOT <- "./work/server"
PROJECT_LIB <- file.path(ROOT, "r_libs/stage1_stage2_v1")
if (dir.exists(PROJECT_LIB)) .libPaths(c(PROJECT_LIB, .libPaths()))

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(data.table)
})

WORK_IN <- "./work/benchmark/inputs"
OUT_STATUS <- "./study/fig5_mapping_scpower_v1"
dir.create(OUT_STATUS, recursive = TRUE, showWarnings = FALSE)

features_3804 <- readLines(file.path(WORK_IN, "features_3804.txt"))
scp_rds <- file.path(ROOT, "data/SCP2849/ATLAS_seurat.rds")
scp_meta_tsv <- file.path(ROOT, "data/SCP2849/ATLAS_metadata.tsv")

cat("[SCP2849] Reading metadata TSV...\n")
md_lines <- readLines(scp_meta_tsv)
md <- fread(text = md_lines[-2])  # drop row 2 ('TYPE', 'group', ...)

cat("[SCP2849] Reading ATLAS_seurat.rds (read-only)...\n")
obj <- readRDS(scp_rds)
DefaultAssay(obj) <- "RNA"
cnt <- tryCatch(LayerData(obj[["RNA"]], layer = "counts"), error = function(e) GetAssayData(obj, assay = "RNA", slot = "counts"))
cat("[SCP2849] Counts dim:", nrow(cnt), "x", ncol(cnt), "\n")

# Match metadata to columns
common_cells <- intersect(colnames(cnt), md$NAME)
cnt <- cnt[, common_cells, drop = FALSE]
md <- md[match(common_cells, NAME)]

# Full-library log1p(CP10K) normalization BEFORE subsetting to 3,804 features
lib_sizes <- Matrix::colSums(cnt)
keep_qc <- lib_sizes > 0
cnt <- cnt[, keep_qc, drop = FALSE]
md <- md[keep_qc]
lib_sizes <- lib_sizes[keep_qc]

inv_sf <- Diagonal(x = 10000.0 / lib_sizes)
# Map 3,804 reference genes (fill 0 for any missing genes)
present <- intersect(features_3804, rownames(cnt))
cat("[SCP2849] Present reference features:", length(present), "/", length(features_3804), "\n")
sub_cnt <- cnt[present, , drop = FALSE]
sub_norm <- sub_cnt %*% inv_sf
sub_norm@x <- log1p(sub_norm@x)

# Reindex to exact 3,804 row order
row_map <- match(present, features_3804)
sm <- summary(sub_norm)
aligned_norm <- sparseMatrix(
  i = row_map[sm$i],
  j = sm$j,
  x = sm$x,
  dims = c(length(features_3804), ncol(sub_norm))
)
rownames(aligned_norm) <- features_3804
colnames(aligned_norm) <- md$NAME

writeMM(aligned_norm, file.path(WORK_IN, "scp2849_3804_lognorm.mtx"))
fwrite(md[, .(cell_id = NAME, biosample_id, donor_id, visit, labels_major, labels_minor)],
       file.path(WORK_IN, "scp2849_metadata.csv.gz"))

writeLines("SCP2849_EXPORT_OK", file.path(OUT_STATUS, "scp2849_export_status.txt"))
cat("[SCP2849] Export complete.\n")
