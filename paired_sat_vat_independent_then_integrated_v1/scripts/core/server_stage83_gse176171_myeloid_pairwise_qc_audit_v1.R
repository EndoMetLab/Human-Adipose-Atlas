#!/usr/bin/env Rscript

ROOT <- Sys.getenv("SCRNA_ROOT", unset = "./work/server")
PROJECT_LIB <- file.path(ROOT, "r_libs/stage1_stage2_v1")
if (dir.exists(PROJECT_LIB)) .libPaths(c(PROJECT_LIB, .libPaths()))

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(edgeR)
})

DATA_DIR <- file.path(ROOT, "data/GSE176171")
META_FILE <- file.path(
  ROOT, "results/stage21_gse176171_independent_paired_discovery_harmony_v2",
  "Myeloid_DC/stage21_umap_coordinates_and_metadata_v1.csv.gz"
)
OUT_DIR <- file.path(ROOT, "results/stage83_gse176171_myeloid_pairwise_qc_audit_v1")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

MATRIX_FILE <- file.path(DATA_DIR, "GSE176171_Hs10X.counts.mtx.gz")
FEATURE_FILE <- file.path(DATA_DIR, "GSE176171_Hs10X.counts.features.tsv.gz")
BARCODE_FILE <- file.path(DATA_DIR, "GSE176171_Hs10X.counts.barcodes.tsv.gz")

comparisons <- data.table(
  comparison = c(
    "0_vs_1", "0_vs_2", "1_vs_2",
    "3_vs_8", "3_vs_9", "3_vs_10", "8_vs_9", "8_vs_10", "9_vs_10",
    "6_vs_7", "11_vs_3", "11_vs_4", "11_vs_6", "12_vs_6", "12_vs_7"
  )
)
comparisons[, c("ident_1", "ident_2") := tstrsplit(comparison, "_vs_", fixed = TRUE)]

cat("Reading Stage 21 metadata\n")
meta <- fread(META_FILE)
meta[, cluster := as.character(stage21_cluster)]

features <- fread(
  cmd = paste("gzip -dc", shQuote(FEATURE_FILE)), header = FALSE,
  col.names = c("ensembl_id", "gene_symbol", "feature_type")
)
barcodes <- fread(
  cmd = paste("gzip -dc", shQuote(BARCODE_FILE)), header = FALSE,
  col.names = "cell_id"
)$cell_id
idx <- match(meta$cell_id, barcodes)
if (anyNA(idx)) stop("Stage 21 cell IDs do not all match GSE176171 count barcodes")

cat("Reading original integer UMI matrix\n")
counts_all <- as(readMM(gzfile(MATRIX_FILE)), "dgCMatrix")
if (nrow(counts_all) != nrow(features) || ncol(counts_all) != length(barcodes)) {
  stop("Matrix dimensions do not match feature/barcode files")
}
counts <- counts_all[, idx, drop = FALSE]
rm(counts_all)
gc(verbose = FALSE)
rownames(counts) <- make.unique(ifelse(
  is.na(features$gene_symbol) | !nzchar(features$gene_symbol),
  features$ensembl_id, features$gene_symbol
))
symbol_by_feature <- setNames(features$gene_symbol, rownames(counts))
symbol_by_feature[is.na(symbol_by_feature) | !nzchar(symbol_by_feature)] <-
  rownames(counts)[is.na(symbol_by_feature) | !nzchar(symbol_by_feature)]

meta[, `:=`(
  raw_nCount = as.numeric(Matrix::colSums(counts)),
  raw_nFeature = as.numeric(Matrix::colSums(counts > 0))
)]
qc <- meta[, .(
  n_nuclei = .N,
  median_nCount = as.numeric(median(raw_nCount)),
  median_nFeature = as.numeric(median(raw_nFeature)),
  q10_nFeature = as.numeric(quantile(raw_nFeature, 0.10)),
  q90_nFeature = as.numeric(quantile(raw_nFeature, 0.90)),
  median_mito_percent = as.numeric(median(mitochondrial_percent)),
  n_libraries = uniqueN(library_id),
  n_donors = uniqueN(donor_id_curated),
  dominant_donor_fraction = max(table(donor_id_curated)) / .N
), by = cluster][order(as.integer(cluster))]
fwrite(qc, file.path(OUT_DIR, "stage83_cluster_qc_summary_v1.csv"))

meta[, pseudobulk_id := paste(library_id, cluster, sep = "__cluster_")]
pb_levels <- unique(meta$pseudobulk_id)
group_factor <- factor(meta$pseudobulk_id, levels = pb_levels)
group_matrix <- sparse.model.matrix(~ 0 + group_factor)
colnames(group_matrix) <- pb_levels
pseudobulk_counts <- counts %*% group_matrix
pb_meta <- unique(meta[, .(pseudobulk_id, library_id, cluster)])
pb_meta <- pb_meta[match(colnames(pseudobulk_counts), pseudobulk_id)]

cell_libsize <- Matrix::colSums(counts)
cell_libsize[cell_libsize == 0] <- 1
lognorm <- counts %*% Diagonal(x = 10000 / cell_libsize)
lognorm@x <- log1p(lognorm@x)

results <- vector("list", nrow(comparisons))
for (i in seq_len(nrow(comparisons))) {
  cmp <- comparisons[i]
  cat("Testing ", cmp$comparison, "\n", sep = "")
  keep_pb <- pb_meta$cluster %in% c(cmp$ident_1, cmp$ident_2)
  cmp_meta <- copy(pb_meta[keep_pb])
  both <- cmp_meta[, uniqueN(cluster), by = library_id][V1 == 2, library_id]
  cmp_meta <- cmp_meta[library_id %chin% both]
  cmp_counts <- pseudobulk_counts[, cmp_meta$pseudobulk_id, drop = FALSE]
  cmp_meta[, cluster_factor := factor(cluster, levels = c(cmp$ident_2, cmp$ident_1))]
  cmp_meta[, library_factor := factor(library_id)]

  y <- DGEList(counts = cmp_counts)
  keep_gene <- filterByExpr(y, group = cmp_meta$cluster_factor)
  y <- y[keep_gene, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  design <- model.matrix(~ library_factor + cluster_factor, data = cmp_meta)
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  qlf <- glmQLFTest(fit, coef = ncol(design))
  edge <- as.data.table(topTags(qlf, n = Inf, sort.by = "none")$table,
    keep.rownames = "assay_feature")

  idx1 <- which(meta$cluster == cmp$ident_1)
  idx2 <- which(meta$cluster == cmp$ident_2)
  desc <- data.table(
    assay_feature = rownames(counts),
    pct.1 = as.numeric(Matrix::rowMeans(counts[, idx1, drop = FALSE] > 0)),
    pct.2 = as.numeric(Matrix::rowMeans(counts[, idx2, drop = FALSE] > 0)),
    mean_logexpr_1 = as.numeric(Matrix::rowMeans(lognorm[, idx1, drop = FALSE])),
    mean_logexpr_2 = as.numeric(Matrix::rowMeans(lognorm[, idx2, drop = FALSE]))
  )
  res <- merge(desc, edge, by = "assay_feature", all.x = TRUE, sort = FALSE)
  res[, gene := unname(symbol_by_feature[assay_feature])]
  res[, `:=`(
    comparison = cmp$comparison, ident_1 = cmp$ident_1, ident_2 = cmp$ident_2,
    detection_delta = pct.1 - pct.2,
    mean_logexpr_delta = mean_logexpr_1 - mean_logexpr_2,
    enriched_cluster = fifelse(logFC > 0, cmp$ident_1, cmp$ident_2),
    strong_marker = !is.na(FDR) & FDR < 0.05 & abs(logFC) >= 0.25 &
      abs(pct.1 - pct.2) >= 0.10 & logFC * (pct.1 - pct.2) > 0,
    n_paired_libraries = length(both)
  )]
  results[[i]] <- res
  fwrite(res, file.path(OUT_DIR,
    paste0("stage83_", cmp$comparison, "_paired_edgeR_v1.csv.gz")),
    compress = "gzip")
}

all_res <- rbindlist(results, fill = TRUE)
fwrite(all_res, file.path(OUT_DIR, "stage83_all_pairwise_edgeR_v1.csv.gz"),
  compress = "gzip")
strong <- all_res[strong_marker == TRUE]
strong[, rank_score := abs(logFC) * abs(detection_delta)]
setorder(strong, comparison, enriched_cluster, -rank_score, FDR)
top <- strong[, head(.SD, 30), by = .(comparison, enriched_cluster)]
fwrite(top, file.path(OUT_DIR, "stage83_top30_strong_markers_by_direction_v1.csv"))

summary <- all_res[, {
  pos <- strong_marker & !is.na(logFC) & logFC > 0
  neg <- strong_marker & !is.na(logFC) & logFC < 0
  pos_order <- order(-(abs(logFC[pos]) * abs(detection_delta[pos])))
  neg_order <- order(-(abs(logFC[neg]) * abs(detection_delta[neg])))
  .(
    n_tested_genes = sum(!is.na(FDR)),
    n_strong_ident_1 = sum(pos, na.rm = TRUE),
    n_strong_ident_2 = sum(neg, na.rm = TRUE),
    top_ident_1 = paste(head(gene[pos][pos_order], 12), collapse = ";"),
    top_ident_2 = paste(head(gene[neg][neg_order], 12), collapse = ";"),
    n_paired_libraries = max(n_paired_libraries)
  )
}, by = .(comparison, ident_1, ident_2)]
fwrite(summary, file.path(OUT_DIR, "stage83_pairwise_marker_summary_v1.csv"))

writeLines(c(
  "# Stage 83 GSE176171 Myeloid/DC pairwise marker and QC audit",
  "",
  "- Input: original integer UMI matrix and Stage 21 independent cluster assignments.",
  "- Counts were aggregated by library and cluster without cross-dataset integration or downsampling.",
  "- Differential expression used a paired edgeR quasi-likelihood GLM with library as blocking factor.",
  "- Strong marker: FDR < 0.05, |log2FC| >= 0.25, |detection delta| >= 0.10, concordant directions.",
  "- Low RNA content alone was not used as an exclusion rule, because granulocytes can be intrinsically low-feature."
), file.path(OUT_DIR, "stage83_methods_and_decision_rules_v1.md"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "stage83_sessionInfo_v1.txt"))
cat("Stage 83 complete\n")
