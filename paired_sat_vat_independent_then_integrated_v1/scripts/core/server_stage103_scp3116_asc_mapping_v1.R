#!/usr/bin/env Rscript
root <- Sys.getenv("SCRNA_ROOT", "./work/server")
out <- file.path(root, "results/stage103_scp3116_paired_validation_v1")
ref_dir <- file.path(root, "results/stage100_adipose_reference_v1")
scratch <- readLines(file.path(ref_dir, "scratch_path.txt"), n = 1L)
.libPaths(c(file.path(root, "r_libs/stage1_stage2_v1"), .libPaths()))
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
})
setDTthreads(4)
set.seed(10200)
dict <- fread(file.path(ref_dir, "stage100_state_dictionary_v1.csv"))
states <- dict[lineage == "Stromal_ASC" & core_transfer_class == TRUE, state_id]
stopifnot(length(states) == 7L, "ASC.011" %in% states)
read_matrix <- function(p) {
  if (!endsWith(p, ".gz")) return(as(readMM(p), "CsparseMatrix"))
  connection <- gzfile(p, "rt")
  on.exit(close(connection))
  as(readMM(connection), "CsparseMatrix")
}
meta <- fread(file.path(out, "stage103_asc_query_metadata_v1.csv"))
query_genes <- readLines(file.path(out, "stage103_asc_query_features_v1.txt"))
counts <- read_matrix(file.path(out, "stage103_asc_query_counts_v1.mtx.gz"))
stopifnot(all(dim(counts) == c(length(query_genes), nrow(meta))), !anyDuplicated(meta$cell_id),
  !anyDuplicated(query_genes), all(meta$qc & meta$cell_type_level1 == "APC"),
  all(meta$condition %chin% c("Obese", "Weightloss")), all(counts@x > 0 & counts@x == round(counts@x)))
dimnames(counts) <- list(query_genes, meta$cell_id)
cohorts <- c("CAP", "GSE176171")
map_one <- function(cohort) {
  fold <- paste0(cohort, "__Stromal_ASC")
  d <- file.path(scratch, fold)
  ref_meta <- fread(file.path(d, "metadata.csv"))
  genes <- readLines(file.path(d, "genes.txt"))
  ref_counts <- read_matrix(file.path(d, "counts.mtx"))
  stopifnot(all(dim(ref_counts) == c(length(genes), nrow(ref_meta))),
    !anyDuplicated(genes), !anyDuplicated(ref_meta$cell_key))
  dimnames(ref_counts) <- list(genes, ref_meta$cell_key)
  overlap <- match(gsub("_", "-", genes, fixed = TRUE), query_genes)
  keep <- !is.na(overlap)
  stopifnot(sum(keep) >= 750L, !anyDuplicated(overlap[keep]))
  genes <- genes[keep]
  query <- counts[overlap[keep], , drop = FALSE]
  rownames(query) <- genes
  fit <- ref_meta[role == "fit"]
  ref <- CreateSeuratObject(ref_counts[genes, fit$cell_key, drop = FALSE])
  ref$state_id <- fit$state_id
  stopifnot(setequal(ref$state_id, states))
  qobj <- CreateSeuratObject(query[, colSums(query) > 0, drop = FALSE])
  ref <- NormalizeData(ref, verbose = FALSE)
  qobj <- NormalizeData(qobj, verbose = FALSE)
  features <- intersect(rownames(ref), rownames(qobj))
  features <- features[Matrix::rowSums(LayerData(ref[["RNA"]], layer = "counts")[features, , drop = FALSE] > 0) > 0]
  ref <- ScaleData(ref, features = features, verbose = FALSE)
  ref <- RunPCA(ref, features = features, npcs = 25, seed.use = 10200, verbose = FALSE)
  anchors <- FindTransferAnchors(reference = ref, query = qobj, reference.reduction = "pca",
    reduction = "pcaproject", features = features, dims = 1:20, k.filter = NA, verbose = FALSE)
  pred <- TransferData(anchorset = anchors, refdata = ref$state_id, dims = 1:20,
    k.weight = min(50L, nrow(anchors@anchors)), verbose = FALSE)
  stopifnot(setequal(rownames(pred), colnames(qobj)), all(pred$prediction.score.max >= 0 & pred$prediction.score.max <= 1 + 1e-8))
  fwrite(data.table(gene = features), file.path(out, paste0("stage103_", fold, "_features_v1.csv")))
  cat(fold, "fit nuclei", ncol(ref), "mapped nuclei", ncol(qobj), "features", length(features), "\n")
  scores <- data.table(cell_id = rownames(pred), state = pred$predicted.id, score = pred$prediction.score.max)
  merge(meta[, .(cell_id, donor_id, condition)], scores, by = "cell_id", all.x = TRUE)[, reference_cohort := cohort]
}
pred <- rbindlist(lapply(cohorts, map_one))
wide <- dcast(pred, cell_id + donor_id + condition ~ reference_cohort, value.var = c("state", "score"))
wide[, agree := !is.na(state_CAP) & !is.na(state_GSE176171) & state_CAP == state_GSE176171]
wide[, min_score := pmin(score_CAP, score_GSE176171)]
wide[, `:=`(call060 = fifelse(agree & min_score >= 0.60, state_CAP, "Unassigned"),
  call080 = fifelse(agree & min_score >= 0.80, state_CAP, "Unassigned"))]
stopifnot(!anyNA(wide$call060), !anyNA(wide$call080), nrow(wide) == nrow(meta),
  all(wide[call080 != "Unassigned", call080 == call060]))
fwrite(wide, file.path(out, "stage103_asc_dual_reference_calls_v1.csv.gz"))
summary <- rbindlist(lapply(c(0.60, 0.80), function(cutoff) {
  field <- if (cutoff == 0.60) "call060" else "call080"
  wide[, .(lineage_n = .N, accepted_n = sum(get(field) != "Unassigned"),
    state_n = sum(get(field) == "ASC.011")), by = .(donor_id, condition)
  ][, threshold := cutoff]
}))
fwrite(summary, file.path(out, "stage103_asc011_by_donor_v1.csv"))
writeLines(capture.output(sessionInfo()), file.path(out, "stage103_R_sessionInfo.txt"))
writeLines("Stage 103 ASC dual mapping completed.", file.path(out, "stage103_mapping_complete.txt"))
