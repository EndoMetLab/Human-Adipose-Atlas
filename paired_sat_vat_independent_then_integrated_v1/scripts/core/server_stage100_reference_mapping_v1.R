#!/usr/bin/env Rscript

root <- Sys.getenv("SCRNA_ROOT", "./work/server")
out <- Sys.getenv("STAGE100_OUT", file.path(root, "results/stage100_adipose_reference_v1"))
scratch <- Sys.getenv("STAGE100_SCRATCH", out)
project_lib <- file.path(root, "r_libs/stage1_stage2_v1")
if (dir.exists(project_lib)) .libPaths(c(project_lib, .libPaths()))
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(org.Hs.eg.db)
})
setDTthreads(4)
set.seed(10097)

lineages <- c(Adipocyte = "ADP", Stromal_ASC = "ASC", Myeloid_DC = "MYE")
cohorts <- c("CAP", "GSE176171")
dictionary <- fread(file.path(out, "stage100_state_dictionary_v1.csv"))
crosswalk <- fread(file.path(root, "results/stage89_final_lineage_harmony_integration_v1/stage90_unified_state_mapping_v1.csv"))
metadata <- rbindlist(lapply(names(lineages), function(lin) {
  fread(file.path(root, "manifests", sprintf("stage88_%s_final_integration_manifest_v1.csv.gz", lin)),
    colClasses = list(character = c("donor_id", "independent_cluster")))
}))
metadata <- merge(metadata, crosswalk, by.x = c("lineage", "dataset", "independent_state"),
  by.y = c("lineage", "dataset", "independent_state"), all.x = TRUE)
metadata <- merge(metadata, dictionary[, .(lineage, unified_state, state_id, core_transfer_class)],
  by = c("lineage", "unified_state"), all.x = TRUE)
stopifnot(nrow(metadata) == 204250L, !anyDuplicated(metadata$cell_key), !anyNA(metadata$state_id),
  !anyNA(metadata$donor_id), all(nzchar(metadata$donor_id)))
setorder(metadata, cell_key)
sampled <- metadata[, .SD[sample.int(.N, min(.N, 55L))],
  by = .(dataset, lineage, donor_id, depot, state_id)]

symbol_mapper <- function(symbols) {
  use <- which(!is.na(symbols) & nzchar(symbols))
  stopifnot(length(use) > 0)
  levels <- unique(symbols[use])
  sparseMatrix(i = match(symbols[use], levels), j = use, x = 1,
    dims = c(length(levels), length(symbols)), dimnames = list(levels, NULL))
}

check_counts <- function(counts) {
  stopifnot(all(is.finite(counts@x)), all(counts@x >= 0), all(counts@x == round(counts@x)))
}

load_cap <- function(cells) {
  cap_dir <- file.path(root, "objects/count_extraction_v1/CAP_Jalkanen_2026_2725")
  paths <- list.files(cap_dir, "__clean_counts_v1[.]seurat[.]rds$", full.names = TRUE)
  stopifnot(length(paths) > 0)
  result <- list()
  features <- NULL
  for (path in paths) {
    prefix <- sub("__clean_counts_v1[.]seurat[.]rds$", "", basename(path))
    wanted <- cells[startsWith(cell_id, paste0(prefix, "__"))]
    if (!nrow(wanted)) next
    obj <- readRDS(path)
    raw <- as(LayerData(obj[["RNA"]], layer = "counts"), "dgCMatrix")
    if (is.null(features)) {
      features <- rownames(raw)
      ensembl <- sub("[.][0-9]+$", "", features)
      symbols <- unname(AnnotationDbi::mapIds(org.Hs.eg.db, keys = ensembl,
        column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"))
      mapper <- symbol_mapper(symbols)
    }
    stopifnot(identical(features, rownames(raw)))
    idx <- match(wanted$cell_id, paste0(prefix, "__", colnames(raw)))
    stopifnot(!anyNA(idx))
    raw <- raw[, idx, drop = FALSE]
    check_counts(raw)
    mat <- as(mapper %*% raw, "dgCMatrix")
    colnames(mat) <- wanted$cell_key
    result[[length(result) + 1L]] <- mat
    rm(obj, raw)
    gc(verbose = FALSE)
  }
  combined <- do.call(cbind, result)
  stopifnot(!anyDuplicated(colnames(combined)), setequal(colnames(combined), cells$cell_key))
  combined
}

load_gse <- function(cells) {
  stem <- file.path(root, "data/GSE176171/GSE176171_Hs10X.counts")
  gz_table <- function(suffix) fread(cmd = paste("gzip -dc", shQuote(paste0(stem, suffix))), header = FALSE)
  symbols <- gz_table(".features.tsv.gz")[[2L]]
  barcode <- gz_table(".barcodes.tsv.gz")[[1L]]
  idx <- match(cells$cell_id, barcode)
  stopifnot(!anyNA(idx), !anyDuplicated(idx))
  mat <- readMM(gzfile(paste0(stem, ".mtx.gz")))
  stopifnot(nrow(mat) == length(symbols), ncol(mat) == length(barcode))
  mat <- as(mat, "CsparseMatrix")[, idx, drop = FALSE]
  check_counts(mat)
  mat <- as(symbol_mapper(symbols) %*% mat, "dgCMatrix")
  colnames(mat) <- cells$cell_key
  mat
}

cat("Extracting CAP integer counts\n")
cap <- load_cap(sampled[dataset == "CAP"])
cat("Extracting GSE176171 integer counts\n")
gse <- load_gse(sampled[dataset == "GSE176171"])
genes <- sort(intersect(rownames(cap), rownames(gse)))
counts <- cbind(cap[genes, , drop = FALSE], gse[genes, , drop = FALSE])
rm(cap, gse)
stopifnot(!anyDuplicated(colnames(counts)), length(genes) > 1000L)
sampled <- sampled[match(colnames(counts), cell_key)]
sampled <- sampled[colSums(counts) > 0]
counts <- counts[, sampled$cell_key, drop = FALSE]
fwrite(sampled[, .N, by = .(dataset, lineage, donor_id, depot, state_id)],
  file.path(out, "stage100_sampling_audit_v1.csv"))

calibration_donors <- function(training) {
  donors <- sort(unique(training$donor_id))
  n_cal <- max(2L, ceiling(length(donors) * 0.28))
  options <- combn(donors, n_cal, simplify = FALSE)
  per_state <- unique(training[core_transfer_class == TRUE, .(state_id, donor_id)])
  support <- table(per_state$state_id)
  quality <- vapply(options, function(option) {
    cal <- per_state[donor_id %chin% option, .N, by = state_id]
    represented <- cal$N[match(names(support), cal$state_id)]
    represented[is.na(represented)] <- 0L
    if (any(support - represented < pmin(support, 2L))) return(-Inf)
    sum(represented > 0) + 0.001 * sum(represented)
  }, numeric(1))
  if (all(!is.finite(quality))) stop("No valid donor-disjoint split")
  options[[which.max(quality)]]
}

project_query <- function(reference, query, features) {
  query <- NormalizeData(query, verbose = FALSE)
  anchors <- FindTransferAnchors(reference = reference, query = query,
    reference.reduction = "pca", reduction = "pcaproject", dims = 1:20,
    features = features, k.filter = NA, verbose = FALSE)
  if (nrow(anchors@anchors) < 2L) stop("Insufficient transfer anchors")
  TransferData(anchorset = anchors, refdata = reference$state_id, dims = 1:20,
    k.weight = min(50L, nrow(anchors@anchors)), verbose = FALSE)
}

for (training_cohort in cohorts) {
  for (lin in names(lineages)) {
    fold <- paste(training_cohort, lin, sep = "__")
    cat("Preparing fold", fold, "\n")
    training <- sampled[dataset == training_cohort & lineage == lin]
    test <- sampled[dataset != training_cohort & lineage == lin]
    held_out <- calibration_donors(training)
    data <- rbindlist(list(training[!donor_id %chin% held_out & core_transfer_class == TRUE][, role := "fit"],
      training[donor_id %chin% held_out][, role := "calibration"], test[, role := "test"]))
    stopifnot(setequal(data[role == "fit", state_id], dictionary[lineage == lin & core_transfer_class == TRUE, state_id]))
    ref_info <- data[role == "fit"]
    reference <- CreateSeuratObject(counts[, ref_info$cell_key, drop = FALSE])
    reference$state_id <- ref_info$state_id
    reference <- NormalizeData(reference, verbose = FALSE)
    reference <- FindVariableFeatures(reference, nfeatures = 1500L, verbose = FALSE)
    features <- VariableFeatures(reference)
    reference <- ScaleData(reference, features = features, verbose = FALSE)
    reference <- RunPCA(reference, features = features, npcs = 25L, verbose = FALSE, seed.use = 10097)
    dir.create(file.path(scratch, fold), recursive = TRUE, showWarnings = FALSE)
    work <- file.path(scratch, fold)
    fwrite(data, file.path(work, "metadata.csv"))
    writeLines(features, file.path(work, "genes.txt"))
    writeLines(features, file.path(out, paste0("stage100_", fold, "_features.txt")))
    writeMM(counts[features, data$cell_key, drop = FALSE], file.path(work, "counts.mtx"))
    prediction <- rbindlist(lapply(c("calibration", "test"), function(role_name) {
      query_info <- data[role == role_name]
      query <- CreateSeuratObject(counts[, query_info$cell_key, drop = FALSE])
      pred <- project_query(reference, query, features)
      stopifnot(identical(rownames(pred), query_info$cell_key))
      cbind(query_info[, .(cell_key, dataset, donor_id, depot, state_id, core_transfer_class,
        independent_state, lineage, role)], as.data.table(pred[, c("predicted.id", "prediction.score.max")]))
    }))
    fwrite(prediction, file.path(out, paste0("stage100_Seurat_", fold, "_predictions.csv.gz")))
    fwrite(data[, .N, by = .(role, dataset, donor_id, state_id)], file.path(out, paste0("stage100_", fold, "_split.csv")))
    cat("Completed Seurat transfer", fold, "\n")
  }
}
writeLines(capture.output(sessionInfo()), file.path(out, "stage100_R_sessionInfo.txt"))
writeLines("Stage 100 Seurat transfer completed for all six folds.", file.path(out, "stage100_anchors_complete.txt"))
