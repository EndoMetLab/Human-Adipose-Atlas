#!/usr/bin/env Rscript

root <- Sys.getenv("SCRNA_ROOT", "./work/server")
base_out <- file.path(root, "results/stage101_neck_sat_mapping_v1")
layer <- Sys.getenv("STAGE101_QUERY_COUNTS", "decontx")
stopifnot(layer %in% c("decontx", "raw_umi"))
out <- if (layer == "raw_umi") file.path(base_out, "raw_umi") else base_out
dir.create(out, recursive = TRUE, showWarnings = FALSE)
stage100 <- file.path(root, "results/stage100_adipose_reference_v1")
scratch <- Sys.getenv("STAGE100_SCRATCH", readLines(file.path(stage100, "scratch_path.txt"), n = 1L))
project_lib <- file.path(root, "r_libs/stage1_stage2_v1")
if (dir.exists(project_lib)) .libPaths(c(project_lib, .libPaths()))
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
})
setDTthreads(4)
set.seed(10100)

lineages <- c("Adipocyte", "Stromal_ASC", "Myeloid_DC")
cohorts <- c("CAP", "GSE176171")
dictionary <- fread(file.path(stage100, "stage100_state_dictionary_v1.csv"))
priority <- fread(file.path(base_out, "stage100_transfer_per_state_v1.csv"))[
  model == "Seurat" & mode == "forced_label", .(minimum_stage100_f1 = min(f1), directions = .N), by = state_id
][directions == 2L & minimum_stage100_f1 >= 0.75]

query_stem <- "stage18_independent_discovery_v1/GSE184687"
ann <- fread(file.path(root, "results", query_stem, "stage18_GSE184687_candidate_annotation_v1.csv"))
ann[, cluster := as.character(cluster)]
stopifnot(!anyDuplicated(ann$cluster))
obj <- readRDS(file.path(root, "objects", query_stem, "stage18_GSE184687_independent_discovery_v1.seurat.rds"))
counts <- as(LayerData(obj[["RNA"]], layer = "counts"), "dgCMatrix")
meta <- as.data.table(obj[[]], keep.rownames = "cell_id")
meta[, cluster := as.character(stage18_cluster)]
sample_fields <- intersect(c("stage3_sample_id", "sample_id", "orig.ident", "stage18_sample_id"), names(meta))
sample_fields <- sample_fields[vapply(sample_fields, function(x) {
  values <- as.character(meta[[x]])
  !anyNA(values) && all(nzchar(values)) && uniqueN(values) == 4L
}, logical(1))]
if (!length(sample_fields)) stop("Missing four-sample query assignment. Metadata fields: ", paste(names(meta), collapse = ", "))
sample_field <- sample_fields[1L]
meta[, sample := as.character(get(sample_field))]
meta <- merge(meta[, .(cell_id, cluster, sample)], ann, by = "cluster", all.x = TRUE)
stopifnot(!anyNA(meta$major_lineage), !anyDuplicated(meta$cell_id), setequal(meta$cell_id, colnames(counts)),
  all(is.finite(counts@x)), all(counts@x >= 0))
meta[, lineage := fifelse(major_lineage == "Myeloid", "Myeloid_DC", major_lineage)]
meta[, eligible := lineage %chin% lineages & disposition == "retain"]
stage18_features <- rownames(counts)
stage18_assays <- paste(sort(unique(obj$stage18_source_assay)), collapse = "|")
if (layer == "raw_umi") {
  raw_dir <- file.path(root, "objects/count_extraction_v1/GSE184687")
  alignment <- list()
  raw_counts <- lapply(sort(unique(meta$sample)), function(s) {
    path <- file.path(raw_dir, paste0("GSE184687__", s, "__clean_counts_v1.seurat.rds"))
    raw <- as(LayerData(readRDS(path)[["RNA"]], layer = "counts"), "dgCMatrix")
    stopifnot(length(raw@x) > 0L, all(is.finite(raw@x)), all(raw@x >= 0),
      all(raw@x == round(raw@x)), !anyDuplicated(colnames(raw)), !anyDuplicated(rownames(raw)))
    wanted <- meta[sample == s, cell_id]
    stage18_ids <- paste0("GSE184687__", s, "__", colnames(raw))
    idx <- match(wanted, stage18_ids)
    if (anyNA(idx) || anyDuplicated(idx)) stop("Raw cell match failed in ", s,
      ": ", sum(is.na(idx)), "/", length(idx), " cells unmatched")
    alignment[[s]] <<- data.table(sample = s, stage18_n = length(wanted), raw_object_n = ncol(raw),
      exact_matches = sum(!is.na(idx)), source_file = basename(path))
    sub <- raw[, idx, drop = FALSE]
    colnames(sub) <- wanted
    sub
  })
  shared_genes <- Reduce(intersect, lapply(raw_counts, rownames))
  stopifnot(length(shared_genes) >= 10000L)
  counts <- do.call(cbind, lapply(raw_counts, function(x) x[shared_genes, , drop = FALSE]))
  stopifnot(!anyDuplicated(colnames(counts)), setequal(colnames(counts), meta$cell_id))
  fwrite(rbindlist(alignment), file.path(out, "stage101_raw_cell_alignment_v1.csv"))
  rm(raw_counts, alignment)
}
fractional <- mean(counts@x != round(counts@x))
fwrite(meta[, .N, by = .(sample, cluster, candidate_label, lineage, disposition, eligible)], file.path(out, "stage101_query_inventory_v1.csv"))
fwrite(data.table(layer, stage18_assays, sample_field, nuclei = ncol(counts), features = nrow(counts), n_samples = uniqueN(meta$sample),
  eligible_nuclei = sum(meta$eligible), nonzero_fractional_fraction = fractional), file.path(out, "stage101_query_provenance_v1.csv"))
rm(obj)

strip_symbols <- function(x) gsub("_", "-", x, fixed = TRUE)
map_one <- function(lin, cohort) {
  fold <- paste(cohort, lin, sep = "__")
  dir <- file.path(scratch, fold)
  ref_meta <- fread(file.path(dir, "metadata.csv"))
  genes <- readLines(file.path(dir, "genes.txt"))
  stopifnot(!anyDuplicated(genes), !anyDuplicated(ref_meta$cell_key))
  ref_counts <- as(readMM(file.path(dir, "counts.mtx")), "CsparseMatrix")
  stopifnot(all(dim(ref_counts) == c(length(genes), nrow(ref_meta))))
  dimnames(ref_counts) <- list(genes, ref_meta$cell_key)
  query <- meta[eligible == TRUE & lineage == lin]
  overlapping <- match(strip_symbols(genes), rownames(counts))
  present <- !is.na(overlapping) & strip_symbols(genes) %chin% stage18_features
  genes <- genes[present]
  stopifnot(length(genes) >= 750L, !anyDuplicated(overlapping[present]), nrow(query) >= 30L)
  qmat <- counts[overlapping[present], query$cell_id, drop = FALSE]
  rownames(qmat) <- genes
  mapped_cells <- colSums(qmat) > 0
  fit <- ref_meta[role == "fit"]
  ref <- CreateSeuratObject(ref_counts[genes, fit$cell_key, drop = FALSE])
  ref$state_id <- fit$state_id
  stopifnot(setequal(ref$state_id, dictionary[lineage == lin & core_transfer_class == TRUE, state_id]))
  qobj <- CreateSeuratObject(qmat[, mapped_cells, drop = FALSE])
  ref <- NormalizeData(ref, verbose = FALSE)
  qobj <- NormalizeData(qobj, verbose = FALSE)
  genes <- intersect(rownames(ref), rownames(qobj))
  not_constant <- Matrix::rowSums(LayerData(ref[["RNA"]], layer = "counts")[genes, , drop = FALSE] > 0) > 0
  features <- genes[not_constant]
  ref <- ScaleData(ref, features = features, verbose = FALSE)
  ref <- RunPCA(ref, features = features, npcs = 25, seed.use = 10100, verbose = FALSE)
  anchors <- FindTransferAnchors(reference = ref, query = qobj, reference.reduction = "pca",
    reduction = "pcaproject", features = features, dims = 1:20, k.filter = NA, verbose = FALSE)
  pred <- TransferData(anchorset = anchors, refdata = ref$state_id, dims = 1:20,
    k.weight = min(50L, nrow(anchors@anchors)), verbose = FALSE)
  stopifnot(setequal(rownames(pred), colnames(qobj)))
  cat(fold, "reference nuclei", ncol(ref), "query nuclei", ncol(qobj), "genes", length(features), "\n")
  fwrite(data.table(gene = features), file.path(out, paste0("stage101_", fold, "_features.csv")))
  scores <- data.table(cell_id = rownames(pred), predicted_state = pred$predicted.id, score = pred$prediction.score.max)
  merge(query[, .(cell_id, sample, cluster, lineage)], scores, by = "cell_id", all.x = TRUE)[, reference_cohort := cohort]
}

pred <- rbindlist(lapply(lineages, function(lin) rbindlist(lapply(cohorts, function(c) map_one(lin, c)))))
fwrite(pred, file.path(out, "stage101_dual_reference_predictions_v1.csv.gz"))
wide <- dcast(pred, cell_id + sample + cluster + lineage ~ reference_cohort, value.var = c("predicted_state", "score"))
wide[, agreement := !is.na(predicted_state_CAP) & !is.na(predicted_state_GSE176171) & predicted_state_CAP == predicted_state_GSE176171]
wide[, `:=`(consensus_state = fifelse(agreement, predicted_state_CAP, NA_character_), minimum_score = pmin(score_CAP, score_GSE176171))]
wide[, `:=`(pass_060 = agreement & minimum_score >= 0.60, pass_080 = agreement & minimum_score >= 0.80)]
wide[is.na(pass_060), `:=`(pass_060 = FALSE, pass_080 = FALSE)]
fwrite(wide, file.path(out, "stage101_consensus_nuclei_v1.csv.gz"))
fwrite(wide[, .(n = .N, agreement_n = sum(agreement), pass_060 = sum(pass_060), pass_080 = sum(pass_080)),
  by = .(sample, lineage, cluster)], file.path(out, "stage101_agreement_by_sample_cluster_v1.csv"))
counts_state <- wide[agreement == TRUE, .(agreement_n = .N, pass_060 = sum(pass_060), pass_080 = sum(pass_080)),
  by = .(lineage, consensus_state, sample, cluster)]
fwrite(counts_state, file.path(out, "stage101_state_by_sample_cluster_v1.csv"))

panel <- dictionary[core_transfer_class == TRUE | state_id == "ADP.006"]
parse_genes <- function(x) strsplit(ifelse(is.na(x), "", x), "|", fixed = TRUE)[[1L]]
panel <- rbindlist(lapply(seq_len(nrow(panel)), function(i) {
  row <- panel[i]
  display <- parse_genes(row$display_markers)
  strict <- parse_genes(row$strict_replicated_marker_examples)
  genes <- unique(c(display, strict))
  data.table(lineage = row$lineage, state_id = row$state_id, gene = genes, display = genes %chin% display,
    strict = genes %chin% strict)
}))
panel <- rbind(panel, data.table(lineage = "Adipocyte", state_id = "ADP.002",
  gene = c("UCP1", "DIO2", "CDO1", "ACSS3", "PPARGC1A", "ADIPOQ", "PLIN1"), display = FALSE, strict = FALSE))
panel[, query_gene := strip_symbols(gene)]
panel[, query_gene_present := query_gene %chin% rownames(counts)]
fwrite(panel, file.path(out, "stage101_marker_panel_v1.csv"))
libs <- colSums(counts)
marker_stats <- function(cells, other, query_genes) {
  selected <- counts[query_genes, cells, drop = FALSE]
  rest <- counts[query_genes, other, drop = FALSE]
  lognorm <- function(x, cells) {
    norm <- as(x %*% Diagonal(x = 1e4 / pmax(libs[cells], 1)), "dgCMatrix")
    norm@x <- log1p(norm@x)
    rowMeans(norm)
  }
  data.table(query_gene = query_genes, target_n = length(cells), rest_n = length(other),
    pct_target = rowMeans(selected > 0), pct_other = rowMeans(rest > 0),
    mean_log1p_cp10k_target = lognorm(selected, cells), mean_log1p_cp10k_other = lognorm(rest, other))
}

cluster_markers <- rbindlist(lapply(split(meta[eligible == TRUE], by = c("sample", "lineage", "cluster")), function(x) {
  other <- meta[eligible == TRUE & lineage == x$lineage[1L] & sample == x$sample[1L] & cluster != x$cluster[1L], cell_id]
  if (nrow(x) < 3L || length(other) < 3L) return(NULL)
  genes <- panel[lineage == x$lineage[1L] & query_gene_present == TRUE, unique(query_gene)]
  marker_stats(x$cell_id, other, genes)[, `:=`(sample = x$sample[1L], lineage = x$lineage[1L], cluster = x$cluster[1L])]
}))
fwrite(cluster_markers, file.path(out, "stage101_independent_cluster_markers_v1.csv"))

state_markers <- rbindlist(lapply(split(wide[pass_060 == TRUE], by = c("sample", "lineage", "consensus_state")), function(x) {
  other <- wide[sample == x$sample[1L] & lineage == x$lineage[1L] & !cell_id %chin% x$cell_id, cell_id]
  if (nrow(x) < 3L || length(other) < 3L) return(NULL)
  genes <- panel[state_id == x$consensus_state[1L] & query_gene_present == TRUE, unique(query_gene)]
  marker_stats(x$cell_id, other, genes)[, `:=`(sample = x$sample[1L], lineage = x$lineage[1L], state_id = x$consensus_state[1L])]
}))
fwrite(state_markers, file.path(out, "stage101_consensus_marker_support_v1.csv"))
fwrite(priority, file.path(out, "stage101_stage100_priority_states_v1.csv"))
writeLines(capture.output(sessionInfo()), file.path(out, "stage101_sessionInfo.txt"))
writeLines("Stage 101 GSE184687 mapping and marker summaries completed.", file.path(out, "stage101_complete.txt"))
