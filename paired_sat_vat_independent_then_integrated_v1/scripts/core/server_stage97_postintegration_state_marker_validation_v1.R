ROOT <- Sys.getenv("SCRNA_ROOT", unset = "./work/server")
PROJECT_LIB <- file.path(ROOT, "r_libs/stage1_stage2_v1")
if (dir.exists(PROJECT_LIB)) .libPaths(c(PROJECT_LIB, .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(SeuratObject)
  library(edgeR)
  library(org.Hs.eg.db)
})

LINEAGE <- Sys.getenv("LINEAGE", unset = "Adipocyte")
VALID <- c("Adipocyte", "Stromal_ASC", "Myeloid_DC")
if (!LINEAGE %chin% VALID) stop("Invalid LINEAGE: ", LINEAGE)

MIN_TARGET_CELLS <- 20L
MIN_REST_CELLS <- 50L
MIN_PAIRED_LIBRARIES <- 4L

MANIFEST_FILE <- file.path(ROOT, "manifests",
  paste0("stage88_", LINEAGE, "_final_integration_manifest_v1.csv.gz"))
CAP_RAW_DIR <- file.path(ROOT, "objects/count_extraction_v1/CAP_Jalkanen_2026_2725")
GSE_MATRIX <- file.path(ROOT, "data/GSE176171/GSE176171_Hs10X.counts.mtx.gz")
GSE_FEATURES <- file.path(ROOT, "data/GSE176171/GSE176171_Hs10X.counts.features.tsv.gz")
GSE_BARCODES <- file.path(ROOT, "data/GSE176171/GSE176171_Hs10X.counts.barcodes.tsv.gz")
STAGE89_DIR <- file.path(ROOT, "results/stage89_final_lineage_harmony_integration_v1")
COORD_FILE <- file.path(STAGE89_DIR, LINEAGE,
  paste0("stage89_", LINEAGE, "_harmony_umap_source_v1.csv.gz"))
MAPPING_FILE <- file.path(STAGE89_DIR, "stage90_unified_state_mapping_v1.csv")
OUT_DIR <- file.path(ROOT, "results/stage97_postintegration_state_marker_validation_v1", LINEAGE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(OUT_DIR, paste0("stage97_", LINEAGE, "_v1.log"))
sink(LOG_FILE, split = TRUE)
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

make_group_matrix <- function(ids) {
  lev <- unique(ids)
  out <- sparseMatrix(
    i = seq_along(ids), j = match(ids, lev), x = 1,
    dims = c(length(ids), length(lev))
  )
  colnames(out) <- lev
  out
}

load_cap_raw_counts <- function(retained_meta) {
  cat("Reconstructing CAP raw integer UMI counts from clean sample objects\n")
  raw_files <- list.files(CAP_RAW_DIR,
    pattern = "clean_counts_v1[.]seurat[.]rds$", full.names = TRUE)
  if (!length(raw_files)) stop("No CAP clean count-extraction objects found")
  retained_set <- retained_meta$cell_id
  matrices <- list()
  mapper <- NULL
  expected_features <- NULL
  for (path in raw_files) {
    obj <- readRDS(path)
    raw <- as(LayerData(obj[["RNA"]], layer = "counts"), "dgCMatrix")
    if (any(raw@x < 0) || any(abs(raw@x - round(raw@x)) > 1e-8)) {
      stop("Non-integer CAP count-extraction object: ", path)
    }
    if (is.null(expected_features)) {
      expected_features <- rownames(raw)
      ensembl <- sub("[.][0-9]+$", "", expected_features)
      symbols <- unname(AnnotationDbi::mapIds(
        org.Hs.eg.db, keys = ensembl, column = "SYMBOL",
        keytype = "ENSEMBL", multiVals = "first"
      ))
      valid <- !is.na(symbols) & nzchar(symbols)
      symbol_factor <- factor(symbols[valid], levels = unique(symbols[valid]))
      mapper <- sparseMatrix(
        i = as.integer(symbol_factor), j = which(valid), x = 1,
        dims = c(nlevels(symbol_factor), length(symbols)),
        dimnames = list(levels(symbol_factor), expected_features)
      )
    } else if (!identical(rownames(raw), expected_features)) {
      stop("CAP count-extraction feature order differs: ", basename(path))
    }
    sample_prefix <- sub("__clean_counts_v1[.]seurat[.]rds$", "", basename(path))
    stage18_cell_ids <- paste0(sample_prefix, "__", colnames(raw))
    keep <- which(stage18_cell_ids %chin% retained_set)
    if (length(keep)) {
      mapped <- as(mapper %*% raw[, keep, drop = FALSE], "dgCMatrix")
      colnames(mapped) <- stage18_cell_ids[keep]
      matrices[[basename(path)]] <- mapped
    }
    rm(obj, raw)
    gc(verbose = FALSE)
  }
  if (!length(matrices)) stop("No retained CAP cells found in raw objects")
  counts <- do.call(cbind, matrices)
  idx <- match(retained_meta$cell_id, colnames(counts))
  if (anyNA(idx)) stop("CAP retained cells missing from raw matrix: ", sum(is.na(idx)))
  counts <- counts[, idx, drop = FALSE]
  colnames(counts) <- retained_meta$cell_key
  counts
}

run_dataset <- function(counts, meta, dataset_id) {
  cat("\nDataset ", dataset_id, ": ", ncol(counts), " nuclei, ",
    nrow(counts), " genes\n", sep = "")
  stopifnot(identical(colnames(counts), meta$cell_key))
  if (any(counts@x < 0) || any(abs(counts@x - round(counts@x)) > 1e-8)) {
    stop(dataset_id, " count integrity failure: non-integer or negative values")
  }

  meta[, state_library_id := paste(library_id, unified_state, sep = "||")]
  state_levels <- unique(meta$state_library_id)
  state_map <- make_group_matrix(meta$state_library_id)
  state_counts <- counts %*% state_map
  state_meta <- meta[, .(
    n_cells = .N,
    donor_id = donor_id[1]
  ), by = .(state_library_id, library_id, unified_state)]
  state_meta <- state_meta[match(colnames(state_counts), state_library_id)]

  library_map <- make_group_matrix(meta$library_id)
  library_counts <- counts %*% library_map
  library_n <- meta[, .(n_library_cells = .N, donor_id = donor_id[1]), by = library_id]
  library_n <- library_n[match(colnames(library_counts), library_id)]

  cell_libsize <- colSums(counts)
  cell_libsize[cell_libsize == 0] <- 1
  lognorm <- counts %*% Diagonal(x = 10000 / cell_libsize)
  lognorm@x <- log1p(lognorm@x)

  states <- sort(unique(meta$unified_state))
  results <- vector("list", length(states))
  audit <- vector("list", length(states))
  descriptive <- vector("list", length(states))

  for (i in seq_along(states)) {
    state <- states[i]
    cat("  State ", i, "/", length(states), ": ", state, "\n", sep = "")
    sm <- state_meta[unified_state == state]
    sm <- merge(sm, library_n[, .(library_id, n_library_cells)],
      by = "library_id", all.x = TRUE, sort = FALSE)
    sm[, n_rest_cells := n_library_cells - n_cells]
    eligible <- sm[n_cells >= MIN_TARGET_CELLS & n_rest_cells >= MIN_REST_CELLS]

    idx_target <- which(meta$unified_state == state)
    idx_rest <- which(meta$unified_state != state)
    pct_target <- rowMeans(counts[, idx_target, drop = FALSE] > 0)
    pct_rest <- rowMeans(counts[, idx_rest, drop = FALSE] > 0)
    mean_target <- rowMeans(lognorm[, idx_target, drop = FALSE])
    mean_rest <- rowMeans(lognorm[, idx_rest, drop = FALSE])
    desc <- data.table(
      dataset = dataset_id,
      lineage = LINEAGE,
      unified_state = state,
      gene = rownames(counts),
      pct_target = as.numeric(pct_target),
      pct_rest = as.numeric(pct_rest),
      detection_delta = as.numeric(pct_target - pct_rest),
      mean_logexpr_target = as.numeric(mean_target),
      mean_logexpr_rest = as.numeric(mean_rest),
      mean_logexpr_delta = as.numeric(mean_target - mean_rest),
      n_target_cells = length(idx_target),
      n_rest_cells = length(idx_rest),
      n_target_donors = uniqueN(meta$donor_id[idx_target])
    )
    descriptive[[i]] <- desc

    audit[[i]] <- data.table(
      dataset = dataset_id,
      lineage = LINEAGE,
      unified_state = state,
      n_target_cells = length(idx_target),
      n_target_donors = uniqueN(meta$donor_id[idx_target]),
      n_eligible_paired_libraries = nrow(eligible),
      eligible_libraries = paste(eligible$library_id, collapse = ";"),
      edgeR_status = if (nrow(eligible) >= MIN_PAIRED_LIBRARIES) "run" else "insufficient_libraries"
    )

    if (nrow(eligible) < MIN_PAIRED_LIBRARIES) next
    target_idx <- match(eligible$state_library_id, colnames(state_counts))
    total_idx <- match(eligible$library_id, colnames(library_counts))
    target_pb <- state_counts[, target_idx, drop = FALSE]
    rest_pb <- library_counts[, total_idx, drop = FALSE] - target_pb
    colnames(target_pb) <- paste0(eligible$library_id, "||target")
    colnames(rest_pb) <- paste0(eligible$library_id, "||rest")
    cmp_counts <- cbind(rest_pb, target_pb)
    cmp_meta <- data.table(
      library_id = rep(eligible$library_id, 2),
      group = factor(rep(c("rest", "target"), each = nrow(eligible)),
        levels = c("rest", "target"))
    )
    cmp_meta[, library_factor := factor(library_id)]
    design <- model.matrix(~ library_factor + group, data = cmp_meta)
    y <- DGEList(counts = cmp_counts)
    keep_gene <- filterByExpr(y, design = design)
    y <- y[keep_gene, , keep.lib.sizes = FALSE]
    y <- calcNormFactors(y)
    y <- estimateDisp(y, design, robust = TRUE)
    fit <- glmQLFit(y, design, robust = TRUE)
    qlf <- glmQLFTest(fit, coef = ncol(design))
    edge <- as.data.table(topTags(qlf, n = Inf, sort.by = "none")$table,
      keep.rownames = "gene")
    edge[, `:=`(
      dataset = dataset_id,
      lineage = LINEAGE,
      unified_state = state,
      n_eligible_paired_libraries = nrow(eligible)
    )]
    results[[i]] <- edge
    rm(target_pb, rest_pb, cmp_counts, y, fit, qlf, edge)
    gc(verbose = FALSE)
  }

  edge_all <- rbindlist(results, fill = TRUE)
  desc_all <- rbindlist(descriptive, fill = TRUE)
  if (nrow(edge_all)) {
    edge_all <- merge(edge_all, desc_all,
      by = c("dataset", "lineage", "unified_state", "gene"),
      all.x = TRUE, sort = FALSE)
    edge_all[, strong_positive_marker :=
      !is.na(FDR) & FDR < 0.05 & logFC >= 0.25 & detection_delta >= 0.05]
  }
  fwrite(edge_all, file.path(OUT_DIR,
    paste0("stage97_", dataset_id, "_state_vs_rest_pseudobulk_edgeR_v1.csv.gz")),
    compress = "gzip")
  fwrite(desc_all, file.path(OUT_DIR,
    paste0("stage97_", dataset_id, "_state_expression_summary_v1.csv.gz")),
    compress = "gzip")
  fwrite(rbindlist(audit, fill = TRUE), file.path(OUT_DIR,
    paste0("stage97_", dataset_id, "_state_pseudobulk_audit_v1.csv")))
  list(edge = edge_all, descriptive = desc_all, audit = rbindlist(audit, fill = TRUE))
}

cat("Stage 97 post-integration state marker validation: ", LINEAGE, "\n", sep = "")
manifest <- fread(MANIFEST_FILE)
coords <- fread(COORD_FILE)
mapping <- fread(MAPPING_FILE)[lineage == LINEAGE]
coords <- merge(coords, mapping[, .(dataset, independent_state, unified_state)],
  by = c("dataset", "independent_state"), all.x = TRUE, sort = FALSE)
if (anyNA(coords$unified_state)) stop("Missing unified-state mappings")

cap_meta <- coords[dataset == "CAP"]
cap_counts <- load_cap_raw_counts(cap_meta)
cap_res <- run_dataset(cap_counts, cap_meta, "CAP")
rm(cap_counts)
gc(verbose = FALSE)

gse_barcodes <- fread(cmd = paste("gzip -dc", shQuote(GSE_BARCODES)),
  header = FALSE, col.names = "cell_id")$cell_id
gse_features <- fread(cmd = paste("gzip -dc", shQuote(GSE_FEATURES)),
  header = FALSE, col.names = c("ensembl_id", "gene_symbol", "feature_type"))
gse_meta <- coords[dataset == "GSE176171"]
gse_idx <- match(gse_meta$cell_id, gse_barcodes)
if (anyNA(gse_idx)) stop("GSE cells missing from matrix")
gse_full <- as(readMM(gzfile(GSE_MATRIX)), "dgCMatrix")
gse_counts <- gse_full[, gse_idx, drop = FALSE]
rm(gse_full, gse_barcodes, gse_idx)
gc(verbose = FALSE)
gse_counts <- aggregate_duplicate_symbols(gse_counts, gse_features$gene_symbol)
colnames(gse_counts) <- gse_meta$cell_key
gse_res <- run_dataset(gse_counts, gse_meta, "GSE176171")
rm(gse_counts)
gc(verbose = FALSE)

cap_edge <- copy(cap_res$edge)
gse_edge <- copy(gse_res$edge)
cap_keep <- cap_edge[, .(
  unified_state, gene,
  CAP_logFC = logFC, CAP_FDR = FDR,
  CAP_detection_delta = detection_delta,
  CAP_pct_target = pct_target,
  CAP_mean_logexpr_target = mean_logexpr_target,
  CAP_n_libraries = n_eligible_paired_libraries
)]
gse_keep <- gse_edge[, .(
  unified_state, gene,
  GSE176171_logFC = logFC, GSE176171_FDR = FDR,
  GSE176171_detection_delta = detection_delta,
  GSE176171_pct_target = pct_target,
  GSE176171_mean_logexpr_target = mean_logexpr_target,
  GSE176171_n_libraries = n_eligible_paired_libraries
)]
consensus <- merge(cap_keep, gse_keep,
  by = c("unified_state", "gene"), all = TRUE, sort = FALSE)
consensus[, evidence_class := fcase(
  !is.na(CAP_FDR) & !is.na(GSE176171_FDR) &
    CAP_FDR < 0.05 & GSE176171_FDR < 0.05 &
    CAP_logFC >= 0.25 & GSE176171_logFC >= 0.25 &
    CAP_detection_delta >= 0.05 & GSE176171_detection_delta >= 0.05,
    "replicated_strict",
  !is.na(CAP_logFC) & !is.na(GSE176171_logFC) &
    CAP_logFC > 0 & GSE176171_logFC > 0,
    "direction_concordant",
  !is.na(CAP_FDR) & CAP_FDR < 0.05 & CAP_logFC >= 0.25 & CAP_detection_delta >= 0.05 &
    is.na(GSE176171_FDR),
    "CAP_only_state_or_test",
  !is.na(GSE176171_FDR) & GSE176171_FDR < 0.05 & GSE176171_logFC >= 0.25 &
    GSE176171_detection_delta >= 0.05 & is.na(CAP_FDR),
    "GSE176171_only_state_or_test",
  default = "not_replicated"
)]
consensus[, evidence_rank := fcase(
  evidence_class == "replicated_strict", 1L,
  evidence_class == "direction_concordant", 2L,
  evidence_class %chin% c("CAP_only_state_or_test", "GSE176171_only_state_or_test"), 3L,
  default = 4L
)]
consensus[, min_logFC := pmin(CAP_logFC, GSE176171_logFC, na.rm = TRUE)]
consensus[!is.finite(min_logFC), min_logFC := fcoalesce(CAP_logFC, GSE176171_logFC)]
setorder(consensus, unified_state, evidence_rank, -min_logFC,
  CAP_FDR, GSE176171_FDR, gene)
fwrite(consensus, file.path(OUT_DIR,
  "stage97_cross_cohort_state_marker_consensus_v1.csv.gz"), compress = "gzip")

exclude_gene <- grepl("^(MT-|RPS|RPL|MALAT1$|NEAT1$)", consensus$gene)
top_markers <- consensus[!exclude_gene & evidence_rank <= 3L,
  head(.SD, 8L), by = unified_state]
fwrite(top_markers, file.path(OUT_DIR,
  "stage97_cross_cohort_state_marker_top_candidates_v1.csv"))

state_summary <- consensus[, .(
  n_replicated_strict_markers = sum(evidence_class == "replicated_strict"),
  n_direction_concordant_markers = sum(evidence_class == "direction_concordant"),
  n_CAP_only_markers = sum(evidence_class == "CAP_only_state_or_test"),
  n_GSE176171_only_markers = sum(evidence_class == "GSE176171_only_state_or_test")
), by = unified_state]
state_summary <- merge(state_summary,
  cap_res$audit[, .(unified_state, CAP_cells = n_target_cells,
    CAP_donors = n_target_donors, CAP_libraries = n_eligible_paired_libraries,
    CAP_test_status = edgeR_status)], by = "unified_state", all = TRUE)
state_summary <- merge(state_summary,
  gse_res$audit[, .(unified_state, GSE176171_cells = n_target_cells,
    GSE176171_donors = n_target_donors,
    GSE176171_libraries = n_eligible_paired_libraries,
    GSE176171_test_status = edgeR_status)], by = "unified_state", all = TRUE)
state_summary[, validation_tier := fcase(
  n_replicated_strict_markers >= 3, "cross_cohort_marker_replicated",
  !is.na(CAP_cells) & !is.na(GSE176171_cells) & n_direction_concordant_markers >= 3,
    "cross_cohort_direction_supported",
  xor(!is.na(CAP_cells), !is.na(GSE176171_cells)), "single_cohort_state",
  default = "marker_review_required"
)]
fwrite(state_summary, file.path(OUT_DIR,
  "stage97_state_validation_summary_v1.csv"))

writeLines(c(
  paste0("# Stage 97 ", LINEAGE, " post-integration marker validation"), "",
  "- Harmony and UMAP values were not used for differential expression.",
  "- Original non-negative integer UMI counts were re-extracted independently for CAP and GSE176171.",
  "- Each unified state was compared with the remaining cells of the same lineage using paired pseudobulk edgeR quasi-likelihood GLMs.",
  "- Library/sample ID was included as a blocking factor; cells were not treated as biological replicates.",
  "- Strict cross-cohort marker replication requires FDR < 0.05, log2FC >= 0.25 and detection difference >= 0.05 in both cohorts.",
  "- Single-cohort states remain explicitly separated from cross-cohort replicated states."
), file.path(OUT_DIR, "stage97_methods_and_reproducibility_record_v1.md"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "stage97_sessionInfo_v1.txt"))
writeLines(c(
  paste0("Stage 97 complete: ", LINEAGE),
  paste0("states=", nrow(state_summary)),
  paste0("cross_cohort_marker_replicated=",
    sum(state_summary$validation_tier == "cross_cohort_marker_replicated", na.rm = TRUE))
), file.path(OUT_DIR, paste0("stage97_", LINEAGE, "_complete_v1.txt")))
cat("Stage 97 complete: ", LINEAGE, "\n", sep = "")
