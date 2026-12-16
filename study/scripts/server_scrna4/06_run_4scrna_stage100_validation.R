#!/usr/bin/env Rscript
# Multi-cohort orthogonal whole-cell scRNA-seq validation (GSE129363, GSE155960, GSE156110, GSE163830)
# using the locked Stage 100 two-tier architecture:
#   Tier 1: 11-class Level-1 broad routing (verifying FACS gates, ~0% mature adipocytes, & omental Mesothelial boundary)
#   Tier 2: Exact Stage 100 / Stage 102 dual-reference (CAP + GSE176171 role=="fit", frozen fold features,
#           agree & min_score >= 0.60 [and >= 0.50 sensitivity]) within-lineage Level-2 core-state mapping
#           for Stromal_ASC (7 core states) and Myeloid_DC (7 core states), plus raw-UMI marker verification,
#           GSE129363 donor-paired SAT vs VAT testing (11 pairs), and GSE155960/GSE156110 Lean vs Obese shifts.
#


ROOT <- "./work/server"
PROJECT_LIB <- file.path(ROOT, "r_libs/stage1_stage2_v1")
if (dir.exists(PROJECT_LIB)) .libPaths(c(PROJECT_LIB, .libPaths()))

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(org.Hs.eg.db)
})
if (requireNamespace("future", quietly = TRUE)) future::plan("sequential")
options(future.globals.maxSize = 200 * 1024^3)
setDTthreads(8)

OUT_DIR <- "./study/scrna_4cohorts_stage100_v1/results"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

log_msg <- function(...) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), paste(..., collapse = " ")))
  flush.console()
}

strip_symbols <- function(x) gsub("_", "-", x, fixed = TRUE)

symbol_mapper <- function(symbols) {
  symbols <- trimws(as.character(symbols))
  use <- which(!is.na(symbols) & nzchar(symbols))
  stopifnot(length(use) > 0L)
  levs <- unique(symbols[use])
  sparseMatrix(
    i = match(symbols[use], levs), j = use, x = 1,
    dims = c(length(levs), length(symbols)), dimnames = list(levs, NULL)
  )
}

collapse_duplicate_genes <- function(mat, genes) {
  genes <- trimws(as.character(genes))
  keep <- !is.na(genes) & nzchar(genes)
  mat <- mat[keep, , drop = FALSE]
  genes <- genes[keep]
  base <- sub("\\.\\d+$", "", genes)
  if (anyDuplicated(base)) {
    levs <- unique(base)
    grp_mat <- sparseMatrix(
      i = match(base, levs), j = seq_along(base), x = 1,
      dims = c(length(levs), length(base)), dimnames = list(levs, NULL)
    )
    mat <- as(grp_mat %*% mat, "dgCMatrix")
  } else {
    rownames(mat) <- base
    mat <- as(mat, "dgCMatrix")
  }
  mat
}

# 1. Reconstruct Exact Stage 100 Level-2 Dual References (Stromal_ASC & Myeloid_DC)
#    + Stratified 11-Class Level-1 Reference from Full-Gene Raw Integer UMI Counts
log_msg("Step 1: Loading Stage 100 dictionary, frozen splits/features, and Stage 86/88 manifests...")
REF100_DIR <- file.path(ROOT, "results/stage100_adipose_reference_v1")
dict_all <- fread(file.path(REF100_DIR, "stage100_state_dictionary_v1.csv"))
dict_core <- dict_all[core_transfer_class == TRUE & lineage %chin% c("Stromal_ASC", "Myeloid_DC")]
stopifnot(nrow(dict_core) == 14L)

# Exact Stage 100 seed & sampling for Level-2 lineages so role == "fit" matches Stage 100 1-to-1
set.seed(10097)
lineages_all <- c("Adipocyte", "Stromal_ASC", "Myeloid_DC")
crosswalk <- fread(file.path(ROOT, "results/stage89_final_lineage_harmony_integration_v1/stage90_unified_state_mapping_v1.csv"))
meta_l2 <- rbindlist(lapply(lineages_all, function(lin) {
  fread(file.path(ROOT, "manifests", sprintf("stage88_%s_final_integration_manifest_v1.csv.gz", lin)),
        colClasses = list(character = c("donor_id", "independent_cluster")))
}))
meta_l2 <- merge(meta_l2, crosswalk, by = c("lineage", "dataset", "independent_state"), all.x = TRUE)
meta_l2 <- merge(meta_l2, dict_all[, .(lineage, unified_state, state_id, core_transfer_class)],
                 by = c("lineage", "unified_state"), all.x = TRUE)
setorder(meta_l2, cell_key)
sampled_l2 <- meta_l2[, .SD[sample.int(.N, min(.N, 55L))], by = .(dataset, lineage, donor_id, depot, state_id)]

# Also sample up to 600 nuclei per (dataset, broad_cell_type) across all 11 Level-1 classes for Tier-1 router
manifest_l1 <- fread(file.path(ROOT, "manifests/stage86_clean_all_cell_manifest_v1.csv.gz"))
set.seed(8701)
sampled_l1 <- manifest_l1[, .SD[sample.int(.N, min(.N, 600L))], by = .(dataset, broad_cell_type)]
features_3804 <- fread(file.path(ROOT, "results/stage87_clean_all_cell_harmony_atlas_v1/stage87_features_used_v1.csv"))$feature

needed_cells <- unique(rbindlist(list(
  sampled_l2[lineage %chin% c("Stromal_ASC", "Myeloid_DC"), .(dataset, cell_id, cell_key)],
  sampled_l1[, .(dataset, cell_id, cell_key)]
)))
log_msg("Total unique reference nuclei to extract:", nrow(needed_cells))

load_cap_subset <- function(cells) {
  cap_dir <- file.path(ROOT, "objects/count_extraction_v1/CAP_Jalkanen_2026_2725")
  paths <- list.files(cap_dir, "__clean_counts_v1[.]seurat[.]rds$", full.names = TRUE)
  res <- list()
  feats <- NULL
  mapper <- NULL
  for (p in paths) {
    prefix <- sub("__clean_counts_v1[.]seurat[.]rds$", "", basename(p))
    wanted <- cells[startsWith(cell_id, paste0(prefix, "__"))]
    if (!nrow(wanted)) next
    obj <- readRDS(p)
    raw <- as(LayerData(obj[["RNA"]], layer = "counts"), "dgCMatrix")
    if (is.null(feats)) {
      feats <- rownames(raw)
      ens <- sub("[.][0-9]+$", "", feats)
      syms <- unname(AnnotationDbi::mapIds(org.Hs.eg.db, keys = ens, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"))
      mapper <- symbol_mapper(syms)
    }
    idx <- match(wanted$cell_id, paste0(prefix, "__", colnames(raw)))
    stopifnot(!anyNA(idx))
    mat <- as(mapper %*% raw[, idx, drop = FALSE], "dgCMatrix")
    colnames(mat) <- wanted$cell_key
    res[[length(res) + 1L]] <- mat
    rm(obj, raw); gc(verbose = FALSE)
  }
  do.call(cbind, res)
}

load_gse176171_subset <- function(cells) {
  stem <- file.path(ROOT, "data/GSE176171/GSE176171_Hs10X.counts")
  syms <- fread(cmd = paste("gzip -dc", shQuote(paste0(stem, ".features.tsv.gz"))), header = FALSE)[[2L]]
  bcs <- fread(cmd = paste("gzip -dc", shQuote(paste0(stem, ".barcodes.tsv.gz"))), header = FALSE)[[1L]]
  idx <- match(cells$cell_id, bcs)
  stopifnot(!anyNA(idx))
  mat <- as(readMM(gzfile(paste0(stem, ".mtx.gz"))), "CsparseMatrix")[, idx, drop = FALSE]
  mat <- as(symbol_mapper(syms) %*% mat, "dgCMatrix")
  colnames(mat) <- cells$cell_key
  mat
}

log_msg("Extracting CAP integer UMI counts for reference nuclei...")
cap_ref_mat <- load_cap_subset(needed_cells[dataset == "CAP"])
log_msg("Extracting GSE176171 integer UMI counts for reference nuclei...")
gse_ref_mat <- load_gse176171_subset(needed_cells[dataset == "GSE176171"])

shared_ref_genes <- sort(intersect(rownames(cap_ref_mat), rownames(gse_ref_mat)))
ref_counts_all <- cbind(cap_ref_mat[shared_ref_genes, , drop = FALSE], gse_ref_mat[shared_ref_genes, , drop = FALSE])
rm(cap_ref_mat, gse_ref_mat); gc(verbose = FALSE)
log_msg("Combined reference count matrix ready:", nrow(ref_counts_all), "genes x", ncol(ref_counts_all), "nuclei")

# Build Tier-1 Level-1 Seurat PCA Reference (11 classes)
l1_keep <- sampled_l1[cell_key %chin% colnames(ref_counts_all) & colSums(ref_counts_all[, sampled_l1$cell_key, drop = FALSE]) > 0]
ref_l1_obj <- CreateSeuratObject(counts = ref_counts_all[, l1_keep$cell_key, drop = FALSE])
ref_l1_obj$broad_cell_type <- l1_keep$broad_cell_type
ref_l1_obj <- NormalizeData(ref_l1_obj, verbose = FALSE)
l1_feats <- intersect(strip_symbols(features_3804), rownames(ref_l1_obj))
VariableFeatures(ref_l1_obj) <- l1_feats
ref_l1_obj <- ScaleData(ref_l1_obj, features = l1_feats, verbose = FALSE)
ref_l1_obj <- RunPCA(ref_l1_obj, features = l1_feats, npcs = 30, seed.use = 8701, verbose = FALSE)
log_msg("Tier-1 Level-1 Reference built:", ncol(ref_l1_obj), "nuclei,", length(l1_feats), "features")

# Build Exact Stage 100 Tier-2 Dual References (CAP & GSE176171 x Stromal_ASC & Myeloid_DC)
l2_refs <- list()
for (lin in c("Stromal_ASC", "Myeloid_DC")) {
  for (coh in c("CAP", "GSE176171")) {
    fold <- paste(coh, lin, sep = "__")
    split_dt <- fread(file.path(REF100_DIR, sprintf("stage100_%s_split.csv", fold)),
                      colClasses = list(character = "donor_id"))
    fit_donors <- unique(split_dt[role == "fit", donor_id])
    fold_feats <- strip_symbols(readLines(file.path(REF100_DIR, sprintf("stage100_%s_features.txt", fold))))

    sub_cells <- sampled_l2[
      dataset == coh & lineage == lin & core_transfer_class == TRUE & donor_id %chin% fit_donors &
      cell_key %chin% colnames(ref_counts_all)
    ]
    rmat <- ref_counts_all[, sub_cells$cell_key, drop = FALSE]
    rmat <- rmat[, colSums(rmat) > 0, drop = FALSE]
    sub_cells <- sub_cells[match(colnames(rmat), cell_key)]
    stopifnot(setequal(sub_cells$state_id, dict_core[lineage == lin, state_id]))

    robj <- CreateSeuratObject(counts = rmat)
    robj$state_id <- sub_cells$state_id
    robj <- NormalizeData(robj, verbose = FALSE)
    l2_refs[[fold]] <- list(obj = robj, features = fold_feats)
    log_msg("Tier-2 Fold ready:", fold, "| fit nuclei =", ncol(robj), "| frozen features =", length(fold_feats))
  }
}
rm(ref_counts_all); gc(verbose = FALSE)

# 2. Loaders for the 4 External Whole-Cell scRNA-seq Cohorts
load_gene_map <- function() {
  p <- file.path(ROOT, "results/snRNA_gene_id_harmonization_v1/snRNA_gene_id_mapping_for_ensembl_objects_v1.csv")
  gm <- fread(p)
  gm <- gm[mapped == TRUE & !is.na(harmonized_symbol) & nzchar(harmonized_symbol)]
  unique(gm[, .(ensembl = original_feature_stripped, symbol = strip_symbols(harmonized_symbol))])
}
GENE_MAP <- load_gene_map()

load_gse129363 <- function() {
  d <- file.path(ROOT, "data/GSE129363")
  mat <- as(readMM(gzfile(file.path(d, "GSE129363_Discovery_Cohort_matrix.mtx.gz"))), "CsparseMatrix")
  g <- fread(cmd = paste("gzip -dc", shQuote(file.path(d, "GSE129363_Discovery_Cohort_genes.tsv.gz"))), header = FALSE)
  b <- fread(cmd = paste("gzip -dc", shQuote(file.path(d, "GSE129363_Discovery_Cohort_barcodes.tsv.gz"))), header = FALSE)[[1L]]
  anno <- fread(cmd = paste("gzip -dc", shQuote(file.path(d, "GSE129363_Discovery_Cohort_CellAnnotation.txt.gz"))))
  mat <- collapse_duplicate_genes(mat, strip_symbols(g[[2L]]))
  colnames(mat) <- as.character(b)
  # Retain author-annotated cells with sample/condition/tissue metadata
  keep_bc <- intersect(anno$CellID, colnames(mat))
  mat <- mat[, keep_bc, drop = FALSE]
  anno <- anno[match(keep_bc, CellID)]
  donor_id <- sub("[-_](SAT|VAT)$", "", anno$SampleName)
  meta <- data.table(
    cell_id = paste0("GSE129363__", keep_bc),
    dataset = "GSE129363",
    sample_id = anno$SampleName,
    donor_id = donor_id,
    depot = anno$Tissue,
    condition = anno$Condition,
    experimental_fraction = paste0("Unfractionated_SVF_", anno$Tissue)
  )
  colnames(mat) <- meta$cell_id
  list(counts = mat, meta = meta)
}

load_csv_cohort <- function(dataset_name) {
  raw_dir <- file.path(ROOT, "data", dataset_name, "extracted_from_tar", paste0(dataset_name, "_RAW"))
  files <- sort(list.files(raw_dir, pattern = "\\.csv\\.gz$", full.names = TRUE))
  mats <- list()
  metas <- list()
  for (f in files) {
    samp <- sub("\\.csv\\.gz$", "", basename(f))
    log_msg("Reading", dataset_name, samp)
    dt <- fread(cmd = paste("gzip -dc", shQuote(f)))
    ens <- sub("\\.\\d+$", "", as.character(dt[[1L]]))
    vals <- as.matrix(dt[, -1, with = FALSE])
    storage.mode(vals) <- "double"
    m <- as(Matrix(vals, sparse = TRUE), "dgCMatrix")
    rm(vals, dt); gc(verbose = FALSE)
    sy <- GENE_MAP$symbol[match(ens, GENE_MAP$ensembl)]
    keep <- !is.na(sy) & nzchar(sy)
    m <- collapse_duplicate_genes(m[keep, , drop = FALSE], sy[keep])
    cids <- paste(dataset_name, samp, colnames(m), sep = "__")
    colnames(m) <- cids

    if (dataset_name == "GSE155960") {
      # e.g. GSM4717152_CD45N-L1 -> fraction=CD45N, donor=L1, condition=Lean, depot=SAT
      tok <- sub("^GSM\\d+_", "", samp)
      frac <- fifelse(grepl("CD45P", tok), "CD45+ Immune", "CD45- Stromal")
      dnr <- sub("^CD45[NP]-", "", tok)
      cond <- fifelse(startsWith(dnr, "O"), "Obese", "Lean")
      md <- data.table(
        cell_id = cids, dataset = dataset_name, sample_id = samp,
        donor_id = dnr, depot = "SAT", condition = cond, experimental_fraction = frac
      )
    } else {
      # GSE156110: Mac / DC / CD200r+ / CD200r- x Lean / Obese
      cond <- fifelse(grepl("Obese", samp, ignore.case = TRUE), "Obese", "Lean")
      frac <- fifelse(grepl("Mac", samp, ignore.case = TRUE), "FACS_Macrophage",
              fifelse(grepl("DC", samp, ignore.case = TRUE), "FACS_DC",
              fifelse(grepl("CD200r_Positive", samp, ignore.case = TRUE), "FACS_CD200R+", "FACS_CD200R-")))
      md <- data.table(
        cell_id = cids, dataset = dataset_name, sample_id = samp,
        donor_id = paste(frac, cond, sep = "_"), depot = "SAT", condition = cond, experimental_fraction = frac
      )
    }
    mats[[length(mats) + 1L]] <- m
    metas[[length(metas) + 1L]] <- md
  }
  all_genes <- sort(unique(unlist(lapply(mats, rownames), use.names = FALSE)))
  aligned <- lapply(mats, function(m) {
    miss <- setdiff(all_genes, rownames(m))
    if (length(miss)) {
      z <- sparseMatrix(i = integer(0), j = integer(0), x = numeric(0),
                        dims = c(length(miss), ncol(m)), dimnames = list(miss, colnames(m)))
      m <- rbind(m, z)
    }
    m[all_genes, , drop = FALSE]
  })
  list(counts = do.call(cbind, aligned), meta = rbindlist(metas))
}

load_gse163830 <- function() {
  raw_dir <- file.path(ROOT, "data/GSE163830/extracted_from_tar/GSE163830_RAW")
  prefixes <- sort(sub("_matrix\\.mtx\\.gz$", "", list.files(raw_dir, pattern = "_matrix\\.mtx\\.gz$")))
  mats <- list()
  metas <- list()
  for (px in prefixes) {
    log_msg("Reading GSE163830", px)
    m <- ReadMtx(
      mtx = file.path(raw_dir, paste0(px, "_matrix.mtx.gz")),
      cells = file.path(raw_dir, paste0(px, "_barcodes.tsv.gz")),
      features = file.path(raw_dir, paste0(px, "_features.tsv.gz")),
      feature.column = 2, unique.features = TRUE
    )
    m <- collapse_duplicate_genes(m, strip_symbols(rownames(m)))
    cids <- paste("GSE163830", px, colnames(m), sep = "__")
    colnames(m) <- cids
    metas[[length(metas) + 1L]] <- data.table(
      cell_id = cids, dataset = "GSE163830", sample_id = px,
      donor_id = px, depot = "VAT", condition = "Omental_VAT", experimental_fraction = "Omental_SVF_Mesothelial"
    )
    mats[[length(mats) + 1L]] <- m
  }
  all_genes <- sort(unique(unlist(lapply(mats, rownames), use.names = FALSE)))
  aligned <- lapply(mats, function(m) m[all_genes, , drop = FALSE])
  list(counts = do.call(cbind, aligned), meta = rbindlist(metas))
}

# 3. Run Two-Tier Mapping + Marker Verification on Each External scRNA-seq Cohort
project_level2_dual <- function(q_counts, q_ids, lin) {
  if (length(q_ids) < 35L) {
    return(data.table(
      cell_id = q_ids, state_CAP = NA_character_, score_CAP = NA_real_,
      state_GSE176171 = NA_character_, score_GSE176171 = NA_real_,
      agree = FALSE, min_score = NA_real_, call050 = "Unassigned", call060 = "Unassigned"
    ))
  }
  qsub <- CreateSeuratObject(counts = q_counts[, q_ids, drop = FALSE])
  qsub <- NormalizeData(qsub, verbose = FALSE)

  fold_preds <- list()
  for (coh in c("CAP", "GSE176171")) {
    fold <- paste(coh, lin, sep = "__")
    robj <- l2_refs[[fold]]$obj
    feats <- intersect(l2_refs[[fold]]$features, intersect(rownames(robj), rownames(qsub)))
    feats <- feats[Matrix::rowSums(LayerData(robj[["RNA"]], layer = "counts")[feats, , drop = FALSE] > 0) > 0]
    robj_use <- ScaleData(robj, features = feats, verbose = FALSE)
    robj_use <- RunPCA(robj_use, features = feats, npcs = 25, seed.use = 10200, verbose = FALSE)
    k_w <- min(50L, max(5L, ncol(qsub) - 2L))
    anc <- FindTransferAnchors(
      reference = robj_use, query = qsub, reference.reduction = "pca",
      reduction = "pcaproject", features = feats, dims = 1:20, k.filter = NA, verbose = FALSE
    )
    k_w <- min(k_w, nrow(anc@anchors))
    pr <- TransferData(anchorset = anc, refdata = robj_use$state_id, dims = 1:20, k.weight = k_w, verbose = FALSE)
    fold_preds[[coh]] <- data.table(cell_id = rownames(pr), state = pr$predicted.id, score = pr$prediction.score.max)
  }
  m <- merge(fold_preds[["CAP"]], fold_preds[["GSE176171"]], by = "cell_id", suffixes = c("_CAP", "_GSE176171"))
  m[, agree := !is.na(state_CAP) & !is.na(state_GSE176171) & state_CAP == state_GSE176171]
  m[, min_score := pmin(score_CAP, score_GSE176171)]
  m[, call050 := fifelse(agree & min_score >= 0.50, state_CAP, "Unassigned")]
  m[, call060 := fifelse(agree & min_score >= 0.60, state_CAP, "Unassigned")]
  m
}

# Marker panel for independent raw-count expression verification in mapped scRNA-seq states
marker_specs <- rbind(
  dict_core[, .(group_type = lineage, state_id, unified_state, genes = display_markers)],
  data.table(
    group_type = "Level1_Boundary",
    state_id = c("L1_Mesothelial", "L1_Endothelial", "L1_Pericyte_SMC", "L1_Lymphoid"),
    unified_state = c("Mesothelial", "Endothelial", "Pericyte/SMC", "Lymphoid"),
    genes = c("MSLN|UPK3B|WT1|KRT18", "PECAM1|VWF|CLDN5", "RGS5|ACTA2|PDGFRB", "CD3D|IL7R|MS4A1")
  )
)
marker_genes_dt <- marker_specs[, .(gene = strip_symbols(strsplit(genes, "|", fixed = TRUE)[[1L]])),
                                by = .(group_type, state_id, unified_state)]
all_marker_genes <- unique(marker_genes_dt$gene)

cohorts_to_run <- list(
  GSE129363 = load_gse129363,
  GSE155960 = function() load_csv_cohort("GSE155960"),
  GSE156110 = function() load_csv_cohort("GSE156110"),
  GSE163830 = load_gse163830
)

qc_summaries <- list()
l1_summaries <- list()
l2_cell_calls <- list()
marker_expr_rows <- list()

for (ds_name in names(cohorts_to_run)) {
  log_msg("=== Processing external scRNA-seq cohort:", ds_name, "===")
  dat <- cohorts_to_run[[ds_name]]()
  cnt <- dat$counts
  md <- dat$meta
  stopifnot(identical(colnames(cnt), md$cell_id))

  # Standard scRNA-seq QC matching Stage 11
  n_umi <- as.numeric(Matrix::colSums(cnt))
  n_feat <- as.numeric(Matrix::colSums(cnt > 0))
  mt_genes <- grep("^MT-", rownames(cnt), value = TRUE)
  pct_mt <- if (length(mt_genes)) as.numeric(Matrix::colSums(cnt[mt_genes, , drop = FALSE])) / pmax(n_umi, 1) * 100 else rep(0, ncol(cnt))

  min_umi <- if (ds_name == "GSE129363") 400 else 300
  min_feat <- if (ds_name == "GSE129363") 150 else 100
  keep_qc <- n_umi >= min_umi & n_feat >= min_feat & pct_mt <= 25 & is.finite(n_umi)

  qc_summaries[[ds_name]] <- data.table(
    dataset = ds_name,
    raw_cells = ncol(cnt),
    qc_cells = sum(keep_qc),
    n_genes = nrow(cnt),
    n_samples = uniqueN(md$sample_id[keep_qc]),
    n_donors = uniqueN(md$donor_id[keep_qc]),
    median_umi = median(n_umi[keep_qc]),
    median_features = median(n_feat[keep_qc]),
    median_pct_mt = median(pct_mt[keep_qc])
  )

  cnt <- cnt[, keep_qc, drop = FALSE]
  md <- md[keep_qc]
  md[, `:=`(n_umi = n_umi[keep_qc], n_features = n_feat[keep_qc])]

  # Tier 1: Level-1 11-Class Broad Routing
  q_l1 <- CreateSeuratObject(counts = cnt)
  q_l1 <- NormalizeData(q_l1, verbose = FALSE)
  common_l1 <- intersect(VariableFeatures(ref_l1_obj), rownames(q_l1))
  log_msg(ds_name, "Tier-1 routing on", length(common_l1), "shared features across", ncol(q_l1), "QC cells...")
  anc_l1 <- FindTransferAnchors(
    reference = ref_l1_obj, query = q_l1, reference.reduction = "pca",
    reduction = "pcaproject", features = common_l1, dims = 1:25, k.filter = NA, verbose = FALSE
  )
  pr_l1 <- TransferData(anchorset = anc_l1, refdata = ref_l1_obj$broad_cell_type, dims = 1:25,
                        k.weight = min(50L, nrow(anc_l1@anchors)), verbose = FALSE)
  md[, `:=`(pred_level1 = pr_l1[cell_id, "predicted.id"], score_level1 = pr_l1[cell_id, "prediction.score.max"])]
  rm(q_l1, anc_l1, pr_l1); gc(verbose = FALSE)

  l1_summaries[[ds_name]] <- md[, .(
    n_cells = .N,
    n_highconf_050 = sum(score_level1 >= 0.50),
    median_score = median(score_level1)
  ), by = .(dataset, experimental_fraction, depot, condition, pred_level1)]

  # Map stromal and myeloid states within predicted lineages.
  # Keep mesothelial cells separate from Stromal/ASC.
  strom_ids <- md[pred_level1 == "Stromal/ASC" & score_level1 >= 0.50, cell_id]
  mye_ids <- md[pred_level1 == "Myeloid/DC" & score_level1 >= 0.50, cell_id]
  log_msg(ds_name, "routed high-conf Stromal/ASC =", length(strom_ids), "| Myeloid/DC =", length(mye_ids))

  res_strom <- project_level2_dual(cnt, strom_ids, "Stromal_ASC")[, target_lineage := "Stromal_ASC"]
  res_mye <- project_level2_dual(cnt, mye_ids, "Myeloid_DC")[, target_lineage := "Myeloid_DC"]
  l2_both <- rbind(res_strom, res_mye, fill = TRUE)
  md_l2 <- merge(md, l2_both, by = "cell_id", all.x = TRUE)
  l2_cell_calls[[ds_name]] <- md_l2

  # Check markers in normalized query counts.
  present_mk <- intersect(all_marker_genes, rownames(cnt))
  if (length(present_mk) > 0L) {
    logm <- cnt[present_mk, , drop = FALSE] %*% Diagonal(x = 1e4 / md_l2$n_umi)
    logm <- as(logm, "dgCMatrix")
    dimnames(logm) <- list(present_mk, md_l2$cell_id)
    logm@x <- log1p(logm@x)

    # Assign evaluation label: call060 for Level-2 core states, or high-conf Level-1 for boundary lineages
    md_l2[, eval_group := fifelse(
      !is.na(call060) & call060 != "Unassigned", call060,
      fifelse(pred_level1 == "Mesothelial" & score_level1 >= 0.50, "L1_Mesothelial",
      fifelse(pred_level1 == "Endothelial" & score_level1 >= 0.50, "L1_Endothelial",
      fifelse(pred_level1 == "Pericyte/SMC" & score_level1 >= 0.50, "L1_Pericyte_SMC",
      fifelse(pred_level1 == "Lymphoid" & score_level1 >= 0.50, "L1_Lymphoid", NA_character_))))
    )]

    valid_grps <- md_l2[!is.na(eval_group), .N, by = eval_group][N >= 10L, eval_group]
    for (eg in valid_grps) {
      c_eg <- md_l2[eval_group == eg, cell_id]
      sub_m <- logm[, c_eg, drop = FALSE]
      marker_expr_rows[[length(marker_expr_rows) + 1L]] <- data.table(
        dataset = ds_name,
        eval_group = eg,
        n_cells = length(c_eg),
        gene = present_mk,
        mean_log1p_cp10k = as.numeric(Matrix::rowMeans(sub_m)),
        pct_expr = as.numeric(Matrix::rowMeans(sub_m > 0)) * 100.0
      )
    }
    rm(logm)
  }
  rm(dat, cnt); gc(verbose = FALSE)
}

# 4. Aggregate & Statistical Tests (Dual-Ref Recall, Marker Dotplot, Paired SAT-VAT & Lean-Obese)
df_qc <- rbindlist(qc_summaries)
df_l1 <- rbindlist(l1_summaries)
df_all_cells <- rbindlist(l2_cell_calls, fill = TRUE)
df_markers <- rbindlist(marker_expr_rows)

# Summarize dual-reference recall within each lineage.
df_routed <- df_all_cells[!is.na(target_lineage)]
l2_totals <- df_routed[, .(lineage_routed_n = .N, agree_n = sum(agree, na.rm = TRUE),
                           accepted050_n = sum(call050 != "Unassigned"),
                           accepted060_n = sum(call060 != "Unassigned")),
                       by = .(dataset, target_lineage)]

l2_state_counts <- df_routed[call060 != "Unassigned", .(
  cells_call060 = .N,
  median_min_score = median(min_score, na.rm = TRUE)
), by = .(dataset, target_lineage, state_id = call060)]

l2_state_050 <- df_routed[call050 != "Unassigned", .(cells_call050 = .N),
                          by = .(dataset, target_lineage, state_id = call050)]

grid_ds_st <- CJ(dataset = names(cohorts_to_run), state_id = dict_core$state_id)
grid_ds_st <- merge(grid_ds_st, dict_core[, .(state_id, target_lineage = lineage, unified_state, display_markers)], by = "state_id")
l2_summary <- merge(grid_ds_st, l2_totals, by = c("dataset", "target_lineage"), all.x = TRUE)
l2_summary <- merge(l2_summary, l2_state_counts, by = c("dataset", "target_lineage", "state_id"), all.x = TRUE)
l2_summary <- merge(l2_summary, l2_state_050, by = c("dataset", "target_lineage", "state_id"), all.x = TRUE)
for (cc in c("lineage_routed_n", "agree_n", "accepted050_n", "accepted060_n", "cells_call060", "cells_call050")) {
  l2_summary[is.na(get(cc)), (cc) := 0L]
}
l2_summary[, `:=`(
  frac_within_lineage_060 = fifelse(lineage_routed_n > 0, cells_call060 / lineage_routed_n, 0.0),
  frac_within_accepted_060 = fifelse(accepted060_n > 0, cells_call060 / accepted060_n, 0.0),
  frac_within_lineage_050 = fifelse(lineage_routed_n > 0, cells_call050 / lineage_routed_n, 0.0)
)]
setorder(l2_summary, target_lineage, state_id, dataset)

# 4.2 Pooled Cross-Cohort Raw-UMI Marker Summary (weighted by cell count across the 4 external scRNA-seq cohorts)
df_markers_pooled <- df_markers[, .(
  total_cells = sum(n_cells),
  n_cohorts_supported = .N,
  mean_log1p_cp10k = sum(mean_log1p_cp10k * n_cells) / sum(n_cells),
  pct_expr = sum(pct_expr * n_cells) / sum(n_cells)
), by = .(eval_group, gene)]

# 4.3 Donor-Paired SAT vs VAT Test in GSE129363 (11 paired donors: Ate-04..Ate-15)
sign_flip <- function(d) {
  d <- d[abs(d) > 1e-12]
  if (!length(d)) return(1.0)
  s <- Reduce(function(x, y) c(x + y, x - y), d, init = 0)
  mean(abs(s) >= abs(sum(d)) - 1e-12)
}

g129 <- df_all_cells[dataset == "GSE129363" & grepl("^Ate-", donor_id)]
# A) Level-1 Mesothelial fraction (out of all QC cells per donor x depot)
g129_l1_donor <- g129[, .(
  total_n = .N,
  meso_frac = mean(pred_level1 %chin% c("Mesothelial", "Mesothelial/stromal")),
  stromal_n = sum(target_lineage == "Stromal_ASC", na.rm = TRUE),
  myeloid_n = sum(target_lineage == "Myeloid/DC" | target_lineage == "Myeloid_DC", na.rm = TRUE)
), by = .(donor_id, condition, depot)]

# B) Within-lineage Level-2 fractions (using call050 & call060) per donor x depot in GSE129363
g129_l2_donor <- list()
for (lin in c("Stromal_ASC", "Myeloid_DC")) {
  sub_d <- g129[target_lineage == lin]
  tot_d <- sub_d[, .(lineage_n = .N), by = .(donor_id, depot)]
  sts <- dict_core[lineage == lin, state_id]
  for (st in sts) {
    cnt_d <- sub_d[, .(
      n060 = sum(call060 == st),
      n050 = sum(call050 == st),
      n_cap = sum(state_CAP == st, na.rm = TRUE),
      n_gse = sum(state_GSE176171 == st, na.rm = TRUE)
    ), by = .(donor_id, depot)]
    m_d <- merge(tot_d, cnt_d, by = c("donor_id", "depot"), all.x = TRUE)
    m_d[, `:=`(
      lineage = lin, state_id = st,
      frac060 = n060 / lineage_n,
      frac050 = n050 / lineage_n
    )]
    g129_l2_donor[[length(g129_l2_donor) + 1L]] <- m_d
  }
}
df_g129_donor <- rbindlist(g129_l2_donor)
df_g129_donor <- merge(df_g129_donor, dict_core[, .(state_id, unified_state)], by = "state_id")

# Paired VAT - SAT tests across donors with >= 15 cells of that lineage in both depots (or >= 10 for SVF)
paired_rows <- list()
# First Mesothelial Level-1 VAT vs SAT across all 11 paired donors
p_meso <- merge(g129_l1_donor[depot == "SAT" & total_n >= 20], g129_l1_donor[depot == "VAT" & total_n >= 20],
                by = "donor_id", suffixes = c("_SAT", "_VAT"))
d_meso <- p_meso$meso_frac_VAT - p_meso$meso_frac_SAT
paired_rows[[1L]] <- data.table(
  metric_type = "Level1_all_SVF", lineage = "Mesothelial", state_id = "L1_Mesothelial",
  unified_state = "Mesothelial (Level-1)", n_pairs = nrow(p_meso),
  mean_SAT = mean(p_meso$meso_frac_SAT), mean_VAT = mean(p_meso$meso_frac_VAT),
  mean_VAT_minus_SAT = mean(d_meso), median_VAT_minus_SAT = median(d_meso),
  n_VAT_higher = sum(d_meso > 1e-12), n_SAT_higher = sum(d_meso < -1e-12),
  p_signflip = sign_flip(d_meso)
)

for (st in unique(df_g129_donor$state_id)) {
  sub_s <- df_g129_donor[state_id == st & lineage_n >= 10L]
  ps <- merge(sub_s[depot == "SAT"], sub_s[depot == "VAT"], by = c("donor_id", "lineage", "state_id", "unified_state"),
              suffixes = c("_SAT", "_VAT"))
  if (nrow(ps) >= 5L) {
    d60 <- ps$frac060_VAT - ps$frac060_SAT
    d50 <- ps$frac050_VAT - ps$frac050_SAT
    paired_rows[[length(paired_rows) + 1L]] <- data.table(
      metric_type = "Level2_call060", lineage = ps$lineage[1L], state_id = st, unified_state = ps$unified_state[1L],
      n_pairs = nrow(ps), mean_SAT = mean(ps$frac060_SAT), mean_VAT = mean(ps$frac060_VAT),
      mean_VAT_minus_SAT = mean(d60), median_VAT_minus_SAT = median(d60),
      n_VAT_higher = sum(d60 > 1e-12), n_SAT_higher = sum(d60 < -1e-12),
      p_signflip = sign_flip(d60)
    )
    paired_rows[[length(paired_rows) + 1L]] <- data.table(
      metric_type = "Level2_call050", lineage = ps$lineage[1L], state_id = st, unified_state = ps$unified_state[1L],
      n_pairs = nrow(ps), mean_SAT = mean(ps$frac050_SAT), mean_VAT = mean(ps$frac050_VAT),
      mean_VAT_minus_SAT = mean(d50), median_VAT_minus_SAT = median(d50),
      n_VAT_higher = sum(d50 > 1e-12), n_SAT_higher = sum(d50 < -1e-12),
      p_signflip = sign_flip(d50)
    )
  }
}
df_g129_paired_tests <- rbindlist(paired_rows)
df_g129_paired_tests[, FDR := p.adjust(p_signflip, "BH"), by = metric_type]

# 4.4 Sample/Donor-Level Lean vs Obese Composition in GSE155960 & GSE156110
df_lean_obese <- df_routed[dataset %chin% c("GSE155960", "GSE156110"), .(
  lineage_n = .N,
  MYE011_LAM_frac060 = mean(call060 == "MYE.011"),
  MYE011_LAM_frac050 = mean(call050 == "MYE.011"),
  MYE012_Res_frac060 = mean(call060 == "MYE.012"),
  MYE002_cDC2_frac060 = mean(call060 == "MYE.002"),
  ASC011_ECM_frac060 = mean(call060 == "ASC.011"),
  ASC011_ECM_frac050 = mean(call050 == "ASC.011"),
  ASC005_AdipoASC_frac060 = mean(call060 == "ASC.005")
), by = .(dataset, sample_id, donor_id, experimental_fraction, condition, target_lineage)]

# Save all clean summary tables
fwrite(df_qc, file.path(OUT_DIR, "scrna4_cohort_qc_summary_v1.csv"))
fwrite(df_l1, file.path(OUT_DIR, "scrna4_level1_routing_by_fraction_v1.csv"))
fwrite(l2_summary, file.path(OUT_DIR, "scrna4_stage100_level2_dualref_recall_v1.csv"))
fwrite(df_markers, file.path(OUT_DIR, "scrna4_per_cohort_marker_verification_v1.csv"))
fwrite(df_markers_pooled, file.path(OUT_DIR, "scrna4_pooled_marker_verification_v1.csv"))
fwrite(g129_l1_donor, file.path(OUT_DIR, "gse129363_donor_level1_summary_v1.csv"))
fwrite(df_g129_donor, file.path(OUT_DIR, "gse129363_donor_level2_fractions_v1.csv"))
fwrite(df_g129_paired_tests, file.path(OUT_DIR, "gse129363_paired_sat_vat_tests_v1.csv"))
fwrite(df_lean_obese, file.path(OUT_DIR, "gse155960_gse156110_lean_vs_obese_fractions_v1.csv"))
writeLines("SCRNA4_STAGE100_DONE", file.path(OUT_DIR, "SCRNA4_COMPLETE.txt"))

log_msg("=== External SVF mapping complete. ===")
print(df_qc)
cat("\n=== Level-2 Dual-Reference Summary (cells_call060 > 0) ===\n")
print(l2_summary[cells_call060 > 0, .(dataset, target_lineage, state_id, unified_state, lineage_routed_n, cells_call060, frac_within_lineage_060, median_min_score)])
cat("\n=== GSE129363 Paired SAT vs VAT Tests ===\n")
print(df_g129_paired_tests[order(metric_type, p_signflip)])
