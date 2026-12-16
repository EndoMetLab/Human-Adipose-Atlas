#!/usr/bin/env Rscript

ROOT <- Sys.getenv("SCRNA_ROOT", unset = "./work/server")
PROJECT_LIB <- file.path(ROOT, "r_libs/stage1_stage2_v1")
if (dir.exists(PROJECT_LIB)) .libPaths(c(PROJECT_LIB, .libPaths()))

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(data.table)
  library(CellChat)
  library(future)
})
future::plan("sequential")
options(future.globals.maxSize = 32 * 1024^3)

SEED <- 9101L
MIN_CELLS <- 20L
MAX_PER_DONOR_DEPOT_GROUP <- 75L
set.seed(SEED)

MANIFEST_FILE <- file.path(ROOT, "manifests/stage86_clean_all_cell_manifest_v1.csv.gz")
CAP_OBJECT <- file.path(ROOT, "objects/stage18_independent_discovery_v1/CAP_Jalkanen_2026_2725",
  "stage18_CAP_Jalkanen_2026_2725_independent_discovery_v1.seurat.rds")
GSE_MATRIX <- file.path(ROOT, "data/GSE176171/GSE176171_Hs10X.counts.mtx.gz")
GSE_FEATURES <- file.path(ROOT, "data/GSE176171/GSE176171_Hs10X.counts.features.tsv.gz")
GSE_BARCODES <- file.path(ROOT, "data/GSE176171/GSE176171_Hs10X.counts.barcodes.tsv.gz")
GSE_META <- file.path(ROOT, "results/stage21_gse176171_independent_paired_discovery_v1/inventory",
  "stage21_gse176171_human10x_curated_cell_metadata_v1.csv.gz")
OUT_DIR <- file.path(ROOT, "results/stage91_broad_cellchat_paired_cohorts_v1")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(OUT_DIR, "stage91_broad_cellchat_paired_cohorts_v1.log")
log_con <- file(LOG_FILE, open = "wt")
sink(log_con, split = TRUE)
sink(log_con, type = "message")
on.exit({ sink(type = "message"); sink(); close(log_con) }, add = TRUE)

required <- c(MANIFEST_FILE, CAP_OBJECT, GSE_MATRIX, GSE_FEATURES, GSE_BARCODES, GSE_META)
missing <- required[!file.exists(required)]
if (length(missing)) stop("Missing files: ", paste(missing, collapse = "; "))

GROUP_ORDER <- c("Adipocyte", "Stromal/ASC", "Myeloid/DC", "Endothelial",
  "Lymphatic endothelial", "Mesothelial", "Mesothelial/stromal",
  "Pericyte/SMC", "Lymphoid", "Mast", "Neural-like")

aggregate_symbols <- function(counts, symbols) {
  symbols <- trimws(as.character(symbols))
  keep <- !is.na(symbols) & nzchar(symbols)
  counts <- counts[keep, , drop = FALSE]
  symbols <- symbols[keep]
  lev <- unique(symbols)
  map <- sparseMatrix(i = match(symbols, lev), j = seq_along(symbols), x = 1,
    dims = c(length(lev), length(symbols)))
  out <- as(map %*% counts, "dgCMatrix")
  rownames(out) <- lev
  out
}

normalize_cp10k <- function(counts) {
  lib <- Matrix::colSums(counts)
  out <- counts %*% Diagonal(x = 10000 / pmax(lib, 1))
  out@x <- log1p(out@x)
  as(out, "dgCMatrix")
}

read_inputs <- function() {
  manifest <- fread(MANIFEST_FILE)[keep_for_clean_atlas == TRUE]

  cat("Reading CAP counts\n")
  cap_obj <- readRDS(CAP_OBJECT)
  cap_m <- manifest[dataset == "CAP"]
  cap_idx <- match(cap_m$cell_id, colnames(cap_obj))
  if (anyNA(cap_idx)) stop("CAP manifest mismatch")
  cap_counts <- LayerData(cap_obj[["RNA"]], layer = "counts")[, cap_idx, drop = FALSE]
  colnames(cap_counts) <- cap_m$cell_key
  cap_md <- as.data.table(cap_obj[[]], keep.rownames = "cell_id")
  cap_meta <- merge(cap_m, cap_md[, .(cell_id, donor_id = as.character(donor_id),
    tissue = as.character(tissue))], by = "cell_id", all.x = TRUE, sort = FALSE)
  cap_meta[, depot := fifelse(grepl("subcutaneous", tissue, ignore.case = TRUE), "SAT",
    fifelse(grepl("visceral", tissue, ignore.case = TRUE), "VAT", NA_character_))]
  cap_meta[, cell_key := paste0("CAP__", cell_id)]
  cap_meta <- cap_meta[match(colnames(cap_counts), cell_key)]
  rm(cap_obj, cap_md); gc(verbose = FALSE)

  cat("Reading GSE176171 counts\n")
  gse_m <- manifest[dataset == "GSE176171"]
  barcodes <- fread(cmd = paste("gzip -dc", shQuote(GSE_BARCODES)), header = FALSE)$V1
  features <- fread(cmd = paste("gzip -dc", shQuote(GSE_FEATURES)), header = FALSE,
    col.names = c("ensembl", "symbol", "feature_type"))
  gse_idx <- match(gse_m$cell_id, barcodes)
  if (anyNA(gse_idx)) stop("GSE manifest mismatch")
  gse_full <- as(readMM(gzfile(GSE_MATRIX)), "dgCMatrix")
  gse_counts <- aggregate_symbols(gse_full[, gse_idx, drop = FALSE], features$symbol)
  colnames(gse_counts) <- gse_m$cell_key
  rm(gse_full); gc(verbose = FALSE)
  gse_md <- fread(GSE_META)
  gse_meta <- merge(gse_m, gse_md[, .(cell_id, donor_id = as.character(donor_id_curated),
    depot_raw = as.character(depot))], by = "cell_id", all.x = TRUE, sort = FALSE)
  gse_meta[, depot := fifelse(depot_raw %chin% c("subcutaneous", "SAT"), "SAT",
    fifelse(depot_raw %chin% c("omental_visceral", "visceral", "VAT"), "VAT", NA_character_))]
  gse_meta[, cell_key := paste0("GSE176171__", cell_id)]
  gse_meta <- gse_meta[match(colnames(gse_counts), cell_key)]
  rm(gse_md, barcodes); gc(verbose = FALSE)

  if (anyNA(cap_meta$donor_id) || anyNA(cap_meta$depot) ||
      anyNA(gse_meta$donor_id) || anyNA(gse_meta$depot)) stop("Incomplete donor/depot metadata")
  list(CAP = list(counts = cap_counts, meta = cap_meta),
    GSE176171 = list(counts = gse_counts, meta = gse_meta))
}

make_sampling <- function(meta, cohort) {
  paired <- meta[, .(n_depots = uniqueN(depot)), by = donor_id][n_depots == 2, donor_id]
  x <- meta[donor_id %in% paired & depot %chin% c("SAT", "VAT") &
    broad_cell_type %chin% GROUP_ORDER]
  inventory <- x[, .N, by = .(donor_id, depot, broad_cell_type)]
  wide <- dcast(inventory, donor_id + broad_cell_type ~ depot, value.var = "N", fill = 0)
  wide[, supported := SAT >= MIN_CELLS & VAT >= MIN_CELLS]
  support <- wide[, .(paired_donors_supported = sum(supported)), by = broad_cell_type]
  required_donors <- ceiling(length(paired) / 2)
  groups <- support[paired_donors_supported >= required_donors, broad_cell_type]
  if (length(groups) < 3) stop(cohort, ": fewer than three supported groups")
  sample_plan <- wide[broad_cell_type %chin% groups & supported == TRUE]
  sample_plan[, n_take := pmin(SAT, VAT, MAX_PER_DONOR_DEPOT_GROUP)]
  selected <- rbindlist(lapply(seq_len(nrow(sample_plan)), function(i) {
    z <- sample_plan[i]
    rbindlist(lapply(c("SAT", "VAT"), function(dep) {
      pool <- x[donor_id == z$donor_id & depot == dep & broad_cell_type == z$broad_cell_type]
      pool[sample.int(.N, z$n_take)]
    }))
  }))
  fwrite(inventory, file.path(OUT_DIR, paste0("stage91_", cohort, "_full_inventory_v1.csv")))
  fwrite(support[, `:=`(paired_donors_total = length(paired), required_donors = required_donors,
    eligible = broad_cell_type %chin% groups)], file.path(OUT_DIR,
      paste0("stage91_", cohort, "_group_support_v1.csv")))
  fwrite(selected[, .(cell_key, cell_id, donor_id, depot, broad_cell_type)], file.path(OUT_DIR,
    paste0("stage91_", cohort, "_balanced_sampling_manifest_v1.csv.gz")), compress = "gzip")
  selected
}

matrix_long <- function(mat, value_name) {
  out <- as.data.table(as.table(mat))
  setnames(out, c("sender", "receiver", value_name))
  out
}

run_cellchat <- function(counts, selected, cohort, depot_name) {
  meta <- selected[depot == depot_name]
  idx <- match(meta$cell_key, colnames(counts))
  if (anyNA(idx)) stop(cohort, " ", depot_name, ": count matrix mismatch")
  norm <- normalize_cp10k(counts[, idx, drop = FALSE])
  colnames(norm) <- meta$cell_key
  keep_levels <- GROUP_ORDER[GROUP_ORDER %chin% unique(meta$broad_cell_type)]
  md <- data.frame(group = factor(meta$broad_cell_type, levels = keep_levels),
    donor_id = meta$donor_id, row.names = meta$cell_key)
  cat("Running ", cohort, " ", depot_name, ": ", ncol(norm), " cells, ",
    length(keep_levels), " groups\n", sep = "")
  cc <- createCellChat(norm, meta = md, group.by = "group")
  cc@DB <- CellChatDB.human
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc, do.fast = FALSE)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = "truncatedMean", trim = 0.1, raw.use = TRUE,
    population.size = FALSE, nboot = 100, seed.use = SEED)
  cc <- filterCommunication(cc, min.cells = MIN_CELLS)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  stem <- paste0("stage91_", cohort, "_", depot_name)
  lr <- as.data.table(subsetCommunication(cc))
  pw <- as.data.table(subsetCommunication(cc, slot.name = "netP"))
  fwrite(lr, file.path(OUT_DIR, paste0(stem, "_significant_lr_v1.csv.gz")), compress = "gzip")
  fwrite(pw, file.path(OUT_DIR, paste0(stem, "_significant_pathways_v1.csv.gz")), compress = "gzip")
  net <- merge(matrix_long(cc@net$count, "interaction_count"),
    matrix_long(cc@net$weight, "interaction_weight"), by = c("sender", "receiver"), all = TRUE)
  net[, `:=`(cohort = cohort, depot = depot_name)]
  fwrite(net, file.path(OUT_DIR, paste0(stem, "_network_long_v1.csv")))
  groups <- meta[, .N, by = .(donor_id, broad_cell_type)]
  fwrite(groups, file.path(OUT_DIR, paste0(stem, "_group_counts_v1.csv")))
  data.table(cohort = cohort, depot = depot_name, cells = nrow(meta),
    donors = uniqueN(meta$donor_id), groups = length(keep_levels),
    significant_lr = nrow(lr), significant_pathways = nrow(pw),
    total_count = sum(cc@net$count), total_weight = sum(cc@net$weight))
}

cat("Stage 91 paired-cohort broad CellChat\n")
cat("CellChat version: ", as.character(packageVersion("CellChat")), "\n", sep = "")
inputs <- read_inputs()
summaries <- list()
for (cohort in names(inputs)) {
  selected <- make_sampling(inputs[[cohort]]$meta, cohort)
  for (dep in c("SAT", "VAT")) {
    summaries[[paste(cohort, dep)]] <- run_cellchat(inputs[[cohort]]$counts,
      selected, cohort, dep)
    gc(verbose = FALSE)
  }
  rm(selected); gc(verbose = FALSE)
}
summary <- rbindlist(summaries)
fwrite(summary, file.path(OUT_DIR, "stage91_run_summary_v1.csv"))
fwrite(data.table(parameter = c("seed", "min_cells", "max_per_donor_depot_group",
  "support_rule", "normalization", "cellchat_db", "population_size", "nboot"),
  value = c(SEED, MIN_CELLS, MAX_PER_DONOR_DEPOT_GROUP,
    "present >=20 cells in both depots for >=half paired donors", "log1p(CP10K)",
    "CellChatDB.human full", FALSE, 100)),
  file.path(OUT_DIR, "stage91_parameter_manifest_v1.csv"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "stage91_sessionInfo_v1.txt"))
writeLines(c("Stage 91 completed", paste("Completed:", Sys.time()),
  "CAP used Stage 18 DecontX-adjusted expression; GSE176171 used deposited UMI counts; Harmony expression was not used.",
  "No large CellChat RDS objects were retained."),
  file.path(OUT_DIR, "stage91_complete_v1.txt"))
cat("Stage 91 complete\n")
