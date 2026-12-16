#!/usr/bin/env Rscript

ROOT <- Sys.getenv("SCRNA_ROOT", unset = "./work/server")
PROJECT_LIB <- file.path(ROOT, "r_libs/stage1_stage2_v1")
if (dir.exists(PROJECT_LIB)) .libPaths(c(PROJECT_LIB, .libPaths()))

suppressPackageStartupMessages({
  library(Matrix)
  library(SeuratObject)
  library(data.table)
  library(CellChat)
  library(future)
})
future::plan("sequential")
options(future.globals.maxSize = 32 * 1024^3)

SEED <- 9801L
MIN_CELLS_PER_BLOCK <- 10L
MIN_PAIRED_DONORS <- 2L
MAX_PER_DONOR_DEPOT_STATE <- 40L
MIN_CELLS_CELLCHAT <- 10L
set.seed(SEED)

LINEAGES <- c("Adipocyte", "Stromal_ASC", "Myeloid_DC")
MANIFEST_FILES <- setNames(file.path(ROOT, "manifests",
  paste0("stage88_", LINEAGES, "_final_integration_manifest_v1.csv.gz")), LINEAGES)
MAPPING_FILE <- file.path(ROOT,
  "results/stage89_final_lineage_harmony_integration_v1/stage90_unified_state_mapping_v1.csv")
FINAL_DECISION_FILE <- file.path(ROOT, "scripts",
  "stage97_1_final_annotation_decision_table_v1.csv")
CAP_OBJECT <- file.path(ROOT,
  "objects/stage18_independent_discovery_v1/CAP_Jalkanen_2026_2725",
  "stage18_CAP_Jalkanen_2026_2725_independent_discovery_v1.seurat.rds")
GSE_MATRIX <- file.path(ROOT, "data/GSE176171/GSE176171_Hs10X.counts.mtx.gz")
GSE_FEATURES <- file.path(ROOT, "data/GSE176171/GSE176171_Hs10X.counts.features.tsv.gz")
GSE_BARCODES <- file.path(ROOT, "data/GSE176171/GSE176171_Hs10X.counts.barcodes.tsv.gz")
OUT_DIR <- file.path(ROOT, "results/stage98_subtype_cellchat_paired_cohorts_v1")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

log_con <- file(file.path(OUT_DIR, "stage98_subtype_cellchat_paired_cohorts_v1.log"), "wt")
sink(log_con, split = TRUE)
sink(log_con, type = "message")
on.exit({sink(type = "message"); sink(); close(log_con)}, add = TRUE)

required <- c(MANIFEST_FILES, MAPPING_FILE, FINAL_DECISION_FILE, CAP_OBJECT,
  GSE_MATRIX, GSE_FEATURES, GSE_BARCODES)
if (any(!file.exists(required))) stop("Missing inputs: ",
  paste(required[!file.exists(required)], collapse = "; "))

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
  lib <- colSums(counts)
  out <- counts %*% Diagonal(x = 10000 / pmax(lib, 1))
  out@x <- log1p(out@x)
  as(out, "dgCMatrix")
}

matrix_long <- function(mat, value_name) {
  out <- as.data.table(as.table(mat))
  setnames(out, c("sender", "receiver", value_name))
  out
}

lineage_prefix <- c(
  Adipocyte = "Adipo",
  Stromal_ASC = "ASC",
  Myeloid_DC = "Myeloid"
)

cat("Reading Stage 88 manifests and Stage 90 unified labels\n")
mapping <- fread(MAPPING_FILE)
decisions <- fread(FINAL_DECISION_FILE)
meta <- rbindlist(lapply(LINEAGES, function(lin) {
  x <- fread(MANIFEST_FILES[[lin]])
  x[, lineage := lin]
  x
}), use.names = TRUE, fill = TRUE)
meta <- merge(meta, mapping[, .(lineage, dataset, independent_state, unified_state)],
  by = c("lineage", "dataset", "independent_state"), all.x = TRUE, sort = FALSE)
if (anyNA(meta$unified_state)) stop("Missing Stage 90 unified labels")
meta <- merge(meta, decisions[, .(lineage, unified_state,
    final_annotation_tier, communication_eligibility)],
  by = c("lineage", "unified_state"), all.x = TRUE, sort = FALSE)
if (anyNA(meta$communication_eligibility)) stop("Missing final annotation decisions")
meta <- meta[communication_eligibility == TRUE]
meta[, subtype := paste0(lineage_prefix[lineage], ": ", unified_state)]
meta[, depot := fifelse(grepl("visceral|vat|omental|oat", depot, ignore.case = TRUE),
  "VAT", "SAT")]
if (anyNA(meta$donor_id) || anyNA(meta$library_id) || anyNA(meta$depot)) {
  stop("Incomplete donor/library/depot metadata")
}

make_sampling <- function(x, cohort) {
  paired <- x[, .(n_depots = uniqueN(depot)), by = donor_id][n_depots == 2, donor_id]
  z <- x[donor_id %chin% paired & depot %chin% c("SAT", "VAT")]
  inventory <- z[, .N, by = .(donor_id, depot, lineage, subtype)]
  inventory[, supported_block := N >= MIN_CELLS_PER_BLOCK]
  support <- inventory[supported_block == TRUE, .(
    SAT_donors_supported = uniqueN(donor_id[depot == "SAT"]),
    VAT_donors_supported = uniqueN(donor_id[depot == "VAT"]),
    paired_donors_supported = uniqueN(intersect(
      donor_id[depot == "SAT"], donor_id[depot == "VAT"]
    )),
    paired_donors_total = length(paired)
  ), by = .(lineage, subtype)]
  support[, eligible := SAT_donors_supported >= MIN_PAIRED_DONORS |
    VAT_donors_supported >= MIN_PAIRED_DONORS]
  eligible_states <- support[eligible == TRUE, subtype]
  plan <- inventory[subtype %chin% eligible_states & supported_block == TRUE]
  plan[, n_take := pmin(N, MAX_PER_DONOR_DEPOT_STATE)]
  selected <- rbindlist(lapply(seq_len(nrow(plan)), function(i) {
    q <- plan[i]
    pool <- z[donor_id == q$donor_id & depot == q$depot & subtype == q$subtype]
    pool[sample.int(.N, q$n_take)]
  }))
  fwrite(inventory, file.path(OUT_DIR,
    paste0("stage98_", cohort, "_full_subtype_inventory_v1.csv")))
  fwrite(support, file.path(OUT_DIR,
    paste0("stage98_", cohort, "_subtype_support_v1.csv")))
  fwrite(selected[, .(cell_key, cell_id, donor_id, library_id, depot,
      lineage, independent_state, unified_state, subtype)],
    file.path(OUT_DIR, paste0("stage98_", cohort,
      "_balanced_subtype_sampling_manifest_v1.csv.gz")), compress = "gzip")
  selected
}

selected_by_cohort <- lapply(c("CAP", "GSE176171"), function(ds) {
  make_sampling(meta[dataset == ds], ds)
})
names(selected_by_cohort) <- c("CAP", "GSE176171")

cat("Reading only balanced CAP cells from DecontX-adjusted Stage 18 counts\n")
cap_obj <- readRDS(CAP_OBJECT)
cap_sel <- selected_by_cohort$CAP
cap_idx <- match(cap_sel$cell_id, colnames(cap_obj))
if (anyNA(cap_idx)) stop("CAP selected cells missing from Stage 18 object")
cap_counts <- LayerData(cap_obj[["RNA"]], layer = "counts")[, cap_idx, drop = FALSE]
colnames(cap_counts) <- cap_sel$cell_key
rm(cap_obj)
gc(verbose = FALSE)

cat("Reading only balanced GSE176171 cells from deposited UMI matrix\n")
gse_sel <- selected_by_cohort$GSE176171
barcodes <- fread(cmd = paste("gzip -dc", shQuote(GSE_BARCODES)),
  header = FALSE)$V1
features <- fread(cmd = paste("gzip -dc", shQuote(GSE_FEATURES)), header = FALSE,
  col.names = c("ensembl", "symbol", "feature_type"))
gse_idx <- match(gse_sel$cell_id, barcodes)
if (anyNA(gse_idx)) stop("GSE selected cells missing from deposited matrix")
gse_full <- as(readMM(gzfile(GSE_MATRIX)), "dgCMatrix")
gse_counts <- aggregate_symbols(gse_full[, gse_idx, drop = FALSE], features$symbol)
colnames(gse_counts) <- gse_sel$cell_key
rm(gse_full, barcodes)
gc(verbose = FALSE)

run_cellchat <- function(counts, selected, cohort, depot_name) {
  md <- selected[depot == depot_name]
  idx <- match(md$cell_key, colnames(counts))
  if (anyNA(idx)) stop(cohort, " ", depot_name, ": matrix mismatch")
  norm <- normalize_cp10k(counts[, idx, drop = FALSE])
  colnames(norm) <- md$cell_key
  state_order <- unique(md[order(lineage, subtype), subtype])
  cell_md <- data.frame(
    group = factor(md$subtype, levels = state_order),
    donor_id = md$donor_id,
    lineage = md$lineage,
    row.names = md$cell_key
  )
  cat("Running ", cohort, " ", depot_name, ": ", ncol(norm), " cells; ",
    length(state_order), " subtypes\n", sep = "")
  cc <- createCellChat(norm, meta = cell_md, group.by = "group")
  cc@DB <- CellChatDB.human
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc, do.fast = FALSE)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = "truncatedMean", trim = 0.1,
    raw.use = TRUE, population.size = FALSE, nboot = 100, seed.use = SEED)
  cc <- filterCommunication(cc, min.cells = MIN_CELLS_CELLCHAT)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  stem <- paste0("stage98_", cohort, "_", depot_name)
  lr <- as.data.table(subsetCommunication(cc))
  pw <- as.data.table(subsetCommunication(cc, slot.name = "netP"))
  fwrite(lr, file.path(OUT_DIR, paste0(stem, "_significant_lr_v1.csv.gz")),
    compress = "gzip")
  fwrite(pw, file.path(OUT_DIR, paste0(stem, "_significant_pathways_v1.csv.gz")),
    compress = "gzip")
  net <- merge(matrix_long(cc@net$count, "interaction_count"),
    matrix_long(cc@net$weight, "interaction_weight"),
    by = c("sender", "receiver"), all = TRUE)
  net[, `:=`(cohort = cohort, depot = depot_name)]
  fwrite(net, file.path(OUT_DIR, paste0(stem, "_network_long_v1.csv")))
  data.table(
    cohort = cohort, depot = depot_name, cells = nrow(md),
    donors = uniqueN(md$donor_id), subtypes = length(state_order),
    significant_lr = nrow(lr), significant_pathways = nrow(pw),
    total_count = sum(cc@net$count), total_weight = sum(cc@net$weight)
  )
}

summaries <- list()
for (dep in c("SAT", "VAT")) {
  summaries[[paste("CAP", dep)]] <- run_cellchat(cap_counts, cap_sel, "CAP", dep)
  gc(verbose = FALSE)
}
rm(cap_counts)
gc(verbose = FALSE)
for (dep in c("SAT", "VAT")) {
  summaries[[paste("GSE176171", dep)]] <- run_cellchat(
    gse_counts, gse_sel, "GSE176171", dep)
  gc(verbose = FALSE)
}
rm(gse_counts)
gc(verbose = FALSE)

fwrite(rbindlist(summaries), file.path(OUT_DIR, "stage98_run_summary_v1.csv"))
fwrite(data.table(
  parameter = c("seed", "min_cells_per_donor_depot_state", "min_paired_donors",
    "max_per_donor_depot_state", "cellchat_min_cells", "normalization",
    "CAP_expression_layer", "GSE176171_expression_layer", "population_size", "nboot"),
  value = c(SEED, MIN_CELLS_PER_BLOCK, MIN_PAIRED_DONORS,
    MAX_PER_DONOR_DEPOT_STATE, MIN_CELLS_CELLCHAT, "log1p(CP10K)",
    "Stage 18 DecontX-adjusted counts", "deposited integer UMI counts", FALSE, 100)
), file.path(OUT_DIR, "stage98_parameter_manifest_v1.csv"))
writeLines(c(
  "# Stage 98 subtype-level paired-cohort CellChat", "",
  "- Stage 90 unified post-integration subtype labels define sender and receiver groups.",
  "- Stage 97.1 sensitivity-only and lineage-ambiguous states are excluded before communication analysis.",
  "- CAP and GSE176171 are analyzed separately; SAT and VAT are analyzed separately within each cohort.",
  "- Sampling is capped within donor, depot and subtype; a state enters a depot-specific network when supported by at least two donors in that depot. Direct SAT-VAT contrasts are restricted downstream to states present on both sides. No Harmony expression is used.",
  "- CAP uses DecontX-adjusted expression to mitigate ambient RNA; GSE176171 uses deposited UMI counts.",
  "- Aggregate CellChat probabilities are descriptive. Cross-cohort and donor-level validation is performed downstream.",
  "- No large CellChat RDS object is retained."
), file.path(OUT_DIR, "stage98_methods_and_reproducibility_record_v1.md"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "stage98_sessionInfo_v1.txt"))
writeLines(c("Stage 98 completed", paste("Completed:", Sys.time())),
  file.path(OUT_DIR, "stage98_complete_v1.txt"))
cat("Stage 98 complete\n")
