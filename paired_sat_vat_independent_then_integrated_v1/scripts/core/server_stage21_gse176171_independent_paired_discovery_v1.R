ROOT <- Sys.getenv("SCRNA_ROOT", unset = "./work/server")
PROJECT_LIB <- file.path(ROOT, "r_libs/stage1_stage2_v1")
if (dir.exists(PROJECT_LIB)) .libPaths(c(PROJECT_LIB, .libPaths()))

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(data.table)
  library(ggplot2)
  library(edgeR)
})
if (requireNamespace("future", quietly = TRUE)) future::plan("sequential")
options(future.globals.maxSize = 200 * 1024^3)

LINEAGE <- Sys.getenv("LINEAGE", unset = "Adipocyte")
VALID_LINEAGES <- c("Adipocyte", "Stromal_ASC", "Myeloid_DC")
if (!LINEAGE %chin% VALID_LINEAGES) {
  stop("LINEAGE must be one of: ", paste(VALID_LINEAGES, collapse = ", "))
}

SEED <- 2121L
set.seed(SEED)
NFEATURES <- 3000L
N_PCS <- 50L
DIMS_USE <- 1:30
GRAPH_K <- 50L
UMAP_K <- 150L
UMAP_MIN_DIST <- 0.1
RESOLUTIONS <- c(0.2, 0.4, 0.6, 0.8)
MAIN_RES <- c(Adipocyte = 0.4, Stromal_ASC = 0.6, Myeloid_DC = 0.6)[[LINEAGE]]
SKIP_MARKERS <- tolower(Sys.getenv("SKIP_MARKERS", unset = "false")) %chin%
  c("true", "1", "yes")
USE_HARMONY <- tolower(Sys.getenv("USE_HARMONY", unset = "false")) %chin%
  c("true", "1", "yes")
if (USE_HARMONY) {
  suppressPackageStartupMessages(library(harmony))
}

DATA_DIR <- file.path(ROOT, "data/GSE176171")
INVENTORY_DIR <- file.path(
  ROOT, "results/stage21_gse176171_independent_paired_discovery_v1/inventory"
)
RESULT_ROOT_NAME <- if (USE_HARMONY) {
  "stage21_gse176171_independent_paired_discovery_harmony_v2"
} else {
  "stage21_gse176171_independent_paired_discovery_v1"
}
OUT_DIR <- file.path(
  ROOT, "results", RESULT_ROOT_NAME, LINEAGE
)
FIG_DIR <- file.path(OUT_DIR, "figures")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(
  OUT_DIR, paste0("stage21_", LINEAGE, "_independent_paired_discovery_v1.log")
)
sink(LOG_FILE, split = TRUE)
on.exit(sink(), add = TRUE)

MATRIX_FILE <- file.path(DATA_DIR, "GSE176171_Hs10X.counts.mtx.gz")
FEATURE_FILE <- file.path(DATA_DIR, "GSE176171_Hs10X.counts.features.tsv.gz")
BARCODE_FILE <- file.path(DATA_DIR, "GSE176171_Hs10X.counts.barcodes.tsv.gz")
META_FILE <- file.path(
  INVENTORY_DIR, "stage21_gse176171_human10x_curated_cell_metadata_v1.csv.gz"
)

lineage_types <- list(
  Adipocyte = "adipocyte",
  Stromal_ASC = "ASPC",
  Myeloid_DC = c("macrophage", "monocyte", "dendritic_cell", "neutrophil")
)

modules <- list(
  Adipocyte = list(
    thermogenic_canonical = c(
      "UCP1", "DIO2", "CIDEA", "COX7A1", "CKMT2", "ELOVL3"
    ),
    thermogenic_competence = c(
      "PPARGC1A", "PRDM16", "EBF2", "ESRRG", "PPARA", "PLIN5"
    ),
    mitochondrial_oxidation = c(
      "CPT1B", "ACADM", "ACADVL", "HADHA", "HADHB", "NDUFA4",
      "COX6A1", "ATP5F1A"
    ),
    white_lipid_storage = c(
      "LEP", "PLIN1", "PLIN4", "ADIPOQ", "SCD", "GPAM", "DGAT2"
    ),
    stress_fibrosis = c(
      "NOX4", "LOX", "COL1A1", "COL3A1", "THBS1", "TGFB1", "SPP1"
    ),
    neural_adhesion = c(
      "GRIA4", "NRCAM", "ABLIM3", "PHACTR3", "C14orf39"
    ),
    metabolic_PCK1_MOGAT1 = c(
      "PCK1", "MOGAT1", "PDE3B", "GPAM", "DGAT2"
    )
  ),
  Stromal_ASC = list(
    adipogenic_progenitor = c(
      "PDGFRA", "CD34", "DPP4", "PI16", "APOD", "COL15A1"
    ),
    EBF2_FGF10 = c(
      "EBF2", "FGF10", "SFRP2", "COL15A1", "BMPER", "PTGDS"
    ),
    inflammatory_ASC = c(
      "IL6", "CXCL2", "CXCL3", "CCL2", "NFKBIA", "PTGS2"
    ),
    ECM_fibrosis = c(
      "COL1A1", "COL1A2", "COL3A1", "COL6A1", "FN1", "THBS1"
    ),
    IGFBP2_WNT4 = c(
      "IGFBP2", "WNT4", "CLDN1", "C7", "COL14A1", "PDGFRA"
    )
  ),
  Myeloid_DC = list(
    resident_macrophage = c(
      "TIMD4", "MARCO", "VSIG4", "MRC1", "F13A1", "CD163"
    ),
    inflammatory_monocyte = c(
      "S100A8", "S100A9", "FCN1", "IL1B", "NAMPT", "NR4A1"
    ),
    lipid_associated_macrophage = c(
      "TREM2", "LPL", "GPNMB", "CTSD", "LGALS3", "APOE"
    ),
    dendritic = c(
      "FCER1A", "CD1C", "CLEC10A", "LAMP3", "ITGAX"
    ),
    inflammasome = c(
      "NLRP3", "C5AR1", "PLAUR", "IL1B", "TNF"
    )
  )
)

marker_panels <- list(
  Adipocyte = c(
    "ADIPOQ", "PLIN1", "FABP4", "LEP", "PLIN4", "PCK1", "MOGAT1",
    "UCP1", "DIO2", "CIDEA", "PPARGC1A", "RORB", "GRIA4", "NRCAM",
    "ABLIM3", "NOX4", "ALDH1A1"
  ),
  Stromal_ASC = c(
    "PDGFRA", "CD34", "DPP4", "PI16", "COL15A1", "EBF2", "FGF10",
    "SFRP2", "IGFBP2", "WNT4", "CLDN1", "COL1A1", "COL3A1", "IL6",
    "CXCL2"
  ),
  Myeloid_DC = c(
    "LST1", "TYROBP", "CD68", "F13A1", "CD163", "TIMD4", "MARCO",
    "S100A8", "S100A9", "FCN1", "NAMPT", "NR4A1", "TREM2", "GPNMB",
    "FCER1A", "CD1C", "LAMP3"
  )
)

safe_z <- function(x) {
  s <- sd(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) return(rep(0, length(x)))
  as.numeric((x - mean(x, na.rm = TRUE)) / s)
}

save_plot <- function(p, stem, width, height) {
  ggsave(
    file.path(FIG_DIR, paste0(stem, ".svg")), p,
    width = width, height = height, bg = "white"
  )
  ggsave(
    file.path(FIG_DIR, paste0(stem, ".png")), p,
    width = width, height = height, dpi = 400, bg = "white"
  )
}

paired_wilcox <- function(dt, value_col, group_cols) {
  x <- copy(dt)
  setnames(x, value_col, "value")
  wide <- dcast(
    x, as.formula(paste(paste(group_cols, collapse = " + "), "~ depot")),
    value.var = "value", fun.aggregate = mean
  )
  if (!all(c("subcutaneous", "omental_visceral") %chin% names(wide))) {
    return(data.table())
  }
  wide <- wide[
    is.finite(subcutaneous) & is.finite(omental_visceral)
  ]
  if (!nrow(wide)) return(data.table())
  p <- if (nrow(wide) >= 3) {
    suppressWarnings(wilcox.test(
      wide$omental_visceral, wide$subcutaneous,
      paired = TRUE, exact = FALSE
    )$p.value)
  } else {
    NA_real_
  }
  data.table(
    n_pairs = nrow(wide),
    mean_subcutaneous = mean(wide$subcutaneous),
    mean_omental_visceral = mean(wide$omental_visceral),
    median_paired_delta_vat_minus_sat = median(
      wide$omental_visceral - wide$subcutaneous
    ),
    wilcox_p = p
  )
}

aggregate_sparse_counts <- function(counts, groups) {
  groups <- factor(groups, levels = unique(groups))
  design <- sparseMatrix(
    i = seq_along(groups),
    j = as.integer(groups),
    x = 1,
    dims = c(length(groups), nlevels(groups)),
    dimnames = list(NULL, levels(groups))
  )
  as(counts %*% design, "dgCMatrix")
}

cat("Stage 21 GSE176171 independent paired discovery\n")
cat("Lineage:", LINEAGE, "\n")
cat("Within-dataset Harmony by donor:", USE_HARMONY, "\n")
cat("Reading curated metadata and matrix indices...\n")
meta <- fread(META_FILE)
barcodes <- fread(
  cmd = paste("gzip -dc", shQuote(BARCODE_FILE)),
  header = FALSE, col.names = "cell_id"
)$cell_id
features <- fread(
  cmd = paste("gzip -dc", shQuote(FEATURE_FILE)),
  header = FALSE,
  col.names = c("ensembl_id", "gene_symbol", "feature_type")
)
if (length(barcodes) != nrow(meta)) stop("Barcode/metadata row count mismatch")
if (!setequal(barcodes, meta$cell_id)) stop("Barcode/metadata sets differ")
setkey(meta, cell_id)
meta <- meta[barcodes]
if (!identical(meta$cell_id, barcodes)) stop("Metadata reordering failed")

cat("Reading full sparse matrix...\n")
counts_all <- as(readMM(gzfile(MATRIX_FILE)), "dgCMatrix")
if (nrow(counts_all) != nrow(features) || ncol(counts_all) != length(barcodes)) {
  stop("Matrix dimensions do not match feature/barcode files")
}
rownames(counts_all) <- features$ensembl_id
colnames(counts_all) <- barcodes
integer_ok <- all(
  is.finite(counts_all@x) & counts_all@x >= 0 & counts_all@x == floor(counts_all@x)
)
if (!integer_ok) stop("Count matrix is not non-negative integer UMI data")

keep_types <- lineage_types[[LINEAGE]]
keep_idx <- which(meta$cell_type__custom %chin% keep_types)
if (length(keep_idx) < 500) stop("Too few cells for ", LINEAGE)
counts <- counts_all[, keep_idx, drop = FALSE]
lineage_meta <- copy(meta[keep_idx])
rm(counts_all)
gc(verbose = FALSE)

cat("Applying conservative per-library QC sensitivity filter...\n")
lineage_meta[, `:=`(
  qc_n_genes_lower = max(
    100, median(n_genes, na.rm = TRUE) -
      5 * mad(n_genes, constant = 1.4826, na.rm = TRUE)
  ),
  qc_n_umis_lower = max(
    200, median(n_umis, na.rm = TRUE) -
      5 * mad(n_umis, constant = 1.4826, na.rm = TRUE)
  ),
  qc_mito_upper = min(
    20, median(mitochondrial_percent, na.rm = TRUE) +
      5 * mad(mitochondrial_percent, constant = 1.4826, na.rm = TRUE)
  )
), by = library_id]
lineage_meta[, stage21_qc_pass :=
  is.finite(n_genes) & is.finite(n_umis) & is.finite(mitochondrial_percent) &
  n_genes >= qc_n_genes_lower &
  n_umis >= qc_n_umis_lower &
  mitochondrial_percent <= qc_mito_upper
]
qc_summary <- lineage_meta[, .(
  author_final_nuclei = .N,
  retained_nuclei = sum(stage21_qc_pass),
  retained_fraction = mean(stage21_qc_pass),
  median_n_genes = median(n_genes),
  median_n_umis = median(n_umis),
  median_mito_percent = median(mitochondrial_percent),
  n_genes_lower = first(qc_n_genes_lower),
  n_umis_lower = first(qc_n_umis_lower),
  mito_upper = first(qc_mito_upper)
), by = .(library_id, donor_id_curated, pair_id, depot)]
fwrite(qc_summary, file.path(OUT_DIR, "stage21_qc_summary_by_library_v1.csv"))

keep_qc <- which(lineage_meta$stage21_qc_pass)
counts <- counts[, keep_qc, drop = FALSE]
lineage_meta <- lineage_meta[keep_qc]

cat("Aggregating duplicated gene symbols...\n")
symbols <- trimws(features$gene_symbol)
valid_symbol <- !is.na(symbols) & nzchar(symbols)
symbol_factor <- factor(symbols[valid_symbol], levels = unique(symbols[valid_symbol]))
mapper <- sparseMatrix(
  i = as.integer(symbol_factor),
  j = which(valid_symbol),
  x = 1,
  dims = c(nlevels(symbol_factor), nrow(features)),
  dimnames = list(levels(symbol_factor), features$ensembl_id)
)
counts <- as(mapper %*% counts, "dgCMatrix")
counts <- counts[Matrix::rowSums(counts) > 0, , drop = FALSE]
colnames(counts) <- lineage_meta$cell_id
rm(mapper, symbol_factor)
gc(verbose = FALSE)

meta_df <- as.data.frame(lineage_meta)
rownames(meta_df) <- meta_df$cell_id
obj <- CreateSeuratObject(
  counts = counts, meta.data = meta_df, min.cells = 0, min.features = 0,
  project = paste0("GSE176171_", LINEAGE)
)
rm(meta_df)
DefaultAssay(obj) <- "RNA"

cat("Independent normalization, PCA, graph and clustering...\n")
obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(
  obj, selection.method = "vst",
  nfeatures = min(NFEATURES, nrow(obj)), verbose = FALSE
)
obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
obj <- RunPCA(
  obj, features = VariableFeatures(obj), npcs = N_PCS,
  seed.use = SEED, verbose = FALSE
)
dims_use <- DIMS_USE[DIMS_USE <= ncol(Embeddings(obj, "pca"))]
reduction_use <- "pca"
if (USE_HARMONY) {
  cat("Running within-dataset Harmony on curated donor ID...\n")
  obj <- RunHarmony(
    obj,
    group.by.vars = "donor_id_curated",
    reduction.use = "pca",
    dims.use = dims_use,
    reduction.save = "harmony",
    project.dim = FALSE,
    plot_convergence = FALSE,
    verbose = TRUE
  )
  reduction_use <- "harmony"
  dims_use <- DIMS_USE[DIMS_USE <= ncol(Embeddings(obj, reduction_use))]
}
obj <- FindNeighbors(
  obj, reduction = reduction_use, dims = dims_use,
  k.param = min(GRAPH_K, ncol(obj) - 1L), verbose = FALSE
)
cluster_columns <- character()
for (res in RESOLUTIONS) {
  nm <- paste0("stage21_clusters_res", gsub("\\.", "p", res))
  obj <- FindClusters(
    obj, resolution = res, cluster.name = nm,
    random.seed = SEED, verbose = FALSE
  )
  cluster_columns <- c(cluster_columns, nm)
}
main_col <- paste0("stage21_clusters_res", gsub("\\.", "p", MAIN_RES))
obj$stage21_cluster <- as.character(obj[[main_col]][, 1])
Idents(obj) <- obj$stage21_cluster
obj <- RunUMAP(
  obj, reduction = reduction_use, dims = dims_use,
  n.neighbors = min(UMAP_K, ncol(obj) - 1L),
  min.dist = UMAP_MIN_DIST, seed.use = SEED,
  reduction.name = "umap", verbose = FALSE
)

cat("Writing coordinates, cluster support and author-label cross-checks...\n")
emb <- as.data.table(Embeddings(obj, "umap"), keep.rownames = "cell_id")
setnames(emb, names(emb)[2:3], c("UMAP_1", "UMAP_2"))
meta_out <- as.data.table(obj[[]], keep.rownames = "cell_id_from_object")
meta_out[, cell_id_from_object := NULL]
coord <- merge(emb, meta_out, by = "cell_id", all.x = TRUE, sort = FALSE)
fwrite(
  coord[, .(
    cell_id, UMAP_1, UMAP_2, stage21_cluster,
    library_id, pair_id, donor_id_curated, depot,
    nCount_RNA, nFeature_RNA, mitochondrial_percent,
    cell_type__custom, cell_subtype__custom
  )],
  file.path(OUT_DIR, "stage21_umap_coordinates_and_metadata_v1.csv.gz"),
  compress = "gzip"
)

resolution_table <- rbindlist(lapply(cluster_columns, function(nm) {
  data.table(
    resolution = nm,
    clusters = uniqueN(obj[[nm]][, 1]),
    smallest_cluster = min(table(obj[[nm]][, 1])),
    largest_cluster = max(table(obj[[nm]][, 1]))
  )
}))
fwrite(
  resolution_table,
  file.path(OUT_DIR, "stage21_resolution_sensitivity_v1.csv")
)

sample_cluster <- as.data.table(table(
  library_id = obj$library_id,
  cluster = obj$stage21_cluster
))
setnames(sample_cluster, "N", "nuclei")
sample_cluster[, sample_total := sum(nuclei), by = library_id]
sample_cluster[, cluster_total := sum(nuclei), by = cluster]
sample_cluster[, `:=`(
  fraction_within_sample = nuclei / sample_total,
  fraction_of_cluster = nuclei / cluster_total
)]
cluster_support <- sample_cluster[, .(
  libraries_with_cells = sum(nuclei > 0),
  libraries_ge_1pct_cluster = sum(fraction_of_cluster >= 0.01),
  dominant_library_fraction = max(fraction_of_cluster)
), by = cluster]
donor_cluster <- as.data.table(table(
  donor_id_curated = obj$donor_id_curated,
  cluster = obj$stage21_cluster
))
setnames(donor_cluster, "N", "nuclei")
donor_cluster[, cluster_total := sum(nuclei), by = cluster]
donor_cluster[, fraction_of_cluster := nuclei / cluster_total]
donor_support <- donor_cluster[, .(
  donors_with_cells = sum(nuclei > 0),
  donors_ge_1pct_cluster = sum(fraction_of_cluster >= 0.01),
  dominant_donor_fraction = max(fraction_of_cluster)
), by = cluster]
cluster_support <- merge(
  cluster_support, donor_support, by = "cluster", all = TRUE
)
cluster_support[, interpretation_support_pass :=
  donors_with_cells >= 5 & dominant_donor_fraction < 0.50
]
fwrite(
  sample_cluster,
  file.path(OUT_DIR, "stage21_cluster_library_composition_v1.csv")
)
fwrite(
  donor_cluster,
  file.path(OUT_DIR, "stage21_cluster_donor_composition_v1.csv")
)
fwrite(
  cluster_support,
  file.path(OUT_DIR, "stage21_cluster_library_support_v1.csv")
)

author_cross <- as.data.table(table(
  cluster = obj$stage21_cluster,
  author_subtype = obj$cell_subtype__custom,
  useNA = "ifany"
))
setnames(author_cross, "N", "nuclei")
fwrite(
  author_cross,
  file.path(OUT_DIR, "stage21_cluster_by_author_subtype_crosscheck_v1.csv")
)

marker_file <- file.path(OUT_DIR, "stage21_cluster_markers_all_v1.csv.gz")
if (SKIP_MARKERS && file.exists(marker_file)) {
  cat("Reusing completed marker table:", marker_file, "\n")
  markers <- fread(marker_file)
} else {
  cat("Discovering markers...\n")
  markers <- FindAllMarkers(
    obj, assay = "RNA", slot = "data", only.pos = TRUE,
    test.use = "wilcox", min.pct = 0.10, logfc.threshold = 0.25,
    max.cells.per.ident = 5000, random.seed = SEED, verbose = TRUE
  )
  markers <- as.data.table(markers)
  gene_col <- intersect(c("gene", "features"), names(markers))[1]
  if (is.na(gene_col)) stop("Marker table has no gene column")
  if (gene_col != "gene") setnames(markers, gene_col, "gene")
  fwrite(markers, marker_file, compress = "gzip")
  top_markers <- markers[
    order(cluster, p_val_adj, -avg_log2FC),
    head(.SD, 50), by = cluster
  ]
  fwrite(
    top_markers,
    file.path(OUT_DIR, "stage21_cluster_markers_top50_v1.csv")
  )
}

cat("Computing predefined biological modules...\n")
data_mat <- LayerData(obj[["RNA"]], layer = "data")
count_mat <- LayerData(obj[["RNA"]], layer = "counts")
module_cell <- data.table(
  cell_id = colnames(obj),
  cluster = obj$stage21_cluster,
  library_id = obj$library_id,
  pair_id = obj$pair_id,
  donor_id_curated = obj$donor_id_curated,
  depot = obj$depot,
  primary_paired_analysis = obj$primary_paired_analysis
)
module_gene_audit <- list()
for (module_name in names(modules[[LINEAGE]])) {
  requested <- modules[[LINEAGE]][[module_name]]
  present <- requested[requested %chin% rownames(obj)]
  module_gene_audit[[module_name]] <- data.table(
    module = module_name,
    requested_gene = requested,
    present = requested %chin% present
  )
  if (!length(present)) next
  module_cell[[module_name]] <- as.numeric(
    Matrix::colMeans(data_mat[present, , drop = FALSE])
  )
  module_cell[[paste0(module_name, "_detected_fraction")]] <- as.numeric(
    Matrix::colMeans(count_mat[present, , drop = FALSE] > 0)
  )
}
fwrite(
  rbindlist(module_gene_audit),
  file.path(OUT_DIR, "stage21_module_gene_audit_v1.csv")
)
module_cols <- intersect(names(modules[[LINEAGE]]), names(module_cell))
module_sample <- module_cell[, lapply(.SD, mean), by = .(
  cluster, pair_id, donor_id_curated, depot, primary_paired_analysis
), .SDcols = module_cols]
fwrite(
  module_sample,
  file.path(OUT_DIR, "stage21_module_scores_by_cluster_donor_depot_v1.csv")
)
module_cluster <- module_cell[, lapply(.SD, mean), by = cluster, .SDcols = module_cols]
fwrite(
  module_cluster,
  file.path(OUT_DIR, "stage21_module_scores_by_cluster_v1.csv")
)

module_stats <- rbindlist(lapply(module_cols, function(module_name) {
  rbindlist(lapply(sort(unique(module_sample$cluster)), function(cl) {
    d <- module_sample[
      cluster == cl & primary_paired_analysis == TRUE
    ]
    s <- paired_wilcox(d, module_name, c("pair_id"))
    if (!nrow(s)) return(NULL)
    s[, `:=`(cluster = cl, module = module_name)]
    s
  }), fill = TRUE)
}), fill = TRUE)
if (nrow(module_stats)) {
  module_stats[, FDR := p.adjust(wilcox_p, "BH"), by = module]
  setcolorder(module_stats, c("cluster", "module"))
}
fwrite(
  module_stats,
  file.path(OUT_DIR, "stage21_paired_module_tests_v1.csv")
)

cat("Running donor-paired edgeR composition model...\n")
paired_meta <- module_cell[primary_paired_analysis == TRUE]
paired_meta[, donor_depot_id := paste(donor_id_curated, depot, sep = "__")]
sample_info <- unique(paired_meta[, .(
  donor_depot_id, pair_id, donor_id_curated, depot
)])
complete_pair_ids <- sample_info[
  , .(n_depots = uniqueN(depot)), by = pair_id
][n_depots == 2, pair_id]
sample_info <- sample_info[pair_id %in% complete_pair_ids]
paired_meta <- paired_meta[pair_id %in% complete_pair_ids]
setorder(sample_info, pair_id, depot)
composition_counts <- as.data.table(table(
  cluster = paired_meta$cluster,
  donor_depot_id = paired_meta$donor_depot_id
))
setnames(composition_counts, "N", "nuclei")
composition_wide <- dcast(
  composition_counts, cluster ~ donor_depot_id,
  value.var = "nuclei", fill = 0
)
composition_mat <- as.matrix(composition_wide[, -1])
rownames(composition_mat) <- composition_wide$cluster
composition_mat <- composition_mat[, sample_info$donor_depot_id, drop = FALSE]
nonzero_units <- colSums(composition_mat) > 0
if (!all(nonzero_units)) {
  zero_pairs <- sample_info$pair_id[!nonzero_units]
  keep_pairs <- setdiff(sample_info$pair_id, zero_pairs)
  sample_info <- sample_info[pair_id %chin% keep_pairs]
  composition_mat <- composition_mat[
    , sample_info$donor_depot_id, drop = FALSE
  ]
}
if (uniqueN(sample_info$pair_id) < 5) {
  stop("Fewer than five complete paired units remain for composition testing")
}
sample_info[, pair_factor := factor(pair_id)]
sample_info[, depot_factor := factor(
  depot, levels = c("subcutaneous", "omental_visceral")
)]
design_comp <- model.matrix(
  ~ pair_factor + depot_factor, data = sample_info
)
y_comp <- DGEList(
  counts = composition_mat,
  lib.size = colSums(composition_mat)
)
y_comp <- calcNormFactors(y_comp)
y_comp <- estimateDisp(y_comp, design_comp, robust = TRUE)
fit_comp <- glmQLFit(y_comp, design_comp, robust = TRUE)
coef_name <- "depot_factoromental_visceral"
ql_comp <- glmQLFTest(fit_comp, coef = which(colnames(design_comp) == coef_name))
comp_edge <- as.data.table(topTags(ql_comp, n = Inf)$table, keep.rownames = "cluster")
setnames(comp_edge, c("PValue", "FDR"), c("edgeR_PValue", "edgeR_FDR"))
comp_edge[, direction := fifelse(
  logFC > 0, "VAT_higher",
  fifelse(logFC < 0, "SAT_higher", "no_direction")
)]

composition_counts <- merge(
  composition_counts, sample_info,
  by = "donor_depot_id", all.x = TRUE
)
composition_counts[, total_lineage_nuclei := sum(nuclei), by = donor_depot_id]
composition_counts[, fraction := nuclei / total_lineage_nuclei]
composition_counts[, cluster_count := uniqueN(cluster), by = donor_depot_id]
composition_counts[, clr := {
  p <- (nuclei + 0.5) / (total_lineage_nuclei + 0.5 * cluster_count)
  log(p) - mean(log(p))
}, by = donor_depot_id]
clr_tests <- composition_counts[, {
  wide <- dcast(
    .SD, pair_id ~ depot, value.var = "clr", fun.aggregate = mean
  )
  wide <- wide[
    is.finite(subcutaneous) & is.finite(omental_visceral)
  ]
  list(
    n_pairs = nrow(wide),
    median_clr_delta_vat_minus_sat = median(
      wide$omental_visceral - wide$subcutaneous
    ),
    clr_wilcox_p = suppressWarnings(wilcox.test(
      wide$omental_visceral, wide$subcutaneous,
      paired = TRUE, exact = FALSE
    )$p.value)
  )
}, by = cluster]
clr_tests[, clr_FDR := p.adjust(clr_wilcox_p, "BH")]
comp_result <- merge(comp_edge, clr_tests, by = "cluster", all = TRUE)
fwrite(
  composition_counts,
  file.path(OUT_DIR, "stage21_paired_cluster_composition_source_v1.csv")
)
fwrite(
  comp_result,
  file.path(OUT_DIR, "stage21_paired_cluster_composition_edger_clr_v1.csv")
)

cat("Running within-cluster donor-paired pseudobulk edgeR...\n")
pb_results <- list()
pb_audit <- list()
paired_cell_meta <- module_cell[primary_paired_analysis == TRUE]
for (cl in sort(unique(paired_cell_meta$cluster))) {
  cell_counts <- paired_cell_meta[cluster == cl, .N, by = .(
    pair_id, donor_id_curated, depot
  )]
  eligible <- dcast(
    cell_counts, pair_id + donor_id_curated ~ depot,
    value.var = "N", fill = 0
  )
  if (!all(c("subcutaneous", "omental_visceral") %chin% names(eligible))) {
    pb_audit[[cl]] <- data.table(
      cluster = cl, n_pairs = 0L,
      status = "skipped_cluster_absent_from_one_depot"
    )
    next
  }
  eligible <- eligible[subcutaneous >= 20 & omental_visceral >= 20]
  n_pairs <- nrow(eligible)
  if (n_pairs < 5) {
    pb_audit[[cl]] <- data.table(
      cluster = cl, n_pairs = n_pairs, status = "skipped_lt5_pairs_with_20_cells"
    )
    next
  }
  use_pair <- eligible$pair_id
  cell_idx <- which(
    obj$stage21_cluster == cl &
      obj$primary_paired_analysis == TRUE &
    obj$pair_id %in% use_pair
  )
  group_id <- paste(
    obj$pair_id[cell_idx], obj$depot[cell_idx], sep = "__"
  )
  pb <- aggregate_sparse_counts(count_mat[, cell_idx, drop = FALSE], group_id)
  pb_info <- data.table(group_id = colnames(pb))
  pb_info[, c("pair_id", "depot") := tstrsplit(
    group_id, "__", fixed = TRUE
  )]
  pb_info[, pair_factor := factor(pair_id)]
  pb_info[, depot_factor := factor(
    depot, levels = c("subcutaneous", "omental_visceral")
  )]
  design_pb <- model.matrix(~ pair_factor + depot_factor, data = pb_info)
  y <- DGEList(counts = pb)
  keep_gene <- filterByExpr(y, design = design_pb)
  if (sum(keep_gene) < 500) {
    pb_audit[[cl]] <- data.table(
      cluster = cl, n_pairs = n_pairs,
      status = "skipped_lt500_expressed_genes"
    )
    next
  }
  y <- y[keep_gene, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  y <- estimateDisp(y, design_pb, robust = TRUE)
  fit <- glmQLFit(y, design_pb, robust = TRUE)
  qlf <- glmQLFTest(
    fit, coef = which(colnames(design_pb) == "depot_factoromental_visceral")
  )
  tt <- as.data.table(topTags(qlf, n = Inf)$table, keep.rownames = "gene")
  setnames(tt, c("PValue", "FDR"), c("edgeR_PValue", "edgeR_FDR"))
  tt[, `:=`(
    cluster = cl,
    n_pairs = n_pairs,
    direction = fifelse(
      logFC > 0, "VAT_higher",
      fifelse(logFC < 0, "SAT_higher", "no_direction")
    )
  )]
  pb_results[[cl]] <- tt
  pb_audit[[cl]] <- data.table(
    cluster = cl, n_pairs = n_pairs,
    cells = length(cell_idx), expressed_genes = sum(keep_gene),
    status = "completed"
  )
  rm(pb, y, fit, qlf, tt)
  gc(verbose = FALSE)
}
pb_all <- if (length(pb_results)) {
  rbindlist(pb_results, fill = TRUE)
} else {
  data.table()
}
if (nrow(pb_all)) {
  fwrite(
    pb_all,
    file.path(OUT_DIR, "stage21_paired_pseudobulk_de_all_v1.csv.gz"),
    compress = "gzip"
  )
  fwrite(
    pb_all[edgeR_FDR < 0.10],
    file.path(OUT_DIR, "stage21_paired_pseudobulk_de_fdr0p10_v1.csv")
  )
  fwrite(
    pb_all[order(cluster, edgeR_FDR, -abs(logFC)), head(.SD, 100), by = cluster],
    file.path(OUT_DIR, "stage21_paired_pseudobulk_de_top100_v1.csv")
  )
}
fwrite(
  rbindlist(pb_audit, fill = TRUE),
  file.path(OUT_DIR, "stage21_paired_pseudobulk_audit_v1.csv")
)

if (LINEAGE == "Adipocyte") {
  candidate <- merge(
    comp_result[, .(
      cluster, composition_logFC = logFC,
      composition_FDR = edgeR_FDR,
      clr_FDR, median_clr_delta_vat_minus_sat
    )],
    module_cluster, by = "cluster", all = TRUE
  )
  candidate <- merge(
    candidate,
    cluster_support[, .(
      cluster, donors_with_cells, dominant_donor_fraction,
      interpretation_support_pass
    )],
    by = "cluster", all.x = TRUE
  )
  for (nm in c(
    "composition_logFC", "thermogenic_canonical",
    "thermogenic_competence", "stress_fibrosis", "white_lipid_storage"
  )) {
    candidate[[paste0(nm, "_z")]] <- safe_z(candidate[[nm]])
  }
  candidate[, browning_resistance_priority_score :=
    composition_logFC_z -
      thermogenic_canonical_z -
      thermogenic_competence_z +
      stress_fibrosis_z +
      white_lipid_storage_z
  ]
  candidate[, interpretation_boundary :=
    "Exploratory prioritization only; not proof of a brown/beige lineage"
  ]
  candidate[interpretation_support_pass != TRUE,
    browning_resistance_priority_score := NA_real_
  ]
  setorder(candidate, -browning_resistance_priority_score, na.last = TRUE)
  fwrite(
    candidate,
    file.path(OUT_DIR, "stage21_adipocyte_browning_resistance_priority_v1.csv")
  )
}

cat("Drawing independent UMAP and marker dotplot...\n")
plot_dt <- coord[, .(
  UMAP_1, UMAP_2, stage21_cluster, depot
)]
centers <- plot_dt[, .(
  UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2)
), by = stage21_cluster]
p_cluster <- ggplot(
  plot_dt, aes(UMAP_1, UMAP_2, color = stage21_cluster)
) +
  geom_point(size = 0.32, alpha = 0.82, stroke = 0) +
  geom_text(
    data = centers,
    aes(label = stage21_cluster),
    color = "black", fontface = "bold", size = 3.6
  ) +
  guides(color = guide_legend(
    override.aes = list(size = 3, alpha = 1), title = "Cluster"
  )) +
  labs(
    title = paste("GSE176171", gsub("_", "/", LINEAGE), "independent clusters"),
    x = "UMAP 1", y = "UMAP 2"
  ) +
  theme_classic(base_family = "Arial", base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.text = element_text(face = "bold", size = 10),
    axis.title = element_text(face = "bold")
  )
save_plot(p_cluster, "stage21_independent_umap_by_cluster_v1", 8.0, 6.3)

p_depot <- ggplot(plot_dt, aes(UMAP_1, UMAP_2, color = depot)) +
  geom_point(size = 0.32, alpha = 0.78, stroke = 0) +
  scale_color_manual(values = c(
    subcutaneous = "#3B73B9", omental_visceral = "#C4473A"
  )) +
  labs(
    title = paste("GSE176171", gsub("_", "/", LINEAGE), "by depot"),
    x = "UMAP 1", y = "UMAP 2", color = "Depot"
  ) +
  theme_classic(base_family = "Arial", base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.text = element_text(face = "bold", size = 10),
    axis.title = element_text(face = "bold")
  )
save_plot(p_depot, "stage21_independent_umap_by_depot_v1", 8.0, 6.3)

dot_genes <- marker_panels[[LINEAGE]][marker_panels[[LINEAGE]] %chin% rownames(obj)]
if (length(dot_genes)) {
  p_dot <- DotPlot(obj, features = dot_genes, group.by = "stage21_cluster") +
    RotatedAxis() +
    labs(
      title = paste("Marker support across", gsub("_", "/", LINEAGE), "clusters"),
      x = NULL, y = "Cluster", color = "Average expression", size = "Percent expressed"
    ) +
    theme_classic(base_family = "Arial", base_size = 11) +
    theme(
      plot.title = element_text(face = "bold"),
      axis.text = element_text(face = "bold", size = 10),
      axis.title = element_text(face = "bold")
    )
  save_plot(
    p_dot, "stage21_marker_dotplot_by_cluster_v1",
    max(9, length(dot_genes) * 0.55), 4.8
  )
}

candidate_count <- if (LINEAGE == "Adipocyte") nrow(candidate) else NA_integer_
report <- c(
  paste0("# Stage 21 GSE176171 independent ", LINEAGE, " analysis"),
  "",
  paste0("- Input author-final nuclei in lineage: ", sum(qc_summary$author_final_nuclei), "."),
  paste0("- Retained after conservative per-library MAD sensitivity QC: ", ncol(obj), "."),
  paste0("- Genes after symbol aggregation: ", nrow(obj), "."),
  paste0("- Independent clustering main resolution: ", MAIN_RES, "."),
  paste0("- Main clusters: ", uniqueN(obj$stage21_cluster), "."),
  "- Embedding/clustering used no CAP cells, no CAP labels and no cross-dataset correction.",
  paste0(
    "- Within-dataset reduction used: ", reduction_use,
    if (USE_HARMONY) " (Harmony grouped by curated donor ID)." else "."
  ),
  "- Paired inference used 10 curated SAT-OAT donors; TP01 OAT technical libraries were aggregated at donor x depot level.",
  "- edgeR composition and pseudobulk coefficients are positive for OAT/VAT relative to SAT.",
  "- Author subtypes are retained only as a post hoc cross-check.",
  if (LINEAGE == "Adipocyte") paste0(
    "- Browning-resistance priority table contains ", candidate_count,
    " clusters and is exploratory; canonical UCP1/DIO2/CIDEA support is required before any thermogenic lineage claim."
  ) else NULL
)
writeLines(
  report,
  file.path(OUT_DIR, paste0("stage21_", LINEAGE, "_analysis_report_v1.md"))
)

session <- capture.output(sessionInfo())
writeLines(session, file.path(OUT_DIR, "stage21_sessionInfo_v1.txt"))
cat("Completed", LINEAGE, "at", format(Sys.time()), "\n")
