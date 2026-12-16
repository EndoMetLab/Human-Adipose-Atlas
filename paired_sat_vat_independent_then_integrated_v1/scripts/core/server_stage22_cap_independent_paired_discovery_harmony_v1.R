ROOT <- Sys.getenv("SCRNA_ROOT", unset = "./work/server")
PROJECT_LIB <- file.path(ROOT, "r_libs/stage1_stage2_v1")
if (dir.exists(PROJECT_LIB)) .libPaths(c(PROJECT_LIB, .libPaths()))

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(data.table)
  library(ggplot2)
  library(edgeR)
  library(harmony)
})
if (requireNamespace("future", quietly = TRUE)) future::plan("sequential")
options(future.globals.maxSize = 200 * 1024^3)

LINEAGE <- Sys.getenv("LINEAGE", unset = "Adipocyte")
VALID_LINEAGES <- c("Adipocyte", "Stromal_ASC", "Myeloid_DC")
if (!LINEAGE %chin% VALID_LINEAGES) {
  stop("LINEAGE must be one of: ", paste(VALID_LINEAGES, collapse = ", "))
}

SEED <- 2222L
set.seed(SEED)
NFEATURES <- 3000L
N_PCS <- 50L
DIMS_USE <- 1:30
GRAPH_K <- 50L
UMAP_K <- 150L
UMAP_MIN_DIST <- 0.1
RESOLUTIONS <- c(0.2, 0.4, 0.6, 0.8)
MAIN_RES <- c(Adipocyte = 0.4, Stromal_ASC = 0.6, Myeloid_DC = 0.6)[[LINEAGE]]

IN_OBJ <- file.path(
  ROOT, "objects/stage18_independent_discovery_v1/CAP_Jalkanen_2026_2725",
  "stage18_CAP_Jalkanen_2026_2725_independent_discovery_v1.seurat.rds"
)
OUT_DIR <- file.path(
  ROOT, "results/stage22_cap_independent_paired_discovery_harmony_v1", LINEAGE
)
FIG_DIR <- file.path(OUT_DIR, "figures")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
LOG_FILE <- file.path(
  OUT_DIR, paste0("stage22_", LINEAGE, "_independent_paired_discovery_v1.log")
)
sink(LOG_FILE, split = TRUE)
on.exit(sink(), add = TRUE)

lineage_parent_clusters <- list(
  Adipocyte = c("2", "5", "6", "14", "22"),
  Stromal_ASC = c("1", "8", "12", "17", "26"),
  Myeloid_DC = c("0", "10", "19", "21")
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

paired_summary <- function(dt, value_col, group_cols = character()) {
  x <- copy(dt)
  setnames(x, value_col, "value")
  lhs <- c(group_cols, "donor_id")
  wide <- dcast(
    x, as.formula(paste(paste(lhs, collapse = " + "), "~ depot")),
    value.var = "value", fun.aggregate = mean
  )
  if (!all(c("subcutaneous", "visceral") %chin% names(wide))) {
    return(data.table())
  }
  wide <- wide[is.finite(subcutaneous) & is.finite(visceral)]
  if (!nrow(wide)) return(data.table())
  p <- if (nrow(wide) >= 3) {
    suppressWarnings(wilcox.test(
      wide$visceral, wide$subcutaneous, paired = TRUE, exact = FALSE
    )$p.value)
  } else {
    NA_real_
  }
  data.table(
    n_pairs = nrow(wide),
    mean_subcutaneous = mean(wide$subcutaneous),
    mean_visceral = mean(wide$visceral),
    median_paired_delta_vat_minus_sat = median(
      wide$visceral - wide$subcutaneous
    ),
    wilcox_p = p
  )
}

cat("Stage 22 CAP independent paired discovery with donor Harmony\n")
cat("Lineage:", LINEAGE, "\n")
cat("Loading clean Stage 18 CAP object:", IN_OBJ, "\n")
source_obj <- readRDS(IN_OBJ)
DefaultAssay(source_obj) <- "RNA"
md <- as.data.table(source_obj[[]], keep.rownames = "cell_id")

required <- c(
  "cell_id", "stage18_sample_id", "donor_id", "tissue", "stage18_cluster"
)
missing_required <- setdiff(required, names(md))
if (length(missing_required)) {
  stop("Missing required metadata: ", paste(missing_required, collapse = ", "))
}

target_parent_clusters <- lineage_parent_clusters[[LINEAGE]]
cells <- md[as.character(stage18_cluster) %chin% target_parent_clusters, cell_id]
if (length(cells) < 500) stop("Too few cells for ", LINEAGE)
counts <- LayerData(source_obj[["RNA"]], layer = "counts")[, cells, drop = FALSE]
counts <- counts[Matrix::rowSums(counts) > 0, , drop = FALSE]
lineage_meta <- md[match(cells, cell_id)]
lineage_meta[, `:=`(
  library_id = as.character(stage18_sample_id),
  donor_id_curated = as.character(donor_id),
  pair_id = as.character(donor_id),
  depot = fifelse(
    grepl("subcutaneous", as.character(tissue), ignore.case = TRUE),
    "subcutaneous",
    fifelse(
      grepl("visceral", as.character(tissue), ignore.case = TRUE),
      "visceral", NA_character_
    )
  ),
  primary_paired_analysis = TRUE
)]
if (anyNA(lineage_meta$depot)) stop("Unresolved CAP depot labels")
pair_audit <- lineage_meta[, .(
  libraries = uniqueN(library_id),
  nuclei = .N
), by = .(donor_id_curated, depot)]
pair_complete <- pair_audit[, .(n_depots = uniqueN(depot)), by = donor_id_curated]
if (nrow(pair_complete[n_depots == 2]) != 7) {
  stop("Expected seven complete CAP donor pairs")
}
fwrite(pair_audit, file.path(OUT_DIR, "stage22_input_donor_depot_audit_v1.csv"))

meta_df <- as.data.frame(lineage_meta)
rownames(meta_df) <- meta_df$cell_id
obj <- CreateSeuratObject(
  counts = counts, meta.data = meta_df, min.cells = 0, min.features = 0,
  project = paste0("CAP_", LINEAGE)
)
rm(source_obj, counts, meta_df, md)
gc(verbose = FALSE)
DefaultAssay(obj) <- "RNA"

cat("Rebuilding lineage-specific HVGs, PCA and donor-corrected graph...\n")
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
obj <- RunHarmony(
  obj, group.by.vars = "donor_id_curated",
  reduction.use = "pca", dims.use = dims_use,
  reduction.save = "harmony", project.dim = FALSE,
  plot_convergence = FALSE, verbose = TRUE
)
dims_use <- DIMS_USE[DIMS_USE <= ncol(Embeddings(obj, "harmony"))]
obj <- FindNeighbors(
  obj, reduction = "harmony", dims = dims_use,
  k.param = min(GRAPH_K, ncol(obj) - 1L), verbose = FALSE
)
cluster_columns <- character()
for (res in RESOLUTIONS) {
  nm <- paste0("stage22_clusters_res", gsub("\\.", "p", res))
  obj <- FindClusters(
    obj, resolution = res, cluster.name = nm,
    random.seed = SEED, verbose = FALSE
  )
  cluster_columns <- c(cluster_columns, nm)
}
main_col <- paste0("stage22_clusters_res", gsub("\\.", "p", MAIN_RES))
obj$stage22_cluster <- as.character(obj[[main_col]][, 1])
Idents(obj) <- obj$stage22_cluster
obj <- RunUMAP(
  obj, reduction = "harmony", dims = dims_use,
  n.neighbors = min(UMAP_K, ncol(obj) - 1L),
  min.dist = UMAP_MIN_DIST, seed.use = SEED,
  reduction.name = "umap", verbose = FALSE
)

emb <- as.data.table(Embeddings(obj, "umap"), keep.rownames = "cell_id")
setnames(emb, names(emb)[2:3], c("UMAP_1", "UMAP_2"))
meta_out <- as.data.table(obj[[]], keep.rownames = "cell_id_from_object")
meta_out[, cell_id_from_object := NULL]
coord <- merge(emb, meta_out, by = "cell_id", all.x = TRUE, sort = FALSE)
fwrite(
  coord[, .(
    cell_id, UMAP_1, UMAP_2, stage22_cluster,
    library_id, pair_id, donor_id_curated, depot,
    nCount_RNA, nFeature_RNA, stage18_cluster
  )],
  file.path(OUT_DIR, "stage22_umap_coordinates_and_metadata_v1.csv.gz"),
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
fwrite(resolution_table, file.path(OUT_DIR, "stage22_resolution_sensitivity_v1.csv"))

library_cluster <- as.data.table(table(
  library_id = obj$library_id, cluster = obj$stage22_cluster
))
setnames(library_cluster, "N", "nuclei")
library_cluster[, cluster_total := sum(nuclei), by = cluster]
library_cluster[, fraction_of_cluster := nuclei / cluster_total]
donor_cluster <- as.data.table(table(
  donor_id_curated = obj$donor_id_curated, cluster = obj$stage22_cluster
))
setnames(donor_cluster, "N", "nuclei")
donor_cluster[, cluster_total := sum(nuclei), by = cluster]
donor_cluster[, fraction_of_cluster := nuclei / cluster_total]
support <- merge(
  library_cluster[, .(
    libraries_with_cells = sum(nuclei > 0),
    libraries_ge_1pct_cluster = sum(fraction_of_cluster >= 0.01),
    dominant_library_fraction = max(fraction_of_cluster)
  ), by = cluster],
  donor_cluster[, .(
    donors_with_cells = sum(nuclei > 0),
    donors_ge_1pct_cluster = sum(fraction_of_cluster >= 0.01),
    dominant_donor_fraction = max(fraction_of_cluster)
  ), by = cluster],
  by = "cluster", all = TRUE
)
support[, interpretation_support_pass :=
  donors_with_cells >= 5 &
  dominant_donor_fraction < 0.50 &
  dominant_library_fraction < 0.50
]
fwrite(
  library_cluster,
  file.path(OUT_DIR, "stage22_cluster_library_composition_v1.csv")
)
fwrite(
  donor_cluster,
  file.path(OUT_DIR, "stage22_cluster_donor_composition_v1.csv")
)
fwrite(support, file.path(OUT_DIR, "stage22_cluster_support_v1.csv"))

parent_cross <- as.data.table(table(
  cluster = obj$stage22_cluster,
  stage18_parent_cluster = obj$stage18_cluster
))
setnames(parent_cross, "N", "nuclei")
fwrite(
  parent_cross,
  file.path(OUT_DIR, "stage22_cluster_by_stage18_parent_crosscheck_v1.csv")
)

cat("Discovering data-driven markers...\n")
markers <- as.data.table(FindAllMarkers(
  obj, assay = "RNA", slot = "data", only.pos = TRUE,
  test.use = "wilcox", min.pct = 0.10, logfc.threshold = 0.25,
  max.cells.per.ident = 5000, random.seed = SEED, verbose = TRUE
))
gene_col <- intersect(c("gene", "features"), names(markers))[1]
if (is.na(gene_col)) stop("Marker table has no gene column")
if (gene_col != "gene") setnames(markers, gene_col, "gene")
fwrite(
  markers,
  file.path(OUT_DIR, "stage22_cluster_markers_all_v1.csv.gz"),
  compress = "gzip"
)
top_markers <- markers[
  order(cluster, p_val_adj, -avg_log2FC),
  head(.SD, 50), by = cluster
]
fwrite(
  top_markers,
  file.path(OUT_DIR, "stage22_cluster_markers_top50_v1.csv")
)

cat("Computing biological modules and paired tests...\n")
data_mat <- LayerData(obj[["RNA"]], layer = "data")
count_mat <- LayerData(obj[["RNA"]], layer = "counts")
module_cell <- data.table(
  cell_id = colnames(obj),
  cluster = obj$stage22_cluster,
  library_id = obj$library_id,
  donor_id = obj$donor_id_curated,
  depot = obj$depot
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
}
fwrite(
  rbindlist(module_gene_audit),
  file.path(OUT_DIR, "stage22_module_gene_audit_v1.csv")
)
module_cols <- intersect(names(modules[[LINEAGE]]), names(module_cell))
module_cluster <- module_cell[, lapply(.SD, mean), by = cluster, .SDcols = module_cols]
fwrite(
  module_cluster,
  file.path(OUT_DIR, "stage22_module_scores_by_cluster_v1.csv")
)
module_donor_depot <- module_cell[, lapply(.SD, mean), by = .(
  cluster, donor_id, depot
), .SDcols = module_cols]
fwrite(
  module_donor_depot,
  file.path(OUT_DIR, "stage22_module_scores_by_cluster_donor_depot_v1.csv")
)
module_tests_cluster <- rbindlist(lapply(module_cols, function(module_name) {
  rbindlist(lapply(sort(unique(module_donor_depot$cluster)), function(cl) {
    s <- paired_summary(
      module_donor_depot[cluster == cl], module_name, "cluster"
    )
    if (!nrow(s)) return(NULL)
    s[, `:=`(cluster = cl, module = module_name)]
    s
  }), fill = TRUE)
}), fill = TRUE)
if (nrow(module_tests_cluster)) {
  module_tests_cluster[, FDR := p.adjust(wilcox_p, "BH"), by = module]
}
fwrite(
  module_tests_cluster,
  file.path(OUT_DIR, "stage22_paired_module_tests_by_cluster_v1.csv")
)
module_overall <- module_cell[, lapply(.SD, mean), by = .(
  donor_id, depot
), .SDcols = module_cols]
module_tests_overall <- rbindlist(lapply(module_cols, function(module_name) {
  s <- paired_summary(module_overall, module_name)
  if (!nrow(s)) return(NULL)
  s[, module := module_name]
  s
}), fill = TRUE)
if (nrow(module_tests_overall)) {
  module_tests_overall[, FDR := p.adjust(wilcox_p, "BH")]
}
fwrite(
  module_tests_overall,
  file.path(OUT_DIR, "stage22_paired_module_tests_overall_v1.csv")
)

cat("Running donor-paired edgeR and CLR composition tests...\n")
module_cell[, donor_depot_id := paste(donor_id, depot, sep = "__")]
sample_info <- unique(module_cell[, .(donor_depot_id, donor_id, depot)])
setorder(sample_info, donor_id, depot)
composition_counts <- as.data.table(table(
  cluster = module_cell$cluster,
  donor_depot_id = module_cell$donor_depot_id
))
setnames(composition_counts, "N", "nuclei")
composition_wide <- dcast(
  composition_counts, cluster ~ donor_depot_id,
  value.var = "nuclei", fill = 0
)
composition_mat <- as.matrix(composition_wide[, -1])
rownames(composition_mat) <- composition_wide$cluster
composition_mat <- composition_mat[, sample_info$donor_depot_id, drop = FALSE]
sample_info[, donor_factor := factor(donor_id)]
sample_info[, depot_factor := factor(
  depot, levels = c("subcutaneous", "visceral")
)]
design_comp <- model.matrix(~ donor_factor + depot_factor, data = sample_info)
y_comp <- DGEList(counts = composition_mat, lib.size = colSums(composition_mat))
y_comp <- calcNormFactors(y_comp)
y_comp <- estimateDisp(y_comp, design_comp, robust = TRUE)
fit_comp <- glmQLFit(y_comp, design_comp, robust = TRUE)
coef_idx <- which(colnames(design_comp) == "depot_factorvisceral")
ql_comp <- glmQLFTest(fit_comp, coef = coef_idx)
comp_edge <- as.data.table(
  topTags(ql_comp, n = Inf)$table, keep.rownames = "cluster"
)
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
composition_counts[, cluster_count := uniqueN(cluster), by = donor_depot_id]
composition_counts[, `:=`(
  fraction = nuclei / total_lineage_nuclei,
  clr = {
    p <- (nuclei + 0.5) / (total_lineage_nuclei + 0.5 * cluster_count)
    log(p) - mean(log(p))
  }
), by = donor_depot_id]
clr_tests <- composition_counts[, {
  wide <- dcast(.SD, donor_id ~ depot, value.var = "clr", fun.aggregate = mean)
  wide <- wide[is.finite(subcutaneous) & is.finite(visceral)]
  list(
    n_pairs = nrow(wide),
    median_clr_delta_vat_minus_sat = median(
      wide$visceral - wide$subcutaneous
    ),
    clr_wilcox_p = suppressWarnings(wilcox.test(
      wide$visceral, wide$subcutaneous,
      paired = TRUE, exact = FALSE
    )$p.value)
  )
}, by = cluster]
clr_tests[, clr_FDR := p.adjust(clr_wilcox_p, "BH")]
comp_result <- merge(comp_edge, clr_tests, by = "cluster", all = TRUE)
fwrite(
  composition_counts,
  file.path(OUT_DIR, "stage22_paired_cluster_composition_source_v1.csv")
)
fwrite(
  comp_result,
  file.path(OUT_DIR, "stage22_paired_cluster_composition_edger_clr_v1.csv")
)

if (LINEAGE == "Adipocyte") {
  candidate <- merge(
    comp_result[, .(
      cluster, composition_logFC = logFC,
      composition_FDR = edgeR_FDR, clr_FDR,
      median_clr_delta_vat_minus_sat
    )],
    module_cluster, by = "cluster", all = TRUE
  )
  candidate <- merge(
    candidate,
    support[, .(
      cluster, donors_with_cells, dominant_donor_fraction,
      dominant_library_fraction, interpretation_support_pass
    )],
    by = "cluster", all.x = TRUE
  )
  candidate[, interpretation_boundary :=
    "Candidate prioritization only; canonical thermogenic genes and independent-cohort replication are required"
  ]
  fwrite(
    candidate,
    file.path(OUT_DIR, "stage22_adipocyte_depot_candidate_table_v1.csv")
  )
}

plot_dt <- coord[, .(UMAP_1, UMAP_2, stage22_cluster, depot)]
centers <- plot_dt[, .(
  UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2)
), by = stage22_cluster]
base_theme <- theme_classic(base_family = "Arial", base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.text = element_text(face = "bold", size = 10),
    axis.title = element_text(face = "bold")
  )
p_cluster <- ggplot(
  plot_dt, aes(UMAP_1, UMAP_2, color = stage22_cluster)
) +
  geom_point(size = 0.25, alpha = 0.82, stroke = 0) +
  geom_text(
    data = centers, aes(label = stage22_cluster),
    color = "black", fontface = "bold", size = 3.6
  ) +
  guides(color = guide_legend(
    override.aes = list(size = 3, alpha = 1), title = "Cluster"
  )) +
  labs(
    title = paste("CAP", gsub("_", "/", LINEAGE), "independent clusters"),
    x = "UMAP 1", y = "UMAP 2"
  ) +
  base_theme
save_plot(p_cluster, "stage22_independent_umap_by_cluster_v1", 8.0, 6.3)

p_depot <- ggplot(plot_dt, aes(UMAP_1, UMAP_2, color = depot)) +
  geom_point(size = 0.25, alpha = 0.78, stroke = 0) +
  scale_color_manual(values = c(
    subcutaneous = "#3B73B9", visceral = "#C4473A"
  )) +
  labs(
    title = paste("CAP", gsub("_", "/", LINEAGE), "by abdominal depot"),
    x = "UMAP 1", y = "UMAP 2", color = "Depot"
  ) +
  base_theme
save_plot(p_depot, "stage22_independent_umap_by_depot_v1", 8.0, 6.3)

dot_genes <- marker_panels[[LINEAGE]][marker_panels[[LINEAGE]] %chin% rownames(obj)]
if (length(dot_genes)) {
  p_dot <- DotPlot(obj, features = dot_genes, group.by = "stage22_cluster") +
    RotatedAxis() +
    labs(
      title = paste("Marker support across", gsub("_", "/", LINEAGE), "clusters"),
      x = NULL, y = "Cluster",
      color = "Average expression", size = "Percent expressed"
    ) +
    theme_classic(base_family = "Arial", base_size = 11) +
    theme(
      plot.title = element_text(face = "bold"),
      axis.text = element_text(face = "bold", size = 10),
      axis.title = element_text(face = "bold")
    )
  save_plot(
    p_dot, "stage22_marker_dotplot_by_cluster_v1",
    max(9, length(dot_genes) * 0.55), 4.8
  )
}

report <- c(
  paste0("# Stage 22 CAP independent ", LINEAGE, " paired discovery"),
  "",
  paste0("- Retained clean post-DecontX/post-doublet nuclei: ", ncol(obj), "."),
  paste0("- Genes: ", nrow(obj), "."),
  paste0("- Main resolution: ", MAIN_RES, "; clusters: ", uniqueN(obj$stage22_cluster), "."),
  paste0(
    "- The lineage was selected from previously audited high-confidence Stage 18 broad clusters: ",
    paste(target_parent_clusters, collapse = ", "), "."
  ),
  "- HVGs, PCA, Harmony, kNN, UMAP and clustering were rebuilt within CAP and within lineage.",
  "- Harmony was grouped by donor only; abdominal depot was preserved as the biological variable.",
  "- Paired inference used seven donors. Multiple VAT libraries were aggregated to donor x depot.",
  "- edgeR and CLR coefficients are positive for abdominal VAT relative to abdominal SAT.",
  "- No GSE176171 cells, labels or markers entered model fitting or clustering.",
  "- State naming requires marker support, cross-donor support and independent GSE176171 replication."
)
writeLines(
  report,
  file.path(OUT_DIR, paste0("stage22_", LINEAGE, "_analysis_report_v1.md"))
)
writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "stage22_sessionInfo_v1.txt")
)
cat("Completed", LINEAGE, "at", format(Sys.time()), "\n")
