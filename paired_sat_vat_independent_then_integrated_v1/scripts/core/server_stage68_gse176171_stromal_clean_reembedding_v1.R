ROOT <- Sys.getenv("SCRNA_ROOT", unset = "./work/server")
PROJECT_LIB <- file.path(ROOT, "r_libs/stage1_stage2_v1")
if (dir.exists(PROJECT_LIB)) .libPaths(c(PROJECT_LIB, .libPaths()))

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(data.table)
  library(ggplot2)
  library(harmony)
  library(scattermore)
})
if (requireNamespace("future", quietly = TRUE)) future::plan("sequential")
options(future.globals.maxSize = 200 * 1024^3)

SEED <- 2222L
NFEATURES <- 3000L
N_PCS <- 50L
DIMS_USE <- 1:30
GRAPH_K <- 50L
UMAP_K <- 150L
UMAP_MIN_DIST <- 0.1
EXPECTED_RETAINED <- 26856L
set.seed(SEED)

DATA_DIR <- file.path(ROOT, "data/GSE176171")
COORD_FILE <- file.path(
  ROOT,
  "results/stage21_gse176171_independent_paired_discovery_harmony_v2",
  "Stromal_ASC",
  "stage21_umap_coordinates_and_metadata_v1.csv.gz"
)
OUT_DIR <- file.path(
  ROOT,
  "results/stage68_gse176171_stromal_clean_reembedding_v1"
)
FIG_DIR <- file.path(OUT_DIR, "figures")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

MATRIX_FILE <- file.path(DATA_DIR, "GSE176171_Hs10X.counts.mtx.gz")
FEATURE_FILE <- file.path(DATA_DIR, "GSE176171_Hs10X.counts.features.tsv.gz")
BARCODE_FILE <- file.path(DATA_DIR, "GSE176171_Hs10X.counts.barcodes.tsv.gz")

state_labels <- c(
  `0` = "KCND2/SEMA3A SAT-associated ASC",
  `1` = "FMO2/LIFR adipogenic ASC",
  `2` = "NTN1/ITGA11 ECM ASC",
  `4` = "CLDN1/IGFBP2 progenitor ASC",
  `5` = "CD248/MFAP4 perivascular stromal",
  `6` = "C7/LSAMP stromal state",
  `7` = "ADAMTS16/MFAP5 ASC",
  `8` = "EPHA3/NRP1 guidance-associated ASC",
  `10` = "TNC/VCAN fibrotic stromal"
)
retained_clusters <- names(state_labels)
excluded_clusters <- c("3", "9", "11")

marker_panel <- list(
  `0` = c("KCND2", "SEMA3A", "ANK2", "PRR16", "COL4A2"),
  `1` = c("FMO2", "LIFR", "ABCA9", "C7", "FGF10"),
  `2` = c("NTN1", "ITGA11", "ITGBL1", "HMCN2", "CREB5"),
  `4` = c("CLDN1", "IGFBP2", "SOX6", "KIF21A", "FAM155A"),
  `5` = c("CD248", "MFAP4", "IGFBP6", "FBLN2", "ITM2A"),
  `6` = c("C7", "LSAMP", "DHRS3", "SLIT2", "CCDC102B"),
  `7` = c("ADAMTS16", "MFAP5", "NTM", "KCNAB1", "EBF2"),
  `8` = c("EPHA3", "NRP1", "PTCH2", "KCNIP1", "RCAN2"),
  `10` = c("TNC", "VCAN", "LOXL2", "PTPRT", "ITIH5")
)

coord_all <- fread(COORD_FILE)
coord_all[, original_cluster := as.character(stage21_cluster)]
if (nrow(coord_all) != 30570L) {
  stop("Expected 30,570 original Stromal/ASC nuclei; observed ", nrow(coord_all))
}

# Cluster 3 was a low-feature mitochondrial state in Stage 58. Quantify the
# direction of its QC differences within donors before applying the final mask.
audit_cells <- coord_all[original_cluster %chin% c("3", "6")]
donor_qc <- audit_cells[, .(
  n_nuclei = .N,
  median_nCount = median(nCount_RNA),
  median_nFeature = median(nFeature_RNA),
  median_mito_percent = median(mitochondrial_percent)
), by = .(donor_id_curated, original_cluster)]
donor_qc_wide <- dcast(
  donor_qc,
  donor_id_curated ~ original_cluster,
  value.var = c(
    "n_nuclei", "median_nCount", "median_nFeature",
    "median_mito_percent"
  )
)
paired_donors <- donor_qc_wide[
  complete.cases(
    median_nCount_3, median_nCount_6,
    median_nFeature_3, median_nFeature_6,
    median_mito_percent_3, median_mito_percent_6
  )
]
paired_donors[, `:=`(
  nCount_delta_3_minus_6 = median_nCount_3 - median_nCount_6,
  nFeature_delta_3_minus_6 = median_nFeature_3 - median_nFeature_6,
  mito_delta_3_minus_6 =
    median_mito_percent_3 - median_mito_percent_6
)]
fwrite(
  paired_donors,
  file.path(OUT_DIR, "stage68_cluster3_vs6_donor_qc_audit_v1.csv")
)

qc_consistency <- data.table(
  metric = c(
    "Cluster 3 has lower median nCount",
    "Cluster 3 has lower median nFeature",
    "Cluster 3 has higher median mitochondrial percentage"
  ),
  n_paired_donors = nrow(paired_donors),
  n_donors_supporting = c(
    sum(paired_donors$nCount_delta_3_minus_6 < 0),
    sum(paired_donors$nFeature_delta_3_minus_6 < 0),
    sum(paired_donors$mito_delta_3_minus_6 > 0)
  )
)
qc_consistency[, supporting_fraction :=
  n_donors_supporting / n_paired_donors
]
fwrite(
  qc_consistency,
  file.path(OUT_DIR, "stage68_cluster3_qc_consistency_summary_v1.csv")
)

coord <- coord_all[original_cluster %chin% retained_clusters]
if (nrow(coord) != EXPECTED_RETAINED) {
  stop(
    "Expected ", EXPECTED_RETAINED,
    " retained nuclei after excluding clusters 3, 9 and 11; observed ",
    nrow(coord)
  )
}

mask <- coord_all[, .(
  cell_id,
  original_cluster,
  downstream_keep_final = original_cluster %chin% retained_clusters,
  final_exclusion_reason = fifelse(
    original_cluster == "3",
    "Low-feature mitochondrial-stress QC cluster",
    fifelse(
      original_cluster == "9",
      "Mixed stromal/immune/endothelial signal",
      fifelse(
        original_cluster == "11",
        "Mixed stromal/mature-adipocyte signal; possible doublet",
        ""
      )
    )
  )
)]
fwrite(
  mask,
  file.path(OUT_DIR, "stage68_gse176171_stromal_final_cell_mask_v1.csv.gz"),
  compress = "gzip"
)

cat("Reading original integer UMI matrix\n")
features <- fread(
  cmd = paste("gzip -dc", shQuote(FEATURE_FILE)),
  header = FALSE,
  col.names = c("ensembl_id", "gene_symbol", "feature_type")
)
barcodes <- fread(
  cmd = paste("gzip -dc", shQuote(BARCODE_FILE)),
  header = FALSE,
  col.names = "cell_id"
)$cell_id
barcode_idx <- match(coord$cell_id, barcodes)
if (anyNA(barcode_idx)) {
  stop("Retained Stage 21 cell IDs do not all match raw matrix barcodes")
}
counts_all <- as(readMM(gzfile(MATRIX_FILE)), "dgCMatrix")
if (nrow(counts_all) != nrow(features) ||
    ncol(counts_all) != length(barcodes)) {
  stop("Matrix dimensions do not match feature/barcode files")
}
counts <- counts_all[, barcode_idx, drop = FALSE]
rm(counts_all)
gc(verbose = FALSE)

symbols <- trimws(features$gene_symbol)
valid_symbol <- !is.na(symbols) & nzchar(symbols)
symbol_factor <- factor(
  symbols[valid_symbol],
  levels = unique(symbols[valid_symbol])
)
mapper <- sparseMatrix(
  i = as.integer(symbol_factor),
  j = which(valid_symbol),
  x = 1,
  dims = c(nlevels(symbol_factor), nrow(features)),
  dimnames = list(levels(symbol_factor), features$ensembl_id)
)
counts <- as(mapper %*% counts, "dgCMatrix")
counts <- counts[Matrix::rowSums(counts) > 0, , drop = FALSE]
colnames(counts) <- coord$cell_id
rm(mapper, symbol_factor)
gc(verbose = FALSE)

meta <- as.data.frame(coord)
rownames(meta) <- meta$cell_id
obj <- CreateSeuratObject(
  counts = counts,
  meta.data = meta,
  min.cells = 0,
  min.features = 0,
  project = "GSE176171_Stromal_ASC_clean"
)
rm(meta)
DefaultAssay(obj) <- "RNA"
obj$publication_label <- unname(state_labels[obj$original_cluster])
obj$publication_label <- factor(
  obj$publication_label,
  levels = unname(state_labels)
)

cat("Recomputing clean HVGs, PCA, donor Harmony and UMAP\n")
obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(
  obj,
  selection.method = "vst",
  nfeatures = min(NFEATURES, nrow(obj)),
  verbose = FALSE
)
obj <- ScaleData(
  obj,
  features = VariableFeatures(obj),
  verbose = FALSE
)
obj <- RunPCA(
  obj,
  features = VariableFeatures(obj),
  npcs = N_PCS,
  seed.use = SEED,
  verbose = FALSE
)
dims_use <- DIMS_USE[DIMS_USE <= ncol(Embeddings(obj, "pca"))]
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
dims_use <- DIMS_USE[DIMS_USE <= ncol(Embeddings(obj, "harmony"))]
obj <- FindNeighbors(
  obj,
  reduction = "harmony",
  dims = dims_use,
  k.param = min(GRAPH_K, ncol(obj) - 1L),
  verbose = FALSE
)
obj <- RunUMAP(
  obj,
  reduction = "harmony",
  dims = dims_use,
  n.neighbors = min(UMAP_K, ncol(obj) - 1L),
  min.dist = UMAP_MIN_DIST,
  seed.use = SEED,
  reduction.name = "umap_clean",
  verbose = FALSE
)

emb <- as.data.table(
  Embeddings(obj, "umap_clean"),
  keep.rownames = "cell_id"
)
setnames(emb, names(emb)[2:3], c("UMAP_1", "UMAP_2"))
meta_out <- as.data.table(obj[[]], keep.rownames = "cell_id")
coord_clean <- merge(
  emb,
  meta_out[, .(
    cell_id, original_cluster, publication_label,
    donor_id_curated, library_id, depot,
    nCount_RNA, nFeature_RNA, mitochondrial_percent
  )],
  by = "cell_id",
  all.x = TRUE,
  sort = FALSE
)
coord_clean[, publication_label := factor(
  as.character(publication_label),
  levels = unname(state_labels)
)]
centroids <- coord_clean[, .(
  UMAP_1 = median(UMAP_1),
  UMAP_2 = median(UMAP_2)
), by = .(original_cluster, publication_label)]

state_palette <- setNames(
  grDevices::hcl.colors(length(state_labels), palette = "Dark 3"),
  unname(state_labels)
)
p_umap <- ggplot(
  coord_clean,
  aes(UMAP_1, UMAP_2, colour = publication_label)
) +
  scattermore::geom_scattermore(
    pointsize = 4.0,
    pixels = c(2600, 2000),
    alpha = 0.92
  ) +
  geom_label(
    data = centroids,
    aes(UMAP_1, UMAP_2, label = original_cluster),
    inherit.aes = FALSE,
    family = "Arial",
    size = 3.0,
    fontface = "bold",
    linewidth = 0.22,
    label.padding = grid::unit(0.9, "mm"),
    fill = "white",
    colour = "#202020"
  ) +
  scale_colour_manual(values = state_palette, drop = TRUE) +
  coord_equal() +
  labs(
    title = "Stromal/ASC states",
    subtitle = paste0(
      "Clean re-embedding after exclusion of QC/mixed-lineage clusters 3, 9 and 11"
    ),
    x = "UMAP 1",
    y = "UMAP 2",
    colour = "Stromal/ASC state"
  ) +
  theme_classic(base_size = 9.4, base_family = "Arial") +
  theme(
    axis.line = element_line(linewidth = 0.45, colour = "#202020"),
    axis.ticks = element_blank(),
    axis.text = element_blank(),
    axis.title = element_text(size = 10.0, face = "bold"),
    plot.title = element_text(size = 11.5, face = "bold"),
    plot.subtitle = element_text(size = 8.7, colour = "#444444"),
    legend.title = element_text(size = 9.3, face = "bold"),
    legend.text = element_text(size = 7.8),
    legend.key.height = grid::unit(3.8, "mm"),
    panel.grid = element_blank(),
    plot.margin = margin(5, 8, 5, 5)
  )

umap_stem <- file.path(
  FIG_DIR,
  "stage68_GSE176171_stromal_clean_reembedded_state_umap_v1"
)
svglite::svglite(
  paste0(umap_stem, ".svg"),
  width = 190 / 25.4,
  height = 112 / 25.4,
  bg = "white"
)
print(p_umap)
dev.off()
ragg::agg_png(
  paste0(umap_stem, ".png"),
  width = 190 / 25.4,
  height = 112 / 25.4,
  units = "in",
  res = 600,
  background = "white"
)
print(p_umap)
dev.off()

# Recompute dotplot values from the retained raw-count-derived log-normalized data.
marker_genes <- unique(unlist(marker_panel, use.names = FALSE))
available_genes <- marker_genes[marker_genes %chin% rownames(obj)]
missing_genes <- setdiff(marker_genes, available_genes)
if (length(missing_genes)) {
  warning("Marker genes absent from matrix: ", paste(missing_genes, collapse = ", "))
}
rna_data <- GetAssayData(obj, assay = "RNA", layer = "data")
rna_counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
dot_source <- rbindlist(lapply(retained_clusters, function(cl) {
  cells <- which(obj$original_cluster == cl)
  data.table(
    original_cluster = cl,
    gene = available_genes,
    pct_expr = 100 * Matrix::rowMeans(
      rna_counts[available_genes, cells, drop = FALSE] > 0
    ),
    avg_log1p = Matrix::rowMeans(
      rna_data[available_genes, cells, drop = FALSE]
    )
  )
}))
dot_source[, scaled_expression := {
  s <- sd(avg_log1p)
  if (!is.finite(s) || s == 0) rep(0, .N) else
    (avg_log1p - mean(avg_log1p)) / s
}, by = gene]

panel_table <- rbindlist(lapply(names(marker_panel), function(cl) {
  data.table(
    marker_owner = cl,
    gene = marker_panel[[cl]]
  )
}))
panel_table <- panel_table[gene %chin% available_genes]
panel_table[, marker_owner := factor(
  marker_owner,
  levels = retained_clusters
)]
setorder(panel_table, marker_owner)
gene_order <- panel_table$gene
gene_owner <- as.character(panel_table$marker_owner)
plot_dot <- dot_source[gene %chin% gene_order]
plot_dot[, plot_x := match(gene, gene_order)]
plot_dot[, plot_y := match(
  original_cluster,
  rev(retained_clusters)
)]

group_labels <- c(
  `0` = "SAT-associated",
  `1` = "Adipogenic",
  `2` = "ECM",
  `4` = "Progenitor",
  `5` = "Perivascular",
  `6` = "C7/LSAMP",
  `7` = "ADAMTS16/MFAP5",
  `8` = "Guidance",
  `10` = "Fibrotic"
)
pal <- grDevices::colorRampPalette(
  c("#EEEEEE", "#E7B27E", "#D77C32", "#A43B2F")
)(101)
colour_min <- -1.5
colour_max <- 2.5
colour_index <- round(
  100 * (
    pmin(colour_max, pmax(colour_min, plot_dot$scaled_expression)) -
      colour_min
  ) / (colour_max - colour_min)
) + 1

draw_dotplot <- function() {
  nr <- length(retained_clusters)
  ng <- length(gene_order)
  par(
    family = "Arial",
    mar = c(8.6, 23.0, 4.1, 2.0),
    xaxs = "i",
    yaxs = "i"
  )
  plot(
    NA,
    xlim = c(0.3, ng + 8.0),
    ylim = c(0.3, nr + 1.65),
    axes = FALSE,
    xlab = "",
    ylab = "",
    bty = "n"
  )
  axis(
    2,
    at = seq_len(nr),
    labels = unname(state_labels[rev(retained_clusters)]),
    las = 1,
    tick = FALSE,
    cex.axis = 0.84,
    font.axis = 2
  )
  text(
    seq_len(ng),
    rep(0.08, ng),
    labels = gene_order,
    srt = 55,
    adj = c(1, 1),
    xpd = NA,
    cex = 0.71,
    font = 2
  )
  runs <- rle(gene_owner)
  ends <- cumsum(runs$lengths)
  starts <- c(1, head(ends, -1) + 1)
  for (j in seq_along(starts)) {
    if (j > 1) {
      abline(v = starts[j] - 0.5, col = "#D2D2D2", lwd = 0.8)
    }
    rect(
      starts[j] - 0.45,
      nr + 0.55,
      ends[j] + 0.45,
      nr + 1.17,
      col = "#F3F3F3",
      border = "#BDBDBD"
    )
    text(
      mean(c(starts[j], ends[j])),
      nr + 0.86,
      labels = unname(group_labels[runs$values[j]]),
      cex = 0.60,
      font = 2
    )
  }
  points(
    plot_dot$plot_x,
    plot_dot$plot_y,
    pch = 16,
    cex = 0.08 + 1.35 * sqrt(pmax(0, plot_dot$pct_expr) / 100),
    col = pal[colour_index]
  )
  title(
    "Stromal/ASC marker expression across annotated states",
    adj = 0,
    cex.main = 1.18,
    font.main = 2,
    line = 2.55
  )
  lx <- ng + 1.15
  ly <- nr * 0.78
  pct_breaks <- c(10, 25, 50, 75)
  text(
    lx, ly + 0.55, "Nuclei expressed",
    adj = 0, cex = 0.72, font = 2
  )
  points(
    rep(lx + 0.25, length(pct_breaks)),
    ly - seq_along(pct_breaks) * 0.66,
    pch = 16,
    cex = 0.08 + 1.35 * sqrt(pct_breaks / 100),
    col = "#303030"
  )
  text(
    rep(lx + 1.1, length(pct_breaks)),
    ly - seq_along(pct_breaks) * 0.66,
    paste0(pct_breaks, "%"),
    adj = 0,
    cex = 0.66
  )
  colour_breaks <- c(-1, 0, 1, 2)
  colour_break_index <- round(
    100 * (colour_breaks - colour_min) / (colour_max - colour_min)
  ) + 1
  colour_lx <- lx + 3.25
  cy <- ly
  text(
    colour_lx, cy + 0.55, "Scaled expression",
    adj = 0, cex = 0.72, font = 2
  )
  points(
    rep(colour_lx + 0.25, length(colour_breaks)),
    cy - seq_along(colour_breaks) * 0.66,
    pch = 16,
    cex = 1.03,
    col = pal[colour_break_index]
  )
  text(
    rep(colour_lx + 1.1, length(colour_breaks)),
    cy - seq_along(colour_breaks) * 0.66,
    colour_breaks,
    adj = 0,
    cex = 0.66
  )
}

dot_stem <- file.path(
  FIG_DIR,
  "stage68_GSE176171_stromal_publication_marker_dotplot_v1"
)
svg(
  paste0(dot_stem, ".svg"),
  width = 355 / 25.4,
  height = 118 / 25.4,
  family = "Arial",
  bg = "white"
)
draw_dotplot()
dev.off()
png(
  paste0(dot_stem, ".png"),
  width = 355 / 25.4,
  height = 118 / 25.4,
  units = "in",
  res = 600,
  type = "cairo",
  family = "Arial",
  bg = "white"
)
draw_dotplot()
dev.off()

fwrite(
  coord_clean,
  file.path(
    OUT_DIR,
    "stage68_clean_umap_coordinates_and_metadata_v1.csv.gz"
  ),
  compress = "gzip"
)
fwrite(
  dot_source,
  file.path(OUT_DIR, "stage68_publication_dotplot_source_v1.csv")
)
fwrite(
  panel_table,
  file.path(OUT_DIR, "stage68_publication_marker_panel_v1.csv")
)
fwrite(
  data.table(
    original_cluster = names(state_labels),
    publication_label = unname(state_labels),
    colour_hex = unname(state_palette[unname(state_labels)])
  ),
  file.path(OUT_DIR, "stage68_state_label_colour_key_v1.csv")
)
fwrite(
  data.table(
    gene = VariableFeatures(obj),
    hvg_rank = seq_along(VariableFeatures(obj))
  ),
  file.path(OUT_DIR, "stage68_variable_features_v1.csv")
)
fwrite(
  data.table(
    parameter = c(
      "n_nuclei", "excluded_original_clusters", "nfeatures",
      "n_pcs", "dims", "graph_k", "umap_n_neighbors",
      "umap_min_dist", "seed"
    ),
    value = c(
      ncol(obj), "3;9;11", NFEATURES, N_PCS, "1:30",
      GRAPH_K, UMAP_K, UMAP_MIN_DIST, SEED
    )
  ),
  file.path(OUT_DIR, "stage68_parameter_manifest_v1.csv")
)
writeLines(
  c(
    "# Stage 68 clean GSE176171 Stromal/ASC re-embedding",
    "",
    "- Input: original non-negative integer UMI matrix and Stage 21 independent cluster assignments.",
    "- Excluded original clusters: 3, 9 and 11.",
    paste0("- Retained nuclei: ", format(ncol(obj), big.mark = ","), "."),
    "- Cluster 3 was excluded as a low-feature mitochondrial-stress QC state after Stage 58 marker and QC audit.",
    "- Cluster 9 was excluded for mixed stromal, immune and endothelial signal.",
    "- Cluster 11 was excluded for mixed stromal and mature-adipocyte signal with possible doublet identity.",
    "- Normalization: log normalization with Seurat defaults.",
    "- HVGs: 3,000 VST variable genes recomputed after exclusion.",
    "- PCA: 50 components; dimensions 1:30 used.",
    "- Batch correction: Harmony by donor_id_curated.",
    "- Neighbor graph: k = 50.",
    "- UMAP: n.neighbors = 150, min.dist = 0.1, seed = 2222.",
    "- Original state labels were retained; clustering was not rerun.",
    "- Small numeric labels denote original Stage 21 cluster IDs and were not renumbered.",
    "- Dotplot values were recomputed from retained raw-count-derived log-normalized data.",
    "- Plot styling matches the conservative adipocyte and CAP Stromal/ASC UMAPs."
  ),
  file.path(OUT_DIR, "stage68_methods_and_figure_record_v1.md")
)
writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "sessionInfo.txt")
)

cat("Stage 68 complete\n")
