ROOT <- Sys.getenv("SCRNA_ROOT", unset = "./work/server")
PROJECT_LIB <- file.path(ROOT, "r_libs/stage1_stage2_v1")
if (dir.exists(PROJECT_LIB)) .libPaths(c(PROJECT_LIB, .libPaths()))

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(data.table)
  library(ggplot2)
  library(harmony)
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
set.seed(SEED)

IN_OBJ <- file.path(
  ROOT,
  "objects/stage18_independent_discovery_v1",
  "CAP_Jalkanen_2026_2725",
  "stage18_CAP_Jalkanen_2026_2725_independent_discovery_v1.seurat.rds"
)
COORD_FILE <- file.path(
  ROOT,
  "results/stage22_cap_independent_paired_discovery_harmony_v1",
  "Stromal_ASC",
  "stage22_umap_coordinates_and_metadata_v1.csv.gz"
)
OUT_DIR <- file.path(
  ROOT,
  "results/stage67_cap_stromal_clean_reembedding_v1"
)
FIG_DIR <- file.path(OUT_DIR, "figures")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

state_labels <- c(
  `0` = "BMPER/IGF1-enriched stromal state",
  `1` = "SFRP2/RORA ECM ASC",
  `2` = "CD36/CXCL14 adipogenic ASC",
  `4` = "EBF2/ADAMTS16 ASC",
  `5` = "NTN1/ITGA11 ECM ASC",
  `6` = "FMO2/ABCA9 adipogenic ASC",
  `7` = "KIF21A/SOX6 stromal state",
  `8` = "Immediate-early activated ASC",
  `10` = "PLXNA4/VEGFC guidance-associated stromal",
  `11` = "EPHA3/PTCH2 ASC",
  `12` = "HAS1/UGDH activated ASC (donor-skewed)",
  `13` = "CNTN4/NTM neural-associated stromal (donor-skewed)"
)
retained_clusters <- names(state_labels)

coord_old <- fread(COORD_FILE)
coord_old[, original_cluster := as.character(stage22_cluster)]
coord_old <- coord_old[original_cluster %chin% retained_clusters]
if (nrow(coord_old) != 40256L) {
  stop("Expected 40,256 retained nuclei; observed ", nrow(coord_old))
}

cat("Loading Stage 18 CAP object\n")
source_obj <- readRDS(IN_OBJ)
DefaultAssay(source_obj) <- "RNA"
obj <- subset(source_obj, cells = coord_old$cell_id)
rm(source_obj)
gc(verbose = FALSE)

cluster_map <- setNames(coord_old$original_cluster, coord_old$cell_id)
donor_map <- setNames(
  as.character(coord_old$donor_id_curated), coord_old$cell_id
)
depot_map <- setNames(as.character(coord_old$depot), coord_old$cell_id)
obj$original_cluster <- unname(cluster_map[colnames(obj)])
obj$donor_id_curated <- unname(donor_map[colnames(obj)])
obj$depot <- unname(depot_map[colnames(obj)])
obj$publication_label <- unname(state_labels[obj$original_cluster])
obj$publication_label <- factor(
  obj$publication_label,
  levels = unname(state_labels)
)

cat("Recomputing clean HVGs, PCA, Harmony and UMAP\n")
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
meta <- as.data.table(obj[[]], keep.rownames = "cell_id")
coord <- merge(
  emb,
  meta[, .(
    cell_id, original_cluster, publication_label,
    donor_id_curated, depot, nCount_RNA, nFeature_RNA
  )],
  by = "cell_id",
  all.x = TRUE,
  sort = FALSE
)
coord[, publication_label := factor(
  as.character(publication_label),
  levels = unname(state_labels)
)]
centroids <- coord[, .(
  UMAP_1 = median(UMAP_1),
  UMAP_2 = median(UMAP_2)
), by = .(original_cluster, publication_label)]

state_palette <- setNames(
  grDevices::hcl.colors(length(state_labels), palette = "Dark 3"),
  unname(state_labels)
)

p_umap <- ggplot(
  coord,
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
      "Clean re-embedding after exclusion of low-complexity clusters 3 and 9"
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

svglite::svglite(
  file.path(
    FIG_DIR,
    "stage67_CAP_stromal_clean_reembedded_state_umap_v1.svg"
  ),
  width = 190 / 25.4,
  height = 112 / 25.4,
  bg = "white"
)
print(p_umap)
dev.off()
ragg::agg_png(
  file.path(
    FIG_DIR,
    "stage67_CAP_stromal_clean_reembedded_state_umap_v1.png"
  ),
  width = 190 / 25.4,
  height = 112 / 25.4,
  units = "in",
  res = 600,
  background = "white"
)
print(p_umap)
dev.off()

fwrite(
  coord,
  file.path(
    OUT_DIR,
    "stage67_clean_umap_coordinates_and_metadata_v1.csv.gz"
  ),
  compress = "gzip"
)
fwrite(
  data.table(
    original_cluster = names(state_labels),
    publication_label = unname(state_labels),
    colour_hex = unname(state_palette[unname(state_labels)])
  ),
  file.path(OUT_DIR, "stage67_state_label_colour_key_v1.csv")
)
fwrite(
  data.table(
    gene = VariableFeatures(obj),
    hvg_rank = seq_along(VariableFeatures(obj))
  ),
  file.path(OUT_DIR, "stage67_variable_features_v1.csv")
)
fwrite(
  data.table(
    parameter = c(
      "n_nuclei", "nfeatures", "n_pcs", "dims",
      "graph_k", "umap_n_neighbors", "umap_min_dist", "seed"
    ),
    value = c(
      ncol(obj), NFEATURES, N_PCS, "1:30",
      GRAPH_K, UMAP_K, UMAP_MIN_DIST, SEED
    )
  ),
  file.path(OUT_DIR, "stage67_parameter_manifest_v1.csv")
)
writeLines(
  c(
    "# Stage 67 clean CAP Stromal/ASC re-embedding",
    "",
    "- Input: Stage 18 clean CAP RNA counts.",
    "- Excluded original clusters: 3 and 9.",
    "- Retained nuclei: 40,256.",
    "- Normalization: log normalization with Seurat defaults.",
    "- HVGs: 3,000 VST variable genes recomputed after exclusion.",
    "- PCA: 50 components; dimensions 1:30 used.",
    "- Batch correction: Harmony by donor_id_curated.",
    "- Neighbor graph: k = 50.",
    "- UMAP: n.neighbors = 150, min.dist = 0.1, seed = 2222.",
    "- Original state labels were retained; clustering was not rerun.",
    "- Small numeric labels denote original Stage 22 cluster IDs and were not renumbered.",
    "- Plot styling matches the CAP adipocyte conservative-state UMAP."
  ),
  file.path(OUT_DIR, "stage67_methods_and_figure_record_v1.md")
)
writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "sessionInfo.txt")
)

cat("Stage 67 complete\n")
