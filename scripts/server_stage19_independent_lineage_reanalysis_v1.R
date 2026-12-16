ROOT <- Sys.getenv("SCRNA_ROOT", unset = "./work/server")
PROJECT_LIB <- file.path(ROOT, "r_libs/stage1_stage2_v1")
if (dir.exists(PROJECT_LIB)) .libPaths(c(PROJECT_LIB, .libPaths()))
suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(data.table)
  library(ggplot2)
  library(msigdbr)
})

DATASET <- Sys.getenv("DATASET", unset = "")
if (!DATASET %chin% c("CAP_Jalkanen_2026_2725", "GSE184687")) {
  stop("DATASET must be CAP_Jalkanen_2026_2725 or GSE184687")
}

SEED <- 1919L
set.seed(SEED)
N_DIMS <- 30L
RESOLUTIONS <- c(0.2, 0.4, 0.6, 0.8)
GRAPH_K <- if (DATASET == "CAP_Jalkanen_2026_2725") 40L else 20L
UMAP_K <- if (DATASET == "CAP_Jalkanen_2026_2725") 100L else 50L
POINT_SIZE <- if (DATASET == "CAP_Jalkanen_2026_2725") 0.06 else 0.28

IN_OBJ <- file.path(
  ROOT, "objects/stage18_independent_discovery_v1", DATASET,
  paste0("stage18_", DATASET, "_independent_discovery_v1.seurat.rds")
)
OUT_ROOT <- Sys.getenv(
  "STAGE19_OUT_ROOT",
  unset = file.path(
    ROOT, "results/stage19_independent_lineage_reanalysis_v1", DATASET
  )
)
OBJ_ROOT <- Sys.getenv(
  "STAGE19_OBJ_ROOT",
  unset = file.path(
    ROOT, "objects/stage19_independent_lineage_reanalysis_v1", DATASET
  )
)
SAVE_OBJECTS <- tolower(Sys.getenv("SAVE_OBJECTS", unset = "true")) %chin%
  c("true", "1", "yes")
dir.create(OUT_ROOT, recursive = TRUE, showWarnings = FALSE)
dir.create(OBJ_ROOT, recursive = TRUE, showWarnings = FALSE)

lineage_clusters <- if (DATASET == "CAP_Jalkanen_2026_2725") {
  list(
    Adipocyte = c("2", "5", "6", "14", "22"),
    Stromal_ASC = c("1", "8", "12", "17", "26"),
    Myeloid_DC = c("0", "10", "19", "21")
  )
} else {
  list(
    Adipocyte = c("0", "12"),
    Stromal_ASC = c("1", "4", "15"),
    Myeloid_DC = c("3")
  )
}
requested_lineages <- trimws(strsplit(
  Sys.getenv("LINEAGES", unset = ""), ",", fixed = TRUE
)[[1]])
requested_lineages <- requested_lineages[nzchar(requested_lineages)]
if (length(requested_lineages)) {
  unknown_lineages <- setdiff(requested_lineages, names(lineage_clusters))
  if (length(unknown_lineages)) {
    stop("Unknown LINEAGES: ", paste(unknown_lineages, collapse = ", "))
  }
  lineage_clusters <- lineage_clusters[requested_lineages]
}

parent_labels <- if (DATASET == "CAP_Jalkanen_2026_2725") {
  c(
    "0" = "Macrophage_F13A1_CD163L1",
    "1" = "Stromal_FGF10_SFRP2",
    "2" = "Adipocyte_LEP",
    "5" = "Adipocyte_PLIN5",
    "6" = "Adipocyte_KLB_LRRTM4",
    "8" = "Stromal_PRRX1_CXCL14",
    "10" = "Myeloid_FCN1_CLEC7A",
    "12" = "Stromal_MFAP5_ADAMTS16",
    "14" = "Adipocyte_GRIA4_neural_adhesion",
    "17" = "Stromal_IGFBP2_C7",
    "19" = "Macrophage_TIMD4_MARCO",
    "21" = "Inflammatory_myeloid_NLRP3_C5AR1",
    "22" = "Adipocyte_NRCAM_GRIA4_neural_adhesion",
    "26" = "Activated_stromal_NR4A1_GFPT2_review"
  )
} else {
  c(
    "0" = "Adipocyte_LEP_PLIN4",
    "1" = "Stromal_ABCA10_LAMA2",
    "3" = "Macrophage_CD163_NLRP3",
    "4" = "Stromal_FBN1_MFAP5",
    "12" = "Adipocyte_CIDEA_CDO1",
    "15" = "Stromal_CLDN1_SLC2A1_review"
  )
}

modules <- list(
  Adipocyte = list(
    neural_adhesion = c("GRIA4", "NRCAM", "PHACTR3", "C14orf39", "ABLIM3"),
    CIDEA_CDO1 = c("CIDEA", "CDO1", "ADH1B", "ACSS3", "ADRA1A", "PECR"),
    LEP_PLIN4 = c("LEP", "PLIN4", "PNPLA2", "CIDEC", "PDE3B"),
    adipocyte_core = c("ADIPOQ", "PLIN1", "FABP4", "LPL", "CIDEC")
  ),
  Stromal_ASC = list(
    FGF10_SFRP2 = c("FGF10", "SFRP2", "PTGDS", "FBLN5", "BMPER", "ABCA9"),
    IGFBP2_C7 = c("IGFBP2", "C7", "COL14A1", "PDGFRA", "IGFBP7", "PAMR1"),
    FBN1_MFAP5 = c("FBN1", "MFAP5", "ITGA11", "SCARA5", "FNDC1", "HMCN2"),
    CLDN1_stromal = c("CLDN1", "SLC2A1", "TENM2", "COL1A2", "DCN", "MFAP5")
  ),
  Myeloid_DC = list(
    F13A1_CD163 = c("F13A1", "CD163", "CD163L1", "MS4A4A", "MRC1"),
    TIMD4_MARCO = c("TIMD4", "MARCO", "VSIG4", "SLC11A1", "FCGR3A"),
    NLRP3_C5AR1 = c("NLRP3", "C5AR1", "PLAUR", "SLC16A10", "TFRC"),
    FCN1_CLEC7A = c("FCN1", "CLEC7A", "ITGAX", "LYZ", "CLEC12A")
  )
)

safe_z <- function(x) {
  s <- sd(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) return(rep(0, length(x)))
  as.numeric((x - mean(x, na.rm = TRUE)) / s)
}

save_plot <- function(p, stem, width, height, fig_dir) {
  ggsave(file.path(fig_dir, paste0(stem, ".svg")), p, width = width, height = height, bg = "white")
  ggsave(file.path(fig_dir, paste0(stem, ".png")), p, width = width, height = height, dpi = 400, bg = "white")
}

ora <- function(markers_dt, msig, collection_name, universe) {
  set_dt <- unique(as.data.table(msig)[
    gene_symbol %chin% universe, .(gs_name, gene = gene_symbol)
  ])
  set_size <- set_dt[, .(set_size = uniqueN(gene)), by = gs_name][
    set_size >= 10 & set_size <= 500
  ]
  set_dt <- set_dt[gs_name %chin% set_size$gs_name]
  mk <- markers_dt[
    p_val_adj < 0.05 & avg_log2FC > 0.25,
    head(.SD[order(-avg_log2FC)], 300),
    by = stage19_subcluster
  ][, .(stage19_subcluster, gene)]
  mk <- unique(mk[gene %chin% universe])
  marker_n <- mk[, .(marker_n = uniqueN(gene)), by = stage19_subcluster]
  hits <- merge(mk, set_dt, by = "gene", allow.cartesian = TRUE)
  if (!nrow(hits)) return(data.table())
  out <- hits[, .(
    overlap = uniqueN(gene),
    overlap_genes = paste(sort(unique(gene)), collapse = ";")
  ), by = .(stage19_subcluster, gs_name)]
  out <- merge(out, set_size, by = "gs_name")
  out <- merge(out, marker_n, by = "stage19_subcluster")
  out[, p_value := phyper(
    overlap - 1, set_size, length(universe) - set_size, marker_n,
    lower.tail = FALSE
  )]
  out[, FDR := p.adjust(p_value, "BH"), by = stage19_subcluster]
  out[, collection := collection_name]
  setorder(out, stage19_subcluster, FDR, -overlap)
  out
}

cat("Loading independent Stage 18 object:", IN_OBJ, "\n")
source_obj <- readRDS(IN_OBJ)
DefaultAssay(source_obj) <- "RNA"
if (!"stage18_cluster" %in% colnames(source_obj[[]])) {
  stop("stage18_cluster is absent from source object")
}

core_manifest <- list()
marker_files <- list()
for (lineage in names(lineage_clusters)) {
  cat("Processing", DATASET, lineage, "\n")
  out_dir <- file.path(OUT_ROOT, lineage)
  fig_dir <- file.path(out_dir, "figures")
  obj_dir <- file.path(OBJ_ROOT, lineage)
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(obj_dir, recursive = TRUE, showWarnings = FALSE)

  keep_clusters <- lineage_clusters[[lineage]]
  cells <- colnames(source_obj)[
    as.character(source_obj$stage18_cluster) %chin% keep_clusters
  ]
  if (length(cells) < 200) stop("Too few cells for ", DATASET, " ", lineage)
  counts <- LayerData(source_obj[["RNA"]], layer = "counts")[, cells, drop = FALSE]
  counts <- counts[Matrix::rowSums(counts) > 0, , drop = FALSE]
  fwrite(
    data.table(gene = rownames(counts)),
    file.path(out_dir, "stage19_lineage_gene_universe_v1.csv")
  )
  meta <- source_obj[[]][cells, , drop = FALSE]
  meta$stage19_parent_cluster <- as.character(meta$stage18_cluster)
  meta$stage19_parent_label <- unname(parent_labels[meta$stage19_parent_cluster])
  meta$stage19_lineage <- lineage

  obj <- CreateSeuratObject(
    counts = counts, meta.data = meta, min.cells = 0, min.features = 0,
    project = paste(DATASET, lineage, sep = "_")
  )
  rm(counts, meta)
  gc(verbose = FALSE)
  DefaultAssay(obj) <- "RNA"
  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- FindVariableFeatures(
    obj, selection.method = "vst",
    nfeatures = min(3000L, nrow(obj)), verbose = FALSE
  )
  obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
  obj <- RunPCA(
    obj, features = VariableFeatures(obj), npcs = N_DIMS,
    seed.use = SEED, verbose = FALSE
  )
  dims_use <- seq_len(min(N_DIMS, ncol(Embeddings(obj, "pca"))))
  k_use <- min(GRAPH_K, ncol(obj) - 1L)
  obj <- FindNeighbors(
    obj, reduction = "pca", dims = dims_use, k.param = k_use,
    verbose = FALSE
  )
  for (res in RESOLUTIONS) {
    nm <- paste0("stage19_clusters_res", gsub("\\.", "p", as.character(res)))
    obj <- FindClusters(
      obj, resolution = res, cluster.name = nm,
      random.seed = SEED, verbose = FALSE
    )
  }
  main_res <- if (ncol(obj) < 3000) 0.4 else 0.6
  main_col <- paste0(
    "stage19_clusters_res", gsub("\\.", "p", as.character(main_res))
  )
  obj$stage19_subcluster <- as.character(obj[[main_col]][, 1])
  Idents(obj) <- obj$stage19_subcluster
  obj <- RunUMAP(
    obj, reduction = "pca", dims = dims_use,
    n.neighbors = min(UMAP_K, ncol(obj) - 1L), min.dist = 0.1,
    seed.use = SEED, reduction.name = "umap", verbose = FALSE
  )

  data_mat <- LayerData(obj[["RNA"]], layer = "data")
  count_mat <- LayerData(obj[["RNA"]], layer = "counts")
  module_defs <- modules[[lineage]]
  module_cell <- data.table(
    cell = colnames(obj),
    sample_id = as.character(obj$stage18_sample_id),
    parent_cluster = as.character(obj$stage19_parent_cluster),
    parent_label = as.character(obj$stage19_parent_label),
    stage19_subcluster = as.character(obj$stage19_subcluster)
  )
  module_gene_rows <- list()
  for (module_name in names(module_defs)) {
    requested <- module_defs[[module_name]]
    present <- requested[requested %chin% rownames(obj)]
    if (!length(present)) next
    mean_expr <- as.numeric(Matrix::colMeans(data_mat[present, , drop = FALSE]))
    detected_fraction <- as.numeric(
      Matrix::colMeans(count_mat[present, , drop = FALSE] > 0)
    )
    score_col <- paste0("module_", module_name, "_mean_logexpr")
    detect_col <- paste0("module_", module_name, "_detected_fraction")
    z_col <- paste0("module_", module_name, "_z")
    module_cell[, (score_col) := mean_expr]
    module_cell[, (detect_col) := detected_fraction]
    module_cell[, (z_col) := safe_z(mean_expr)]
    obj[[z_col]] <- safe_z(mean_expr)
    module_gene_rows[[module_name]] <- rbindlist(lapply(
      sort(unique(as.character(obj$stage19_subcluster))),
      function(cl) {
        cl_cells <- colnames(obj)[as.character(obj$stage19_subcluster) == cl]
        data.table(
          module = module_name,
          requested_gene = requested,
          gene_present = requested %chin% rownames(obj),
          stage19_subcluster = cl,
          percent_expressed_raw_count = vapply(requested, function(gene) {
            if (!gene %chin% rownames(obj)) return(NA_real_)
            mean(count_mat[gene, cl_cells, drop = TRUE] > 0) * 100
          }, numeric(1))
        )
      }
    ))
  }
  fwrite(module_cell, file.path(out_dir, "stage19_module_scores_by_cell_v1.csv"))
  module_gene <- rbindlist(module_gene_rows, use.names = TRUE, fill = TRUE)
  fwrite(
    module_gene,
    file.path(out_dir, "stage19_module_gene_detection_by_subcluster_v1.csv")
  )
  score_cols <- grep("_mean_logexpr$|_detected_fraction$|_z$", names(module_cell), value = TRUE)
  module_subcluster_long <- rbindlist(lapply(score_cols, function(metric_name) {
    out <- module_cell[, .(
      mean = mean(get(metric_name), na.rm = TRUE),
      median = median(get(metric_name), na.rm = TRUE),
      q25 = as.numeric(quantile(get(metric_name), 0.25, na.rm = TRUE)),
      q75 = as.numeric(quantile(get(metric_name), 0.75, na.rm = TRUE))
    ), by = stage19_subcluster]
    out[, metric := metric_name]
    out
  }), use.names = TRUE, fill = TRUE)
  setcolorder(
    module_subcluster_long,
    c("stage19_subcluster", "metric", "mean", "median", "q25", "q75")
  )
  fwrite(
    module_subcluster_long,
    file.path(out_dir, "stage19_module_summary_by_subcluster_v1.csv")
  )
  module_sample <- module_cell[, lapply(.SD, mean, na.rm = TRUE), by = sample_id, .SDcols = score_cols]
  fwrite(
    module_sample,
    file.path(out_dir, "stage19_module_summary_by_sample_v1.csv")
  )

  cluster_sizes <- as.data.table(table(
    stage19_subcluster = obj$stage19_subcluster
  ))
  setnames(cluster_sizes, "N", "nuclei")
  sample_cluster <- as.data.table(table(
    sample_id = obj$stage18_sample_id,
    stage19_subcluster = obj$stage19_subcluster
  ))
  setnames(sample_cluster, "N", "nuclei")
  sample_cluster[, cluster_total := sum(nuclei), by = stage19_subcluster]
  sample_cluster[, fraction_of_subcluster := nuclei / cluster_total]
  sample_support <- sample_cluster[, .(
    samples_with_cells = sum(nuclei > 0),
    samples_ge_1pct_subcluster = sum(fraction_of_subcluster >= 0.01),
    dominant_sample_fraction = max(fraction_of_subcluster)
  ), by = stage19_subcluster]
  fwrite(cluster_sizes, file.path(out_dir, "stage19_subcluster_sizes_v1.csv"))
  fwrite(
    sample_cluster,
    file.path(out_dir, "stage19_subcluster_sample_composition_v1.csv")
  )
  fwrite(
    sample_support,
    file.path(out_dir, "stage19_subcluster_sample_support_v1.csv")
  )

  cat("Running markers for", DATASET, lineage, "\n")
  markers <- as.data.table(FindAllMarkers(
    obj, assay = "RNA", slot = "data", only.pos = TRUE,
    test.use = "wilcox", min.pct = 0.10, logfc.threshold = 0.25,
    max.cells.per.ident = 5000, random.seed = SEED, verbose = TRUE
  ))
  gene_col <- intersect(c("gene", "features"), names(markers))[1]
  if (is.na(gene_col)) stop("Marker table lacks gene column")
  if (gene_col != "gene") setnames(markers, gene_col, "gene")
  setnames(markers, "cluster", "stage19_subcluster")
  fwrite(markers, file.path(out_dir, "stage19_subcluster_markers_all_v1.csv"))
  top_markers <- markers[
    order(stage19_subcluster, p_val_adj, -avg_log2FC),
    head(.SD, 50),
    by = stage19_subcluster
  ]
  fwrite(
    top_markers,
    file.path(out_dir, "stage19_subcluster_markers_top50_v1.csv")
  )
  marker_files[[lineage]] <- markers

  emb <- as.data.table(Embeddings(obj, "umap"), keep.rownames = "cell")
  setnames(emb, names(emb)[2:3], c("UMAP_1", "UMAP_2"))
  emb[, `:=`(
    stage19_subcluster = as.character(obj$stage19_subcluster[cell]),
    sample_id = as.character(obj$stage18_sample_id[cell]),
    parent_label = as.character(obj$stage19_parent_label[cell])
  )]
  fwrite(emb, file.path(out_dir, "stage19_umap_coordinates_v1.csv"))

  plot_theme <- theme_classic(base_family = "Arial", base_size = 10) +
    theme(
      axis.title = element_text(face = "bold"),
      plot.title = element_text(face = "bold"),
      legend.text = element_text(size = 8)
    )
  p_cluster <- DimPlot(
    obj, reduction = "umap", group.by = "stage19_subcluster",
    label = TRUE, repel = TRUE, pt.size = POINT_SIZE, raster = TRUE
  ) + ggtitle(paste(DATASET, lineage, "independent subclusters")) + plot_theme
  save_plot(p_cluster, "stage19_umap_by_subcluster_v1", 7.5, 6.2, fig_dir)

  p_parent <- DimPlot(
    obj, reduction = "umap", group.by = "stage19_parent_label",
    pt.size = POINT_SIZE, raster = TRUE
  ) + ggtitle(paste(DATASET, lineage, "Stage 18 parent clusters")) + plot_theme
  save_plot(p_parent, "stage19_umap_by_parent_cluster_v1", 9.0, 6.2, fig_dir)

  p_sample <- DimPlot(
    obj, reduction = "umap", group.by = "stage18_sample_id",
    pt.size = POINT_SIZE, raster = TRUE
  ) + ggtitle(paste(DATASET, lineage, "sample distribution")) + plot_theme
  save_plot(p_sample, "stage19_umap_by_sample_v1", 9.0, 6.2, fig_dir)

  z_cols <- grep("^module_.*_z$", colnames(obj[[]]), value = TRUE)
  if (length(z_cols)) {
    p_module <- FeaturePlot(
      obj, features = z_cols, reduction = "umap",
      min.cutoff = "q05", max.cutoff = "q95",
      pt.size = POINT_SIZE, raster = TRUE, ncol = 2,
      order = TRUE
    ) & scale_color_gradientn(colors = c("#2166AC", "#F7F7F7", "#B2182B")) &
      theme_classic(base_family = "Arial", base_size = 9)
    save_plot(p_module, "stage19_umap_module_scores_v1", 10.0, 8.0, fig_dir)
  }

  obj[["RNA"]] <- tryCatch({
    assay_obj <- obj[["RNA"]]
    LayerData(assay_obj, layer = "scale.data") <- NULL
    assay_obj
  }, error = function(e) obj[["RNA"]])
  obj@misc$stage19_independent_lineage <- list(
    dataset = DATASET, lineage = lineage,
    no_cross_dataset_integration = TRUE,
    parent_stage18_clusters = keep_clusters,
    graph_k = k_use, umap_neighbors = min(UMAP_K, ncol(obj) - 1L),
    umap_min_dist = 0.1, pca_dims = dims_use,
    main_resolution = main_res, seed = SEED
  )
  obj_path <- file.path(
    obj_dir,
    paste0("stage19_", DATASET, "_", lineage, "_independent_v1.seurat.rds")
  )
  if (SAVE_OBJECTS) {
    saveRDS(obj, obj_path, compress = TRUE)
  } else {
    obj_path <- NA_character_
  }
  core_manifest[[lineage]] <- data.table(
    dataset = DATASET,
    lineage = lineage,
    nuclei = ncol(obj),
    genes = nrow(obj),
    parent_clusters = paste(keep_clusters, collapse = ";"),
    main_resolution = main_res,
    subclusters = uniqueN(obj$stage19_subcluster),
    object_path = obj_path
  )
  rm(obj, data_mat, count_mat, module_cell, module_gene, markers, top_markers, emb)
  gc(verbose = FALSE)
}

manifest <- rbindlist(core_manifest)
fwrite(manifest, file.path(OUT_ROOT, "stage19_lineage_run_manifest_v1.csv"))
cat("All core lineage objects saved before MSigDB enrichment.\n")

cat("Loading MSigDB collections once for all lineages.\n")
c8 <- msigdbr(species = "Homo sapiens", collection = "C8")
hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
cp <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP")
gobp <- msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")
for (lineage in names(marker_files)) {
  out_dir <- file.path(OUT_ROOT, lineage)
  universe <- fread(
    file.path(out_dir, "stage19_lineage_gene_universe_v1.csv")
  )$gene
  markers <- marker_files[[lineage]]
  enrich <- rbindlist(list(
    ora(markers, c8, "C8_cell_type_signatures", universe),
    ora(markers, hallmark, "H_hallmark", universe),
    ora(markers, cp, "C2_CP_canonical_pathways", universe),
    ora(markers, gobp, "C5_GO_BP", universe)
  ), fill = TRUE)
  fwrite(
    enrich,
    file.path(out_dir, "stage19_msigdb_subcluster_enrichment_all_v1.csv")
  )
  fwrite(
    enrich[FDR < 0.05, head(.SD, 20), by = .(collection, stage19_subcluster)],
    file.path(out_dir, "stage19_msigdb_subcluster_enrichment_top20_v1.csv")
  )
}

writeLines(c(
  paste0("# Stage 19 ", DATASET, " independent lineage reanalysis v1"),
  "",
  paste0("- Dataset: ", DATASET),
  "- CAP and GSE184687 were not merged or integrated.",
  "- Each lineage rebuilt its own variable features, PCA, kNN graph, UMAP and subclusters.",
  "- Module outputs are within-dataset expression-support audits, not label transfer.",
  "- Pseudotime was not run at this stage.",
  paste0("- Completed lineages: ", paste(names(lineage_clusters), collapse = ", "), ".")
), file.path(OUT_ROOT, "stage19_independent_lineage_reanalysis_report_v1.md"))
cat("Completed Stage 19 for", DATASET, "\n")
