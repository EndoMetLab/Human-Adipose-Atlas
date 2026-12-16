ROOT <- Sys.getenv("SCRNA_ROOT", unset = "./work/server")
PROJECT_LIB <- file.path(ROOT, "r_libs/stage1_stage2_v1")
if (dir.exists(PROJECT_LIB)) .libPaths(c(PROJECT_LIB, .libPaths()))

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(SeuratObject)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(scuttle)
  library(celda)
  library(scDblFinder)
  library(BiocParallel)
  library(data.table)
})

IN_RES_DIR <- file.path(ROOT, "results/count_extraction_v1")
OUT_RES_DIR <- file.path(ROOT, "results/stage1_stage2_adaptive_qc_decontx_scdblfinder_v1")
OUT_OBJ_DIR <- file.path(ROOT, "objects/stage1_stage2_adaptive_qc_decontx_scdblfinder_v1")
FIG_DIR <- file.path(OUT_RES_DIR, "figures")
dir.create(OUT_RES_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_OBJ_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(OUT_RES_DIR, "stage1_stage2_adaptive_qc_decontx_scdblfinder_v1.log")
sink(log_file, split = TRUE)
on.exit(sink(), add = TRUE)

cat("stage1_stage2_adaptive_qc_decontx_scdblfinder_v1\n")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n")
cat("ROOT:", ROOT, "\n")
cat("PROJECT_LIB:", PROJECT_LIB, "\n")
cat(".libPaths:", paste(.libPaths(), collapse = " | "), "\n")
cat("No downsampling will be performed.\n\n")

required_pkgs <- c("celda", "scDblFinder", "SingleCellExperiment", "scuttle", "BiocParallel")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("Missing required Stage 2 packages: ", paste(missing_pkgs, collapse = ", "))
}

safe_name <- function(x) {
  x <- as.character(x)
  x <- gsub("[^A-Za-z0-9_.-]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  ifelse(is.na(x) | nchar(x) == 0, "unknown", x)
}

get_counts <- function(obj) {
  DefaultAssay(obj) <- "RNA"
  mat <- tryCatch(
    GetAssayData(obj, assay = "RNA", layer = "counts"),
    error = function(e) GetAssayData(obj, assay = "RNA", slot = "counts")
  )
  if (!inherits(mat, "dgCMatrix")) mat <- as(mat, "dgCMatrix")
  mat
}

mad_bounds <- function(x, nmads = 3, lower = TRUE, upper = TRUE) {
  x <- as.numeric(x)
  finite <- is.finite(x)
  x_f <- x[finite]
  if (length(x_f) == 0) {
    return(list(median = NA_real_, mad = NA_real_, lower = NA_real_, upper = NA_real_))
  }
  med <- stats::median(x_f, na.rm = TRUE)
  mad_val <- stats::mad(x_f, center = med, constant = 1.4826, na.rm = TRUE)
  if (!is.finite(mad_val) || mad_val == 0) {
    lo <- if (lower) as.numeric(stats::quantile(x_f, probs = 0.01, na.rm = TRUE, names = FALSE)) else NA_real_
    hi <- if (upper) as.numeric(stats::quantile(x_f, probs = 0.99, na.rm = TRUE, names = FALSE)) else NA_real_
  } else {
    lo <- if (lower) med - nmads * mad_val else NA_real_
    hi <- if (upper) med + nmads * mad_val else NA_real_
  }
  list(median = med, mad = mad_val, lower = lo, upper = hi)
}

calc_qc <- function(counts, feature_table = NULL, nmads = 3) {
  n_count <- Matrix::colSums(counts)
  n_feature <- Matrix::colSums(counts > 0)

  gene_label <- rownames(counts)
  if (!is.null(feature_table) && nrow(feature_table) > 0 &&
      all(c("original_feature_id", "gene_symbol") %in% colnames(feature_table))) {
    idx <- match(rownames(counts), feature_table$original_feature_id)
    mapped <- as.character(feature_table$gene_symbol[idx])
    gene_label[!is.na(mapped) & nzchar(mapped)] <- mapped[!is.na(mapped) & nzchar(mapped)]
  }

  mt_features <- grepl("^MT-", gene_label, ignore.case = FALSE) |
    grepl("^mt-", gene_label, ignore.case = FALSE)
  mt_count <- if (any(mt_features)) Matrix::colSums(counts[mt_features, , drop = FALSE]) else rep(NA_real_, ncol(counts))
  percent_mt <- if (any(mt_features)) as.numeric(mt_count / pmax(n_count, 1) * 100) else rep(NA_real_, ncol(counts))

  log_count <- log10(as.numeric(n_count) + 1)
  log_feature <- log10(as.numeric(n_feature) + 1)
  count_bounds <- mad_bounds(log_count, nmads = nmads, lower = TRUE, upper = TRUE)
  feature_bounds <- mad_bounds(log_feature, nmads = nmads, lower = TRUE, upper = TRUE)
  mt_bounds <- if (any(mt_features) && any(is.finite(percent_mt))) {
    mad_bounds(percent_mt, nmads = nmads, lower = FALSE, upper = TRUE)
  } else {
    list(median = NA_real_, mad = NA_real_, lower = NA_real_, upper = NA_real_)
  }

  min_n_count <- max(0, 10^count_bounds$lower - 1)
  min_n_feature <- max(0, 10^feature_bounds$lower - 1)
  max_n_count_flag <- 10^count_bounds$upper - 1
  max_n_feature_flag <- 10^feature_bounds$upper - 1
  max_percent_mt <- mt_bounds$upper

  low_n_count <- as.numeric(n_count) < min_n_count
  low_n_feature <- as.numeric(n_feature) < min_n_feature
  high_n_count_flag <- as.numeric(n_count) > max_n_count_flag
  high_n_feature_flag <- as.numeric(n_feature) > max_n_feature_flag
  high_percent_mt <- if (is.finite(max_percent_mt) && max_percent_mt > 0) {
    percent_mt > max_percent_mt
  } else {
    rep(FALSE, ncol(counts))
  }

  qc_pass <- !(low_n_count | low_n_feature | high_percent_mt)

  list(
    metrics = data.table(
      cell_id = colnames(counts),
      nCount_RNA_fresh = as.numeric(n_count),
      nFeature_RNA_fresh = as.numeric(n_feature),
      percent_mt_fresh = as.numeric(percent_mt),
      low_nCount_mad = low_n_count,
      low_nFeature_mad = low_n_feature,
      high_percent_mt_mad = high_percent_mt,
      high_nCount_mad_flag_only = high_n_count_flag,
      high_nFeature_mad_flag_only = high_n_feature_flag,
      qc_pass_stage1 = qc_pass
    ),
    thresholds = list(
      mt_features_n = sum(mt_features),
      nCount_log10_median = count_bounds$median,
      nCount_log10_mad = count_bounds$mad,
      nFeature_log10_median = feature_bounds$median,
      nFeature_log10_mad = feature_bounds$mad,
      percent_mt_median = mt_bounds$median,
      percent_mt_mad = mt_bounds$mad,
      min_nCount_RNA = min_n_count,
      min_nFeature_RNA = min_n_feature,
      max_percent_mt = max_percent_mt,
      high_nCount_flag_threshold = max_n_count_flag,
      high_nFeature_flag_threshold = max_n_feature_flag
    )
  )
}

read_feature_table <- function(accession_safe) {
  path <- file.path(IN_RES_DIR, paste0(accession_safe, "_feature_table_v1.csv"))
  if (!file.exists(path)) return(NULL)
  fread(path)
}

get_decontx_counts <- function(sce) {
  if ("decontXcounts" %in% SummarizedExperiment::assayNames(sce)) {
    return(SummarizedExperiment::assay(sce, "decontXcounts"))
  }
  NULL
}

clear_seurat_derived_slots <- function(obj) {
  VariableFeatures(obj) <- character()
  obj@reductions <- list()
  obj@graphs <- list()
  obj@neighbors <- list()
  obj@commands <- list()
  obj@tools <- list()
  obj
}

manifest_files <- list.files(IN_RES_DIR, pattern = "_split_object_manifest_v1\\.csv$", full.names = TRUE)
if (length(manifest_files) == 0) stop("No split object manifests found in ", IN_RES_DIR)
manifest <- rbindlist(lapply(manifest_files, fread), fill = TRUE)
manifest <- manifest[order(accession_safe, split_id)]
fwrite(manifest, file.path(OUT_RES_DIR, "stage1_stage2_input_manifest_v1.csv"))

cat("Input split objects:", nrow(manifest), "\n")
cat("Input cells:", sum(as.integer(manifest$cells)), "\n\n")

cell_metrics_paths <- character()
summary_rows <- list()
threshold_rows <- list()

set.seed(20260614)

for (i in seq_len(nrow(manifest))) {
  row <- manifest[i]
  accession <- row$accession
  accession_safe <- row$accession_safe
  split_id <- row$split_id
  split_safe <- safe_name(split_id)
  object_path <- row$object_path
  sample_label <- paste(accession_safe, split_safe, sep = "__")

  cat("\n[", i, "/", nrow(manifest), "] ", sample_label, "\n", sep = "")
  cat("Object:", object_path, "\n")

  status <- "started"
  error_message <- ""
  decontx_status <- "not_started"
  scdbl_status <- "not_started"
  sce_path <- ""
  seurat_path <- ""
  metrics_path <- file.path(OUT_RES_DIR, paste0(sample_label, "_cell_metrics_stage1_stage2_v1.csv"))
  out_dataset_dir <- file.path(OUT_OBJ_DIR, accession_safe)
  dir.create(out_dataset_dir, recursive = TRUE, showWarnings = FALSE)

  tryCatch({
    obj <- readRDS(object_path)
    counts <- get_counts(obj)
    feature_table <- read_feature_table(accession_safe)
    qc <- calc_qc(counts, feature_table = feature_table, nmads = 3)
    metrics <- qc$metrics

    # Safety valve: keep the adaptive MAD logic, but if an unusual sample would lose
    # more than half of cells, relax only the QC-fragment thresholds to 5 MADs.
    qc_relaxed <- FALSE
    if (mean(metrics$qc_pass_stage1) < 0.5 && ncol(counts) >= 100) {
      cat("QC pass fraction below 50%; relaxing to 5 MADs for this sample\n")
      qc <- calc_qc(counts, feature_table = feature_table, nmads = 5)
      metrics <- qc$metrics
      qc_relaxed <- TRUE
    }

    keep <- metrics$cell_id[metrics$qc_pass_stage1]
    counts_qc <- counts[, keep, drop = FALSE]
    meta <- obj@meta.data[keep, , drop = FALSE]
    meta$stage1_qc_pass <- TRUE
    meta$stage1_qc_nmads <- if (qc_relaxed) 5 else 3
    meta$stage1_qc_relaxed <- qc_relaxed
    rownames(meta) <- keep

    metrics[, accession := accession]
    metrics[, accession_safe := accession_safe]
    metrics[, split_id := split_id]
    metrics[, sample_label := sample_label]
    setcolorder(metrics, c("accession", "accession_safe", "split_id", "sample_label", "cell_id"))

    sce <- SingleCellExperiment::SingleCellExperiment(
      assays = list(counts = counts_qc),
      colData = S4Vectors::DataFrame(meta)
    )

    decontx_error <- ""
    sce <- tryCatch({
      decontx_status <<- "running"
      ans <- celda::decontX(sce, verbose = FALSE)
      decontx_status <<- "success"
      ans
    }, error = function(e) {
      decontx_status <<- "failed"
      decontx_error <<- conditionMessage(e)
      sce
    })

    scdbl_error <- ""
    sce <- tryCatch({
      scdbl_status <<- "running"
      ans <- scDblFinder::scDblFinder(
        sce,
        BPPARAM = BiocParallel::SerialParam()
      )
      scdbl_status <<- "success"
      ans
    }, error = function(e) {
      scdbl_status <<- "failed"
      scdbl_error <<- conditionMessage(e)
      sce
    })

    cd <- as.data.frame(SummarizedExperiment::colData(sce))
    cd$cell_id <- rownames(cd)
    add_cols <- setdiff(colnames(cd), colnames(metrics))
    if (length(add_cols) > 0) {
      metrics <- merge(
        metrics,
        as.data.table(cd[, c("cell_id", add_cols), drop = FALSE]),
        by = "cell_id",
        all.x = TRUE,
        sort = FALSE
      )
    }
    metrics[, qc_retained_for_stage2 := cell_id %in% keep]
    fwrite(metrics, metrics_path)
    cell_metrics_paths <- c(cell_metrics_paths, metrics_path)

    sce@metadata$stage1_stage2_v1 <- list(
      accession = accession,
      accession_safe = accession_safe,
      split_id = split_id,
      sample_label = sample_label,
      input_object_path = object_path,
      qc_nmads = if (qc_relaxed) 5 else 3,
      qc_relaxed = qc_relaxed,
      no_downsampling_performed = TRUE,
      decontx_status = decontx_status,
      decontx_error = decontx_error,
      scDblFinder_status = scdbl_status,
      scDblFinder_error = scdbl_error
    )
    sce_path <- file.path(out_dataset_dir, paste0(sample_label, "_stage1_qc_stage2_decontx_scdblfinder_v1.sce.rds"))
    saveRDS(sce, sce_path, compress = "gzip")

    out_meta <- as.data.frame(SummarizedExperiment::colData(sce))
    rownames(out_meta) <- colnames(counts_qc)
    obj_out <- CreateSeuratObject(
      counts = counts_qc,
      project = sample_label,
      min.cells = 0,
      min.features = 0,
      meta.data = out_meta
    )
    decontx_counts <- get_decontx_counts(sce)
    if (!is.null(decontx_counts)) {
      decontx_counts <- decontx_counts[, colnames(obj_out), drop = FALSE]
      add_decontx <- tryCatch({
        obj_out[["decontX"]] <- CreateAssayObject(counts = decontx_counts)
        TRUE
      }, error = function(e) {
        obj_out@misc$decontX_assay_add_error <- conditionMessage(e)
        FALSE
      })
      obj_out@misc$decontX_assay_added <- add_decontx
    } else {
      obj_out@misc$decontX_assay_added <- FALSE
    }
    obj_out <- clear_seurat_derived_slots(obj_out)
    obj_out@misc$stage1_stage2_v1 <- sce@metadata$stage1_stage2_v1
    seurat_path <- file.path(out_dataset_dir, paste0(sample_label, "_stage1_qc_stage2_decontx_scdblfinder_v1.seurat.rds"))
    saveRDS(obj_out, seurat_path, compress = "gzip")

    scdbl_class <- if ("scDblFinder.class" %in% colnames(cd)) cd$scDblFinder.class else rep(NA_character_, nrow(cd))
    scdbl_score <- if ("scDblFinder.score" %in% colnames(cd)) as.numeric(cd$scDblFinder.score) else rep(NA_real_, nrow(cd))
    decontx_contam <- if ("decontX_contamination" %in% colnames(cd)) as.numeric(cd$decontX_contamination) else rep(NA_real_, nrow(cd))

    th <- qc$thresholds
    threshold_rows[[length(threshold_rows) + 1]] <- data.table(
      accession = accession,
      accession_safe = accession_safe,
      split_id = split_id,
      sample_label = sample_label,
      qc_nmads = if (qc_relaxed) 5 else 3,
      qc_relaxed = qc_relaxed,
      mt_features_n = th$mt_features_n,
      nCount_log10_median = th$nCount_log10_median,
      nCount_log10_mad = th$nCount_log10_mad,
      nFeature_log10_median = th$nFeature_log10_median,
      nFeature_log10_mad = th$nFeature_log10_mad,
      percent_mt_median = th$percent_mt_median,
      percent_mt_mad = th$percent_mt_mad,
      min_nCount_RNA = th$min_nCount_RNA,
      min_nFeature_RNA = th$min_nFeature_RNA,
      max_percent_mt = th$max_percent_mt,
      high_nCount_flag_threshold = th$high_nCount_flag_threshold,
      high_nFeature_flag_threshold = th$high_nFeature_flag_threshold
    )

    summary_rows[[length(summary_rows) + 1]] <- data.table(
      accession = accession,
      accession_safe = accession_safe,
      split_id = split_id,
      sample_label = sample_label,
      input_cells = ncol(counts),
      qc_pass_cells = ncol(counts_qc),
      qc_removed_cells = ncol(counts) - ncol(counts_qc),
      qc_pass_fraction = ncol(counts_qc) / ncol(counts),
      low_nCount_cells = sum(metrics$low_nCount_mad, na.rm = TRUE),
      low_nFeature_cells = sum(metrics$low_nFeature_mad, na.rm = TRUE),
      high_percent_mt_cells = sum(metrics$high_percent_mt_mad, na.rm = TRUE),
      high_nCount_flag_only_cells = sum(metrics$high_nCount_mad_flag_only, na.rm = TRUE),
      high_nFeature_flag_only_cells = sum(metrics$high_nFeature_mad_flag_only, na.rm = TRUE),
      decontx_status = decontx_status,
      decontx_error = decontx_error,
      decontx_contamination_median = stats::median(decontx_contam, na.rm = TRUE),
      decontx_contamination_p90 = as.numeric(stats::quantile(decontx_contam, 0.90, na.rm = TRUE, names = FALSE)),
      decontx_contamination_mean = mean(decontx_contam, na.rm = TRUE),
      scDblFinder_status = scdbl_status,
      scDblFinder_error = scdbl_error,
      scDblFinder_score_median = stats::median(scdbl_score, na.rm = TRUE),
      scDblFinder_score_p90 = as.numeric(stats::quantile(scdbl_score, 0.90, na.rm = TRUE, names = FALSE)),
      scDblFinder_doublet_calls = sum(scdbl_class == "doublet", na.rm = TRUE),
      scDblFinder_doublet_rate = mean(scdbl_class == "doublet", na.rm = TRUE),
      sce_path = sce_path,
      seurat_path = seurat_path,
      cell_metrics_path = metrics_path
    )

    status <- "success"
    rm(obj, counts, counts_qc, sce, obj_out, metrics, cd)
    gc()
  }, error = function(e) {
    status <<- "failed"
    error_message <<- conditionMessage(e)
    cat("FAILED:", error_message, "\n")
    summary_rows[[length(summary_rows) + 1]] <<- data.table(
      accession = accession,
      accession_safe = accession_safe,
      split_id = split_id,
      sample_label = sample_label,
      status = status,
      error = error_message,
      decontx_status = decontx_status,
      scDblFinder_status = scdbl_status,
      sce_path = sce_path,
      seurat_path = seurat_path,
      cell_metrics_path = metrics_path
    )
  })

  cat("Status:", status, "\n")
  if (nzchar(error_message)) cat("Error:", error_message, "\n")
  if (length(summary_rows) > 0) {
    fwrite(rbindlist(summary_rows, fill = TRUE), file.path(OUT_RES_DIR, "stage1_stage2_sample_summary_v1.csv"))
  }
  if (length(threshold_rows) > 0) {
    fwrite(rbindlist(threshold_rows, fill = TRUE), file.path(OUT_RES_DIR, "stage1_adaptive_qc_thresholds_v1.csv"))
  }
}

summary_dt <- rbindlist(summary_rows, fill = TRUE)
threshold_dt <- rbindlist(threshold_rows, fill = TRUE)
fwrite(summary_dt, file.path(OUT_RES_DIR, "stage1_stage2_sample_summary_v1.csv"))
fwrite(threshold_dt, file.path(OUT_RES_DIR, "stage1_adaptive_qc_thresholds_v1.csv"))

dataset_summary <- summary_dt[
  ,
  .(
    samples = .N,
    input_cells = sum(input_cells, na.rm = TRUE),
    qc_pass_cells = sum(qc_pass_cells, na.rm = TRUE),
    qc_removed_cells = sum(qc_removed_cells, na.rm = TRUE),
    qc_pass_fraction = sum(qc_pass_cells, na.rm = TRUE) / sum(input_cells, na.rm = TRUE),
    decontx_success_samples = sum(decontx_status == "success", na.rm = TRUE),
    scDblFinder_success_samples = sum(scDblFinder_status == "success", na.rm = TRUE),
    median_decontx_contamination = stats::median(decontx_contamination_median, na.rm = TRUE),
    total_doublet_calls = sum(scDblFinder_doublet_calls, na.rm = TRUE),
    overall_doublet_rate = sum(scDblFinder_doublet_calls, na.rm = TRUE) / sum(qc_pass_cells, na.rm = TRUE)
  ),
  by = .(accession, accession_safe)
]
fwrite(dataset_summary, file.path(OUT_RES_DIR, "stage1_stage2_dataset_summary_v1.csv"))

make_plots <- function(summary_dt, threshold_dt) {
  png(file.path(FIG_DIR, "stage1_qc_retention_by_sample_v1.png"), width = 2400, height = 1200, res = 180)
  op <- par(mar = c(11, 5, 4, 2))
  on.exit(par(op), add = TRUE)
  vals <- summary_dt$qc_pass_fraction
  names(vals) <- summary_dt$sample_label
  bp_cols <- ifelse(summary_dt$accession_safe == "CAP_Jalkanen_2026_2725", "#386cb0", "#7fc97f")
  barplot(vals, las = 2, col = bp_cols, ylim = c(0, 1), ylab = "Stage 1 QC pass fraction", main = "Adaptive MAD QC retention by sample")
  abline(h = seq(0, 1, 0.1), col = "grey90", lwd = 0.6)
  dev.off()

  png(file.path(FIG_DIR, "stage2_decontx_contamination_by_sample_v1.png"), width = 2400, height = 1200, res = 180)
  op <- par(mar = c(11, 5, 4, 2))
  vals <- summary_dt$decontx_contamination_median
  names(vals) <- summary_dt$sample_label
  barplot(vals, las = 2, col = bp_cols, ylab = "Median DecontX contamination", main = "DecontX contamination by sample")
  abline(h = pretty(vals), col = "grey90", lwd = 0.6)
  par(op)
  dev.off()

  png(file.path(FIG_DIR, "stage2_scdblfinder_doublet_rate_by_sample_v1.png"), width = 2400, height = 1200, res = 180)
  op <- par(mar = c(11, 5, 4, 2))
  vals <- summary_dt$scDblFinder_doublet_rate
  names(vals) <- summary_dt$sample_label
  barplot(vals, las = 2, col = bp_cols, ylab = "scDblFinder doublet rate", main = "scDblFinder doublet calls by sample")
  abline(h = pretty(vals), col = "grey90", lwd = 0.6)
  par(op)
  dev.off()
}

tryCatch(make_plots(summary_dt, threshold_dt), error = function(e) {
  cat("Plotting failed:", conditionMessage(e), "\n")
})

cat("\nDataset summary:\n")
print(dataset_summary)
cat("Finished:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n")
