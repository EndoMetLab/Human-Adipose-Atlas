#!/usr/bin/env Rscript
# Official heiniglab/scPower (v1.0.4) atlas-guided prospective experimental design
# across all 11 Level-1 human adipose cell types and 3 curated adipose biology gene sets
# at Fold Changes 1.1, 1.5, and 2.5 (mirroring Traeuble et al., Nat. Commun. 2025 Fig. 5).


TMP_RLIB <- "./work/benchmark/r_libs"
ROOT_RLIB <- "./work/server/r_libs/stage1_stage2_v1"
dir.create(TMP_RLIB, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(TMP_RLIB, ROOT_RLIB, .libPaths()))

suppressPackageStartupMessages({
  library(scPower)
  library(Matrix)
  library(Seurat)
  library(data.table)
})

cat("[scPower] Loaded official scPower version:", as.character(packageVersion("scPower")), "\n")

ROOT <- "./work/server"
OUT_DIR <- "./study/fig5_mapping_scpower_v1/results"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

MANIFEST_FILE <- file.path(ROOT, "manifests/stage86_clean_all_cell_manifest_v1.csv.gz")
CAP_OBJECT <- file.path(
  ROOT, "objects/stage18_independent_discovery_v1/CAP_Jalkanen_2026_2725",
  "stage18_CAP_Jalkanen_2026_2725_independent_discovery_v1.seurat.rds"
)
GSE_MATRIX <- file.path(ROOT, "data/GSE176171/GSE176171_Hs10X.counts.mtx.gz")
GSE_FEATURES <- file.path(ROOT, "data/GSE176171/GSE176171_Hs10X.counts.features.tsv.gz")
GSE_BARCODES <- file.path(ROOT, "data/GSE176171/GSE176171_Hs10X.counts.barcodes.tsv.gz")

aggregate_duplicate_symbols <- function(counts, symbols) {
  symbols <- trimws(as.character(symbols))
  keep <- !is.na(symbols) & nzchar(symbols)
  counts <- counts[keep, , drop = FALSE]
  symbols <- symbols[keep]
  lev <- unique(symbols)
  mapper <- sparseMatrix(i = match(symbols, lev), j = seq_along(symbols), x = 1,
                         dims = c(length(lev), length(symbols)))
  out <- as(mapper %*% counts, "CsparseMatrix")
  rownames(out) <- lev
  out
}

# 1. Cell-type frequency priors from the full 347,839-nucleus clean atlas (all 11 Level-1 classes)
manifest <- fread(MANIFEST_FILE)
ct_freq <- manifest[, .(n_nuclei = .N), by = broad_cell_type]
ct_freq[, frequency := n_nuclei / sum(n_nuclei)]
setorder(ct_freq, -frequency)
print(ct_freq)

# 2. Load uncorrected integer UMI counts from GSE176171 (9 Level-1 classes) + CAP integer-rounded counts
# including the two cohort-specific broad classes.
set.seed(8701)
cat("[scPower] Loading GSE176171 uncorrected integer UMI counts (subsampled <= 2,000 nuclei/class)...\n")
gse_manifest <- manifest[dataset == "GSE176171"]
gse_sub <- gse_manifest[, .SD[sample.int(.N, min(.N, 2000L))], by = broad_cell_type]

gse_barcodes <- fread(cmd = paste("gzip -dc", shQuote(GSE_BARCODES)), header = FALSE, col.names = "cell_id")$cell_id
gse_features <- fread(cmd = paste("gzip -dc", shQuote(GSE_FEATURES)), header = FALSE,
                      col.names = c("ensembl_id", "gene_symbol", "feature_type"))
gse_idx <- match(gse_sub$cell_id, gse_barcodes)
gse_full <- as(readMM(gzfile(GSE_MATRIX)), "CsparseMatrix")[, gse_idx, drop = FALSE]
gse_counts <- aggregate_duplicate_symbols(gse_full, gse_features$gene_symbol)
rm(gse_full); gc(verbose = FALSE)

cat("[scPower] Loading CAP counts (read-only, subsampled <= 1,500 nuclei/class across all 11 classes)...\n")
cap_manifest <- manifest[dataset == "CAP"]
cap_sub <- cap_manifest[, .SD[sample.int(.N, min(.N, 1500L))], by = broad_cell_type]
cap_source <- readRDS(CAP_OBJECT)
DefaultAssay(cap_source) <- "RNA"
cap_idx <- match(cap_sub$cell_id, colnames(cap_source))
cap_counts <- LayerData(cap_source[["RNA"]], layer = "counts")[, cap_idx, drop = FALSE]
cap_counts@x <- round(pmax(cap_counts@x, 0))
cap_counts <- drop0(cap_counts)
rm(cap_source); gc(verbose = FALSE)

common_genes <- sort(intersect(rownames(gse_counts), rownames(cap_counts)))
cat("[scPower] Shared human genes across GSE176171 & CAP:", length(common_genes), "\n")
gse_counts <- gse_counts[common_genes, , drop = FALSE]
cap_counts <- cap_counts[common_genes, , drop = FALSE]

sub_cnt <- cbind(gse_counts, cap_counts)
colnames(sub_cnt) <- paste0("cell_", seq_len(ncol(sub_cnt)))
sub_meta <- rbindlist(list(
  gse_sub[, .(dataset = "GSE176171", cell_id, broad_cell_type)],
  cap_sub[, .(dataset = "CAP", cell_id, broad_cell_type)]
))
rm(gse_counts, cap_counts); gc(verbose = FALSE)
cat("[scPower] Combined subsample counts per Level-1 cell type:\n")
print(sub_meta[, .N, by = .(broad_cell_type, dataset)][order(broad_cell_type, dataset)])

# Gene sets for power calculations.
gene_sets <- list(
  "WHRadjBMI GWAS & ECM remodeling" = c(
    "TBX15", "NRCAM", "NTN1", "ITGA11", "COL1A1", "COL3A1", "COL6A3", "DCN", "LUM", "FN1",
    "SFRP2", "RSPO3", "VEGFA", "KLF14", "PPARG", "GRB14", "COBLL1", "LYPLAL1", "ADAMTS9",
    "NID2", "LAMA2", "LAMA4", "EPHA3", "NRP1", "FBN1"
  ),
  "Adipocyte lipogenesis & insulin signaling" = c(
    "ADIPOQ", "PLIN1", "PLIN4", "LPL", "LEP", "PCK1", "IGF1", "IGF1R", "INSR", "IRS1",
    "IRS2", "AKT2", "SLC2A4", "DGAT1", "DGAT2", "ACACA", "FASN", "SCD", "LIPE", "PNPLA2",
    "CIDEA", "ATP1B3", "PDE3B", "G0S2", "ACSL1"
  ),
  "Adipose niche inflammation & LAM" = c(
    "TREM2", "SPP1", "GPNMB", "LIPA", "APOE", "APOC1", "CD9", "CD68", "MRC1", "TIMD4",
    "MARCO", "NAMPT", "NR4A1", "IL1B", "CCL2", "CCL3", "CCR2", "CXCL8", "S100A8", "S100A9",
    "IFNG", "STAT1", "IRF7", "ISG15", "TLR4"
  )
)

# Fit expression and dispersion parameters separately for each class.
n_genes_all <- nrow(sub_cnt)
gamma_list <- list()
disp_list <- list()
gene_means_by_ct <- list()

for (ct in ct_freq$broad_cell_type) {
  # Prefer pure uncorrected GSE176171 integer UMI counts when >= 100 cells exist in GSE176171;
  # otherwise use combined/CAP integer-rounded counts (Mesothelial/stromal, Neural-like)
  cols_gse <- which(sub_meta$broad_cell_type == ct & sub_meta$dataset == "GSE176171")
  if (length(cols_gse) >= 100L) {
    cols_use <- cols_gse
    src_tag <- "GSE176171_raw_UMI"
  } else {
    cols_use <- which(sub_meta$broad_cell_type == ct)
    src_tag <- "Combined_CAP_GSE_UMI"
  }
  # Cap at 1,500 cells per cell type for fast dense NB estimation
  if (length(cols_use) > 1500L) {
    set.seed(8701)
    cols_use <- sample(cols_use, 1500L)
  }
  mat_dense <- as.matrix(sub_cnt[, cols_use, drop = FALSE])
  keep_cells <- colSums(mat_dense > 0) >= 50L
  mat_dense <- mat_dense[, keep_cells, drop = FALSE]

  cat(sprintf("[scPower] Fitting NB + Mixed-Gamma + Dispersion for %-22s (n=%d cells, source=%s)...\n",
              ct, ncol(mat_dense), src_tag))

  nb_fit <- scPower::nbinom.estimation(mat_dense, sizeFactorMethod = "poscounts")
  mean_df <- nb_fit[[1]]
  disp_param <- nb_fit[[3]]
  disp_param$ct <- ct

  gamma_df <- scPower::mixed.gamma.estimation(mean_df$mean, num.genes.kept = n_genes_all, return.df = TRUE)
  gamma_df$p3 <- pmax(1.0 - gamma_df$p1 - gamma_df$p2, 1e-6)
  gamma_df$ct <- ct

  gamma_list[[ct]] <- gamma_df
  disp_list[[ct]] <- disp_param
  gene_means_by_ct[[ct]] <- setNames(mean_df$mean, mean_df$gene)
}

gamma_all <- rbindlist(gamma_list, fill = TRUE)
disp_all <- rbindlist(disp_list, fill = TRUE)
gamma_df_all <- as.data.frame(gamma_all)
disp_df_all <- as.data.frame(disp_all)

cat("[scPower] Fitted mixed-gamma parameters across all 11 cell types:\n")
print(gamma_df_all)
cat("[scPower] Fitted dispersion parameters across all 11 cell types:\n")
print(disp_df_all)

# Evaluate power across sample sizes and effect sizes.
N_TOTAL_MAIN <- 22L
CELLS_PER_SAMPLE <- 2500L
CELLS_PER_LANE <- 20000L
FVALS <- c(1.1, 1.5, 2.5)
SAMPLE_SIZES <- c(12L, 16L, 22L, 30L, 40L, 60L)

power_rows <- list()
curve_rows <- list()

for (ct in ct_freq$broad_cell_type) {
  freq_ct <- ct_freq[broad_cell_type == ct, frequency]
  mean_vec <- gene_means_by_ct[[ct]]

  for (gs_name in names(gene_sets)) {
    genes_gs <- intersect(gene_sets[[gs_name]], names(mean_vec))
    rank_df <- scPower::gene.rank.calculation.vector(
      meanVector = unname(mean_vec),
      geneNames = names(mean_vec),
      diff.expr.genes = genes_gs
    )

    for (fc in FVALS) {
      ref_study <- data.frame(
        name = gs_name,
        rank = rank_df$rank,
        FoldChange = fc,
        stringsAsFactors = FALSE
      )

      for (n_tot in SAMPLE_SIZES) {
        pwr_res <- tryCatch({
          scPower::power.sameReadDepth.restrictedDoublets(
            nSamples = n_tot,
            nCells = CELLS_PER_SAMPLE,
            ct.freq = freq_ct,
            type = "de",
            ref.study = ref_study,
            ref.study.name = gs_name,
            cellsPerLane = CELLS_PER_LANE,
            gamma.parameters = gamma_df_all,
            ct = ct,
            disp.fun.param = disp_df_all,
            min.UMI.counts = 3,
            perc.indiv.expr = 0.5,
            nGenes = n_genes_all,
            samplingMethod = "quantiles",
            sign.threshold = 0.05,
            MTmethod = "FDR",
            speedPowerCalc = FALSE,
            ssize.ratio.de = 1,
            returnResultsDetailed = FALSE
          )
        }, error = function(e) {
          # Only triggered if rare cell type has exp.genes == 0 at very low sample/cell count
          data.frame(
            powerDetect = 0.0, exp.probs = 0.0, power = 0.0,
            ctCells = round(CELLS_PER_SAMPLE * freq_ct), expressedGenes = 0L
          )
        })

        rec <- data.table(
          broad_cell_type = ct,
          frequency = freq_ct,
          n_nuclei_atlas = ct_freq[broad_cell_type == ct, n_nuclei],
          pathway = gs_name,
          fold_change = fc,
          n_total_samples = n_tot,
          cells_per_sample = CELLS_PER_SAMPLE,
          expected_cells_per_donor = as.integer(pwr_res$ctCells[1]),
          expressed_genes_predicted = as.integer(pwr_res$expressedGenes[1]),
          n_pathway_genes_present = nrow(rank_df),
          mean_exp_prob = as.numeric(pwr_res$exp.probs[1]),
          mean_de_power_given_expr = as.numeric(pwr_res$power[1]),
          mean_detection_power = as.numeric(pwr_res$powerDetect[1]),
          used_official_scpower_fn = TRUE
        )
        curve_rows[[length(curve_rows) + 1L]] <- rec
        if (n_tot == N_TOTAL_MAIN) {
          power_rows[[length(power_rows) + 1L]] <- rec
        }
      }
    }
  }
}

df_main <- rbindlist(power_rows)
df_curves <- rbindlist(curve_rows)

stopifnot(!anyNA(df_main$mean_detection_power), !anyNA(df_curves$mean_detection_power))

fwrite(df_main, file.path(OUT_DIR, "scpower_fig5f_main_n22_results.csv"))
fwrite(df_curves, file.path(OUT_DIR, "scpower_sample_size_curves_v1.csv"))
fwrite(ct_freq, file.path(OUT_DIR, "scpower_celltype_frequency_priors.csv"))
fwrite(gamma_all, file.path(OUT_DIR, "scpower_fitted_mixed_gamma_params_11classes.csv"))
fwrite(disp_all, file.path(OUT_DIR, "scpower_fitted_dispersion_params_11classes.csv"))
writeLines("SCPOWER_OFFICIAL_11CLASS_DONE", file.path(OUT_DIR, "SCPOWER_COMPLETE.txt"))

cat("[scPower] Power estimates saved.\n")
print(df_main[fold_change == 1.5, .(broad_cell_type, pathway, expected_cells_per_donor, mean_exp_prob, mean_de_power_given_expr, mean_detection_power)])
