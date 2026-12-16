suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

obj <- readRDS("./SCP2849/ATLAS_seurat.rds")
cts <- GetAssayData(obj, assay = DefaultAssay(obj), layer = "counts")
meta <- obj@meta.data
cat("Meta cols:", paste(colnames(meta), collapse=", "), "\n")
for (col in colnames(meta)) {
  if (is.character(meta[[col]]) || is.factor(meta[[col]])) {
    u <- unique(as.character(meta[[col]]))
    if (length(u) <= 25) cat("  ", col, ":", paste(u, collapse=" | "), "\n")
  }
}

umi <- Matrix::colSums(cts)
nfeat <- Matrix::colSums(cts > 0)
elig <- (umi >= 500) & (nfeat >= 200)

# Match Stage 102 donor_visit table to verify exact lineage column
s102 <- read.csv("./paired_sat_vat_independent_then_integrated_v1/analysis/78_stage102_scp2849_longitudinal_v1/stage102_program_by_donor_visit_v1.csv")
print(head(s102[s102$state_id %in% c("ASC.011", "ADP.005"), ], 10))

# Find which column defines Adipocyte vs Stromal_ASC
lcol <- if ("labels_major" %in% colnames(meta)) "labels_major" else colnames(meta)[sapply(meta, function(x) any(grepl("Adipo", as.character(x))))][1]
dcol <- if ("donor" %in% colnames(meta)) "donor" else "donor_id"
vcol <- "visit"
cat("Using lcol=", lcol, "dcol=", dcol, "vcol=", vcol, "\n")

panels <- list(
  NTN1_PIEZO2 = list(lin = c("FAPs", "ASPCs", "APC", "Stromal", "Fibroblasts", "Preadipocytes"), genes = c("NTN1", "PIEZO2")),
  NTN1_ITGA11_COL1A1 = list(lin = c("FAPs", "ASPCs", "APC", "Stromal", "Fibroblasts", "Preadipocytes"), genes = c("NTN1", "ITGA11", "COL1A1")),
  SAA1_SCD = list(lin = c("Adipocytes", "Adipocyte"), genes = c("SAA1", "SCD")),
  IGF1_PCK1_G0S2_SAA1 = list(lin = c("Adipocytes", "Adipocyte"), genes = c("IGF1", "PCK1", "G0S2", "SAA1")),
  NRCAM_TBX15 = list(lin = c("Adipocytes", "Adipocyte"), genes = c("NRCAM", "TBX15"))
)

exact_p <- function(d) {
  d <- d[abs(d) > 1e-12]
  n <- length(d)
  if (n == 0) return(1.0)
  grid <- as.matrix(expand.grid(rep(list(c(-1, 1)), n)))
  s <- abs(as.vector(grid %*% d))
  mean(s >= abs(sum(d)) - 1e-12)
}

out_rows <- list()
for (nm in names(panels)) {
  p <- panels[[nm]]
  ix <- which(elig & (as.character(meta[[lcol]]) %in% p$lin))
  sub_c <- cts[p$genes, ix, drop = FALSE]
  sub_u <- umi[ix]
  # log1p(CP10K)
  norm_mat <- log1p(t(t(as.matrix(sub_c)) * (1e4 / sub_u)))
  sc <- colMeans(norm_mat)
  df <- data.frame(donor = as.character(meta[[dcol]][ix]), visit = as.character(meta[[vcol]][ix]), sc = sc)
  agg <- aggregate(sc ~ donor + visit, data = df, FUN = function(x) c(m = mean(x), n = length(x)))
  agg_df <- data.frame(donor = agg$donor, visit = agg$visit, value = agg$sc[, "m"], n = agg$sc[, "n"])
  agg_df$program <- nm
  out_rows[[nm]] <- agg_df
  elig_df <- agg_df[agg_df$n >= 20, ]
  v1 <- elig_df[elig_df$visit == "visit1", c("donor", "value")]
  v3 <- elig_df[elig_df$visit == "visit3", c("donor", "value")]
  m <- merge(v1, v3, by = "donor", suffixes = c("_1", "_3"))
  diff <- m$value_3 - m$value_1
  cat(sprintf("%-22s: n=%d, V1=%.4f, V3=%.4f, delta=%+.4f, up=%d/%d, p=%.4g\n",
              nm, nrow(m), mean(m$value_1), mean(m$value_3), mean(diff), sum(diff > 0), nrow(m), exact_p(diff)))
}
all_out <- do.call(rbind, out_rows)
write.csv(all_out, "./scratch/scp2849_new_programs_donor_visit.csv", row.names = FALSE)
