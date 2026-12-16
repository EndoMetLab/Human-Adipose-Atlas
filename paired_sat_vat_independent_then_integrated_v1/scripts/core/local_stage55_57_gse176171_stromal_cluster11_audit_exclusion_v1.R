ROOT <- "."
BRANCH <- file.path(ROOT, "paired_sat_vat_independent_then_integrated_v1")
DATA_DIR <- file.path(ROOT, "GSE176171")
STAGE21_DIR <- file.path(
  BRANCH, "analysis/01_GSE176171_independent_discovery/Stromal_ASC"
)
COORD_FILE <- file.path(
  BRANCH,
  paste0(
    "analysis/20_independent_subtype_annotation_refresh_v1/source_data/",
    "stage40_gse176171_stromal_asc_refreshed_subtype_umap_v1_coordinates_v1.csv.gz"
  )
)
CLUSTER9_FILE <- file.path(
  BRANCH,
  paste0(
    "analysis/31_gse176171_stromal_cluster9_audit_v1/source_data/",
    "stage52_cluster9_primary_exclusion_barcodes_v1.csv"
  )
)
SUMMARY_FILE <- file.path(
  BRANCH,
  paste0(
    "analysis/09_independent_raw_count_annotation_validation_v1/",
    "stage29_raw_count_marker_summary_by_cluster_v1.csv.gz"
  )
)

AUDIT_DIR <- file.path(
  BRANCH, "analysis/34_gse176171_stromal_cluster11_audit_v1"
)
FILTER_DIR <- file.path(
  BRANCH, "analysis/35_gse176171_stromal_primary_exclusion_v2"
)
REVIEW_DIR <- file.path(
  BRANCH, "analysis/36_gse176171_stromal_post_exclusion_marker_review_v2"
)
for (d in c(AUDIT_DIR, FILTER_DIR, REVIEW_DIR)) {
  dir.create(file.path(d, "figures"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(d, "source_data"), recursive = TRUE, showWarnings = FALSE)
}

suppressPackageStartupMessages(library(Matrix))

meta <- read.csv(
  gzfile(file.path(STAGE21_DIR, "stage21_umap_coordinates_and_metadata_v1.csv.gz")),
  stringsAsFactors = FALSE
)
meta$stage21_cluster <- as.character(meta$stage21_cluster)
target <- meta[meta$stage21_cluster == "11", , drop = FALSE]
stopifnot(nrow(target) == 51L)

features <- read.delim(
  gzfile(file.path(DATA_DIR, "GSE176171_Hs10X.counts.features.tsv.gz")),
  header = FALSE, stringsAsFactors = FALSE
)
names(features)[1:3] <- c("ensembl_id", "gene_symbol", "feature_type")
barcodes <- read.delim(
  gzfile(file.path(DATA_DIR, "GSE176171_Hs10X.counts.barcodes.tsv.gz")),
  header = FALSE, stringsAsFactors = FALSE
)[[1]]

marker_sets <- list(
  Stromal = c("PDGFRA", "COL1A1", "COL1A2", "DCN", "LUM"),
  Adipocyte = c("ADIPOQ", "PLIN1", "FABP4", "LPL", "PPARG"),
  Immune = c("PTPRC", "LST1", "TYROBP", "DOCK2", "INPP5D"),
  Endothelial = c("PECAM1", "VWF", "PTPRB", "ADGRL4", "KDR", "EMCN")
)
genes_use <- unique(unlist(marker_sets, use.names = FALSE))
feature_idx <- which(features$gene_symbol %in% genes_use)
barcode_idx <- match(target$cell_id, barcodes)
stopifnot(!anyNA(barcode_idx))

message("Reading the full sparse matrix for the cluster 11 raw-UMI audit...")
counts_all <- as(Matrix::readMM(
  gzfile(file.path(DATA_DIR, "GSE176171_Hs10X.counts.mtx.gz"))
), "dgCMatrix")
stopifnot(nrow(counts_all) == nrow(features), ncol(counts_all) == length(barcodes))
raw_subset <- counts_all[feature_idx, barcode_idx, drop = FALSE]
rm(counts_all)
gc(verbose = FALSE)

symbols <- features$gene_symbol[feature_idx]
marker_counts <- matrix(
  0, nrow = length(genes_use), ncol = nrow(target),
  dimnames = list(genes_use, target$cell_id)
)
for (gene in genes_use) {
  rows <- which(symbols == gene)
  if (length(rows) == 1L) {
    marker_counts[gene, ] <- as.numeric(raw_subset[rows, ])
  } else if (length(rows) > 1L) {
    marker_counts[gene, ] <- Matrix::colSums(raw_subset[rows, , drop = FALSE])
  }
}
rm(raw_subset)

detected <- marker_counts > 0
module_gene_count <- sapply(marker_sets, function(gs) {
  colSums(detected[gs, , drop = FALSE])
})
module_umi <- sapply(marker_sets, function(gs) {
  colSums(marker_counts[gs, , drop = FALSE])
})
cell_audit <- cbind(
  target,
  as.data.frame(module_gene_count),
  setNames(as.data.frame(module_umi), paste0(colnames(module_umi), "_UMI"))
)
for (nm in names(marker_sets)) {
  cell_audit[[paste0(tolower(nm), "_supported")]] <-
    cell_audit[[nm]] >= 2
}

cell_audit$expression_class <- "No coherent lineage module"
s <- cell_audit$stromal_supported
a <- cell_audit$adipocyte_supported
i <- cell_audit$immune_supported
e <- cell_audit$endothelial_supported
cell_audit$expression_class[s & !a & !i & !e] <- "Stromal only"
cell_audit$expression_class[!s & a & !i & !e] <- "Adipocyte only"
cell_audit$expression_class[s & a & !i & !e] <- "Stromal + adipocyte"
cell_audit$expression_class[i & !e] <- "Immune-supported"
cell_audit$expression_class[!i & e] <- "Endothelial-supported"
cell_audit$expression_class[i & e] <- "Immune + endothelial"

class_order <- c(
  "Stromal only", "Adipocyte only", "Stromal + adipocyte",
  "Immune-supported", "Endothelial-supported",
  "Immune + endothelial", "No coherent lineage module"
)
class_counts <- as.data.frame(
  table(factor(cell_audit$expression_class, levels = class_order)),
  stringsAsFactors = FALSE
)
names(class_counts) <- c("expression_class", "n_nuclei")
class_counts$fraction <- class_counts$n_nuclei / nrow(cell_audit)

donor_counts <- as.data.frame(
  sort(table(target$donor_id_curated), decreasing = TRUE),
  stringsAsFactors = FALSE
)
names(donor_counts) <- c("donor_id_curated", "n_nuclei")
donor_counts$fraction <- donor_counts$n_nuclei / nrow(target)

qc <- data.frame(
  cluster = sort(unique(meta$stage21_cluster)),
  stringsAsFactors = FALSE
)
qc <- do.call(rbind, lapply(qc$cluster, function(cl) {
  z <- meta[meta$stage21_cluster == cl, , drop = FALSE]
  data.frame(
    cluster = cl,
    n_nuclei = nrow(z),
    n_donors = length(unique(z$donor_id_curated)),
    median_nCount = median(z$nCount_RNA),
    median_nFeature = median(z$nFeature_RNA),
    median_mito_percent = median(z$mitochondrial_percent)
  )
}))

write_gz_csv <- function(x, path) {
  con <- gzfile(path, open = "wt")
  on.exit(close(con))
  write.csv(x, con, row.names = FALSE)
}
audit_source <- file.path(AUDIT_DIR, "source_data")
write_gz_csv(
  cell_audit,
  file.path(audit_source, "stage55_cluster11_cell_level_lineage_audit_v1.csv.gz")
)
write.csv(
  class_counts,
  file.path(audit_source, "stage55_cluster11_expression_class_counts_v1.csv"),
  row.names = FALSE
)
write.csv(
  donor_counts,
  file.path(audit_source, "stage55_cluster11_donor_counts_v1.csv"),
  row.names = FALSE
)
write.csv(
  qc,
  file.path(audit_source, "stage55_cluster_qc_comparison_v1.csv"),
  row.names = FALSE
)

# A coordinated adipocyte program in this Stromal/ASC cluster is a mixed
# transcriptome warning. The full cluster is excluded to avoid selective rescue.
exclude11 <- data.frame(
  cell_id = target$cell_id,
  exclusion_reason = "cluster11_mixed_stromal_adipocyte_signal"
)
write.csv(
  exclude11,
  file.path(audit_source, "stage55_cluster11_primary_exclusion_barcodes_v1.csv"),
  row.names = FALSE
)

draw_audit <- function() {
  layout(matrix(1:3, nrow = 1), widths = c(1.15, 0.92, 0.92))
  par(family = "Arial", mar = c(4.0, 4.1, 4.2, 0.8), xaxs = "i", yaxs = "i")
  plot(
    meta$UMAP_1, meta$UMAP_2, pch = 16, cex = 0.16,
    col = grDevices::adjustcolor("#C8C8C8", 0.65),
    axes = FALSE, xlab = "", ylab = "", asp = 1
  )
  points(target$UMAP_1, target$UMAP_2, pch = 16, cex = 0.72, col = "#C43C39")
  mtext("UMAP 1", side = 1, line = 2.0, font = 2)
  mtext("UMAP 2", side = 2, line = 2.0, font = 2)
  title("a  Cluster 11 location", adj = 0, font.main = 2, cex.main = 1.0)

  par(family = "Arial", mar = c(7.7, 4.0, 4.2, 0.8))
  cc <- class_counts[class_counts$n_nuclei > 0, , drop = FALSE]
  cols <- c(
    "Stromal only" = "#D4A72C", "Adipocyte only" = "#E28E2C",
    "Stromal + adipocyte" = "#9C6ADE", "Immune-supported" = "#4C78A8",
    "Endothelial-supported" = "#59A14F",
    "Immune + endothelial" = "#E15759",
    "No coherent lineage module" = "#B8B8B8"
  )
  bp <- barplot(
    cc$fraction * 100, names.arg = cc$expression_class, las = 2,
    col = cols[cc$expression_class], border = NA,
    ylab = "Cluster 11 nuclei (%)", cex.names = 0.68,
    ylim = c(0, max(cc$fraction * 100) * 1.22)
  )
  text(
    bp, cc$fraction * 100,
    labels = paste0(cc$n_nuclei, "\n(", sprintf("%.1f", 100 * cc$fraction), "%)"),
    pos = 3, cex = 0.66, font = 2
  )
  title("b  Raw-UMI lineage support", adj = 0, font.main = 2, cex.main = 1.0)

  par(family = "Arial", mar = c(4.2, 4.2, 4.2, 0.9))
  plot(
    jitter(cell_audit$Stromal_UMI, amount = 0.08),
    jitter(cell_audit$Adipocyte_UMI, amount = 0.08),
    pch = 16, cex = 0.78,
    col = grDevices::adjustcolor("#7F3C8D", 0.72),
    xlab = "Stromal marker UMI sum",
    ylab = "Adipocyte marker UMI sum"
  )
  abline(v = 1.5, h = 1.5, lty = 2, col = "#777777")
  title("c  Stromal-adipocyte co-signal", adj = 0, font.main = 2, cex.main = 1.0)
}

audit_stem <- file.path(
  AUDIT_DIR, "figures", "stage55_gse176171_stromal_cluster11_audit_v1"
)
svg(paste0(audit_stem, ".svg"), width = 245 / 25.4, height = 100 / 25.4,
    family = "Arial", bg = "white")
draw_audit()
dev.off()
png(paste0(audit_stem, ".png"), width = 245 / 25.4, height = 100 / 25.4,
    units = "in", res = 600, type = "cairo", family = "Arial", bg = "white")
draw_audit()
dev.off()

writeLines(
  c(
    "# Stage 55 GSE176171 Stromal/ASC cluster 11 audit",
    "",
    "- Raw integer UMI counts were re-read from the original GSE176171 matrix.",
    "- Coherent lineage support required detection of at least two marker genes.",
    "- Cluster 11 contains 51 nuclei and was reviewed as a complete cluster.",
    "- Forty-six of 51 nuclei (90.2%) came from donor dominant_donor; the remaining five nuclei came from three donors.",
    "- Median QC values were nCount = 5,007, nFeature = 2,504 and mitochondrial percentage = 1.02%, arguing against a low-quality debris cluster.",
    "- Coordinated Stromal and mature-adipocyte programs are interpreted as a mixed-transcriptome/doublet warning, not a novel stromal subtype.",
    "- The full cluster is marked for primary-analysis exclusion; the raw matrix and original assignments remain unchanged.",
    "",
    "## Expression classes",
    paste0(
      "- ", class_counts$expression_class, ": ", class_counts$n_nuclei,
      " (", sprintf("%.1f", 100 * class_counts$fraction), "%)"
    )
  ),
  file.path(AUDIT_DIR, "stage55_cluster11_audit_report_v1.md")
)

# Build a versioned joint exclusion mask for clusters 9 and 11.
coords <- read.csv(gzfile(COORD_FILE), stringsAsFactors = FALSE)
coords$cluster <- as.character(coords$cluster)
exclude9 <- read.csv(CLUSTER9_FILE, stringsAsFactors = FALSE)
exclusions <- rbind(
  exclude9[, c("cell_id", "exclusion_reason")],
  exclude11[, c("cell_id", "exclusion_reason")]
)
coords$primary_analysis_include <- !(coords$cell_id_stage37 %in% exclusions$cell_id)
reason_match <- match(coords$cell_id_stage37, exclusions$cell_id)
coords$primary_exclusion_reason <- ifelse(
  is.na(reason_match), "", exclusions$exclusion_reason[reason_match]
)
stopifnot(
  sum(!coords$primary_analysis_include) == 662L,
  all(coords$cluster[!coords$primary_analysis_include] %in% c("9", "11"))
)
filtered <- coords[coords$primary_analysis_include, , drop = FALSE]
stopifnot(nrow(filtered) == 29908L, !any(c("9", "11") %in% filtered$cluster))

filter_source <- file.path(FILTER_DIR, "source_data")
write_gz_csv(
  coords[, c(
    "cell_id_stage37", "cluster", "primary_analysis_include",
    "primary_exclusion_reason"
  )],
  file.path(filter_source, "stage56_gse176171_stromal_primary_analysis_mask_v2.csv.gz")
)
write_gz_csv(
  filtered,
  file.path(filter_source, "stage56_gse176171_stromal_primary_metadata_filtered_v2.csv.gz")
)
write.csv(
  data.frame(
    metric = c(
      "input_nuclei", "excluded_cluster9_nuclei",
      "excluded_cluster11_nuclei", "retained_primary_nuclei",
      "excluded_fraction"
    ),
    value = c(30570, 611, 51, nrow(filtered), 662 / 30570)
  ),
  file.path(filter_source, "stage56_exclusion_summary_v2.csv"),
  row.names = FALSE
)

centroids <- aggregate(cbind(UMAP_1, UMAP_2) ~ cluster, filtered, median)
centroids <- centroids[order(as.integer(centroids$cluster)), , drop = FALSE]
cluster_colours <- setNames(
  grDevices::hcl.colors(nrow(centroids), palette = "Dark 3"),
  centroids$cluster
)
draw_umap <- function() {
  par(family = "Arial", mar = c(4.2, 4.4, 5.3, 1.0), xaxs = "i", yaxs = "i")
  xr <- range(filtered$UMAP_1)
  yr <- range(filtered$UMAP_2)
  plot(
    NA, xlim = xr + c(-1, 1) * diff(xr) * 0.055,
    ylim = yr + c(-1, 1) * diff(yr) * 0.065,
    asp = 1, axes = FALSE, xlab = "", ylab = "", bty = "n"
  )
  points(
    filtered$UMAP_1, filtered$UMAP_2, pch = 16, cex = 0.24,
    col = grDevices::adjustcolor(cluster_colours[filtered$cluster], 0.90)
  )
  mtext("UMAP 1", side = 1, line = 2.0, font = 2)
  mtext("UMAP 2", side = 2, line = 2.1, font = 2)
  mtext(
    "Discovery cohort 2 Stromal/ASC clusters", side = 3,
    line = 3.15, adj = 0, cex = 1.20, font = 2
  )
  mtext(
    "Primary-analysis view after mixed-lineage cluster exclusion",
    side = 3, line = 1.65, adj = 0, cex = 0.84, col = "#444444"
  )
  for (k in seq_len(nrow(centroids))) {
    text(
      centroids$UMAP_1[k], centroids$UMAP_2[k],
      labels = centroids$cluster[k], cex = 0.94, font = 2,
      col = "#202020"
    )
  }
}
umap_stem <- file.path(
  FILTER_DIR, "figures", "stage56_gse176171_stromal_primary_filtered_umap_v2"
)
svg(paste0(umap_stem, ".svg"), width = 145 / 25.4, height = 112 / 25.4,
    family = "Arial", bg = "white")
draw_umap()
dev.off()
png(paste0(umap_stem, ".png"), width = 145 / 25.4, height = 112 / 25.4,
    units = "in", res = 600, type = "cairo", family = "Arial", bg = "white")
draw_umap()
dev.off()

writeLines(
  c(
    "# Stage 56 GSE176171 Stromal/ASC primary exclusion v2",
    "",
    "- Excluded cluster 9 (611 nuclei): mixed Stromal, immune and endothelial signal.",
    "- Excluded cluster 11 (51 nuclei): mixed Stromal and mature-adipocyte signal.",
    "- Retained 29,908 nuclei.",
    "- Exclusion is implemented through a versioned barcode mask; raw counts and original cluster assignments are unchanged.",
    "- Use `primary_analysis_include == TRUE` in all downstream primary analyses."
  ),
  file.path(FILTER_DIR, "stage56_exclusion_decision_and_methods_v2.md")
)

# Re-export the raw-count review dotplot after both exclusions.
x <- read.csv(gzfile(SUMMARY_FILE), stringsAsFactors = FALSE)
x$cluster <- as.character(x$cluster)
x <- x[
  x$dataset == "GSE176171" & x$lineage == "Stromal_ASC" &
    !(x$cluster %in% c("9", "11")),
  , drop = FALSE
]
plot_sets <- list(
  Identity = c("PDGFRA", "COL1A1", "COL1A2", "DCN", "LUM"),
  Adipogenic = c("FMO2", "ABCA9", "FGF10", "EBF2", "CXCL14"),
  Progenitor = c("CLDN1", "IGFBP2", "WNT4", "GATA6"),
  ECM = c("NTN1", "ITGA11", "ITGBL1", "HMCN2", "SFRP2"),
  Guidance = c("EPHA3", "NRP1", "PTCH2", "FLRT2"),
  Perivascular = c("CD248", "PDGFRB", "RGS5", "CSPG4", "ACTA2"),
  Activated = c("HAS1", "PLAUR", "FOS", "NR4A1", "NR4A3"),
  Negative_controls = c(
    "MSLN", "WT1", "KRT19", "PECAM1", "VWF", "PTPRC",
    "ADIPOQ", "PLIN1", "FABP4"
  )
)
genes <- unlist(plot_sets, use.names = FALSE)
gene_group <- rep(names(plot_sets), lengths(plot_sets))
keep <- genes %in% unique(x$gene)
genes <- genes[keep]
gene_group <- gene_group[keep]
clusters <- sort(unique(x$cluster))
clusters <- clusters[order(as.integer(clusters))]
grid <- expand.grid(cluster = clusters, gene = genes, stringsAsFactors = FALSE)
idx <- match(paste(grid$cluster, grid$gene), paste(x$cluster, x$gene))
grid$pct_expr <- ifelse(is.na(idx), 0, x$pct_expr[idx])
grid$avg_log1p_cpm <- ifelse(is.na(idx), 0, x$avg_log1p_cpm[idx])
grid$marker_group <- gene_group[match(grid$gene, genes)]
grid$x <- match(grid$gene, genes)
grid$y <- length(clusters) - match(grid$cluster, clusters) + 1
pal <- grDevices::colorRampPalette(c("#EEEEEE", "#E7B54A", "#B83A3A"))(101)

draw_dotplot <- function() {
  nr <- length(clusters)
  ng <- length(genes)
  par(family = "Arial", mar = c(8.5, 4.4, 5.7, 8.5), xaxs = "i", yaxs = "i")
  plot(NA, xlim = c(0.25, ng + 0.75), ylim = c(0.25, nr + 2.25),
       axes = FALSE, xlab = "", ylab = "", bty = "n")
  axis(2, at = seq_len(nr), labels = rev(clusters), las = 1, tick = FALSE,
       cex.axis = 1.10, font.axis = 2)
  mtext("Independent cluster", side = 2, line = 2.65, cex = 0.96, font = 2)
  text(seq_len(ng), rep(0.10, ng), labels = genes, srt = 55, adj = c(1, 1),
       xpd = NA, cex = 0.72, font = 2)
  runs <- rle(gene_group)
  ends <- cumsum(runs$lengths)
  starts <- c(1, head(ends, -1) + 1)
  for (j in seq_along(starts)) {
    if (j > 1) abline(v = starts[j] - 0.5, col = "#D8D8D8", lwd = 0.7)
    text(mean(c(starts[j], ends[j])), nr + 1.15, labels = runs$values[j],
         cex = 0.76, font = 2)
  }
  cidx <- pmin(100, pmax(0, round(grid$avg_log1p_cpm / 3.5 * 100)))
  points(
    grid$x, grid$y, pch = 16,
    cex = 0.10 + 1.44 * sqrt(pmax(0, grid$pct_expr) / 100),
    col = pal[cidx + 1]
  )
  title(
    "Discovery cohort 2 Stromal/ASC raw-count marker review",
    adj = 0, cex.main = 1.23, font.main = 2, line = 3.25
  )
  mtext(
    "Primary-analysis set after mixed-lineage cluster exclusion",
    side = 3, line = 1.65, adj = 0, cex = 0.84, col = "#444444"
  )
  lx <- ng + 1.6
  ly <- nr * 0.72
  pb <- c(10, 25, 50, 75, 100)
  points(rep(lx, length(pb)), ly - seq_along(pb) * 0.72, pch = 16,
         cex = 0.10 + 1.44 * sqrt(pb / 100), col = "#333333", xpd = NA)
  text(rep(lx + 0.9, length(pb)), ly - seq_along(pb) * 0.72,
       paste0(pb, "%"), adj = 0, cex = 0.72, xpd = NA)
  text(lx, ly + 0.15, "Nuclei expressed", adj = 0, cex = 0.78,
       font = 2, xpd = NA)
  cb <- c(0, 1, 2, 3)
  cy <- ly - 4.75
  points(
    rep(lx, length(cb)), cy - seq_along(cb) * 0.72,
    pch = 16, cex = 1.05,
    col = pal[pmin(100, round(cb / 3.5 * 100)) + 1],
    xpd = NA
  )
  text(
    rep(lx + 0.9, length(cb)), cy - seq_along(cb) * 0.72,
    labels = cb, adj = 0, cex = 0.72, xpd = NA
  )
  text(
    lx, cy + 0.15, "Mean log1p CPM", adj = 0, cex = 0.78,
    font = 2, xpd = NA
  )
}
dot_stem <- file.path(
  REVIEW_DIR, "figures",
  "stage57_gse176171_stromal_post_exclusion_numbered_dotplot_v2"
)
height_mm <- max(128, 72 + 7 * length(clusters))
svg(paste0(dot_stem, ".svg"), width = 330 / 25.4, height = height_mm / 25.4,
    family = "Arial", bg = "white")
draw_dotplot()
dev.off()
png(paste0(dot_stem, ".png"), width = 330 / 25.4, height = height_mm / 25.4,
    units = "in", res = 600, type = "cairo", family = "Arial", bg = "white")
draw_dotplot()
dev.off()

write.csv(
  grid[, c("cluster", "marker_group", "gene", "pct_expr", "avg_log1p_cpm")],
  file.path(
    REVIEW_DIR, "source_data",
    "stage57_gse176171_stromal_post_exclusion_dotplot_source_v2.csv"
  ),
  row.names = FALSE
)
writeLines(
  c(
    "# Stage 57 GSE176171 Stromal/ASC post-exclusion marker review v2",
    "",
    "- Clusters 9 and 11 were removed by the locked Stage 56 barcode mask.",
    "- Original cluster numbers are retained during manual review.",
    "- Dot size is the percentage of nuclei with raw UMI > 0.",
    "- Dot colour is mean log1p CPM.",
    "- Candidate subtype labels remain hidden."
  ),
  file.path(REVIEW_DIR, "stage57_methods_note_v2.md")
)

for (d in c(AUDIT_DIR, FILTER_DIR, REVIEW_DIR)) {
  writeLines(capture.output(sessionInfo()), file.path(d, "sessionInfo.txt"))
}

cat("Stage 55-57 complete\n")
print(class_counts)
cat("Retained primary Stromal/ASC nuclei:", nrow(filtered), "\n")
