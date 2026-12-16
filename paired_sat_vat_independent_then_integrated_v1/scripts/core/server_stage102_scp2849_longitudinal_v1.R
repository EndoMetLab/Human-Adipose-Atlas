#!/usr/bin/env Rscript
root <- Sys.getenv("SCRNA_ROOT", "./work/server")
out <- file.path(root, "results/stage102_scp2849_longitudinal_v1")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
ref_dir <- file.path(root, "results/stage100_adipose_reference_v1")
scratch <- readLines(file.path(ref_dir, "scratch_path.txt"), n = 1L)
.libPaths(c(file.path(root, "r_libs/stage1_stage2_v1"), .libPaths()))
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
})
setDTthreads(4)
set.seed(10200)
save_table <- function(x, name) fwrite(x, file.path(out, paste0("stage102_", name, "_v1.csv")))
dict <- fread(file.path(ref_dir, "stage100_state_dictionary_v1.csv"))[core_transfer_class == TRUE]
stopifnot(nrow(dict) == 18L, !anyDuplicated(dict$state_id))
lineages <- c("Adipocyte", "Stromal_ASC", "Myeloid_DC")
cohorts <- c("CAP", "GSE176171")
folds <- as.vector(outer(cohorts, lineages, paste, sep = "__"))
for (fold in folds) stopifnot(all(file.exists(file.path(scratch, fold, c("metadata.csv", "genes.txt", "counts.mtx")))))
visits <- paste0("visit", 1:3)
crosswalk <- c(Adipocytes = "Adipocyte", ASPCs = "Stromal_ASC", "Myeloid immune cells" = "Myeloid_DC")
input <- file.path(root, "data/SCP2849/ATLAS_seurat.rds")
obj <- readRDS(input)
meta <- as.data.table(obj[[]], keep.rownames = "cell_id")
donor_field <- intersect(c("donor_id", "donor"), names(meta))[1L]
stopifnot(!is.na(donor_field), all(c("visit", "labels_major", "labels_minor") %in% names(meta)))
if (all(c("donor_id", "donor") %in% names(meta))) {
  stopifnot(all(as.character(meta$donor_id) == as.character(meta$donor)))
}
meta[, `:=`(donor = as.character(get(donor_field)), visit = as.character(visit),
  lineage = unname(crosswalk[as.character(labels_major)]))]
rna <- obj[["RNA"]]
rna_layers <- Layers(rna)
cat("RNA assay:", class(rna)[1L], "layers:", paste(rna_layers, collapse = ","), "\n")
if (!"counts" %in% rna_layers) stop("Published object has no usable RNA counts layer.")
counts <- as(LayerData(rna, layer = "counts"), "dgCMatrix")
stopifnot(nrow(counts) >= 10000L, length(counts@x) > 0L,
  all(is.finite(counts@x) & counts@x >= 0 & counts@x == round(counts@x)),
  !anyDuplicated(rownames(counts)), !anyDuplicated(colnames(counts)), !anyDuplicated(meta$cell_id),
  setequal(colnames(counts), meta$cell_id), !anyNA(meta$donor), all(nzchar(meta$donor)),
  setequal(meta$visit, visits), uniqueN(meta$donor) == 14L,
  all(meta[, uniqueN(visit), by = donor]$V1 == 3L))
meta <- meta[match(colnames(counts), cell_id)]
meta[, `:=`(n_umi = as.numeric(colSums(counts)), n_features = as.numeric(colSums(counts > 0)))]
meta[, qc := n_umi >= 500 & n_features >= 200]
if ("nCount_RNA" %in% names(meta)) meta[, published_umi_diff := nCount_RNA != n_umi]
save_table(data.table(input, input_bytes = file.size(input), donor_field, nuclei = ncol(counts),
  genes = nrow(counts), nonzero = length(counts@x), noninteger_fraction = 0,
  qc_nuclei = sum(meta$qc), eligible_nuclei = sum(meta$qc & !is.na(meta$lineage)),
  donor_n = uniqueN(meta$donor)), "input_audit")
save_table(meta[, .(published_n = .N, qc_n = sum(qc), median_umi = median(n_umi),
  median_features = median(n_features)), by = .(donor, visit, labels_major, lineage)], "sample_audit")
rm(obj, rna)
invisible(gc())
cat("Input audited:", nrow(meta), "nuclei;", sum(meta$qc & !is.na(meta$lineage)), "eligible\n")

strip_symbols <- function(x) gsub("_", "-", x, fixed = TRUE)
map_one <- function(lin, cohort) {
  fold <- paste(cohort, lin, sep = "__")
  d <- file.path(scratch, fold)
  ref_meta <- fread(file.path(d, "metadata.csv"))
  genes <- readLines(file.path(d, "genes.txt"))
  stopifnot(!anyDuplicated(genes), !anyDuplicated(ref_meta$cell_key))
  ref_counts <- as(readMM(file.path(d, "counts.mtx")), "CsparseMatrix")
  stopifnot(all(dim(ref_counts) == c(length(genes), nrow(ref_meta))))
  dimnames(ref_counts) <- list(genes, ref_meta$cell_key)
  query <- meta[qc == TRUE & lineage == lin, .(cell_id, donor, visit, lineage)]
  overlap <- match(strip_symbols(genes), rownames(counts))
  keep <- !is.na(overlap)
  genes <- genes[keep]
  stopifnot(length(genes) >= 750L, !anyDuplicated(overlap[keep]))
  qmat <- counts[overlap[keep], query$cell_id, drop = FALSE]
  rownames(qmat) <- genes
  fit <- ref_meta[role == "fit"]
  ref <- CreateSeuratObject(ref_counts[genes, fit$cell_key, drop = FALSE])
  ref$state_id <- fit$state_id
  stopifnot(setequal(ref$state_id, dict[lineage == lin, state_id]))
  qobj <- CreateSeuratObject(qmat[, colSums(qmat) > 0, drop = FALSE])
  ref <- NormalizeData(ref, verbose = FALSE)
  qobj <- NormalizeData(qobj, verbose = FALSE)
  features <- intersect(rownames(ref), rownames(qobj))
  features <- features[Matrix::rowSums(LayerData(ref[["RNA"]], layer = "counts")[features, , drop = FALSE] > 0) > 0]
  ref <- ScaleData(ref, features = features, verbose = FALSE)
  ref <- RunPCA(ref, features = features, npcs = 25, seed.use = 10200, verbose = FALSE)
  anchors <- FindTransferAnchors(reference = ref, query = qobj, reference.reduction = "pca",
    reduction = "pcaproject", features = features, dims = 1:20, k.filter = NA, verbose = FALSE)
  pred <- TransferData(anchorset = anchors, refdata = ref$state_id, dims = 1:20,
    k.weight = min(50L, nrow(anchors@anchors)), verbose = FALSE)
  stopifnot(setequal(rownames(pred), colnames(qobj)), all(pred$prediction.score.max >= 0 & pred$prediction.score.max <= 1 + 1e-8))
  save_table(data.table(gene = features), paste0(fold, "_features"))
  cat(fold, "fit nuclei", ncol(ref), "mapped nuclei", ncol(qobj), "features", length(features), "\n")
  scores <- data.table(cell_id = rownames(pred), state = pred$predicted.id, score = pred$prediction.score.max)
  merge(query, scores, by = "cell_id", all.x = TRUE)[, reference_cohort := cohort]
}

pred <- rbindlist(lapply(lineages, function(lin) rbindlist(lapply(cohorts, function(cohort) map_one(lin, cohort)))))
wide <- dcast(pred, cell_id + donor + visit + lineage ~ reference_cohort, value.var = c("state", "score"))
wide[, agree := !is.na(state_CAP) & !is.na(state_GSE176171) & state_CAP == state_GSE176171]
wide[, min_score := pmin(score_CAP, score_GSE176171)]
wide[, `:=`(call060 = fifelse(agree & min_score >= 0.60, state_CAP, "Unassigned"),
  call080 = fifelse(agree & min_score >= 0.80, state_CAP, "Unassigned"))]
stopifnot(!anyNA(wide$call060), !anyNA(wide$call080),
  all(wide[call080 != "Unassigned", call080 == call060]))
fwrite(wide, file.path(out, "stage102_dual_reference_calls_v1.csv.gz"))
coverage <- wide[, .(lineage_n = .N, agree_n = sum(agree),
  accepted060 = sum(call060 != "Unassigned"), accepted080 = sum(call080 != "Unassigned")),
  by = .(donor, visit, lineage)]
save_table(coverage, "mapping_coverage")
label_grid <- rbind(dict[, .(lineage, state_id)], data.table(lineage = lineages, state_id = "Unassigned"))
grid <- merge(coverage, label_grid, by = "lineage", allow.cartesian = TRUE)
comp <- rbindlist(lapply(c("call060", "call080"), function(call) {
  a <- wide[, .(state_n = .N), by = .(donor, visit, lineage, state_id = get(call))]
  a <- merge(grid, a, by = c("donor", "visit", "lineage", "state_id"), all.x = TRUE)
  a[is.na(state_n), state_n := 0L]
  a[, `:=`(threshold = if (call == "call060") 0.60 else 0.80, fraction = state_n / lineage_n)]
  a
}))
stopifnot(all(comp[, sum(state_n) == first(lineage_n), by = .(threshold, donor, visit, lineage)]$V1))
save_table(comp, "composition_by_donor_visit")

contrast <- list(v2_v1 = c("visit1", "visit2"), v3_v1 = c("visit1", "visit3"), v3_v2 = c("visit2", "visit3"))
sign_flip <- function(d) {
  d <- d[abs(d) > 1e-12]
  if (!length(d)) return(1)
  s <- Reduce(function(x, y) c(x + y, x - y), d, init = 0)
  mean(abs(s) >= abs(sum(d)) - 1e-12)
}
paired <- function(x, value, min_events = FALSE) {
  rbindlist(lapply(names(contrast), function(name) {
    v <- contrast[[name]]
    a <- x[visit == v[1L] & lineage_n >= 20L]
    b <- x[visit == v[2L] & lineage_n >= 20L]
    j <- merge(a, b, by = "donor", suffixes = c("_from", "_to"))
    stopifnot(!anyDuplicated(j$donor))
    d <- j[[paste0(value, "_to")]] - j[[paste0(value, "_from")]]
    signal_pairs <- if (min_events) sum(j$state_n_from + j$state_n_to > 0) else length(d)
    events <- if (min_events) sum(j$state_n_from + j$state_n_to) else NA_integer_
    testable <- length(d) >= 6L && (!min_events || (signal_pairs >= 4L && events >= 10L))
    data.table(contrast = name, from = v[1L], to = v[2L], n_pairs = length(d),
      signal_pairs, events, mean_from = mean(j[[paste0(value, "_from")]]), mean_to = mean(j[[paste0(value, "_to")]]),
      mean_delta = mean(d), median_delta = median(d), n_inc = sum(d > 1e-12), n_dec = sum(d < -1e-12),
      n_equal = sum(abs(d) <= 1e-12), testable, p = if (testable) sign_flip(d) else NA_real_)
  }))
}
tests <- comp[state_id != "Unassigned", paired(.SD, "fraction", TRUE), by = .(threshold, lineage, state_id)]
tests[, `:=`(FDR = p.adjust(p, "BH"), FDR_family_size = sum(!is.na(p))), by = threshold]
tests <- merge(tests, dict[, .(state_id, unified_state)], by = "state_id")
save_table(tests, "paired_state_tests")
covlong <- rbind(coverage[, .(donor, visit, lineage, lineage_n, threshold = 0.60, fraction = accepted060 / lineage_n)],
  coverage[, .(donor, visit, lineage, lineage_n, threshold = 0.80, fraction = accepted080 / lineage_n)])
covtest <- covlong[, paired(.SD, "fraction"), by = .(threshold, lineage)]
covtest[, FDR := p.adjust(p, "BH"), by = threshold]
save_table(covtest, "paired_coverage_tests")

# The program scores do not require a successful transfer call.
panels <- dict[, .(lineage, state_id, genes = display_markers)]
panels <- rbind(panels, data.table(lineage = c("Adipocyte", "Adipocyte", "Adipocyte", "Myeloid_DC"),
  state_id = c("legacy_neural_adhesion", "legacy_PPARGC1A_RORB", "legacy_PCK1_MOGAT1", "legacy_NR4A_NAMPT"),
  genes = c("GRIA4|NRCAM|ABLIM3", "PPARGC1A|RORB", "PCK1|MOGAT1", "NR4A1|NR4A2|NAMPT")))
marker_panel <- panels[, .(gene = strsplit(genes, "|", fixed = TRUE)[[1L]]), by = .(lineage, state_id)]
marker_panel[, present := strip_symbols(gene) %chin% rownames(counts)]
save_table(marker_panel, "program_panel")
genes <- marker_panel[present == TRUE, unique(strip_symbols(gene))]
eligible_ids <- wide$cell_id
logm <- counts[genes, eligible_ids, drop = FALSE] %*%
  Diagonal(x = 1e4 / meta$n_umi[match(eligible_ids, meta$cell_id)])
logm <- as(logm, "dgCMatrix")
dimnames(logm) <- list(genes, eligible_ids)
logm@x <- log1p(logm@x)
groups <- split(wide[, .(cell_id, donor, visit, lineage)], by = c("donor", "visit", "lineage"))
program <- rbindlist(lapply(groups, function(g) {
  g_mean <- Matrix::rowMeans(logm[, g$cell_id, drop = FALSE])
  marker_panel[lineage == g$lineage[1L], {
    m <- g_mean[strip_symbols(gene[present])]
    .(panel_genes = .N, present_genes = length(m), value = if (length(m) >= 2L) mean(m) else NA_real_)
  }, by = state_id][, `:=`(donor = g$donor[1L], visit = g$visit[1L], lineage = g$lineage[1L], lineage_n = nrow(g))]
}))
save_table(program, "program_by_donor_visit")
program_tests <- program[!is.na(value), paired(.SD, "value"), by = .(lineage, state_id)]
program_tests[, FDR := p.adjust(p, "BH")]
save_table(program_tests, "paired_program_tests")
author <- merge(meta[qc == TRUE & !is.na(lineage), .(state_n = .N), by = .(donor, visit, lineage, labels_minor)],
  coverage[, .(donor, visit, lineage, lineage_n)], by = c("donor", "visit", "lineage"))
save_table(author, "published_label_composition")
writeLines(capture.output(sessionInfo()), file.path(out, "stage102_sessionInfo.txt"))
writeLines("Stage 102 mapping and paired analysis completed.", file.path(out, "stage102_complete.txt"))
