ROOT <- Sys.getenv("SCRNA_ROOT", unset = "./work/server")
PROJECT_LIB <- file.path(ROOT, "r_libs/stage1_stage2_v1")
if (dir.exists(PROJECT_LIB)) .libPaths(c(PROJECT_LIB, .libPaths()))

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(data.table)
  library(edgeR)
  library(limma)
  library(msigdbr)
  library(org.Hs.eg.db)
})

OUT_DIR <- file.path(ROOT, "results/stage32_state_pseudobulk_and_pathway_v1")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
LOG_FILE <- file.path(OUT_DIR, "stage32_state_pseudobulk_and_pathway_v1.log")
zz <- file(LOG_FILE, open = "wt")
sink(zz, type = "output", split = TRUE)
sink(zz, type = "message")
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(zz)
}, add = TRUE)

ANNOTATION_FILE <- file.path(ROOT, "scripts/independent_subtype_annotation_map_v1.tsv")
TARGET_FILE <- file.path(ROOT, "scripts/stage32_validated_state_targets_v1.tsv")
DECISION_FILE <- file.path(ROOT, "scripts/stage29_annotation_validation_decision_table_v1.tsv")
CAP_COORD_ROOT <- file.path(
  ROOT, "results/stage22_cap_independent_paired_discovery_harmony_v1"
)
GSE_COORD_ROOT <- file.path(
  ROOT, "results/stage21_gse176171_independent_paired_discovery_harmony_v2"
)
CAP_OBJECT_FILE <- file.path(
  ROOT, "objects/stage18_independent_discovery_v1/CAP_Jalkanen_2026_2725",
  "stage18_CAP_Jalkanen_2026_2725_independent_discovery_v1.seurat.rds"
)
CAP_RAW_DIR <- file.path(
  ROOT, "objects/count_extraction_v1/CAP_Jalkanen_2026_2725"
)
GSE_DATA_DIR <- file.path(ROOT, "data/GSE176171")

required <- c(
  ANNOTATION_FILE, TARGET_FILE, DECISION_FILE,
  file.path(GSE_DATA_DIR, "GSE176171_Hs10X.counts.mtx.gz"),
  file.path(GSE_DATA_DIR, "GSE176171_Hs10X.counts.features.tsv.gz"),
  file.path(GSE_DATA_DIR, "GSE176171_Hs10X.counts.barcodes.tsv.gz")
)
if (!all(file.exists(required))) {
  stop("Missing inputs: ", paste(required[!file.exists(required)], collapse = "; "))
}
if (!dir.exists(CAP_RAW_DIR)) stop("Missing CAP raw count extraction directory")

lineages <- c("Adipocyte", "Stromal_ASC", "Myeloid_DC")
annotation <- fread(ANNOTATION_FILE)
annotation[, cluster := as.character(cluster)]
targets <- fread(TARGET_FILE)
decisions <- fread(DECISION_FILE)
decisions[, cluster := as.character(cluster)]

normalise_depot <- function(x) {
  x <- as.character(x)
  fifelse(grepl("visceral|vat|omental|oat", x, ignore.case = TRUE), "VAT", "SAT")
}

read_locked_cells <- function(dataset) {
  if (dataset == "CAP") {
    coord_root <- CAP_COORD_ROOT
    prefix <- "stage22"
    cluster_col <- "stage22_cluster"
  } else {
    coord_root <- GSE_COORD_ROOT
    prefix <- "stage21"
    cluster_col <- "stage21_cluster"
  }
  ans <- rbindlist(lapply(lineages, function(lineage) {
    path <- file.path(
      coord_root, lineage,
      paste0(prefix, "_umap_coordinates_and_metadata_v1.csv.gz")
    )
    x <- fread(path)
    x[, .(
      dataset = dataset,
      lineage = lineage,
      cell_id = as.character(cell_id),
      cluster = as.character(get(cluster_col)),
      donor_id = as.character(donor_id_curated),
      library_id = as.character(library_id),
      depot = normalise_depot(depot)
    )]
  }))
  ans <- merge(
    ans,
    annotation[, .(dataset, lineage, cluster, provisional_label)],
    by = c("dataset", "lineage", "cluster"),
    all.x = TRUE,
    sort = FALSE
  )
  ans <- merge(
    ans,
    decisions[, .(
      dataset, lineage, cluster, downstream_eligibility
    )],
    by = c("dataset", "lineage", "cluster"),
    all.x = TRUE,
    sort = FALSE
  )
  ans[is.na(downstream_eligibility), downstream_eligibility := "eligible_default"]
  ans[, reference_eligible := !downstream_eligibility %chin% c(
    "exclude_from_claims", "sensitivity_only"
  )]
  if (anyNA(ans$provisional_label)) stop(dataset, ": missing annotations")
  if (anyDuplicated(ans$cell_id)) stop(dataset, ": duplicate retained cell IDs")
  ans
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

collapse_duplicate_symbols <- function(counts, symbols) {
  valid <- !is.na(symbols) & nzchar(trimws(symbols))
  counts <- counts[valid, , drop = FALSE]
  symbols <- trimws(symbols[valid])
  symbol_factor <- factor(symbols, levels = unique(symbols))
  mapper <- sparseMatrix(
    i = as.integer(symbol_factor),
    j = seq_along(symbol_factor),
    x = 1,
    dims = c(nlevels(symbol_factor), length(symbol_factor)),
    dimnames = list(levels(symbol_factor), NULL)
  )
  as(mapper %*% counts, "dgCMatrix")
}

load_dataset_counts <- function(dataset, retained_cells) {
  if (dataset == "CAP") {
    cat("Reconstructing CAP raw integer UMI matrix from count-extraction objects...\n")
    raw_files <- list.files(
      CAP_RAW_DIR,
      pattern = "clean_counts_v1[.]seurat[.]rds$",
      full.names = TRUE
    )
    if (!length(raw_files)) stop("No CAP clean count extraction objects found")
    retained_set <- retained_cells$cell_id
    matrices <- list()
    mapper <- NULL
    expected_features <- NULL
    for (path in raw_files) {
      obj <- readRDS(path)
      raw <- as(LayerData(obj[["RNA"]], layer = "counts"), "dgCMatrix")
      if (!all(raw@x == floor(raw@x))) stop("Non-integer CAP count extraction object: ", path)
      if (is.null(expected_features)) {
        expected_features <- rownames(raw)
        ensembl <- sub("[.][0-9]+$", "", expected_features)
        symbols <- unname(AnnotationDbi::mapIds(
          org.Hs.eg.db,
          keys = ensembl,
          column = "SYMBOL",
          keytype = "ENSEMBL",
          multiVals = "first"
        ))
        valid <- !is.na(symbols) & nzchar(symbols)
        symbol_factor <- factor(symbols[valid], levels = unique(symbols[valid]))
        mapper <- sparseMatrix(
          i = as.integer(symbol_factor),
          j = which(valid),
          x = 1,
          dims = c(nlevels(symbol_factor), length(symbols)),
          dimnames = list(levels(symbol_factor), expected_features)
        )
      } else if (!identical(rownames(raw), expected_features)) {
        stop("CAP count-extraction feature order differs: ", basename(path))
      }
      sample_prefix <- sub("__clean_counts_v1[.]seurat[.]rds$", "", basename(path))
      stage18_cell_ids <- paste0(sample_prefix, "__", colnames(raw))
      keep <- which(stage18_cell_ids %chin% retained_set)
      if (length(keep)) {
        mapped <- as(mapper %*% raw[, keep, drop = FALSE], "dgCMatrix")
        colnames(mapped) <- stage18_cell_ids[keep]
        matrices[[basename(path)]] <- mapped
      }
      rm(obj, raw)
      gc(verbose = FALSE)
    }
    counts <- do.call(cbind, matrices)
    idx <- match(retained_cells$cell_id, colnames(counts))
    if (anyNA(idx)) {
      stop("CAP retained cells missing from reconstructed raw count matrix: ", sum(is.na(idx)))
    }
    counts <- counts[, idx, drop = FALSE]
  } else {
    cat("Reading GSE176171 raw UMI matrix...\n")
    features <- fread(
      cmd = paste("gzip -dc", shQuote(file.path(
        GSE_DATA_DIR, "GSE176171_Hs10X.counts.features.tsv.gz"
      ))),
      header = FALSE,
      col.names = c("ensembl_id", "gene_symbol", "feature_type")
    )
    barcodes <- fread(
      cmd = paste("gzip -dc", shQuote(file.path(
        GSE_DATA_DIR, "GSE176171_Hs10X.counts.barcodes.tsv.gz"
      ))),
      header = FALSE,
      col.names = "cell_id"
    )$cell_id
    idx <- match(retained_cells$cell_id, barcodes)
    if (anyNA(idx)) stop("GSE176171 retained cells missing from count matrix")
    counts <- as(readMM(gzfile(file.path(
      GSE_DATA_DIR, "GSE176171_Hs10X.counts.mtx.gz"
    ))), "dgCMatrix")
    counts <- counts[, idx, drop = FALSE]
    counts <- collapse_duplicate_symbols(counts, features$gene_symbol)
  }
  colnames(counts) <- retained_cells$cell_id
  counts
}

run_edger <- function(pb, sample_meta, design, coefficient) {
  if (ncol(pb) != nrow(sample_meta)) stop("Pseudobulk metadata mismatch")
  y <- DGEList(counts = pb)
  keep <- filterByExpr(y, design = design)
  if (sum(keep) < 100L) stop("Fewer than 100 genes pass filterByExpr")
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  test <- glmQLFTest(fit, coef = coefficient)
  ans <- as.data.table(topTags(test, n = Inf, sort.by = "none")$table, keep.rownames = "gene")
  setorder(ans, PValue)
  ans[]
}

run_state_identity <- function(counts, meta, target_state) {
  target <- meta$provisional_label == target_state
  reference <- meta$provisional_label != target_state & meta$reference_eligible
  block <- paste(meta$donor_id, meta$depot, sep = "__")
  audit <- data.table(
    block = block,
    donor_id = meta$donor_id,
    depot = meta$depot,
    target = as.integer(target),
    reference = as.integer(reference)
  )[, .(
    target_cells = sum(target),
    reference_cells = sum(reference)
  ), by = .(block, donor_id, depot)]
  audit[, eligible := target_cells >= 10 & reference_cells >= 20]
  eligible_blocks <- audit[eligible == TRUE, block]
  keep <- block %chin% eligible_blocks & (target | reference)
  n_donors <- uniqueN(meta$donor_id[keep & target])
  status <- if (length(eligible_blocks) >= 3L && n_donors >= 3L) "estimable" else "not_estimable"
  if (status != "estimable") {
    return(list(de = NULL, audit = audit, status = status))
  }
  group <- ifelse(target[keep], "target", "reference")
  sample_id <- paste(block[keep], group, sep = "__")
  pb <- aggregate_sparse_counts(counts[, keep, drop = FALSE], sample_id)
  sm <- unique(data.table(
    sample_id = sample_id,
    block = block[keep],
    group = group
  ))
  sm <- sm[match(colnames(pb), sample_id)]
  sm[, block := factor(block)]
  sm[, group := factor(group, levels = c("reference", "target"))]
  design <- model.matrix(~ block + group, data = sm)
  coefficient <- grep("^grouptarget$", colnames(design))
  if (length(coefficient) != 1L) stop("State identity coefficient not found")
  list(
    de = run_edger(pb, sm, design, coefficient),
    audit = audit,
    status = status
  )
}

run_within_state_depot <- function(counts, meta, target_state, min_cells) {
  keep_state <- meta$provisional_label == target_state
  x <- meta[keep_state, .(
    cell_index = which(keep_state),
    donor_id,
    depot
  )]
  audit <- x[, .(state_cells = .N), by = .(donor_id, depot)]
  wide <- dcast(audit, donor_id ~ depot, value.var = "state_cells", fill = 0)
  if (!"SAT" %in% names(wide)) wide[, SAT := 0L]
  if (!"VAT" %in% names(wide)) wide[, VAT := 0L]
  paired <- wide[SAT >= min_cells & VAT >= min_cells, donor_id]
  if (length(paired) < 5L) {
    return(list(de = NULL, audit = audit, n_pairs = length(paired), status = "not_estimable"))
  }
  keep <- keep_state & meta$donor_id %chin% paired
  sample_id <- paste(meta$donor_id[keep], meta$depot[keep], sep = "__")
  pb <- aggregate_sparse_counts(counts[, keep, drop = FALSE], sample_id)
  sm <- unique(data.table(
    sample_id = sample_id,
    donor_id = meta$donor_id[keep],
    depot = meta$depot[keep]
  ))
  sm <- sm[match(colnames(pb), sample_id)]
  sm[, donor_id := factor(donor_id)]
  sm[, depot := factor(depot, levels = c("SAT", "VAT"))]
  design <- model.matrix(~ donor_id + depot, data = sm)
  coefficient <- grep("^depotVAT$", colnames(design))
  if (length(coefficient) != 1L) stop("VAT coefficient not found")
  list(
    de = run_edger(pb, sm, design, coefficient),
    audit = audit,
    n_pairs = length(paired),
    status = "estimable"
  )
}

get_msigdbr <- function(collection, subcollection = NULL) {
  args <- list(species = "Homo sapiens", collection = collection)
  if (!is.null(subcollection)) args$subcollection <- subcollection
  ans <- try(do.call(msigdbr, args), silent = TRUE)
  if (inherits(ans, "try-error")) {
    args <- list(species = "Homo sapiens", category = collection)
    if (!is.null(subcollection)) args$subcategory <- subcollection
    ans <- do.call(msigdbr, args)
  }
  as.data.table(ans)
}

cat("Loading MSigDB collections...\n")
gene_sets_raw <- list(
  Hallmark = get_msigdbr("H"),
  Reactome = get_msigdbr("C2", "CP:REACTOME"),
  GO_BP = get_msigdbr("C5", "GO:BP")
)
gene_sets <- lapply(gene_sets_raw, function(x) {
  split(x$gene_symbol, x$gs_name)
})
fwrite(
  rbindlist(lapply(names(gene_sets), function(nm) {
    data.table(collection = nm, n_sets = length(gene_sets[[nm]]))
  })),
  file.path(OUT_DIR, "stage32_gene_set_inventory_v1.tsv"),
  sep = "\t"
)

run_camera_pr <- function(de, contrast_id, metadata) {
  statistic <- sign(de$logFC) * sqrt(pmax(de$F, 0))
  names(statistic) <- de$gene
  result <- list()
  for (collection in names(gene_sets)) {
    index <- ids2indices(gene_sets[[collection]], identifiers = names(statistic))
    sizes <- lengths(index)
    index <- index[sizes >= 10L & sizes <= 500L]
    if (!length(index)) next
    x <- as.data.table(cameraPR(statistic, index, use.ranks = TRUE), keep.rownames = "pathway")
    x[, `:=`(
      contrast_id = contrast_id,
      collection = collection
    )]
    for (nm in names(metadata)) x[, (nm) := metadata[[nm]]]
    result[[collection]] <- x
  }
  rbindlist(result, fill = TRUE)
}

all_cells <- list(
  CAP = read_locked_cells("CAP"),
  GSE176171 = read_locked_cells("GSE176171")
)
identity_audit <- list()
depot_audit <- list()
enrichment_all <- list()
result_manifest <- list()

for (dataset in names(all_cells)) {
  meta_all <- all_cells[[dataset]]
  counts_all <- load_dataset_counts(dataset, meta_all)
  integer_fraction <- mean(counts_all@x == floor(counts_all@x))
  cat(dataset, " retained cells=", ncol(counts_all),
      " genes=", nrow(counts_all),
      " integer_fraction=", integer_fraction, "\n")

  for (lineage in lineages) {
    lin_idx <- which(meta_all$lineage == lineage)
    meta <- copy(meta_all[lin_idx])
    counts <- counts_all[, lin_idx, drop = FALSE]
    current_lineage <- lineage
    target_states <- targets[lineage == current_lineage]
    if (!nrow(target_states)) next

    for (i in seq_len(nrow(target_states))) {
      state <- target_states$state[i]
      slug <- gsub("[^A-Za-z0-9]+", "_", state)
      prefix <- paste(dataset, lineage, slug, sep = "__")
      cat("\n", prefix, "\n")

      identity <- run_state_identity(counts, meta, state)
      ia <- copy(identity$audit)
      ia[, `:=`(
        dataset = dataset,
        lineage = lineage,
        state = state,
        analysis = "state_identity",
        status = identity$status
      )]
      identity_audit[[prefix]] <- ia
      if (!is.null(identity$de)) {
        de <- identity$de
        de[, `:=`(
          dataset = dataset,
          lineage = lineage,
          state = state,
          contrast_type = "state_vs_same_lineage_reference",
          contrast = "target_minus_reference"
        )]
        de_file <- file.path(OUT_DIR, paste0(prefix, "__state_identity_edgeR_v1.csv.gz"))
        fwrite(de, de_file)
        enrich <- run_camera_pr(
          de,
          paste0(prefix, "__state_identity"),
          list(
            dataset = dataset, lineage = lineage, state = state,
            contrast_type = "state_vs_same_lineage_reference"
          )
        )
        enrichment_all[[paste0(prefix, "_identity")]] <- enrich
        result_manifest[[paste0(prefix, "_identity")]] <- data.table(
          dataset, lineage, state,
          analysis = "state_identity",
          status = "completed",
          n_significant_fdr05 = sum(de$FDR < 0.05),
          output_file = basename(de_file)
        )
      } else {
        result_manifest[[paste0(prefix, "_identity")]] <- data.table(
          dataset, lineage, state,
          analysis = "state_identity",
          status = identity$status,
          n_significant_fdr05 = NA_integer_,
          output_file = NA_character_
        )
      }

      min_cells <- target_states$depot_de_min_cells[i]
      depot_result <- run_within_state_depot(counts, meta, state, min_cells)
      da <- copy(depot_result$audit)
      da[, `:=`(
        dataset = dataset,
        lineage = lineage,
        state = state,
        analysis = "within_state_vat_vs_sat",
        min_cells_per_depot = min_cells,
        n_pairs = depot_result$n_pairs,
        status = depot_result$status,
        mode = target_states$depot_de_mode[i]
      )]
      depot_audit[[prefix]] <- da
      if (!is.null(depot_result$de)) {
        de <- depot_result$de
        de[, `:=`(
          dataset = dataset,
          lineage = lineage,
          state = state,
          contrast_type = "within_state_vat_vs_sat",
          contrast = "VAT_minus_SAT",
          n_pairs = depot_result$n_pairs,
          min_cells_per_depot = min_cells,
          analysis_mode = target_states$depot_de_mode[i]
        )]
        de_file <- file.path(OUT_DIR, paste0(prefix, "__within_state_VAT_vs_SAT_edgeR_v1.csv.gz"))
        fwrite(de, de_file)
        enrich <- run_camera_pr(
          de,
          paste0(prefix, "__within_state_VAT_vs_SAT"),
          list(
            dataset = dataset, lineage = lineage, state = state,
            contrast_type = "within_state_vat_vs_sat"
          )
        )
        enrichment_all[[paste0(prefix, "_depot")]] <- enrich
        result_manifest[[paste0(prefix, "_depot")]] <- data.table(
          dataset, lineage, state,
          analysis = "within_state_vat_vs_sat",
          status = "completed",
          n_significant_fdr05 = sum(de$FDR < 0.05),
          output_file = basename(de_file)
        )
      } else {
        result_manifest[[paste0(prefix, "_depot")]] <- data.table(
          dataset, lineage, state,
          analysis = "within_state_vat_vs_sat",
          status = depot_result$status,
          n_significant_fdr05 = NA_integer_,
          output_file = NA_character_
        )
      }
      gc(verbose = FALSE)
    }
  }
  rm(counts_all)
  gc(verbose = FALSE)
}

fwrite(
  rbindlist(identity_audit, fill = TRUE),
  file.path(OUT_DIR, "stage32_state_identity_estimability_audit_v1.csv")
)
fwrite(
  rbindlist(depot_audit, fill = TRUE),
  file.path(OUT_DIR, "stage32_within_state_depot_estimability_audit_v1.csv")
)
manifest <- rbindlist(result_manifest, fill = TRUE)
fwrite(manifest, file.path(OUT_DIR, "stage32_analysis_manifest_v1.csv"))
enrichment <- rbindlist(enrichment_all, fill = TRUE)
fwrite(enrichment, file.path(OUT_DIR, "stage32_cameraPR_pathway_enrichment_all_v1.csv.gz"))
fwrite(
  enrichment[order(FDR, PValue), head(.SD, 15), by = .(
    dataset, lineage, state, contrast_type, collection, Direction
  )],
  file.path(OUT_DIR, "stage32_cameraPR_pathway_enrichment_top15_v1.csv")
)

capture.output(sessionInfo(), file = file.path(OUT_DIR, "stage32_sessionInfo_v1.txt"))
cat("\nStage 32 completed.\n")
