suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

root <- "./paired_sat_vat_independent_then_integrated_v1"
marker_dir <- file.path(root, "analysis/72_stage97_postintegration_state_marker_validation_v1")
audit_file <- file.path(root,
  "analysis/71_stage96_postintegration_annotation_v1/stage96_all_lineages_integrated_cluster_audit_v1.csv")
out_dir <- file.path(root, "analysis/73_stage97_1_final_postintegration_annotation_v1")
fig_dir <- file.path(out_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

lineages <- c("Adipocyte", "Stromal_ASC", "Myeloid_DC")

markers <- list(
  Adipocyte = list(
    "ACOT11-enriched adipocyte (provisional)" = c("ACOT11", "ELN", "COL15A1"),
    "ATP1B3/CIDEA oxidative adipocyte" = c("ATP1B3", "CIDEA", "PGAP1"),
    "BTNL9/SLC27A2-EBF2/ALDH1A1 adipocyte" = c("BTNL9", "SLC27A2", "EBF2", "ALDH1A1"),
    "DDB2/CDKN1A DNA-damage adipocyte" = c("DDB2", "CDKN1A", "ZMAT3"),
    "IGF1/PCK1 metabolic adipocyte" = c("IGF1", "PCK1", "G0S2", "SAA1"),
    "NRCAM/TBX15 neural-adhesion adipocyte" = c("NRCAM", "TBX15", "GRIA4", "ABLIM3"),
    "OSMR/MT stress adipocyte" = c("OSMR", "MT1E", "MT2A", "LBP"),
    "VAT-enriched adipocyte continuum" = c("C6", "C7", "ISL1", "MARCO")
  ),
  Stromal_ASC = list(
    "ADAMTS16/MFAP5 ASC" = c("ADAMTS16", "MFAP5", "PTH2R"),
    "BMPER/IGF1-enriched stromal state" = c("BMPER", "IGF1", "COL15A1"),
    "CD248/MFAP4 perivascular stromal" = c("CD248", "MFAP4", "IGFBP6"),
    "CNTN4/NTM neural-associated stromal (donor-skewed)" = c("CNTN4", "NTM"),
    "CXCL14/SEMA3A adipogenic ASC" = c("CXCL14", "SEMA3A", "CD36"),
    "EPHA3/NRP1 guidance-associated ASC" = c("EPHA3", "NRP1", "PTCH2"),
    "FMO2 adipogenic ASC" = c("FMO2", "FMO1", "LIFR"),
    "HAS1/UGDH activated ASC (donor-skewed)" = c("HAS1", "UGDH"),
    "Immediate-early activated ASC" = c("FOS", "JUN", "EGR1"),
    "KIF21A/SOX6-CLDN1/IGFBP2 progenitor ASC" = c("KIF21A", "SOX6", "CLDN1", "IGFBP2"),
    "NTN1/ITGA11 ECM ASC" = c("NTN1", "ITGA11", "COL1A1"),
    "PLXNA4/VEGFC guidance-associated stromal" = c("PLXNA4", "VEGFC"),
    "SFRP2/RORA-C7/LSAMP ECM stromal" = c("SFRP2", "RORA", "LSAMP"),
    "TNC/VCAN fibrotic stromal" = c("TNC", "VCAN", "COL3A1")
  ),
  Myeloid_DC = list(
    "ACSL1/NAMPT activated resident macrophage" = c("ACSL1", "NAMPT"),
    "CD1C/FCER1A cDC2" = c("CD1C", "FCER1A"),
    "CLEC9A/XCR1 cDC1" = c("CLEC9A", "XCR1"),
    "CSF3R/FCGR3B neutrophil" = c("CSF3R", "FCGR3B"),
    "Cycling myeloid/DC" = c("MKI67", "TOP2A"),
    "ERG/THSD7A vascular-associated macrophage" = c("ERG", "THSD7A"),
    "FCN1/VCAN monocyte" = c("FCN1", "VCAN"),
    "GPNMB/HLA-II activated macrophage" = c("GPNMB", "HLA-DRA", "APOC1"),
    "IFI44L/MX1 interferon-responsive macrophage" = c("IFI44L", "MX1"),
    "LAMP3/CCR7 migratory DC" = c("LAMP3", "CCR7"),
    "Lipid-associated macrophage" = c("APOC1", "TREM2", "LPL"),
    "MAMDC2/F13A1 resident macrophage" = c("MAMDC2", "F13A1", "MRC1"),
    "NR4A-responsive macrophage" = c("NR4A1", "NAMPT"),
    "OLR1/NLRP3 inflammatory macrophage" = c("OLR1", "NLRP3"),
    "PLAC8 monocyte" = c("PLAC8", "FCGR3A"),
    "S100A8/S100A9 inflammatory macrophage" = c("S100A8", "S100A9"),
    "TIMD4/MARCO resident macrophage" = c("TIMD4", "MARCO")
  )
)

save_plot <- function(p, stem, width_mm, height_mm) {
  ggsave(file.path(fig_dir, paste0(stem, ".svg")), p,
    width = width_mm, height = height_mm, units = "mm", bg = "white")
  ggsave(file.path(fig_dir, paste0(stem, ".png")), p,
    width = width_mm, height = height_mm, units = "mm", dpi = 600, bg = "white")
}

audit <- fread(audit_file)
all_final <- list()

for (lin in lineages) {
  message("Finalizing ", lin)
  summary <- fread(file.path(marker_dir, lin, "stage97_state_validation_summary_v1.csv"))
  a <- audit[lineage == lin]
  structural <- a[, .(
    n_integrated_clusters_dominant = .N,
    n_cross_cohort_concordant_clusters = sum(structural_flag == "cross_cohort_concordant"),
    max_integrated_cluster_state_fraction = max(dominant_unified_fraction),
    total_nuclei_in_dominant_clusters = sum(n_nuclei)
  ), by = .(unified_state = dominant_unified_state)]
  final <- merge(summary, structural, by = "unified_state", all.x = TRUE)
  final[is.na(n_integrated_clusters_dominant), `:=`(
    n_integrated_clusters_dominant = 0L,
    n_cross_cohort_concordant_clusters = 0L,
    total_nuclei_in_dominant_clusters = 0L
  )]
  final[, final_annotation_tier := fcase(
    validation_tier == "cross_cohort_marker_replicated",
      "locked_cross_cohort",
    grepl("donor-skewed", unified_state, fixed = TRUE),
      "sensitivity_only_donor_skewed",
    unified_state %chin% c("CLEC9A/XCR1 cDC1", "LAMP3/CCR7 migratory DC",
      "Cycling myeloid/DC"),
      "retained_canonical_rare_state",
    unified_state == "NRCAM/TBX15 neural-adhesion adipocyte",
      "retained_cross_cohort_structural_GSE_marker_supported",
    unified_state %chin% c("ACOT11-enriched adipocyte (provisional)",
      "VAT-enriched adipocyte continuum"),
      "sensitivity_only_lineage_ambiguity",
    validation_tier == "single_cohort_state",
      "retained_cohort_specific",
    default = "review_required"
  )]
  final[, communication_eligibility := !final_annotation_tier %chin% c(
    "sensitivity_only_donor_skewed", "sensitivity_only_lineage_ambiguity",
    "review_required"
  )]
  final[, lineage := lin]
  setcolorder(final, c("lineage", "unified_state", "final_annotation_tier",
    "communication_eligibility", "validation_tier"))
  fwrite(final, file.path(out_dir,
    paste0("stage97_1_", lin, "_final_annotation_decision_table_v1.csv")))
  all_final[[lin]] <- final

  marker_map <- rbindlist(lapply(names(markers[[lin]]), function(state) {
    data.table(
      unified_state = state,
      gene = markers[[lin]][[state]],
      marker_order = seq_along(markers[[lin]][[state]])
    )
  }))
  marker_map[, state_order := match(unified_state, names(markers[[lin]]))]
  marker_map[, global_order := seq_len(.N)]

  desc <- rbindlist(lapply(c("CAP", "GSE176171"), function(ds) {
    x <- fread(file.path(marker_dir, lin,
      paste0("stage97_", ds, "_state_expression_summary_v1.csv.gz")))
    x[gene %chin% marker_map$gene,
      .(dataset, unified_state, gene, pct_target, mean_logexpr_target,
        detection_delta, mean_logexpr_delta)]
  }), fill = TRUE)
  plot_dt <- merge(marker_map, desc,
    by = c("unified_state", "gene"), all.x = TRUE, allow.cartesian = TRUE)
  plot_dt[, state_short := unified_state]
  plot_dt[, state_short := gsub(" adipocyte$| ASC$| macrophage$| stromal$| state$| continuum$",
    "", state_short)]
  state_levels <- unique(marker_map[order(state_order), unified_state])
  short_levels <- unique(plot_dt[match(state_levels, unified_state), state_short])
  plot_dt[, state_short := factor(state_short, levels = short_levels)]
  gene_levels <- rev(marker_map[order(global_order), gene])
  plot_dt[, gene := factor(gene, levels = unique(gene_levels))]
  plot_dt[, dataset := factor(dataset, levels = c("CAP", "GSE176171"))]

  p <- ggplot(plot_dt, aes(state_short, gene)) +
    geom_point(aes(size = 100 * pct_target, colour = mean_logexpr_target),
      alpha = 0.95, na.rm = TRUE) +
    facet_grid(dataset ~ ., scales = "free_y", space = "free_y") +
    scale_size_continuous(range = c(0.2, 5.2), limits = c(0, 100),
      breaks = c(25, 50, 75), name = "Expressed (%)") +
    scale_colour_gradient(low = "#E6E6E6", high = "#9E2F2F",
      name = "Mean log1p\nCP10K") +
    labs(x = NULL, y = NULL,
      title = paste(gsub("_", "/", lin), "raw-count marker support")) +
    theme_classic(base_size = 10, base_family = "Arial") +
    theme(
      axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1,
        size = 9.5, face = "bold"),
      axis.text.y = element_text(size = 9.2, face = "bold"),
      strip.text.y = element_text(size = 10.5, face = "bold"),
      strip.background = element_rect(fill = "#F2F2F2", colour = "#B0B0B0",
        linewidth = 0.35),
      plot.title = element_text(size = 13, face = "bold"),
      legend.title = element_text(size = 9.5, face = "bold"),
      legend.text = element_text(size = 9),
      legend.position = "right",
      panel.spacing.y = grid::unit(2.5, "mm")
    )
  dims <- switch(lin,
    Adipocyte = c(270, 205),
    Stromal_ASC = c(340, 275),
    Myeloid_DC = c(390, 300))
  save_plot(p, paste0("stage97_1_", lin,
    "_cross_cohort_raw_count_marker_dotplot_v1"), dims[1], dims[2])
  fwrite(plot_dt, file.path(out_dir,
    paste0("stage97_1_", lin, "_marker_dotplot_source_v1.csv")))
}

final_all <- rbindlist(all_final, fill = TRUE)
fwrite(final_all, file.path(out_dir,
  "stage97_1_all_lineages_final_annotation_decision_table_v1.csv"))
fwrite(final_all[, .N, by = .(lineage, final_annotation_tier)][order(lineage, final_annotation_tier)],
  file.path(out_dir, "stage97_1_final_annotation_tier_summary_v1.csv"))

writeLines(c(
  "# Stage 97.1 final post-integration annotation record", "",
  "- Final labels are evidence-tiered rather than uniformly declared as novel subtypes.",
  "- `locked_cross_cohort` requires replicated donor/sample-blocked raw-count markers in CAP and GSE176171.",
  "- Cohort-specific programs are retained with an explicit scope restriction.",
  "- Donor-skewed states are sensitivity-only and are not eligible for primary communication claims.",
  "- The provisional CAP ACOT11/ECM-like adipocyte state and the GSE176171 VAT-enriched adipocyte/immune-signal continuum are sensitivity-only because of lineage-ambiguity markers.",
  "- Neural-adhesion adipocytes have cross-cohort structural support and GSE176171 marker support; CAP within-library state-vs-rest pseudobulk testing is not estimable because the state dominates a subset of libraries.",
  "- Marker dot plots show raw-count-derived log1p(CP10K) summaries separately for each cohort; no Harmony expression is displayed."
), file.path(out_dir, "stage97_1_methods_and_decision_record_v1.md"))
writeLines(capture.output(sessionInfo()), file.path(out_dir,
  "stage97_1_sessionInfo_v1.txt"))
