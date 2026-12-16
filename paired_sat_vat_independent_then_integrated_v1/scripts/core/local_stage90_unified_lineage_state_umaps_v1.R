#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(svglite)
  library(ragg)
})

ROOT <- "./paired_sat_vat_independent_then_integrated_v1"
BASE_DIR <- file.path(ROOT, "analysis/68_final_lineage_harmony_integration_v1")

state_maps <- list(
  Adipocyte = c(
    "BTNL9/SLC27A2 adipocyte state" = "BTNL9/SLC27A2-EBF2/ALDH1A1 adipocyte",
    "EBF2/ALDH1A1 adipocyte" = "BTNL9/SLC27A2-EBF2/ALDH1A1 adipocyte",
    "ACOT11-enriched adipocyte state (provisional)" = "ACOT11-enriched adipocyte (provisional)",
    "NRCAM/TBX15-high adipocyte state" = "NRCAM/TBX15 neural-adhesion adipocyte",
    "NRCAM/TBX15 neural-adhesion adipocyte continuum" = "NRCAM/TBX15 neural-adhesion adipocyte",
    "IGF1/CEACAM1 adipocyte state" = "IGF1/PCK1 metabolic adipocyte",
    "G0S2/PCK1 metabolic-stress continuum" = "IGF1/PCK1 metabolic adipocyte",
    "DDB2/ZMAT3 DNA-damage adipocyte state" = "DDB2/CDKN1A DNA-damage adipocyte",
    "DDB2/CDKN1A DNA-damage program" = "DDB2/CDKN1A DNA-damage adipocyte",
    "ATP1B3/PGAP1-high adipocyte state" = "ATP1B3/CIDEA oxidative adipocyte",
    "ATP1B3/CIDEA oxidative adipocyte" = "ATP1B3/CIDEA oxidative adipocyte",
    "OSMR/MT-high stress adipocyte state" = "OSMR/MT stress adipocyte",
    "VAT-enriched adipocyte continuum" = "VAT-enriched adipocyte continuum"
  ),
  Stromal_ASC = c(
    "BMPER/IGF1-enriched stromal state" = "BMPER/IGF1-enriched stromal state",
    "SFRP2/RORA ECM ASC" = "SFRP2/RORA-C7/LSAMP ECM stromal",
    "C7/LSAMP stromal state" = "SFRP2/RORA-C7/LSAMP ECM stromal",
    "CD36/CXCL14 adipogenic ASC" = "CXCL14/SEMA3A adipogenic ASC",
    "KCND2/SEMA3A SAT-associated ASC" = "CXCL14/SEMA3A adipogenic ASC",
    "EBF2/ADAMTS16 ASC" = "ADAMTS16/MFAP5 ASC",
    "ADAMTS16/MFAP5 ASC" = "ADAMTS16/MFAP5 ASC",
    "NTN1/ITGA11 ECM ASC" = "NTN1/ITGA11 ECM ASC",
    "FMO2/ABCA9 adipogenic ASC" = "FMO2 adipogenic ASC",
    "FMO2/LIFR adipogenic ASC" = "FMO2 adipogenic ASC",
    "KIF21A/SOX6 stromal state" = "KIF21A/SOX6-CLDN1/IGFBP2 progenitor ASC",
    "CLDN1/IGFBP2 progenitor ASC" = "KIF21A/SOX6-CLDN1/IGFBP2 progenitor ASC",
    "Immediate-early activated ASC" = "Immediate-early activated ASC",
    "PLXNA4/VEGFC guidance-associated stromal" = "PLXNA4/VEGFC guidance-associated stromal",
    "EPHA3/PTCH2 ASC" = "EPHA3/NRP1 guidance-associated ASC",
    "EPHA3/NRP1 guidance-associated ASC" = "EPHA3/NRP1 guidance-associated ASC",
    "HAS1/UGDH activated ASC (donor-skewed)" = "HAS1/UGDH activated ASC (donor-skewed)",
    "CNTN4/NTM neural-associated stromal (donor-skewed)" = "CNTN4/NTM neural-associated stromal (donor-skewed)",
    "CD248/MFAP4 perivascular stromal" = "CD248/MFAP4 perivascular stromal",
    "TNC/VCAN fibrotic stromal" = "TNC/VCAN fibrotic stromal"
  ),
  Myeloid_DC = c(
    "MAMDC2/ABCA6 resident macrophage" = "MAMDC2/F13A1 resident macrophage",
    "MAMDC2/F13A1 resident macrophage" = "MAMDC2/F13A1 resident macrophage",
    "GPNMB/HLA-II activated macrophage" = "GPNMB/HLA-II activated macrophage",
    "NR4A-responsive macrophage" = "NR4A-responsive macrophage",
    "TIMD4/MARCO resident macrophage" = "TIMD4/MARCO resident macrophage",
    "FCN1/VCAN monocyte" = "FCN1/VCAN monocyte",
    "ACSL1/NAMPT activated resident macrophage" = "ACSL1/NAMPT activated resident macrophage",
    "APOC1/TPRG1 lipid-associated macrophage" = "Lipid-associated macrophage",
    "DCSTAMP/PLA2G7 lipid-associated macrophage" = "Lipid-associated macrophage",
    "SERPINA1/PLAC8 monocyte" = "PLAC8 monocyte",
    "FCGR3A/PLAC8 monocyte" = "PLAC8 monocyte",
    "CD1C/FCER1A cDC2" = "CD1C/FCER1A cDC2",
    "IFI44L/MX1 interferon-responsive macrophage" = "IFI44L/MX1 interferon-responsive macrophage",
    "OLR1/NLRP3 inflammatory macrophage" = "OLR1/NLRP3 inflammatory macrophage",
    "Cycling myeloid/DC" = "Cycling myeloid/DC",
    "CLEC9A/XCR1 cDC1" = "CLEC9A/XCR1 cDC1",
    "LAMP3/CCR7 migratory DC" = "LAMP3/CCR7 migratory DC",
    "ERG/THSD7A vascular-associated macrophage" = "ERG/THSD7A vascular-associated macrophage",
    "S100A8/S100A9 inflammatory macrophage" = "S100A8/S100A9 inflammatory macrophage",
    "CSF3R/FCGR3B neutrophil" = "CSF3R/FCGR3B neutrophil"
  )
)

display_names <- c(
  Adipocyte = "Adipocyte",
  Stromal_ASC = "Stromal/ASC",
  Myeloid_DC = "Myeloid/DC"
)
seeds <- c(Adipocyte = 9001L, Stromal_ASC = 9002L, Myeloid_DC = 9003L)

save_svg_png <- function(plot, stem, width_mm = 285, height_mm = 170) {
  svglite::svglite(paste0(stem, ".svg"), width = width_mm / 25.4,
    height = height_mm / 25.4, bg = "white")
  print(plot)
  dev.off()
  ragg::agg_png(paste0(stem, ".png"), width = width_mm / 25.4,
    height = height_mm / 25.4, units = "in", res = 600, background = "white")
  print(plot)
  dev.off()
}

mapping_records <- list()
for (lineage in names(state_maps)) {
  out_dir <- file.path(BASE_DIR, lineage)
  fig_dir <- file.path(out_dir, "figures")
  source_file <- file.path(out_dir,
    paste0("stage89_", lineage, "_harmony_umap_source_v1.csv.gz"))
  coords <- fread(source_file)
  state_map <- state_maps[[lineage]]
  missing_states <- setdiff(unique(coords$independent_state), names(state_map))
  if (length(missing_states)) {
    stop(lineage, " has unmapped states: ", paste(missing_states, collapse = "; "))
  }
  coords[, unified_state := unname(state_map[independent_state])]
  if (anyNA(coords$unified_state)) stop(lineage, " contains NA unified labels")

  mapping_records[[lineage]] <- unique(coords[, .(
    lineage, dataset, independent_state, unified_state
  )])
  fwrite(coords, file.path(out_dir,
    paste0("stage90_", lineage, "_unified_state_umap_source_v1.csv.gz")),
    compress = "gzip")

  state_counts <- coords[, .N, by = unified_state][order(-N, unified_state)]
  state_levels <- state_counts$unified_state
  coords[, unified_state := factor(unified_state, levels = state_levels)]
  state_colours <- setNames(
    grDevices::hcl.colors(length(state_levels), palette = "Dynamic", rev = FALSE),
    state_levels
  )
  set.seed(seeds[[lineage]])
  plot_dt <- coords[sample.int(.N)]

  theme_atlas <- theme_classic(base_size = 11, base_family = "Arial") + theme(
    axis.title = element_text(size = 12.5, face = "bold"),
    axis.text = element_blank(), axis.ticks = element_blank(),
    plot.title = element_text(size = 15, face = "bold"),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 8.2),
    legend.key.height = grid::unit(3.6, "mm"), panel.grid = element_blank()
  )
  p <- ggplot(plot_dt, aes(UMAP_1, UMAP_2, colour = unified_state)) +
    geom_point(size = 0.38, alpha = 0.86, stroke = 0) +
    scale_colour_manual(values = state_colours, drop = TRUE) +
    coord_equal() +
    labs(
      title = paste(display_names[[lineage]], "states in the integrated space"),
      x = "UMAP 1", y = "UMAP 2", colour = "State"
    ) +
    theme_atlas +
    guides(colour = guide_legend(override.aes = list(size = 3.1, alpha = 1)))

  stem <- file.path(fig_dir,
    paste0("stage89_", lineage, "_umap_by_unified_state_v1"))
  save_svg_png(p, stem)
}

mapping <- rbindlist(mapping_records, use.names = TRUE)
setorder(mapping, lineage, unified_state, dataset, independent_state)
fwrite(mapping, file.path(BASE_DIR, "stage90_unified_state_mapping_v1.csv"))
writeLines(c(
  "# Stage 90 unified lineage-state UMAPs",
  "",
  "- Coordinates are the locked Stage 89 lineage-specific Harmony UMAP coordinates.",
  "- Dataset was not used for colour or faceting in the new figures.",
  "- Independent labels with reciprocal-nearest or strong marker-level correspondence were assigned a shared conservative state label.",
  "- Cohort/donor-sensitive programs without a defensible counterpart were retained as separate conservative labels without displaying dataset names.",
  "- These unified labels are visualization labels; donor-level original counts remain required for differential expression and compositional testing.",
  "- Output backend: R/ggplot2; Arial; editable SVG and 600-dpi PNG."
), file.path(BASE_DIR, "stage90_unified_state_umap_record_v1.md"))
writeLines(capture.output(sessionInfo()),
  file.path(BASE_DIR, "stage90_unified_state_umap_sessionInfo_v1.txt"))
cat("Stage 90 unified lineage-state UMAPs complete\n")
