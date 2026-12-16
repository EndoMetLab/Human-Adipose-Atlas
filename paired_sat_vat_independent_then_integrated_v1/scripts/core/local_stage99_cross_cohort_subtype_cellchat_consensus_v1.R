suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})

root <- "./paired_sat_vat_independent_then_integrated_v1"
in_dir <- file.path(root, "analysis/74_stage98_subtype_cellchat_paired_cohorts_v1")
out_dir <- file.path(root, "analysis/75_stage99_cross_cohort_subtype_cellchat_consensus_v1")
fig_dir <- file.path(out_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

cohorts <- c("CAP", "GSE176171")
key_cols <- c("source", "target", "interaction_name")

read_lr <- function(cohort, depot) {
  x <- fread(file.path(in_dir,
    paste0("stage98_", cohort, "_", depot, "_significant_lr_v1.csv.gz")))
  x[, .(
    source, target, interaction_name, interaction_name_2,
    ligand, receptor, pathway_name, annotation, prob, pval
  )]
}

read_groups <- function(cohort) {
  x <- fread(file.path(in_dir,
    paste0("stage98_", cohort, "_balanced_subtype_sampling_manifest_v1.csv.gz")))
  x[, .(n_cells = .N, n_donors = uniqueN(donor_id)), by = .(depot, subtype)]
}

make_depot_difference <- function(cohort) {
  sat <- read_lr(cohort, "SAT")
  vat <- read_lr(cohort, "VAT")
  setnames(sat, c("prob", "pval"), c("SAT_prob", "SAT_pval"))
  setnames(vat, c("prob", "pval"), c("VAT_prob", "VAT_pval"))
  descriptive <- c("interaction_name_2", "ligand", "receptor", "pathway_name", "annotation")
  x <- merge(sat, vat, by = key_cols, all = TRUE,
    suffixes = c("_SAT", "_VAT"), sort = FALSE)
  for (v in descriptive) {
    a <- paste0(v, "_SAT")
    b <- paste0(v, "_VAT")
    x[, (v) := fcoalesce(get(a), get(b))]
    x[, c(a, b) := NULL]
  }
  x[is.na(SAT_prob), `:=`(SAT_prob = 0, SAT_pval = 1)]
  x[is.na(VAT_prob), `:=`(VAT_prob = 0, VAT_pval = 1)]

  groups <- read_groups(cohort)
  common_states <- intersect(groups[depot == "SAT", subtype],
    groups[depot == "VAT", subtype])
  x[, common_state_contrast := source %chin% common_states & target %chin% common_states]
  x[, `:=`(
    cohort = cohort,
    delta_prob_VAT_minus_SAT = VAT_prob - SAT_prob,
    log2_ratio_VAT_over_SAT = log2((VAT_prob + 1e-6) / (SAT_prob + 1e-6)),
    direction = fcase(VAT_prob > SAT_prob, "VAT_higher",
      VAT_prob < SAT_prob, "SAT_higher", default = "equal")
  )]
  eligible <- x[common_state_contrast == TRUE]
  eligible[, VAT_percentile := frank(delta_prob_VAT_minus_SAT,
    ties.method = "average") / .N]
  eligible[, SAT_percentile := frank(-delta_prob_VAT_minus_SAT,
    ties.method = "average") / .N]
  x <- merge(x, eligible[, c(key_cols, "VAT_percentile", "SAT_percentile"), with = FALSE],
    by = key_cols, all.x = TRUE, sort = FALSE)
  setcolorder(x, c("cohort", key_cols, "interaction_name_2", "ligand", "receptor",
    "pathway_name", "annotation", "common_state_contrast", "SAT_prob", "VAT_prob",
    "delta_prob_VAT_minus_SAT", "log2_ratio_VAT_over_SAT", "direction",
    "SAT_pval", "VAT_pval", "VAT_percentile", "SAT_percentile"))
  fwrite(x, file.path(out_dir,
    paste0("stage99_", cohort, "_SAT_VAT_subtype_lr_difference_v1.csv.gz")),
    compress = "gzip")
  x
}

diffs <- setNames(lapply(cohorts, make_depot_difference), cohorts)

cap <- diffs$CAP[common_state_contrast == TRUE]
gse <- diffs$GSE176171[common_state_contrast == TRUE]
cap_keep <- cap[, .(
  source, target, interaction_name, interaction_name_2, ligand, receptor,
  pathway_name, annotation,
  CAP_SAT_prob = SAT_prob, CAP_VAT_prob = VAT_prob,
  CAP_delta = delta_prob_VAT_minus_SAT,
  CAP_log2_ratio = log2_ratio_VAT_over_SAT,
  CAP_VAT_percentile = VAT_percentile, CAP_SAT_percentile = SAT_percentile
)]
gse_keep <- gse[, .(
  source, target, interaction_name,
  GSE_SAT_prob = SAT_prob, GSE_VAT_prob = VAT_prob,
  GSE_delta = delta_prob_VAT_minus_SAT,
  GSE_log2_ratio = log2_ratio_VAT_over_SAT,
  GSE_VAT_percentile = VAT_percentile, GSE_SAT_percentile = SAT_percentile
)]
consensus <- merge(cap_keep, gse_keep, by = key_cols, all = FALSE, sort = FALSE)
consensus[, consensus_direction := fcase(
  CAP_delta > 0 & GSE_delta > 0, "VAT_higher_both",
  CAP_delta < 0 & GSE_delta < 0, "SAT_higher_both",
  default = "discordant_or_equal"
)]
consensus[, consensus_percentile := fcase(
  consensus_direction == "VAT_higher_both",
    (CAP_VAT_percentile + GSE_VAT_percentile) / 2,
  consensus_direction == "SAT_higher_both",
    (CAP_SAT_percentile + GSE_SAT_percentile) / 2,
  default = NA_real_
)]
consensus[, sender_lineage := sub(":.*$", "", source)]
consensus[, receiver_lineage := sub(":.*$", "", target)]
consensus[, inter_lineage := sender_lineage != receiver_lineage]
setorder(consensus, consensus_direction, -consensus_percentile,
  source, target, interaction_name)
fwrite(consensus, file.path(out_dir,
  "stage99_cross_cohort_subtype_lr_consensus_v1.csv.gz"), compress = "gzip")

focus <- consensus[inter_lineage == TRUE &
  (grepl("^Adipo:", source) | grepl("^Adipo:", target))]
fwrite(focus, file.path(out_dir,
  "stage99_cross_cohort_adipocyte_niche_lr_consensus_v1.csv"))

igf_audit <- rbindlist(lapply(cohorts, function(cohort) {
  rbindlist(lapply(c("SAT", "VAT"), function(depot) {
    x <- read_lr(cohort, depot)
    x[(ligand %chin% c("IGF1", "IGF2") | grepl("IGF", interaction_name)) &
      (grepl("neural-adhesion", source) | grepl("neural-adhesion", target)),
      .(cohort = cohort, depot = depot, source, target, ligand, receptor,
        interaction_name, pathway_name, prob, pval)]
  }))
}))
fwrite(igf_audit, file.path(out_dir,
  "stage99_neural_adhesion_adipocyte_IGF_axis_audit_v1.csv"))

aggregate_network <- function(direction_name, top_n = 24L) {
  z <- consensus[consensus_direction == direction_name & inter_lineage == TRUE]
  if (!nrow(z)) return(data.table())
  z[, edge_strength := pmin(abs(CAP_delta), abs(GSE_delta))]
  net <- z[, .(
    n_concordant_lr = .N,
    aggregate_strength = sum(edge_strength),
    max_consensus_percentile = max(consensus_percentile),
    representative_lr = interaction_name[which.max(edge_strength)],
    representative_pathway = pathway_name[which.max(edge_strength)]
  ), by = .(source, target)]
  setorder(net, -aggregate_strength, -n_concordant_lr)
  head(net, top_n)
}

vat_net <- aggregate_network("VAT_higher_both")
sat_net <- aggregate_network("SAT_higher_both")
fwrite(vat_net, file.path(out_dir,
  "stage99_cross_cohort_VAT_higher_subtype_network_edges_v1.csv"))
fwrite(sat_net, file.path(out_dir,
  "stage99_cross_cohort_SAT_higher_subtype_network_edges_v1.csv"))

short_label <- function(x) {
  x <- sub("^(Adipo|ASC|Myeloid): ", "", x)
  x <- gsub(" adipocyte| macrophage| monocyte| stromal| associated| responsive",
    "", x)
  x
}

plot_network <- function(edges, title, stem) {
  if (!nrow(edges)) return(invisible(NULL))
  nodes <- data.table(node = unique(c(edges$source, edges$target)))
  nodes[, lineage := sub(":.*$", "", node)]
  x_map <- c(Myeloid = -1.25, ASC = 0, Adipo = 1.25)
  nodes[, x := unname(x_map[lineage])]
  nodes[, y := {
    n <- .N
    if (n == 1L) 0 else seq(1, -1, length.out = n)
  }, by = lineage]
  nodes[, label := short_label(node)]
  e <- merge(edges, nodes[, .(source = node, x, y)], by = "source")
  setnames(e, c("x", "y"), c("x_source", "y_source"))
  e <- merge(e, nodes[, .(target = node, x, y)], by = "target")
  setnames(e, c("x", "y"), c("x_target", "y_target"))
  e[, `:=`(dx = x_target - x_source, dy = y_target - y_source)]
  e[, dist := sqrt(dx^2 + dy^2)]
  e[, `:=`(
    x_start = x_source + 0.055 * dx / pmax(dist, 1e-6),
    y_start = y_source + 0.055 * dy / pmax(dist, 1e-6),
    x_end = x_target - 0.075 * dx / pmax(dist, 1e-6),
    y_end = y_target - 0.075 * dy / pmax(dist, 1e-6)
  )]
  e[, pair_key := fifelse(source < target,
    paste(source, target, sep = "||"), paste(target, source, sep = "||"))]
  reciprocal <- e[, uniqueN(paste(source, target)) > 1L, by = pair_key]
  setnames(reciprocal, "V1", "is_reciprocal")
  e <- merge(e, reciprocal, by = "pair_key", all.x = TRUE)
  e[, curvature := fifelse(is_reciprocal,
    fifelse(source < target, 0.16, -0.16), 0.04)]
  lineage_colours <- c(Adipo = "#D28E2C", ASC = "#3A8F78", Myeloid = "#5B6EA6")

  p <- ggplot()
  for (cv in sort(unique(e$curvature))) {
    p <- p + geom_curve(data = e[curvature == cv],
      aes(x = x_start, y = y_start, xend = x_end, yend = y_end,
        linewidth = aggregate_strength, alpha = n_concordant_lr),
      curvature = cv, colour = "#5B5B5B", lineend = "round",
      arrow = arrow(type = "closed", length = unit(2.6, "mm")))
  }
  p <- p +
    geom_point(data = nodes, aes(x, y, fill = lineage), shape = 21,
      size = 7.2, stroke = 0.8, colour = "white") +
    geom_label(data = nodes,
      aes(x = x + fifelse(lineage == "Myeloid", -0.075,
        fifelse(lineage == "Adipo", 0.075, 0)),
        y = y + fifelse(lineage == "ASC", 0.075, 0),
        label = label,
        hjust = fifelse(lineage == "Myeloid", 1,
          fifelse(lineage == "Adipo", 0, 0.5))),
      family = "Arial", fontface = "bold", size = 3.0,
      fill = scales::alpha("white", 0.9), colour = "black",
      linewidth = 0, label.padding = unit(0.08, "lines")) +
    scale_fill_manual(values = lineage_colours, guide = "none") +
    scale_linewidth_continuous(range = c(0.35, 2.1), name = "Aggregate\nLR change") +
    scale_alpha_continuous(range = c(0.35, 0.85), name = "Concordant\nLR pairs") +
    coord_cartesian(xlim = c(-2.2, 2.2), ylim = c(-1.18, 1.18), clip = "off") +
    labs(title = title, x = NULL, y = NULL) +
    theme_void(base_family = "Arial") +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0),
      legend.title = element_text(size = 9.5, face = "bold"),
      legend.text = element_text(size = 9),
      legend.position = "right",
      plot.margin = margin(22, 24, 18, 24)
    )
  ggsave(file.path(fig_dir, paste0(stem, ".svg")), p,
    width = 310, height = 205, units = "mm", bg = "white")
  ggsave(file.path(fig_dir, paste0(stem, ".png")), p,
    width = 310, height = 205, units = "mm", dpi = 600, bg = "white")
}

plot_network(vat_net, "Cross-cohort VAT-higher subtype communication",
  "stage99_cross_cohort_VAT_higher_subtype_network_v1")
plot_network(sat_net, "Cross-cohort SAT-higher subtype communication",
  "stage99_cross_cohort_SAT_higher_subtype_network_v1")

summary <- data.table(
  metric = c(
    "CAP common-state LR comparisons", "GSE176171 common-state LR comparisons",
    "cross-cohort matched LR axes", "VAT-higher in both cohorts",
    "SAT-higher in both cohorts", "discordant/equal",
    "VAT-higher inter-lineage axes", "SAT-higher inter-lineage axes",
    "neural-adhesion IGF audit rows"
  ),
  value = c(
    nrow(cap), nrow(gse), nrow(consensus),
    sum(consensus$consensus_direction == "VAT_higher_both"),
    sum(consensus$consensus_direction == "SAT_higher_both"),
    sum(consensus$consensus_direction == "discordant_or_equal"),
    sum(consensus$consensus_direction == "VAT_higher_both" & consensus$inter_lineage),
    sum(consensus$consensus_direction == "SAT_higher_both" & consensus$inter_lineage),
    nrow(igf_audit)
  )
)
fwrite(summary, file.path(out_dir, "stage99_run_summary_v1.csv"))

writeLines(c(
  "# Stage 99 cross-cohort subtype CellChat consensus", "",
  "- CellChat was run independently in CAP-SAT, CAP-VAT, GSE176171-SAT and GSE176171-VAT.",
  "- Direct SAT-VAT LR differences are restricted to sender and receiver states present in both depots within a cohort.",
  "- CAP and GSE176171 probabilities are not pooled because count preprocessing differs; concordance uses within-cohort direction and percentile rank.",
  "- A consensus edge requires the same LR interaction, sender and receiver to shift in the same direction in both cohorts.",
  "- CellChat aggregate probabilities remain association-level evidence and are not direct proof of causality.",
  "- Depot-specific states are retained in Stage 98 cohort/depot tables but are not forced into a direct SAT-VAT contrast."
), file.path(out_dir, "stage99_methods_and_reproducibility_record_v1.md"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "stage99_sessionInfo_v1.txt"))
