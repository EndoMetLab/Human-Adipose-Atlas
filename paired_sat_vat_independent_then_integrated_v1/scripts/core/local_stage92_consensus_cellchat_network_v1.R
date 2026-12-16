#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(scales)
})

if (.Platform$OS.type == "windows") {
  windowsFonts(Arial = windowsFont("Arial"))
}

ROOT <- "./paired_sat_vat_independent_then_integrated_v1"
IN_DIR <- file.path(ROOT, "analysis/69_stage91_broad_cellchat_paired_cohorts_v1")
OUT_DIR <- file.path(ROOT, "analysis/70_stage92_cross_cohort_consensus_cellchat_v1")
FIG_DIR <- file.path(OUT_DIR, "figures")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

GROUP_ORDER <- c(
  "Adipocyte", "Stromal/ASC", "Myeloid/DC", "Endothelial",
  "Pericyte/SMC", "Lymphoid", "Mast"
)
DISPLAY_LABEL <- c(
  "Adipocyte" = "Adipocyte", "Stromal/ASC" = "Stromal/\nASC",
  "Myeloid/DC" = "Myeloid/\nDC", "Endothelial" = "Endothelial",
  "Pericyte/SMC" = "Pericyte/\nSMC", "Lymphoid" = "Lymphoid",
  "Mast" = "Mast"
)
GROUP_COLORS <- c(
  "Adipocyte" = "#E69F00", "Stromal/ASC" = "#009E73",
  "Myeloid/DC" = "#4C78A8", "Endothelial" = "#56B4E9",
  "Pericyte/SMC" = "#9A7632", "Lymphoid" = "#7A5195",
  "Mast" = "#D55E00"
)
COHORTS <- c("CAP", "GSE176171")
DEPOTS <- c("SAT", "VAT")
TOP_CONTEXT_EDGES <- 28L
TOP_REWIRING_EDGES <- 24L
PSEUDO <- 1e-5

read_net <- function(cohort, depot) {
  path <- file.path(
    IN_DIR, sprintf("stage91_%s_%s_network_long_v1.csv", cohort, depot)
  )
  x <- fread(path)[sender %chin% GROUP_ORDER & receiver %chin% GROUP_ORDER]
  x[, `:=`(
    cohort = cohort,
    depot = depot,
    weight_fraction = interaction_weight / sum(interaction_weight)
  )]
  x[]
}

all_net <- rbindlist(lapply(COHORTS, function(cohort) {
  rbindlist(lapply(DEPOTS, function(depot) read_net(cohort, depot)))
}))

wide <- dcast(
  all_net,
  sender + receiver ~ cohort + depot,
  value.var = "weight_fraction",
  fill = 0
)
setnames(
  wide,
  c("CAP_SAT", "CAP_VAT", "GSE176171_SAT", "GSE176171_VAT"),
  c("cap_sat", "cap_vat", "gse_sat", "gse_vat")
)

wide[, `:=`(
  consensus_sat = sqrt(cap_sat * gse_sat),
  consensus_vat = sqrt(cap_vat * gse_vat),
  cap_log2fc = log2((cap_vat + PSEUDO) / (cap_sat + PSEUDO)),
  gse_log2fc = log2((gse_vat + PSEUDO) / (gse_sat + PSEUDO))
)]
wide[, `:=`(
  consensus_log2fc = (cap_log2fc + gse_log2fc) / 2,
  consistent_direction = fcase(
    cap_log2fc > 0 & gse_log2fc > 0, "VAT higher",
    cap_log2fc < 0 & gse_log2fc < 0, "SAT higher",
    default = "Discordant"
  ),
  mean_support = sqrt((consensus_sat + PSEUDO) * (consensus_vat + PSEUDO))
)]
wide[, rewiring_score := abs(consensus_log2fc) * sqrt(mean_support)]
fwrite(wide, file.path(OUT_DIR, "stage92_consensus_broad_edge_source_v1.csv"))

select_context_edges <- function(value_col) {
  x <- copy(wide)[get(value_col) > 0]
  x[, edge_value := get(value_col)]
  self <- x[sender == receiver]
  inter <- x[sender != receiver][order(-edge_value)][
    seq_len(min(.N, TOP_CONTEXT_EDGES))
  ]
  unique(rbindlist(list(self, inter)), by = c("sender", "receiver"))
}

select_rewiring_edges <- function() {
  x <- copy(wide)[
    consistent_direction != "Discordant" &
      cap_sat > 0 & cap_vat > 0 & gse_sat > 0 & gse_vat > 0
  ]
  x[sender != receiver][order(-rewiring_score)][
    seq_len(min(.N, TOP_REWIRING_EDGES))
  ]
}

NODE_RADIUS <- 0.145
theta <- pi / 14 + seq(0, 2 * pi, length.out = length(GROUP_ORDER) + 1)[
  seq_along(GROUP_ORDER)
]
NODE_POS <- data.table(
  name = GROUP_ORDER,
  x = cos(theta), y = sin(theta),
  label = unname(DISPLAY_LABEL[GROUP_ORDER]),
  color = unname(GROUP_COLORS[GROUP_ORDER])
)

edge_has_reverse <- function(edges, sender, receiver) {
  any(edges$sender == receiver & edges$receiver == sender)
}

draw_curved_edge <- function(x1, y1, x2, y2, color, lwd, curve = 0) {
  dx <- x2 - x1; dy <- y2 - y1
  dist <- sqrt(dx^2 + dy^2)
  ux <- dx / dist; uy <- dy / dist
  sx <- x1 + ux * (NODE_RADIUS + 0.018)
  sy <- y1 + uy * (NODE_RADIUS + 0.018)
  ex <- x2 - ux * (NODE_RADIUS + 0.045)
  ey <- y2 - uy * (NODE_RADIUS + 0.045)
  mx <- (sx + ex) / 2 - uy * curve * dist
  my <- (sy + ey) / 2 + ux * curve * dist
  t <- seq(0, 1, length.out = 80)
  bx <- (1 - t)^2 * sx + 2 * (1 - t) * t * mx + t^2 * ex
  by <- (1 - t)^2 * sy + 2 * (1 - t) * t * my + t^2 * ey
  lines(bx, by, col = color, lwd = lwd, lend = "round")
  arrows(
    bx[length(bx) - 3], by[length(by) - 3], bx[length(bx)], by[length(by)],
    col = color, lwd = lwd, length = 0.075, angle = 22
  )
}

draw_loop <- function(x, y, color, lwd) {
  norm <- sqrt(x^2 + y^2)
  ux <- x / norm; uy <- y / norm
  cx <- x + ux * 0.19; cy <- y + uy * 0.19
  a0 <- atan2(y - cy, x - cx)
  ang <- seq(a0 + 0.45, a0 + 2 * pi - 0.48, length.out = 90)
  radius <- 0.19
  px <- cx + radius * cos(ang); py <- cy + radius * sin(ang)
  lines(px, py, col = color, lwd = lwd, lend = "round")
  arrows(
    px[length(px) - 3], py[length(py) - 3], px[length(px)], py[length(py)],
    col = color, lwd = lwd, length = 0.075, angle = 22
  )
}

draw_network_base <- function(edges, edge_value, edge_colors, edge_widths,
                              title, legend_mode = FALSE) {
  plot.new()
  plot.window(xlim = c(-1.43, 1.43), ylim = c(-1.35, 1.35), asp = 1)
  for (i in seq_len(nrow(edges))) {
    s <- NODE_POS[name == edges$sender[i]]
    r <- NODE_POS[name == edges$receiver[i]]
    if (edges$sender[i] == edges$receiver[i]) {
      draw_loop(s$x, s$y, edge_colors[i], edge_widths[i])
    } else {
      curve <- 0
      if (edge_has_reverse(edges, edges$sender[i], edges$receiver[i])) {
        # Reversing the edge direction already reverses its perpendicular
        # vector. Keep the same curvature sign so reciprocal edges occupy
        # opposite sides of the node pair instead of collapsing together.
        curve <- 0.18
      }
      draw_curved_edge(
        s$x, s$y, r$x, r$y, edge_colors[i], edge_widths[i], curve
      )
    }
  }
  symbols(
    NODE_POS$x, NODE_POS$y, circles = rep(NODE_RADIUS, nrow(NODE_POS)),
    inches = FALSE, bg = NODE_POS$color, fg = "white", lwd = 1.5,
    add = TRUE
  )
  text(
    NODE_POS$x, NODE_POS$y, labels = NODE_POS$label,
    family = "Arial", cex = 0.82, font = 2, col = "#1F1F1F"
  )
  title(main = title, family = "Arial", font.main = 2, cex.main = 1.35)
  if (legend_mode) {
    legend(
      "bottomright", inset = c(0.00, 0.01),
      legend = c("VAT higher", "SAT higher"),
      col = c("#C9483B", "#3976A8"), lwd = 3.2,
      bty = "n", cex = 0.86, text.font = 2
    )
  }
}

open_devices <- function(stem, plot_fun, width = 7.2, height = 6.7) {
  grDevices::svg(
    file.path(FIG_DIR, paste0(stem, ".svg")),
    width = width, height = height, bg = "white", family = "Arial",
    onefile = TRUE
  )
  plot_fun(); dev.off()
  grDevices::png(
    file.path(FIG_DIR, paste0(stem, ".png")),
    width = width, height = height, units = "in", res = 600,
    bg = "white", type = "cairo-png", family = "Arial"
  )
  plot_fun(); dev.off()
}

sat_edges <- select_context_edges("consensus_sat")
vat_edges <- select_context_edges("consensus_vat")
context_max <- max(c(sat_edges$edge_value, vat_edges$edge_value))

draw_context <- function(edges, title, stem) {
  fwrite(edges, file.path(OUT_DIR, paste0(stem, "_plotted_edges.csv")))
  widths <- 0.7 + 6.5 * edges$edge_value / context_max
  colors <- alpha(
    "#555555", 0.25 + 0.62 * edges$edge_value / context_max
  )
  plot_fun <- function() {
    par(family = "Arial", mar = c(0.8, 0.8, 2.7, 0.8), xpd = NA)
    draw_network_base(edges, edges$edge_value, colors, widths, title)
  }
  open_devices(stem, plot_fun)
}

draw_context(
  sat_edges, "Cross-cohort consensus communication: SAT",
  "stage92a_consensus_sat_network_v1"
)
draw_context(
  vat_edges, "Cross-cohort consensus communication: VAT",
  "stage92b_consensus_vat_network_v1"
)

rewire <- select_rewiring_edges()
fwrite(
  rewire,
  file.path(OUT_DIR, "stage92c_consensus_vat_sat_rewiring_plotted_edges_v1.csv")
)
abs_effect <- abs(rewire$consensus_log2fc)
effect_max <- max(abs_effect)
rewire_widths <- 0.8 + 6.8 * abs_effect / effect_max
rewire_colors <- ifelse(
  rewire$consensus_log2fc > 0, "#C9483B", "#3976A8"
)
plot_fun <- function() {
  par(family = "Arial", mar = c(0.8, 0.8, 2.7, 0.8), xpd = NA)
  draw_network_base(
    rewire, rewire$consensus_log2fc, rewire_colors, rewire_widths,
    "Consistent VAT-SAT communication rewiring", legend_mode = TRUE
  )
}
open_devices("stage92c_consensus_vat_sat_rewiring_network_v1", plot_fun)

summary <- data.table(
  metric = c(
    "shared_groups", "sat_edges_available", "vat_edges_available",
    "consistent_vat_higher_edges", "consistent_sat_higher_edges",
    "discordant_edges", "context_edges_displayed", "rewiring_edges_displayed"
  ),
  value = c(
    length(GROUP_ORDER), sum(wide$consensus_sat > 0), sum(wide$consensus_vat > 0),
    sum(wide$consistent_direction == "VAT higher"),
    sum(wide$consistent_direction == "SAT higher"),
    sum(wide$consistent_direction == "Discordant"),
    TOP_CONTEXT_EDGES, TOP_REWIRING_EDGES
  )
)
fwrite(summary, file.path(OUT_DIR, "stage92_consensus_network_summary_v1.csv"))

writeLines(c(
  "Stage 92 cross-cohort consensus CellChat network completed.",
  "Counts were not pooled across cohorts.",
  "Each edge was normalized to its cohort/depot total network weight.",
  "SAT/VAT consensus edge = geometric mean of CAP and GSE176171 edge fractions.",
  "Rewiring edges require the same VAT-SAT direction in both cohorts.",
  "Rewiring line width represents absolute mean log2 fold change.",
  "Red indicates VAT higher; blue indicates SAT higher.",
  "Reciprocal edges are drawn on opposite sides of each node pair.",
  "These are cross-cohort descriptive consensus effects, not donor-level P values."
), file.path(OUT_DIR, "stage92_methods_record_v1.txt"))
writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "stage92_sessionInfo_v1.txt")
)
