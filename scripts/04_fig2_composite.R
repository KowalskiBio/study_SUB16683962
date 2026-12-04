#!/usr/bin/env Rscript
# ================================================================================
# Step 4, Figure 2 composite: panels A–D on one canvas (layout only, runs in seconds)
# Reads the panels saved by 04_fig2ab_composition_chord.R and 04_fig2cd_volcano.R, so
# layout changes do not need the panels to be recomputed. Long subtitles are dropped
# here; that information belongs in the figure legend.
# Run first:  scripts/04_fig2ab_composition_chord.R, scripts/04_fig2cd_volcano.R
# Usage:      Rscript scripts/04_fig2_composite.R
# Output:     results_240419/figures/paired/Figure2_composite.{png,pdf}
# ================================================================================

PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())   # repository root (see README)

suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

FIG_DIR <- file.path(PROJECT_ROOT, "results_240419", "figures", "paired")
WIDTH   <- 16                         # inches; the whole figure is scaled down together for print
HEIGHT  <- 15
panel_title <- theme(plot.title = element_text(size = 16), plot.subtitle = element_text(size = 12))

pA <- readRDS(file.path(FIG_DIR, "fig2_panel_A.rds")) + labs(title = "Genus composition by sample type", subtitle = NULL) + panel_title +
  theme(legend.text = element_text(size = 12, face = "italic"), legend.key.size = unit(0.6, "cm"))
pB <- wrap_elements(full = readRDS(file.path(FIG_DIR, "fig2_panel_B.rds")))
vol <- lapply(readRDS(file.path(FIG_DIR, "fig2_panels_CD.rds")), function(p) p + panel_title)

top    <- (pA | pB) + plot_layout(widths = c(1.15, 1))
bottom <- (vol[[1]] | vol[[2]]) + plot_layout(guides = "collect")
fig <- (top / bottom) + plot_layout(heights = c(1, 0.9)) +
  plot_annotation(tag_levels = "A",
                  theme = theme(plot.background = element_rect(fill = "white", colour = NA))) &
  theme(plot.tag = element_text(size = 22, face = "bold"))

ggsave(file.path(FIG_DIR, "Figure2_composite.png"), fig, width = WIDTH, height = HEIGHT, dpi = 300, bg = "white")
ggsave(file.path(FIG_DIR, "Figure2_composite.pdf"), fig, width = WIDTH, height = HEIGHT, bg = "white")
message("Saved: ", file.path(FIG_DIR, "Figure2_composite.{png,pdf}"))
