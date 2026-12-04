#!/usr/bin/env Rscript
# ================================================================================
# Step 4, Figure 2C and 2D (site branch): LinDA volcanoes, BC vs SR and SC vs SR
# LinDA results from scripts/03_da.R (paired, (1 | patient_id), genus level, same samples
# and pairs). Both contrasts have SR as the reference, so left = higher in rectal swab,
# right = higher in the colon specimen. Significant = BH q < Q_CUT and |log2FC| > LFC_CUT.
# Both panels share axis limits so effect sizes are directly comparable.
# Run first:  scripts/03_da.R
# Usage:      Rscript scripts/04_fig2cd_volcano.R            (10% prevalence filter, default)
#             DA_PREVALENCE=0.20 Rscript scripts/04_fig2cd_volcano.R
# Output:     results_240419/figures/paired/volcano_linda/ (PNG + PDF + plotted data),
#             and fig2_panels_CD.rds for scripts/04_fig2_composite.R
# ================================================================================

PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())   # repository root (see README)

suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(ggrepel); library(patchwork) })

RESULTS_DIR  <- file.path(PROJECT_ROOT, "results_240419")
PREVALENCE   <- as.numeric(Sys.getenv("DA_PREVALENCE", "0.10"))
DA_DIR       <- if (abs(PREVALENCE - 0.20) < 1e-9) "da_methods" else sprintf("da_methods_prev%02d", round(100 * PREVALENCE))
Q_CUT        <- 0.05
LFC_CUT      <- 1                         # significant = q < Q_CUT and |log2FC| > LFC_CUT (2-fold)
CONTRASTS    <- c("BC_vs_SR", "SC_vs_SR")
PANEL_TITLE  <- c(BC_vs_SR = "Biopsy (BC) vs rectal swab (SR)",
                  SC_vs_SR = "Surgery-site swab (SC) vs rectal swab (SR)")
COLORS       <- c("Higher in BC" = "#F8766D", "Higher in SC" = "#00BA38",
                  "Higher in SR" = "#619CFF", "Not significant" = "grey75")
OUT_DIR      <- file.path(RESULTS_DIR, "figures", "paired", "volcano_linda")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# shared study-figure text sizes (same in every section of this script)
theme_study <- function() theme_minimal(base_size = 14) +
  theme(plot.title = element_text(size = 18), plot.subtitle = element_text(size = 13),
        axis.text = element_text(size = 12), axis.title = element_text(size = 14),
        strip.text = element_text(size = 14), legend.text = element_text(size = 13))


v <- bind_rows(lapply(CONTRASTS, function(cn) {
  read.csv(file.path(RESULTS_DIR, "tables", "paired", DA_DIR, sprintf("da_all_methods_long_%s.csv", cn))) %>%
    filter(method == "LinDA", !is.na(q)) %>%
    transmute(contrast = cn, genus, log2FC = effect, p, q)
})) %>%
  mutate(group1 = paste0("Higher in ", substr(contrast, 1, 2)),
         call = case_when(q < Q_CUT & log2FC > LFC_CUT ~ group1,
                          q < Q_CUT & log2FC < -LFC_CUT ~ "Higher in SR",
                          TRUE ~ "Not significant"),
         call = factor(call, levels = names(COLORS)),
         neglog10q = -log10(q),
         panel = factor(PANEL_TITLE[contrast], levels = PANEL_TITLE[CONTRASTS]))
write.csv(dplyr::select(v, contrast, genus, log2FC, p, q, call), file.path(OUT_DIR, "volcano_linda_data.csv"), row.names = FALSE)

n_sig <- v %>% group_by(contrast) %>%
  summarise(lbl = sprintf("%d genera with q < %.2f and |log2FC| > %g", sum(call != "Not significant"), Q_CUT, LFC_CUT), .groups = "drop")
n_sig <- setNames(n_sig$lbl, n_sig$contrast)
x_lim <- range(v$log2FC) + c(-0.6, 1.2)          # shared by both panels; room for labels on the right
y_lim <- c(0, max(v$neglog10q) * 1.05)

# Same look as the alpha/beta figures (section 1): theme_minimal, plain panel
# title + stats subtitle per panel, overall title/subtitle via patchwork, legend on the right.
volcano_panel <- function(cn) {
  d <- filter(v, contrast == cn)
  ggplot(d, aes(log2FC, neglog10q, colour = call)) +
    geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.5) +
    geom_hline(yintercept = -log10(Q_CUT), linetype = "dashed", colour = "grey40", linewidth = 0.5) +
    geom_vline(xintercept = c(-LFC_CUT, LFC_CUT), linetype = "dashed", colour = "grey40", linewidth = 0.5) +
    geom_point(data = filter(d, call == "Not significant"), size = 2, alpha = 0.6, show.legend = TRUE) +
    geom_point(data = filter(d, call != "Not significant"), size = 2.8, alpha = 0.9, show.legend = TRUE) +
    geom_text_repel(data = filter(d, call != "Not significant"), aes(label = genus),
                    size = 4, fontface = "italic", max.overlaps = Inf, box.padding = 0.4,
                    min.segment.length = 0, segment.colour = "grey55", show.legend = FALSE, seed = 1) +
    scale_colour_manual(values = COLORS, limits = names(COLORS), drop = FALSE, name = NULL) +
    scale_x_continuous(limits = x_lim) +
    scale_y_continuous(limits = y_lim, expand = expansion(mult = c(0.02, 0.02))) +
    theme_study() + theme(plot.title = element_text(size = 15)) +   # panel titles below the overall title
    guides(colour = guide_legend(override.aes = list(size = 4))) +
    labs(title = PANEL_TITLE[[cn]], subtitle = n_sig[[cn]],
         x = expression(log[2]~fold~change), y = expression(-log[10]~"(BH-adjusted p)"))
}

p <- (volcano_panel(CONTRASTS[1]) + volcano_panel(CONTRASTS[2])) +
  plot_layout(guides = "collect") +
  plot_annotation(title = "Differential Abundance (LinDA)",
                  subtitle = sprintf("Paired, patient as random effect; genus level, %d%% prevalence filter; dashed lines = BH q %.2f and |log2FC| = %g",
                                     round(100 * PREVALENCE), Q_CUT, LFC_CUT),
                  theme = theme(plot.title = element_text(size = 18), plot.subtitle = element_text(size = 13)))

ggsave(file.path(OUT_DIR, "volcano_linda_BC_SC_vs_SR.png"), p, width = 16, height = 7.5, dpi = 300)
ggsave(file.path(OUT_DIR, "volcano_linda_BC_SC_vs_SR.pdf"), p, width = 16, height = 7.5)
message("Saved: ", OUT_DIR, " (prevalence filter ", round(100 * PREVALENCE), "%)")

saveRDS(setNames(lapply(CONTRASTS, volcano_panel), CONTRASTS),
        file.path(RESULTS_DIR, "figures", "paired", "fig2_panels_CD.rds"))
