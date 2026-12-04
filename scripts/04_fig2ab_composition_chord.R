#!/usr/bin/env Rscript
# ================================================================================
# Step 4, Figure 2A and 2B (site branch), sharing the same genus abundance data
#   A  genus composition by sample type: 6 most abundant + 6 most significant LinDA
#      genera vs SR; colour = paired LinDA result (blues = higher in SR, warm = higher
#      in BC/SC, muted = not significant)
#   B  chord diagram, sample type -> 15 most abundant genera; * = LinDA vs SR significant
# LinDA results: paired, (1 | patient_id), genus level, 10% prevalence (scripts/03_da.R).
# Significant = q < Q_CUT and |log2FC| > LFC_CUT.
# Run first:  scripts/03_da.R
# Usage:      Rscript scripts/04_fig2ab_composition_chord.R
# Output:     results_240419/figures/paired/composition_genus_linda.png, extra/fig_chord_genera.png,
#             and fig2_panel_A.rds, fig2_panel_B.rds for scripts/04_fig2_composite.R
# ================================================================================

PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())   # repository root (see README)

suppressPackageStartupMessages({ library(phyloseq); library(dplyr); library(tidyr); library(ggplot2); library(circlize); library(gridGraphics) })

RESULTS_DIR  <- file.path(PROJECT_ROOT, "results_240419")
DA_DIR       <- file.path(RESULTS_DIR, "tables", "paired", "da_methods_prev10")
OUT_DIR      <- file.path(RESULTS_DIR, "figures", "paired")
EXCLUDE      <- c("P05-sC", "P12-sR", "P06-sC", "P35-sC", "P07-bC", "P34-sC")
RAREFY_DEPTH <- 5000                      # depth cut only (no rarefying), as in the other figures
Q_CUT        <- 0.05
LFC_CUT      <- 1                         # significant = q < Q_CUT and |log2FC| > LFC_CUT (2-fold)
N_ABUNDANT   <- 6
N_SIGNIF     <- 6
GROUPS       <- c("BC", "SC", "SR")
CONTRASTS    <- c("BC_vs_SC", "BC_vs_SR", "SC_vs_SR")


# shared study-figure text sizes (same in every section of this script)
theme_study <- function() theme_minimal(base_size = 14) +
  theme(plot.title = element_text(size = 18), plot.subtitle = element_text(size = 13),
        axis.text = element_text(size = 12), axis.title = element_text(size = 14),
        strip.text = element_text(size = 14), legend.text = element_text(size = 13))

# ------------------------------------------------------------------- data -----
ps <- readRDS(file.path(RESULTS_DIR, "phyloseq", "phyloseq_silva.rds"))
sample_data(ps)$sample_group <- gsub("_group$", "", sample_data(ps)$sample_group)
ps <- prune_samples(!sample_names(ps) %in% EXCLUDE & sample_sums(ps) >= RAREFY_DEPTH, ps)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)
site <- factor(sample_data(ps)$sample_group, levels = GROUPS)

ps_gen <- tax_glom(ps, "Genus", NArm = TRUE)
cnt <- as(otu_table(ps_gen), "matrix"); if (taxa_are_rows(ps_gen)) cnt <- t(cnt)
cnt <- t(rowsum(t(cnt), as.character(tax_table(ps_gen)[colnames(cnt), "Genus"])))   # samples x genera

rel  <- 100 * prop.table(cnt, 1)                                   # per-sample relative abundance (%)
comp <- sapply(GROUPS, function(g) colMeans(rel[site == g, , drop = FALSE]))

# --------------------------------------------------------------- LinDA -----
linda <- bind_rows(lapply(CONTRASTS, function(cn)
  read.csv(file.path(DA_DIR, sprintf("da_all_methods_long_%s.csv", cn))) %>%
    filter(method == "LinDA", !is.na(q)) %>% transmute(contrast = cn, genus, log2FC = effect, q))) %>%
  mutate(sig = q < Q_CUT & abs(log2FC) > LFC_CUT)

# direction of each genus vs SR (paired LinDA)
call_of <- function(g) {
  d <- filter(linda, genus == g, contrast != "BC_vs_SC", sig)
  if (nrow(d) == 0) return("ns")
  if (all(d$log2FC < 0)) return("SR")
  up <- d$contrast[d$log2FC > 0]
  if (length(up) == 2) "BC+SC" else sub("_vs_SR", "", up)
}

abundant <- names(sort(rowMeans(comp), decreasing = TRUE))[1:N_ABUNDANT]
# most significant genera vs SR, half from each direction so BC/SC-enriched genera are not crowded out
sig_tab  <- linda %>% filter(contrast != "BC_vs_SC", sig, !genus %in% abundant) %>%
  group_by(genus) %>% summarise(q = min(q), sr = all(log2FC < 0), .groups = "drop") %>% arrange(q)
signif   <- c(head(sig_tab$genus[sig_tab$sr], ceiling(N_SIGNIF / 2)), head(sig_tab$genus[!sig_tab$sr], floor(N_SIGNIF / 2)))
shown <- c(abundant, signif)
calls <- setNames(vapply(shown, call_of, ""), shown)

# legend: neutrals first, then BC/SC-enriched, then SR-enriched; within class by abundance
cls_order <- c(ns = 1, BC = 2, `BC+SC` = 2, SC = 2, SR = 3)
shown <- shown[order(cls_order[calls[shown]], -rowMeans(comp)[shown])]
pal <- c()
pal_ns   <- c("#E3C567", "#8DB87C", "#9C7FC0", "#B78C6E", "#E39AC0", "#9DB4C0", "#C7D66D", "#A3A3A3")
pal_warm <- c("#D62728", "#FF7F0E", "#8C2D04", "#F4A582", "#B2182B", "#FDB863")
pal_sr   <- c("#08306B", "#2171B5", "#4FB3E8", "#A6D4F2", "#3F4FA0", "#6BAED6", "#C6DBEF")
for (cl in c("ns", "warm", "SR")) {
  g <- shown[if (cl == "warm") calls[shown] %in% c("BC", "SC", "BC+SC") else calls[shown] == cl]
  p <- switch(cl, ns = pal_ns, warm = pal_warm, SR = pal_sr)
  pal[g] <- p[seq_along(g)]
}
lab <- shown
names(lab) <- shown
pal <- c(pal, Other = "grey88"); lab <- c(lab, Other = "Other genera")

df <- data.frame(site = rep(GROUPS, each = nrow(comp)), genus = rep(rownames(comp), 3), pct = as.vector(comp)) %>%
  mutate(genus = ifelse(genus %in% shown, genus, "Other")) %>%
  group_by(site, genus) %>% summarise(pct = sum(pct), .groups = "drop") %>%
  mutate(genus = factor(genus, levels = c(shown, "Other")), site = factor(site, GROUPS))
write.csv(arrange(df, site, genus), file.path(OUT_DIR, "composition_genus_linda_data.csv"), row.names = FALSE)

n_site <- table(site)
pA <- ggplot(df, aes(site, pct, fill = genus)) +
  geom_col(width = 0.8, colour = "white", linewidth = 0.3) +
  scale_fill_manual(values = pal, labels = lab, name = NULL) +
  scale_x_discrete(labels = sprintf("%s\n(n = %d)", GROUPS, n_site[GROUPS])) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02)), labels = function(x) paste0(x, "%")) +
  theme_study() +
  theme(panel.grid.major.x = element_blank(), legend.text = element_text(face = "italic")) +
  labs(title = "Mean per sample type", subtitle = "Arithmetic mean of per-sample relative abundance",
       x = NULL, y = "Relative abundance")

p <- pA + labs(title = "Genus Composition by Sample Type",
               subtitle = sprintf("Mean relative abundance; %d most abundant + %d most significant genera (%d per direction)",
                                  N_ABUNDANT, length(signif), N_SIGNIF / 2)) +
  theme(axis.text.x = element_text(size = 14), legend.text = element_text(size = 14, face = "italic"),
        legend.key.size = unit(0.9, "cm"))

ggsave(file.path(OUT_DIR, "composition_genus_linda.png"), p, width = 12, height = 9, dpi = 300, bg = "white")
message("Saved: ", file.path(OUT_DIR, "composition_genus_linda.png"))

# ============================================================== B: chord =====
EXTRA_DIR <- file.path(OUT_DIR, "extra")
COLORS    <- c(BC = "#F8766D", SC = "#00BA38", SR = "#619CFF")
dir.create(EXTRA_DIR, recursive = TRUE, showWarnings = FALSE)

# same per-type mean relative abundance and LinDA calls as panel A
site_mean <- comp
sig_vs_sr <- unique(linda$genus[linda$sig & linda$contrast != "BC_vs_SC"])

top <- names(sort(rowMeans(site_mean), decreasing = TRUE))[1:15]
mat <- t(site_mean[top, GROUPS])
colnames(mat) <- ifelse(top %in% sig_vs_sr, paste0(top, " *"), top)

# draw_chord(full = TRUE): standalone figure with title + subtitle; FALSE: short title for the composite
draw_chord <- function(full = TRUE) {
  par(mar = c(0.5, 0.5, 4.5, 0.5), family = "sans")
  circos.clear()
  circos.par(start.degree = 90, gap.after = c(rep(2, 2), 12, rep(1.5, ncol(mat) - 1), 12),
             canvas.xlim = c(-1.2, 1.05), canvas.ylim = c(-1.1, 1.1))   # room for the long genus labels on the left
  chordDiagram(mat, grid.col = c(COLORS, setNames(rep("grey70", ncol(mat)), colnames(mat))),
               transparency = 0.35, annotationTrack = "grid",
               preAllocateTracks = list(track.height = 0.25), link.sort = TRUE, link.decreasing = FALSE)
  circos.trackPlotRegion(track.index = 1, bg.border = NA, panel.fun = function(x, y) {
    s <- get.cell.meta.data("sector.index"); xl <- get.cell.meta.data("xlim")
    if (s %in% GROUPS) circos.text(mean(xl), 0.2, s, facing = "bending.inside", cex = 1.5, font = 2, col = COLORS[s])
    else circos.text(mean(xl), 0, s, facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5), cex = 0.95, font = 3)
  })
  if (full) {
    mtext("Dominant Genera by Sample Type", side = 3, line = 2.6, adj = 0, cex = 1.5)
    mtext("Ribbon width = mean relative abundance (%) of the 15 most abundant genera; * = LinDA vs SR q < 0.05, |log2FC| > 1",
          side = 3, line = 1.2, adj = 0, cex = 1.08)
  } else {
    mtext("Dominant genera by sample type", side = 3, line = 1.2, adj = 0.06, cex = 1.35)
  }
  circos.clear()
}

png(file.path(EXTRA_DIR, "fig_chord_genera.png"), width = 10, height = 10.5, units = "in", res = 300)
draw_chord(full = TRUE)
dev.off()
message("Saved: ", file.path(EXTRA_DIR, "fig_chord_genera.png"))
# --------------------------------------------- panels for the composite -----
saveRDS(pA, file.path(OUT_DIR, "fig2_panel_A.rds"))
# chord as a grid grob drawn at its size in the composite (about 7.4 x 7.5 in)
pB <- grid::grid.grabExpr(gridGraphics::grid.echo(function() draw_chord(full = FALSE)), width = 7.4, height = 7.5)
saveRDS(pB, file.path(OUT_DIR, "fig2_panel_B.rds"))
message("Saved: fig2_panel_A.rds, fig2_panel_B.rds")
