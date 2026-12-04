#!/usr/bin/env Rscript
# ================================================================================
# Step 4, Figure 1: alpha/beta diversity with the paired statistics, both branches
#   alpha  brackets = paired Wilcoxon signed-rank, BH across contrasts; corner label =
#          Friedman on complete triplets (site) or n pairs (dnarna)
#   beta   subtitle = PERMANOVA ~ patient_id + specimen_type, permutations blocked by
#          patient, plus blocked PERMDISP
# Fig. 1 = site branch (alpha_sampling_paired.png + beta_sampling_*_paired.png); the
# dnarna versions and the unpaired-vs-paired panels go to the supplement.
# Run first:  scripts/02_diversity.R
# Usage:      Rscript scripts/04_fig1_diversity.R
# Output:     results_*/figures/paired/
# ================================================================================

PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())   # repository root (see README)

suppressPackageStartupMessages({ library(phyloseq); library(ggplot2); library(dplyr); library(tidyr); library(ggsignif); library(ggrepel); library(vegan); library(microbiome); library(patchwork) })

arms <- list(
  site = list(
    results_dir = file.path(PROJECT_ROOT, "results_240419"), tag = "sampling",
    exclude = c("P05-sC", "P12-sR", "P06-sC", "P35-sC", "P07-bC", "P34-sC"),
    rarefy_depth = 5000, groups = c("BC", "SC", "SR"),
    colors = c(BC = "#F8766D", SC = "#00BA38", SR = "#619CFF")),
  dnarna = list(
    results_dir = file.path(PROJECT_ROOT, "results_250430"), tag = "dnarna",
    exclude = c("NTC2-DNA", "NTC1-DNA", "NTC1-RNA", "NTC2-RNA", "EB2-RNA", "EB1-RNA",
                "EB2-DNA", "EB1-DNA",
                "R20-RNA", "R20-DNA", "R11-RNA", "R11-DNA"),
    rarefy_depth = 15000, groups = c("DNA", "RNA"),
    colors = c(DNA = "#F8766D", RNA = "#00BFC4"))
)

# shared study-figure text sizes (same in every section of this script)
theme_study <- function() theme_minimal(base_size = 14) +
  theme(plot.title = element_text(size = 18), plot.subtitle = element_text(size = 13),
        axis.text = element_text(size = 12), axis.title = element_text(size = 14),
        strip.text = element_text(size = 14), legend.text = element_text(size = 13))

fmt_p <- function(p) ifelse(p < 0.001, "< 0.001", sprintf("= %.3f", p))
p_to_stars <- function(p) as.character(cut(p, c(-Inf, 1e-4, 1e-3, 0.01, 0.05, Inf),
                                           c("****", "***", "**", "*", "ns")))

make_figures <- function(a) {
  tab_dir <- file.path(a$results_dir, "tables", "paired")
  fig_dir <- file.path(a$results_dir, "figures", "paired")
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  two_groups <- length(a$groups) == 2

  # ---------------------------------------------------------------- alpha -----
  alpha <- read.csv(file.path(tab_dir, "alpha_diversity_rarefied.csv"), row.names = 1)
  alpha$specimen_type <- factor(alpha$specimen_type, levels = a$groups)
  stats <- read.csv(file.path(tab_dir, "alpha_paired_wilcoxon.csv"))
  metrics <- c("Observed", "Shannon", "Simpson")   # study figures: richness + two evenness-weighted indices

  long <- alpha %>% tibble::rownames_to_column("sample") %>%
    pivot_longer(all_of(metrics), names_to = "metric", values_to = "value") %>%
    mutate(metric = factor(metric, levels = metrics))

  bracket_y <- function(sig) sig %>% group_by(metric) %>%
    mutate(y_max = max(long$value[long$metric == first(metric)]),
           y_rng = diff(range(long$value[long$metric == first(metric)])),
           y_position = y_max + y_rng * 0.08 + row_number() * y_rng * 0.12,
           label = p_to_stars(p_BH)) %>% ungroup() %>%
    mutate(metric = factor(metric, levels = metrics))

  # Unpaired statistics (as in statistics.R): Kruskal-Wallis + pairwise
  # Wilcoxon rank-sum, BH within metric, on all samples.
  pairs <- combn(a$groups, 2, simplify = FALSE)
  sig_unpaired <- bracket_y(do.call(rbind, lapply(metrics, function(m) {
    p_raw <- vapply(pairs, function(pr) wilcox.test(
      alpha[[m]][alpha$specimen_type == pr[1]], alpha[[m]][alpha$specimen_type == pr[2]])$p.value, 0)
    data.frame(metric = m, group1 = sapply(pairs, `[`, 1), group2 = sapply(pairs, `[`, 2),
               p_BH = p.adjust(p_raw, "BH"))
  })))
  kw <- sapply(metrics, function(m) kruskal.test(alpha[[m]] ~ alpha$specimen_type)$p.value)
  corner_unpaired <- data.frame(metric = factor(metrics, levels = metrics),
    label = if (two_groups) sprintf("Wilcoxon rank-sum p %s", fmt_p(kw))
            else sprintf("Kruskal-Wallis p %s", fmt_p(kw)))

  # Paired statistics (02_diversity.R)
  sig_paired <- bracket_y(stats)
  if (!two_groups) {
    fr <- read.csv(file.path(tab_dir, "alpha_friedman_omnibus.csv"))
    corner_paired <- data.frame(metric = factor(fr$metric, levels = metrics),
                                label = sprintf("Friedman p %s (n = %d)", fmt_p(fr$p), fr$n_patients))
  } else {
    corner_paired <- data.frame(metric = factor(stats$metric, levels = metrics),
                                label = sprintf("Paired Wilcoxon p %s (n = %d pairs)", fmt_p(stats$p_BH), stats$n_pairs))
  }

  alpha_plot <- function(sig, corner, title, subtitle) {
    sig    <- dplyr::filter(sig, !is.na(metric))       # drop rows for metrics not shown
    corner <- dplyr::filter(corner, !is.na(metric))
    ggplot(long, aes(specimen_type, value, fill = specimen_type)) +
      geom_boxplot(alpha = 0.8) +
      geom_jitter(aes(colour = specimen_type), position = position_jitter(width = 0.2, seed = 1), alpha = 0.6, show.legend = FALSE) +
      facet_wrap(~ metric, scales = "free_y", nrow = 1) +
      ggsignif::geom_signif(data = sig,
                            aes(xmin = group1, xmax = group2, y_position = y_position, annotations = label),
                            manual = TRUE, inherit.aes = FALSE, tip_length = 0.01, textsize = 5) +
      geom_text(data = corner, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
                hjust = -0.05, vjust = 1.5, size = 4.5, fontface = "italic") +
      scale_fill_manual(values = a$colors) + scale_colour_manual(values = a$colors) +
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
      theme_study() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
      labs(title = title, subtitle = subtitle, x = NULL, y = "Index Value", fill = NULL)
  }

  p_alpha_unpaired <- alpha_plot(sig_unpaired, corner_unpaired, "Alpha Diversity: unpaired (before)",
    if (two_groups) "Wilcoxon rank-sum test, all samples treated as independent"
    else "Kruskal-Wallis + pairwise Wilcoxon rank-sum (BH), all samples treated as independent")
  p_alpha_paired <- alpha_plot(sig_paired, corner_paired, "Alpha Diversity: paired (after)",
    if (two_groups) "Paired Wilcoxon signed-rank test"
    else "Friedman + paired Wilcoxon signed-rank (BH)")
  # study figure: same plot, plain title (the "paired (after)" suffix is only for the comparison panel)
  p_alpha_study <- alpha_plot(sig_paired, corner_paired, "Alpha Diversity",
    if (two_groups) "Paired Wilcoxon signed-rank test"
    else "Friedman + paired Wilcoxon signed-rank (BH)")
  ggsave(file.path(fig_dir, sprintf("alpha_%s_paired.png", a$tag)), p_alpha_study, width = 13, height = 6, dpi = 300)
  ggsave(file.path(fig_dir, sprintf("alpha_%s_unpaired_vs_paired.png", a$tag)),
         p_alpha_unpaired / p_alpha_paired + plot_layout(guides = "collect"), width = 13, height = 11, dpi = 300)

  # ----------------------------------------------------------------- beta -----
  beta <- read.csv(file.path(tab_dir, "beta_permanova_permdisp_blocked.csv"))
  paired_sub <- function(d) {
    b <- beta[beta$distance == d, ]
    b <- b[if (two_groups) 1 else grepl("/", b$comparison), ]
    sprintf("Paired PERMANOVA: R\u00b2 = %.3f, p %s | PERMDISP p = %.3f\n(patient in model, permutations within patient; n = %d patients)",
            b$R2, fmt_p(b$permanova_p), b$permdisp_p, b$n_patients)
  }

  ps <- readRDS(file.path(a$results_dir, "phyloseq", "phyloseq_silva.rds"))
  sample_data(ps)$sample_group <- gsub("_group$", "", sample_data(ps)$sample_group)
  ps <- prune_samples(!sample_names(ps) %in% a$exclude & sample_sums(ps) >= a$rarefy_depth, ps)
  sample_data(ps)$sample_group <- factor(sample_data(ps)$sample_group, levels = a$groups)
  sample_data(ps)$sample_id <- sample_names(ps)
  meta <- data.frame(sample_data(ps))

  # Unpaired statistics (as in statistics.R): adonis2(dist ~ group), free permutations
  unpaired_sub <- function(d) {
    set.seed(1)
    ad <- adonis2(d ~ sample_group, data = meta, by = "terms")
    set.seed(1)
    pd <- permutest(betadisper(d, meta$sample_group), permutations = 999)
    sprintf("PERMANOVA: R\u00b2 = %.3f, p %s | PERMDISP p = %.3f\n(all samples treated as independent; n = %d samples)",
            ad["sample_group", "R2"], fmt_p(ad["sample_group", "Pr(>F)"]), pd$tab["Groups", "Pr(>F)"], nrow(meta))
  }

  ordination_plot <- function(df, x, y, title, subtitle, xlab = x, ylab = y) {
    df <- df %>% group_by(sample_group) %>%
      mutate(mah = tryCatch(mahalanobis(cbind(.data[[x]], .data[[y]]),
                                        colMeans(cbind(.data[[x]], .data[[y]])),
                                        cov(cbind(.data[[x]], .data[[y]]))),
                            error = function(e) rep(0, n())),
             outside = mah > qchisq(0.95, df = 2)) %>% ungroup()
    out <- filter(df, outside)
    ggplot(df, aes(.data[[x]], .data[[y]], colour = sample_group)) +
      stat_ellipse(geom = "polygon", aes(fill = sample_group), alpha = 0.25, linetype = 2) +
      geom_point(data = out, size = 4) +        # outliers shown as points; sample codes not labelled
      scale_fill_manual(values = a$colors) + scale_colour_manual(values = a$colors) +
      theme_study() + labs(title = title, subtitle = subtitle, x = xlab, y = ylab, colour = NULL, fill = NULL)
  }

  ps_prop <- transform_sample_counts(ps, function(x) x / sum(x))
  set.seed(1)
  ord_nmds <- ordinate(ps_prop, method = "NMDS", distance = "bray", trace = 0)
  df_nmds <- plot_ordination(ps_prop, ord_nmds, justDF = TRUE)
  bray <- phyloseq::distance(ps_prop, method = "bray")

  ps_clr <- microbiome::transform(ps, "clr")
  ord_pca <- ordinate(ps_clr, method = "RDA", distance = "euclidean")
  df_pca <- plot_ordination(ps_clr, ord_pca, justDF = TRUE)
  eig <- summary(ord_pca)$cont$importance["Proportion Explained", 1:2] * 100
  aitch <- phyloseq::distance(ps_clr, method = "euclidean")
  pc_lab <- sprintf(c("PC1 (%.1f%%)", "PC2 (%.1f%%)"), eig)

  nmds_t <- "Beta Diversity (NMDS Bray-Curtis)"; pca_t <- "Beta Diversity (PCA Aitchison / CLR)"
  p_nmds_p <- ordination_plot(df_nmds, "NMDS1", "NMDS2", paste(nmds_t, "- paired (after)"), paired_sub("Bray-Curtis"))
  p_nmds_u <- ordination_plot(df_nmds, "NMDS1", "NMDS2", paste(nmds_t, "- unpaired (before)"), unpaired_sub(bray))
  p_pca_p  <- ordination_plot(df_pca, "PC1", "PC2", paste(pca_t, "- paired (after)"), paired_sub("Aitchison"), pc_lab[1], pc_lab[2])
  p_pca_u  <- ordination_plot(df_pca, "PC1", "PC2", paste(pca_t, "- unpaired (before)"), unpaired_sub(aitch), pc_lab[1], pc_lab[2])

  # study figures: same plots, plain titles (the "paired (after)" suffix is only for the comparison panels)
  ggsave(file.path(fig_dir, sprintf("beta_%s_bray_paired.png", a$tag)),
         ordination_plot(df_nmds, "NMDS1", "NMDS2", nmds_t, paired_sub("Bray-Curtis")), width = 10, height = 7, dpi = 300)
  ggsave(file.path(fig_dir, sprintf("beta_%s_aitchison_paired.png", a$tag)),
         ordination_plot(df_pca, "PC1", "PC2", pca_t, paired_sub("Aitchison"), pc_lab[1], pc_lab[2]), width = 10, height = 7, dpi = 300)
  # combined study figure: both ordinations side by side, shared legend; the paired-design note
  # (same for both distances) goes once in the overall subtitle instead of under each panel
  paired_stat <- function(d) {
    b <- beta[beta$distance == d, ]
    b <- b[if (two_groups) 1 else grepl("/", b$comparison), ]
    sprintf("PERMANOVA R\u00b2 = %.3f, p %s | PERMDISP p = %.3f", b$R2, fmt_p(b$permanova_p), b$permdisp_p)
  }
  n_pat <- beta$n_patients[beta$distance == "Bray-Curtis"][1]
  p_beta_combined <-
    (ordination_plot(df_nmds, "NMDS1", "NMDS2", "NMDS (Bray-Curtis)", paired_stat("Bray-Curtis")) +
     ordination_plot(df_pca, "PC1", "PC2", "PCA (Aitchison / CLR)", paired_stat("Aitchison"), pc_lab[1], pc_lab[2])) +
    plot_layout(guides = "collect") +
    plot_annotation(title = "Beta Diversity",
                    subtitle = sprintf("Paired PERMANOVA (patient in model, permutations within patient); n = %d patients", n_pat),
                    theme = theme(plot.title = element_text(size = 18), plot.subtitle = element_text(size = 13)))
  ggsave(file.path(fig_dir, sprintf("beta_%s_paired.png", a$tag)), p_beta_combined, width = 16, height = 7, dpi = 300)

  ggsave(file.path(fig_dir, sprintf("beta_%s_unpaired_vs_paired.png", a$tag)),
         (p_nmds_u + p_nmds_p) / (p_pca_u + p_pca_p) + plot_layout(guides = "collect"),
         width = 20, height = 14, dpi = 300)

  message("Saved figures to ", fig_dir)
}

for (a in arms) make_figures(a)
