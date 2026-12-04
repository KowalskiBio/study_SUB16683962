# ================================================================================
# Paired (within-patient) re-analysis — shared engine
# Sourced by scripts/02_diversity.R, which sets an arm-specific `cfg` list.
#
# Addresses reviewer notes: paired alpha diversity (Wilcoxon signed-rank),
# PERMANOVA/PERMDISP with permutations restricted within patient, pairwise
# contrasts with BH correction, DESeq2 ~ patient_id + specimen_type, and
# SILVA-vs-GreenGenes2 validation of differential abundance.
#
# Reads phyloseq/*.rds READ-ONLY (never saveRDS over them) and writes every
# output to tables/paired/ and plots/paired/.
# ================================================================================

suppressPackageStartupMessages({
  library(phyloseq)
  library(vegan)
  library(permute)
  library(DESeq2)
  library(microbiome)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

stamp <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), sprintf(...)))

run_paired_analysis <- function(cfg) {
  out_tab  <- file.path(cfg$results_dir, "tables", "paired")
  out_plot <- file.path(cfg$results_dir, "plots", "paired")
  dir.create(out_tab,  recursive = TRUE, showWarnings = FALSE)
  dir.create(out_plot, recursive = TRUE, showWarnings = FALSE)

  # ------------------------------------------------------------------------------
  # 1. Load (read-only) and apply the same sample filtering as statistics.R
  # ------------------------------------------------------------------------------
  ps_paths <- file.path(cfg$results_dir, "phyloseq", c("phyloseq_silva.rds", "phyloseq_gg2.rds"))
  mtime_before <- file.mtime(ps_paths)
  ps_silva <- readRDS(ps_paths[1])
  ps_gg2   <- readRDS(ps_paths[2])

  for (nm in c("ps_silva", "ps_gg2")) {
    p <- get(nm)
    sample_data(p)$sample_group <- gsub("_group$", "", sample_data(p)$sample_group)
    assign(nm, p)
  }

  ps_silva <- prune_samples(!sample_names(ps_silva) %in% cfg$exclude, ps_silva)
  ps_silva <- prune_samples(sample_sums(ps_silva) >= cfg$rarefy_depth, ps_silva)
  ps_silva <- prune_taxa(taxa_sums(ps_silva) > 0, ps_silva)
  ps_gg2   <- prune_samples(sample_names(ps_gg2) %in% sample_names(ps_silva), ps_gg2)
  ps_gg2   <- prune_taxa(taxa_sums(ps_gg2) > 0, ps_gg2)

  add_ids <- function(p) {
    sd <- data.frame(sample_data(p))
    sd$patient_id    <- factor(cfg$patient_fun(sample_names(p)))
    sd$specimen_type <- factor(sd$sample_group, levels = cfg$groups)
    if (anyNA(sd$specimen_type)) stop("Unexpected sample_group values: ",
                                     paste(unique(sd$sample_group[is.na(sd$specimen_type)]), collapse = ", "))
    sample_data(p) <- sample_data(sd)
    p
  }
  ps_silva <- add_ids(ps_silva)
  ps_gg2   <- add_ids(ps_gg2)
  meta     <- data.frame(sample_data(ps_silva))

  stamp("%s: %d samples, %d patients, %d ASVs (unrarefied, after exclusions)",
        cfg$label, nsamples(ps_silva), nlevels(meta$patient_id), ntaxa(ps_silva))

  # ------------------------------------------------------------------------------
  # 2. Pairing structure — stop if it differs from what the manuscript assumes
  # ------------------------------------------------------------------------------
  type_tab <- table(meta$patient_id, meta$specimen_type)
  if (any(type_tab > 1)) stop("Some patient has >1 sample of the same type: ",
                              paste(rownames(type_tab)[apply(type_tab > 1, 1, any)], collapse = ", "))

  pair_patients <- lapply(cfg$contrasts, function(cn)
    rownames(type_tab)[type_tab[, cn[1]] == 1 & type_tab[, cn[2]] == 1])
  names(pair_patients) <- vapply(cfg$contrasts, paste, "", collapse = "_vs_")
  n_pairs <- vapply(pair_patients, length, 0L)
  print(n_pairs)
  if (!identical(unname(n_pairs), unname(as.integer(cfg$expected_pairs))))
    stop(sprintf("Pair counts %s differ from expected %s",
                 paste(n_pairs, collapse = "/"), paste(cfg$expected_pairs, collapse = "/")))
  complete_patients <- rownames(type_tab)[rowSums(type_tab) == length(cfg$groups)]
  multi_patients    <- rownames(type_tab)[rowSums(type_tab) >= 2]

  # sample ID of a given patient & type
  sid <- function(patients, type) {
    m <- meta[meta$specimen_type == type, ]
    rownames(m)[match(patients, m$patient_id)]
  }

  # ------------------------------------------------------------------------------
  # 3. Alpha diversity — paired Wilcoxon signed-rank per contrast
  # ------------------------------------------------------------------------------
  set.seed(cfg$rarefy_seed)
  ps_rare <- rarefy_even_depth(ps_silva, sample.size = cfg$rarefy_depth,
                               rngseed = cfg$rarefy_seed, replace = FALSE, verbose = FALSE)
  if (nsamples(ps_rare) != nsamples(ps_silva)) stop("Rarefaction dropped samples")

  alpha_measures <- c("Observed", "Chao1", "ACE", "Shannon", "Simpson")
  alpha <- estimate_richness(ps_rare, measures = alpha_measures)
  alpha <- alpha[, c("Observed", "Chao1", "ACE", "Shannon", "Simpson")]
  rownames(alpha) <- sample_names(ps_rare)   # estimate_richness mangles names
  alpha$patient_id    <- meta[rownames(alpha), "patient_id"]
  alpha$specimen_type <- meta[rownames(alpha), "specimen_type"]
  write.csv(alpha, file.path(out_tab, "alpha_diversity_rarefied.csv"))

  alpha_res <- do.call(rbind, lapply(alpha_measures, function(m) {
    rows <- do.call(rbind, lapply(seq_along(cfg$contrasts), function(k) {
      cn <- cfg$contrasts[[k]]; pts <- pair_patients[[k]]
      x <- alpha[sid(pts, cn[1]), m]; y <- alpha[sid(pts, cn[2]), m]
      wt <- suppressWarnings(wilcox.test(x, y, paired = TRUE))
      data.frame(metric = m, group1 = cn[1], group2 = cn[2], n_pairs = length(pts),
                 median_group1 = median(x), median_group2 = median(y),
                 median_paired_diff = median(x - y), V = unname(wt$statistic),
                 p_raw = wt$p.value, test = "Wilcoxon signed-rank (paired)")
    }))
    rows$p_BH <- p.adjust(rows$p_raw, method = "BH")   # across contrasts, within metric
    rows
  }))
  write.csv(alpha_res, file.path(out_tab, "alpha_paired_wilcoxon.csv"), row.names = FALSE)

  if (length(cfg$groups) > 2) {
    trip <- droplevels(alpha[alpha$patient_id %in% complete_patients, ])
    fr <- do.call(rbind, lapply(alpha_measures, function(m) {
      ft <- friedman.test(as.formula(paste(m, "~ specimen_type | patient_id")), data = trip)
      data.frame(metric = m, n_patients = length(complete_patients),
                 chi2 = unname(ft$statistic), df = unname(ft$parameter), p = ft$p.value)
    }))
    write.csv(fr, file.path(out_tab, "alpha_friedman_omnibus.csv"), row.names = FALSE)
  }

  # ------------------------------------------------------------------------------
  # 4. Beta diversity — PERMANOVA/PERMDISP with permutations blocked by patient
  #    Distances computed exactly as in statistics.R (unrarefied): Bray-Curtis on
  #    relative abundance, Aitchison = Euclidean on CLR.
  # ------------------------------------------------------------------------------
  ps_prop <- transform_sample_counts(ps_silva, function(x) x / sum(x))
  dists <- list(
    "Bray-Curtis" = as.matrix(phyloseq::distance(ps_prop, method = "bray")),
    "Aitchison"   = as.matrix(phyloseq::distance(microbiome::transform(ps_silva, "clr"), method = "euclidean"))
  )

  blocked_test <- function(dmat, samples, label) {
    d  <- as.dist(dmat[samples, samples])
    md <- meta[samples, ]
    md$patient_id <- droplevels(md$patient_id)
    md$specimen_type <- droplevels(md$specimen_type)
    ctrl <- how(blocks = md$patient_id, nperm = cfg$nperm)
    # Patient enters the model so its variance leaves the residual (paired
    # PERMANOVA); specimen_type is tested sequentially after it, with labels
    # permuted only within patient.
    set.seed(1)
    ad <- adonis2(d ~ patient_id + specimen_type, data = md, permutations = ctrl, by = "terms")
    set.seed(1)
    bd <- betadisper(d, md$specimen_type)
    pd <- permutest(bd, permutations = how(blocks = md$patient_id, nperm = cfg$nperm))
    data.frame(comparison = label, n_samples = length(samples),
               n_patients = nlevels(md$patient_id),
               R2 = ad["specimen_type", "R2"], F = ad["specimen_type", "F"],
               R2_patient = ad["patient_id", "R2"],
               permanova_p = ad["specimen_type", "Pr(>F)"],
               permdisp_p = pd$tab["Groups", "Pr(>F)"],
               permutations = sprintf("blocked within patient_id, nperm = %d", cfg$nperm))
  }

  beta_res <- do.call(rbind, lapply(names(dists), function(dn) {
    dm <- dists[[dn]]
    rows <- do.call(rbind, lapply(seq_along(cfg$contrasts), function(k) {
      cn <- cfg$contrasts[[k]]; pts <- pair_patients[[k]]
      blocked_test(dm, c(sid(pts, cn[1]), sid(pts, cn[2])), paste(cn, collapse = " vs "))
    }))
    rows$p_BH <- if (nrow(rows) > 1) p.adjust(rows$permanova_p, method = "BH") else rows$permanova_p
    if (length(cfg$groups) > 2) {
      g <- blocked_test(dm, rownames(meta)[meta$patient_id %in% multi_patients],
                        paste(cfg$groups, collapse = "/"))
      g$p_BH <- NA_real_
      rows <- rbind(g, rows)
    }
    cbind(distance = dn, rows)
  }))
  write.csv(beta_res, file.path(out_tab, "beta_permanova_permdisp_blocked.csv"), row.names = FALSE)

  # ------------------------------------------------------------------------------
  # 5. Differential abundance — DESeq2 ~ patient_id + specimen_type
  #    Unrarefied counts; only patients with >= 2 specimen types (a patient with a
  #    single sample is absorbed entirely by its own patient coefficient).
  #    Prevalence filter (cfg$prevalence, run once per value): after
  #    agglomeration, keep a taxon only if it is detected (count > 0) in any
  #    sample of at least that fraction of the patients entering DESeq2.
  #    0 = no filter.
  # ------------------------------------------------------------------------------
  prev_tag <- function(pf) sprintf("prev%02d", round(100 * pf))

  run_deseq <- function(ps, rank, db, prev) {
    p <- prune_samples(meta[sample_names(ps), "patient_id"] %in% multi_patients, ps)
    p <- prune_taxa(taxa_sums(p) > 0, p)
    p <- tax_glom(p, taxrank = rank)
    if (prev > 0) {
      otu <- as(otu_table(p), "matrix")
      if (!taxa_are_rows(p)) otu <- t(otu)
      pid <- droplevels(meta[colnames(otu), "patient_id"])
      present_by_patient <- rowsum(t(otu > 0) * 1, pid) > 0      # patients x taxa
      keep <- colMeans(present_by_patient) >= prev
      p <- prune_taxa(names(keep)[keep], p)
    }
    sd <- data.frame(sample_data(p))
    sd$patient_id <- droplevels(sd$patient_id)
    sd$specimen_type <- droplevels(sd$specimen_type)
    sample_data(p) <- sample_data(sd)
    dds <- phyloseq_to_deseq2(p, ~ patient_id + specimen_type)
    dds <- tryCatch(
      DESeq(dds, test = "Wald", fitType = "parametric", sfType = "poscounts", quiet = TRUE),
      error = function(e) {
        stamp("%s %s: parametric fit failed (%s); using fitType = 'local'", db, rank, conditionMessage(e))
        DESeq(dds, test = "Wald", fitType = "local", sfType = "poscounts", quiet = TRUE)
      })
    stopifnot(any(grepl("^patient_id", resultsNames(dds))))
    tax <- as.data.frame(tax_table(p)) %>% tibble::rownames_to_column("OTU")
    out <- lapply(cfg$contrasts, function(cn) {
      r <- as.data.frame(results(dds, contrast = c("specimen_type", cn[1], cn[2])))
      r <- r %>% tibble::rownames_to_column("OTU") %>% left_join(tax, by = "OTU") %>%
        mutate(significance = case_when(
          is.na(padj) ~ "NS",
          padj < cfg$padj & log2FoldChange >  cfg$lfc ~ paste("Up in", cn[1]),
          padj < cfg$padj & log2FoldChange < -cfg$lfc ~ paste("Up in", cn[2]),
          TRUE ~ "NS")) %>% arrange(padj)
      write.csv(r, file.path(out_tab, sprintf("deseq2_paired_%s_%s_%s_%s.csv", db, rank,
                                              paste(cn, collapse = "_vs_"), prev_tag(prev))),
                row.names = FALSE)
      r
    })
    names(out) <- vapply(cfg$contrasts, paste, "", collapse = "_vs_")
    attr(out, "n_samples") <- ncol(dds); attr(out, "n_taxa") <- nrow(dds)
    out
  }

  da_all <- list(); da_summary <- NULL; concord <- NULL
  for (prev in cfg$prevalence) {
  tag <- prev_tag(prev)
  stamp("DESeq2 with prevalence filter %s", tag)
  da <- list(
    silva_Genus  = run_deseq(ps_silva, "Genus",  "silva", prev),
    silva_Phylum = run_deseq(ps_silva, "Phylum", "silva", prev),
    gg2_Genus    = run_deseq(ps_gg2,   "Genus",  "gg2",   prev)
  )
  da_all[[tag]] <- da

  da_summary <- rbind(da_summary, do.call(rbind, lapply(names(da), function(nm) {
    do.call(rbind, lapply(names(da[[nm]]), function(cn) {
      r <- da[[nm]][[cn]]
      data.frame(prevalence_filter = tag, analysis = nm, contrast = cn,
                 n_samples = attr(da[[nm]], "n_samples"),
                 n_taxa_tested = attr(da[[nm]], "n_taxa"),
                 n_sig_padj = sum(r$padj < cfg$padj, na.rm = TRUE),
                 n_sig_padj_lfc = sum(r$significance != "NS"),
                 n_sig_abs_lfc_gt10 = sum(r$significance != "NS" & abs(r$log2FoldChange) > 10),
                 sig_taxa = paste(na.omit(r[[sub(".*_", "", nm)]][r$significance != "NS"]), collapse = "; "))
    }))
  })))

  # SILVA vs GG2 genus concordance. GG2 names carry prefixes/suffixes
  # (g__Pseudomonas_B_650326) — normalise to the base genus name to match.
  norm_gg2 <- function(x) sub("(_[A-Z]+)?(_[0-9]+)?$", "", sub("^g__", "", x))
  concord <- rbind(concord, do.call(rbind, lapply(names(da$silva_Genus), function(cn) {
    s <- da$silva_Genus[[cn]] %>% filter(significance != "NS") %>%
      transmute(genus = Genus, silva_lfc = log2FoldChange, silva_padj = padj)
    g <- da$gg2_Genus[[cn]] %>% filter(significance != "NS") %>%
      transmute(genus = norm_gg2(Genus), gg2_name = Genus, gg2_lfc = log2FoldChange, gg2_padj = padj)
    full_join(s, g, by = "genus", relationship = "many-to-many") %>%
      mutate(prevalence_filter = tag, contrast = cn,
             status = case_when(
               !is.na(silva_lfc) & !is.na(gg2_lfc) & sign(silva_lfc) == sign(gg2_lfc) ~ "both, same direction",
               !is.na(silva_lfc) & !is.na(gg2_lfc) ~ "both, opposite direction",
               !is.na(silva_lfc) ~ "SILVA only",
               TRUE ~ "GG2 only"), .before = 1)
  })))

  for (cn in names(da$silva_Genus)) {
    r <- da$silva_Genus[[cn]] %>% filter(!is.na(padj))
    grp <- strsplit(cn, "_vs_")[[1]]
    cols <- c(setNames(cfg$colors[grp], paste("Up in", grp)), NS = "grey75")
    p_v <- ggplot(r, aes(log2FoldChange, -log10(padj), colour = significance)) +
      geom_point(alpha = 0.7) +
      geom_hline(yintercept = -log10(cfg$padj), linetype = 2) +
      geom_vline(xintercept = c(-cfg$lfc, cfg$lfc), linetype = 2) +
      ggrepel::geom_text_repel(data = filter(r, significance != "NS"), aes(label = Genus),
                               size = 3, max.overlaps = Inf, show.legend = FALSE) +
      scale_colour_manual(values = cols) + theme_minimal() +
      labs(title = sprintf("%s (Genus, DESeq2 ~ patient_id + specimen_type)", sub("_vs_", " vs ", cn)),
           subtitle = if (prev > 0) sprintf("Genera detected in >= %d%% of patients (%d tested)",
                                            round(100 * prev), attr(da$silva_Genus, "n_taxa"))
                      else sprintf("No prevalence filter (%d genera tested)", attr(da$silva_Genus, "n_taxa")),
           colour = NULL, y = "-log10(BH-adjusted p)")
    ggsave(file.path(out_plot, sprintf("volcano_genus_%s_paired_%s.png", cn, tag)), p_v,
           width = 8, height = 6, dpi = 300)
  }
  }  # end prevalence loop
  write.csv(da_summary, file.path(out_tab, "deseq2_paired_summary.csv"), row.names = FALSE)
  write.csv(concord, file.path(out_tab, "deseq2_silva_vs_gg2_concordance.csv"), row.names = FALSE)

  # ------------------------------------------------------------------------------
  # 6. Figures
  # ------------------------------------------------------------------------------
  alpha_long <- alpha %>% tibble::rownames_to_column("sample_id") %>%
    pivot_longer(all_of(alpha_measures), names_to = "metric", values_to = "value") %>%
    mutate(metric = factor(metric, levels = alpha_measures))
  p_alpha <- ggplot(alpha_long, aes(specimen_type, value)) +
    geom_line(aes(group = patient_id), colour = "grey70", linewidth = 0.3) +
    geom_boxplot(aes(fill = specimen_type), alpha = 0.5, outlier.shape = NA, width = 0.5) +
    geom_point(aes(colour = specimen_type), size = 1.2) +
    facet_wrap(~ metric, scales = "free_y", nrow = 1) +
    scale_fill_manual(values = cfg$colors) + scale_colour_manual(values = cfg$colors) +
    theme_minimal() + theme(legend.position = "none") +
    labs(x = NULL, y = NULL, title = "Alpha diversity (lines join samples from the same patient)",
         subtitle = "Paired Wilcoxon signed-rank tests, BH-adjusted across contrasts")
  ggsave(file.path(out_plot, "alpha_diversity_paired.png"), p_alpha,
         width = 3 + 2.4 * length(alpha_measures), height = 4.5, dpi = 300)

  # ------------------------------------------------------------------------------
  # 7. Guard: inputs untouched
  # ------------------------------------------------------------------------------
  if (!identical(mtime_before, file.mtime(ps_paths))) stop("phyloseq input files were modified!")

  sink(file.path(out_tab, "sessionInfo.txt")); print(sessionInfo()); sink()
  stamp("%s done -> %s", cfg$label, out_tab)
  invisible(list(alpha = alpha_res, beta = beta_res, da = da_all, da_summary = da_summary,
                 concordance = concord, n_pairs = n_pairs, meta = meta, alpha_values = alpha))
}
