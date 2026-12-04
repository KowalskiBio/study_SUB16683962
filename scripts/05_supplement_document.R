#!/usr/bin/env Rscript
# ================================================================================
# Manuscript-ready supplement (manuscript numbering)
#
# Builds on 05_supplement_tables.R (run that first: it writes the CSV tables in
# study/supplement/tables/). This script renumbers the items to match the
# manuscript, formats the tables (Word + Excel) and redraws the supplementary
# figures in the style of the main figures (ggplot2, theme_minimal, BC/SC/SR hues).
#
# Numbering (S1 clinical data is not produced here; S2a/b primers come from
# data/primers.csv):
#   Tables  (numbered in order of first citation; S3 is cited in Methods)
#           S3 excluded ASVs, S4/S4b permutation null, S5 sample overview,
#           S6 alpha, S7 beta, S8 LinDA phylum/family/genus, S9 7-method consensus,
#           S10/S10b SILVA vs Greengenes2 (prevalence sensitivity not included)
#   Figures (numbered in order of first citation in the manuscript)
#           S1 ASV length, S2a/b SILVA vs Greengenes2, S3 read depth + rarefaction,
#           S4 Aitchison PCA, S5a-d DA panel heatmaps, S6 permutation null,
#           S7 decontam
#
# Usage:  Rscript scripts/05_supplement_document.R
# Output: supplement/Supplementary_Tables_and_Figures.docx,
#         Supplementary_Tables.xlsx, figures/*.png
# ================================================================================

PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())   # repository root (see README)
SITE   <- file.path(PROJECT_ROOT, "results_240419")
DNARNA <- file.path(PROJECT_ROOT, "results_250430")
SRC    <- file.path(PROJECT_ROOT, "study", "supplement", "tables")
OUT    <- file.path(PROJECT_ROOT, "supplement")
FIG    <- file.path(OUT, "figures")

invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
suppressPackageStartupMessages({
  library(phyloseq); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(flextable); library(officer)
})
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
stamp <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), sprintf(...)))

SITE_EXCL <- c("P05-sC", "P12-sR", "P06-sC", "P35-sC", "P07-bC", "P34-sC")
CONTROLS  <- c("EB1-DNA", "EB1-RNA", "EB2-DNA", "EB2-RNA", "NTC1-DNA", "NTC1-RNA", "NTC2-DNA", "NTC2-RNA")
COLS      <- c(BC = "#F8766D", SC = "#00BA38", SR = "#619CFF", DNA = "#F8766D", RNA = "#00BFC4")
BR_SITE   <- "Specimen-matrix/site (V1–V2)"
BR_DR     <- "DNA–RNA (V4)"
PANEL     <- c("LinDA", "ALDEx2", "DESeq2", "fastANCOM", "MaAsLin3", "ZicoSeq", "Wilcoxon")

rd     <- function(f) read.csv(file.path(SRC, f), check.names = FALSE, stringsAsFactors = FALSE)
branch <- function(x) ifelse(grepl("^DNA", x), BR_DR, BR_SITE)
ctr    <- function(x) sub("_vs_", " vs ", x)
fp     <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
f3     <- function(x) ifelse(is.na(x), "", ifelse(abs(x) >= 100, format(round(x), big.mark = ","), as.character(signif(x, 3))))
theme_s <- function(base = 11) theme_minimal(base_size = base) +
  theme(plot.title = element_text(face = "bold"), plot.title.position = "plot", legend.position = "bottom")
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")   # PNG only
  stamp("  %s", name)
}

# ================================================================================
# Tables (data frames with display column names; `docx` = rows shown in Word,
# `full` = complete table for Excel)
# ================================================================================
stamp("Tables")
tabs <- list()

# --- S5 Sample overview --------------------------------------------------------
s3 <- rd("Table_S2_sample_overview.csv") %>%
  transmute(Branch = branch, `Sample ID` = sample_id, `Specimen / template` = specimen_type,
            `Input reads` = reads_input, `Filtered` = reads_filtered, `Merged` = reads_merged,
            `Non-chimeric` = reads_nonchimeric, `Final reads` = reads_final, Status = status) %>%
  mutate(Branch = ifelse(grepl("^DNA", Branch), BR_DR, BR_SITE))
tabs$S5 <- list(
  title  = "Per-sample sequencing output and inclusion status.",
  legend = paste("Reads remaining after each DADA2 step (input, quality-filtered, merged, non-chimeric) and in the final",
                 "phyloseq object after removal of chloroplast/mitochondrial, length-outlier and contaminant ASVs.",
                 "Rarefaction depths were 5,000 (V1–V2) and 15,000 (V4) reads. Sample IDs are pseudonymised",
                 "(P = specimen-matrix/site patient, R = DNA–RNA patient; EB = extraction blank, NTC = PCR no-template control).",
                 "bC, colonic biopsy; sC, intraoperative colonic mucosal swab; sR, preoperative rectal swab."),
  docx = s3, full = s3, group = "Branch", int = c("Input reads", "Filtered", "Merged", "Non-chimeric", "Final reads"))

# --- S3 Excluded ASVs ----------------------------------------------------------
REASONS <- c("Contaminant", "Implausible", "Organelle", "Length outside")
s4 <- rd("Table_S4_excluded_ASVs.csv") %>%
  mutate(Branch = ifelse(grepl("^DNA", branch), BR_DR, BR_SITE),
         Reason = case_when(grepl("^decontam", reason) ~ "Contaminant (decontam, prevalence, threshold 0.1)",
                            grepl("implausible", reason) ~ "Implausible in human samples (likely contaminant)",
                            grepl("chloroplast|mitochondria", reason) ~ paste0("Organelle (", sub(" filter", "", reason), ")"),
                            grepl("^length", reason) ~ sub("^length (outside [0-9]+–[0-9]+ bp).*", "Length \\1", reason),
                            TRUE ~ reason),
         `Length (bp)` = suppressWarnings(as.integer(sub(".*\\((\\d+) bp\\).*", "\\1", ifelse(grepl("^length", reason), reason, NA)))),
         ord = vapply(Reason, function(r) which(startsWith(r, REASONS))[1], 1L)) %>%
  arrange(desc(Branch == BR_DR), ord, `Length (bp)`, desc(reads_in_samples)) %>%
  transmute(Branch, ASV, Reason, Kingdom = kingdom, Family = family, Genus = genus, `Length (bp)`,
            `decontam score, EB` = decontam_score_extraction_blank, `decontam score, NTC` = decontam_score_PCR_blank,
            `Samples present` = n_samples_present, `Controls present` = n_controls_present, `Reads in samples` = reads_in_samples)
# Word: length outliers summarised per dataset and SILVA kingdom (one row per ASV in the Excel sheet)
s4_len  <- s4 %>% filter(startsWith(Reason, "Length outside")) %>%
  group_by(Branch, Reason, Kingdom) %>%
  summarise(ASV = sprintf("%d ASV%s", n(), ifelse(n() == 1, "", "s")),
            `Length (bp)` = ifelse(min(`Length (bp)`) == max(`Length (bp)`), as.character(min(`Length (bp)`)),
                                   sprintf("%d–%d", min(`Length (bp)`), max(`Length (bp)`))),
            `Samples present` = sprintf("max %d", max(`Samples present`)),
            `Controls present` = ifelse(all(is.na(`Controls present`)), NA, sprintf("max %d", max(`Controls present`, na.rm = TRUE))),
            `Reads in samples` = sum(`Reads in samples`), .groups = "drop") %>%
  arrange(desc(Branch == BR_DR), desc(`Reads in samples`))
s4_docx <- bind_rows(s4 %>% filter(!startsWith(Reason, "Length outside")) %>%
                       mutate(across(starts_with("decontam"), ~ ifelse(is.na(.x), NA, sprintf("%.3f", .x))),
                              across(everything(), as.character)),
                     s4_len %>% mutate(across(everything(), as.character))) %>%
  mutate(`Reads in samples` = format(as.integer(`Reads in samples`), big.mark = ",", trim = TRUE)) %>%
  arrange(desc(Branch == BR_DR)) %>% select(names(s4))
tabs$S3 <- list(
  title  = "ASVs excluded before diversity and differential-abundance analyses.",
  legend = paste("DNA–RNA (V4): contaminants identified by decontam (prevalence method, threshold 0.1) against the negative",
                 "controls that passed quality filtering (one extraction blank, EB, and two PCR no-template controls, NTC); scores",
                 "≤ 0.1 identify contaminants; controls present = number of the three controls containing the ASV.",
                 "Specimen-matrix/site (V1–V2; no negative controls sequenced): Acidithiobacillus ASVs removed as biologically",
                 "implausible in human samples. Both datasets: chloroplast and mitochondrial ASVs, and ASVs outside the expected",
                 "length range (240–300 bp for V1–V2, 240–260 bp for V4), which were set aside for diagnostic inspection (Figure S1).",
                 "Length outliers are summarised here by SILVA kingdom; by BLAST, they were mostly human off-target products (V4 mainly",
                 "mitochondrial 12S rRNA gene) and, in V1–V2, also MS2 phage-derived sequences from one specimen. Every ASV is listed in the Excel",
                 "file (sheet S3). Reads = total reads across the biological samples of each dataset (V4: SD swabs)."),
  docx = s4_docx, full = s4, group = "Branch", int = c("Length (bp)", "Samples present", "Controls present", "Reads in samples"),
  dec3 = c("decontam score, EB", "decontam score, NTC"), italic = "Genus")

# --- S6 Alpha diversity --------------------------------------------------------
s5 <- rd("Table_S3_alpha_diversity_tests.csv") %>%
  mutate(Branch = ifelse(grepl("^DNA", branch), BR_DR, BR_SITE),
         Test = ifelse(grepl("Friedman", test), "Friedman", "Wilcoxon signed-rank"),
         metric = ifelse(metric == "Observed", "Observed ASVs", metric)) %>%
  arrange(Branch != BR_SITE, factor(metric, c("Observed ASVs", "Shannon", "Simpson")), Test == "Friedman") %>%
  transmute(Branch, Index = metric, Test, Comparison = sub("BC / SC / SR", "BC, SC, SR", comparison), n,
            `Median, group 1` = f3(median_group1), `Median, group 2` = f3(median_group2),
            `Median paired difference` = f3(median_paired_difference),
            `Statistic` = ifelse(is.na(statistic), "", ifelse(Test == "Friedman", sprintf("χ² = %.2f", statistic), sprintf("V = %.1f", statistic))),
            p = fp(p), `Adjusted p (BH)` = fp(p_adjusted_BH))
tabs$S6 <- list(
  title  = "Alpha diversity: paired comparisons between specimen types and templates.",
  legend = paste("Observed ASVs, Shannon and Simpson indices calculated on counts rarefied to 5,000 (V1–V2) or 15,000 (V4) reads.",
                 "Pairwise comparisons used two-sided Wilcoxon signed-rank tests on matched pairs (n = patients with both specimen",
                 "types); p values were adjusted within each index by the Benjamini–Hochberg method. The Friedman test was the",
                 "omnibus test in patients with all three specimen types. Group 1 and group 2 refer to the order in the comparison;",
                 "the paired difference is group 1 minus group 2."),
  docx = s5, full = s5, group = "Branch")

# --- S7 Beta diversity ---------------------------------------------------------
s6 <- rd("Table_S5_beta_diversity_tests.csv") %>%
  mutate(Branch = ifelse(grepl("^DNA", branch), BR_DR, BR_SITE)) %>%
  arrange(Branch != BR_SITE, distance != "Bray-Curtis", comparison != "BC/SC/SR") %>%
  transmute(Branch, Distance = ifelse(distance == "Bray-Curtis", "Bray–Curtis", distance),
            Comparison = ifelse(comparison == "BC/SC/SR", "BC, SC, SR (omnibus)", comparison),
            Samples = n_samples, Patients = n_patients, `R² specimen type` = sprintf("%.3f", R2_specimen_type),
            `R² patient` = sprintf("%.2f", R2_patient), `F` = sprintf("%.2f", F),
            `PERMANOVA p` = fp(PERMANOVA_p), `Adjusted p (BH)` = fp(PERMANOVA_p_adjusted_BH), `PERMDISP p` = fp(PERMDISP_p))
tabs$S7 <- list(
  title  = "Beta diversity: PERMANOVA and PERMDISP.",
  legend = paste("Bray–Curtis dissimilarities from relative abundances and Aitchison distances (Euclidean distance after CLR",
                 "transformation with a 0.5 pseudocount), both from unrarefied counts. PERMANOVA (adonis2, ~ patient + specimen type,",
                 "sequential terms) with 9,999 permutations restricted within patient; R² specimen type and R² patient are the",
                 "proportions of variance explained by each term. Pairwise p values were adjusted by the Benjamini–Hochberg method.",
                 "PERMDISP tests homogeneity of multivariate dispersion."),
  docx = s6, full = s6, group = "Branch")

# --- S9 Seven-method consensus -------------------------------------------------
sym <- function(x) unname(c("+" = "▲", "-" = "▼", "." = "·")[x])
s7_full <- rd("Table_S6_genus_DA_consensus.csv") %>%
  mutate(Branch = ifelse(grepl("^DNA", branch), BR_DR, BR_SITE),
         tier = factor(tier, c("most probable", "possible", "probably not", "conflicting"))) %>%
  arrange(Branch != BR_SITE, contrast, tier, desc(as.integer(sub("/7", "", score))), genus) %>%
  transmute(Branch, Contrast = ctr(contrast), Genus = genus, across(all_of(PANEL), sym),
            Support = score, Direction = direction, Tier = as.character(tier))
tabs$S9 <- list(
  title  = "Genus-level differential abundance: agreement among seven methods.",
  legend = paste("All genera called significant (adjusted p < 0.05; LinDA additionally |log2 fold change| > 1) by at least one",
                 "of seven methods applied to the same matched pairs (genera present in ≥ 10% of patients). ▲, higher in the first",
                 "group of the contrast; ▼, higher in the second group; ·, not significant. Support = number of methods agreeing in",
                 "direction. Tiers: most probable, 6–7 methods; possible, 4–5; probably not, 1–3; conflicting, significant in",
                 "opposite directions. No genus reached the possible or most probable tier in the BC vs SC contrast."),
  docx = s7_full, full = s7_full, group = "Branch", italic = "Genus", center = PANEL)

# --- S8 LinDA at phylum, family and genus level -------------------------------
s8_full <- rd("Table_S7_LinDA_phylum_family_genus.csv") %>%
  mutate(Branch = ifelse(grepl("^DNA", branch), BR_DR, BR_SITE),
         rank = factor(rank, c("Phylum", "Family", "Genus"))) %>%
  arrange(Branch != BR_SITE, contrast, rank, q) %>%
  transmute(Branch, Contrast = ctr(contrast), Rank = as.character(rank), Pairs = n_pairs, Taxon = taxon,
            `log2 FC` = round(log2FC, 2), p = signif(p, 3), `Adjusted p (BH)` = signif(q, 3),
            Significant = significant, Direction = direction)
s8_docx <- s8_full %>% filter(Significant) %>%
  mutate(p = fp(p), `Adjusted p (BH)` = fp(`Adjusted p (BH)`), `log2 FC` = sprintf("%.2f", `log2 FC`)) %>% select(-Significant)
tabs$S8 <- list(
  title  = "Differentially abundant phyla, families and genera (LinDA, primary method).",
  legend = paste("LinDA linear mixed model (random intercept for patient) on unrarefied counts aggregated at each rank, taxa",
                 "present in ≥ 10% of patients. Shown are taxa with adjusted p < 0.05 and |log2 fold change| > 1; positive log2",
                 "fold changes indicate higher abundance in the first group of the contrast. No taxon differed between BC and SC.",
                 "All tested taxa are listed in the Excel file (sheet S8)."),
  docx = s8_docx, full = s8_full, group = "Branch", italic = "Taxon")

# --- (not included) Prevalence-filter sensitivity -----------------------------------------
s9 <- rd("Table_S9_prevalence_sensitivity.csv") %>%
  mutate(Branch = ifelse(grepl("^DNA", branch), BR_DR, BR_SITE)) %>%
  arrange(Branch != BR_SITE, contrast, as.integer(sub("%", "", cutoff))) %>%
  transmute(Branch, Contrast = ctr(contrast), `Prevalence filter` = paste0("≥ ", cutoff, " of patients"),
            `Genera tested` = genera_tested, `Most probable (6–7/7)` = most_probable, `Possible (4–5/7)` = possible,
            Conflicting = conflicts) %>%
  mutate(`Prevalence filter` = sub("≥ 0% of patients", "none (0%)", `Prevalence filter`))
tabs$Sx_prev <- list(
  title  = "Sensitivity of the seven-method consensus to the prevalence filter.",
  legend = paste("Number of genera tested and assigned to each consensus tier when genera present in fewer than 0%, 10%",
                 "(primary analysis) or 20% of patients were excluded before differential-abundance testing."),
  docx = s9, full = s9, group = "Branch")

# --- S4 Permutation null -----------------------------------------------------
nm <- rd("Table_S10a_permutation_null_methods.csv")
m3_calls <- nm %>% filter(method == "MaAsLin3 (abundance + prevalence)")
m3_p     <- nm %>% filter(method == "MaAsLin3 abundance") %>% select(branch, contrast, null_frac_p05)
s10_m <- bind_rows(nm %>% filter(method %in% PANEL),
                   m3_calls %>% select(-null_frac_p05) %>% left_join(m3_p, by = c("branch", "contrast")) %>% mutate(method = "MaAsLin3")) %>%
  mutate(Branch = ifelse(grepl("^DNA", branch), BR_DR, BR_SITE), method = factor(method, PANEL)) %>%
  arrange(Branch != BR_SITE, contrast, method)
s10 <- s10_m %>%
  transmute(Branch, Contrast = ctr(contrast), Method = as.character(method), Permutations = n_perm,
            `Mean false calls` = sprintf("%.2f", null_mean), `95th percentile` = sprintf("%g", null_q95),
            `P(≥ 1 false call)` = sprintf("%.2f", p_any_false_hit),
            `Genera with p < 0.05 (%)` = ifelse(is.na(null_frac_p05), "–", sprintf("%.1f", 100 * null_frac_p05)),
            `Calls in observed data` = observed, `Estimated FDR` = ifelse(is.na(est_FDR), "–", sprintf("%.3f", est_FDR)))
nc <- rd("Table_S10b_permutation_null_consensus.csv") %>%
  mutate(Branch = ifelse(grepl("^DNA", branch), BR_DR, BR_SITE)) %>%
  transmute(Branch, Contrast = ctr(contrast), Permutations = n_perm,
            `Most probable: mean (max)` = sprintf("%.2f (%d)", most_probable_mean, most_probable_max),
            `Possible: mean (max)` = sprintf("%.2f (%d)", possible_mean, possible_max),
            `Probably not: mean (max)` = sprintf("%.2f (%d)", probably_not_mean, probably_not_max))
tabs$S4 <- list(
  title  = "Permutation null experiment: false-positive calls per method.",
  legend = paste("Specimen-type labels were permuted within each matched pair 100 times and every method was rerun on the",
                 "permuted data, so that no true difference exists. Mean false calls = average number of genera called significant",
                 "per permutation; genera with p < 0.05 = percentage of tests with unadjusted p < 0.05 (expected 5% for a calibrated",
                 "test; for MaAsLin3, abundance model). Estimated FDR = mean false calls /",
                 "calls in the observed data. Calls for MaAsLin3 combine its abundance and prevalence models, as in the consensus."),
  docx = s10, full = s10, group = "Branch")
tabs$S4b <- list(
  title  = "Permutation null experiment: genera reaching each consensus tier.",
  legend = paste("Mean and maximum number of genera per permutation assigned to each consensus tier in the permuted data",
                 "(100 within-pair label permutations)."),
  docx = nc, full = nc, group = "Branch")

# --- S10 SILVA vs Greengenes2 -------------------------------------------------
s11a <- rd("Table_S8a_SILVA_vs_GG2_summary.csv") %>%
  mutate(Branch = ifelse(grepl("^DNA", branch), BR_DR, BR_SITE)) %>%
  transmute(Branch, Contrast = ctr(contrast), `Genera, SILVA` = n_silva, `Genera, GG2` = n_gg2, `Matched genera` = n_matched,
            `Spearman ρ (log2 FC)` = sprintf("%.2f", spearman_rho), `Significant, SILVA` = n_sig_silva,
            `Significant, GG2` = n_sig_gg2, `Significant in both` = n_sig_both,
            `Jaccard` = ifelse(is.na(jaccard), "–", sprintf("%.2f", jaccard)),
            `SILVA only` = silva_only, `GG2 only` = gg2_only)
s11b <- rd("Table_S8b_SILVA_vs_GG2_genus.csv") %>%
  mutate(Branch = ifelse(grepl("^DNA", branch), BR_DR, BR_SITE)) %>%
  transmute(Branch, Contrast = ctr(contrast), Genus = genus, `log2 FC, SILVA` = round(lfc_silva, 2),
            `Adjusted p, SILVA` = signif(q_silva, 3), `Significant, SILVA` = sig_silva, `GG2 genus` = gg2_name,
            `log2 FC, GG2` = round(lfc_gg2, 2), `Adjusted p, GG2` = signif(q_gg2, 3), `Significant, GG2` = sig_gg2, Status = status)
tabs$S10 <- list(
  title  = "Robustness of LinDA genus-level results to the reference database (SILVA 138.2 vs Greengenes2 2024.09).",
  legend = paste("LinDA was repeated with Greengenes2 (GG2) taxonomy on the same samples, pairs and prevalence filter.",
                 "GG2 genus labels were harmonised to SILVA names by removing GG2 suffixes (e.g. g__Bacteroides_H_857956 →",
                 "Bacteroides). Significant = adjusted p < 0.05 and |log2 fold change| > 1. Jaccard = overlap of significant genera",
                 "(not defined when none was significant). The genus-level comparison is in the Excel file (sheet S10b)."),
  docx = s11a, full = s11a, group = "Branch", italic = c("SILVA only", "GG2 only"))
tabs$S10b <- list(title = "SILVA vs Greengenes2: genus-level LinDA results.", legend = tabs$S10$legend,
                  docx = NULL, full = s11b, group = "Branch", italic = "Genus")
tabs <- tabs[c("S3", "S4", "S4b", "S5", "S6", "S7", "S8", "S9", "S10", "S10b")]   # citation order
# (prevalence-filter sensitivity, tabs$Sx_prev, is built but not included: not cited in the manuscript)

# ================================================================================
# Figures
# ================================================================================
stamp("Figures")
figs <- list()

# --- S1 ASV length distribution, both datasets ---------------------------------
# V4: table saved by 01_reads_dnarna.R before the length filter
V4_PRE <- file.path(DNARNA, "tables", "seqtab_nochim_prelenfilter.rds")
lfill <- c("Retained" = "#4C78A8", "Set aside" = "#E45756")
len_data <- function(f, lo, hi, keep = function(s) rep(TRUE, length(s))) {
  pre <- readRDS(f); pre <- pre[keep(rownames(pre)), , drop = FALSE]; pre <- pre[, colSums(pre) > 0, drop = FALSE]
  data.frame(len = nchar(colnames(pre)), reads = colSums(pre)) %>%
    mutate(status = ifelse(len >= lo & len <= hi, "Retained", "Set aside"))
}
len_sub <- function(ld, lo, hi) {
  s <- ld %>% group_by(status) %>% summarise(asvs = n(), reads = sum(reads), .groups = "drop") %>% mutate(pct = 100 * reads / sum(reads))
  r <- s[s$status == "Retained", ]; a <- s[s$status == "Set aside", ]
  sprintf("Expected range %d–%d bp (grey). Retained: %s ASVs, %.2f%% of reads; set aside: %d ASVs, %s reads (%.2f%%)",
          lo, hi, format(r$asvs, big.mark = ","), r$pct, a$asvs, format(a$reads, big.mark = ","), a$pct)
}
len_panel <- function(ld, y, ylab, logy, lo, hi) {
  d <- ld %>% group_by(len, status) %>% summarise(asvs = n(), reads = sum(reads), .groups = "drop")
  p <- ggplot(d, aes(len, .data[[y]], fill = status)) +
    annotate("rect", xmin = lo - 0.5, xmax = hi + 0.5, ymin = if (logy) 1 else 0, ymax = Inf, fill = "grey92") +
    geom_col(width = 0.9) + scale_fill_manual(values = lfill, name = NULL) +
    scale_x_continuous(breaks = seq(150, 300, 25), limits = c(145, 313)) +
    labs(x = "Merged ASV length (bp)", y = ylab) + theme_s(10)
  if (logy) p + scale_y_log10(labels = scales::label_comma())
  else p + scale_y_sqrt(breaks = c(10, 100, 500, 1000, 2000), labels = scales::label_comma())
}
len_row <- function(ld, lo, hi, tag, name) {
  (len_panel(ld, "asvs", "ASVs (square-root scale)", FALSE, lo, hi) + labs(title = sprintf("%s  %s: ASVs per length", tag[1], name), subtitle = len_sub(ld, lo, hi)) +
     theme(legend.position = "none")) +
  (len_panel(ld, "reads", "Reads (log scale)", TRUE, lo, hi) + labs(title = sprintf("%s  %s: reads per length", tag[2], name)) +
     theme(legend.position = "none"))
}
# Retained (analysed) samples only, so the percentages match the manuscript text:
# 90 V1–V2 specimens and 60 V4 samples (30 complete DNA–RNA pairs)
RET_S <- read.csv(file.path(SITE,   "tables", "sequencing_depth_per_sample_RETAINED.csv"))$sample_id
RET_D <- read.csv(file.path(DNARNA, "tables", "sequencing_depth_per_sample_RETAINED.csv"))$sample_id
ld_s <- len_data(file.path(SITE, "tables", "seqtab_nochim_prelenfilter.rds"), 240, 300,
                 keep = function(s) s %in% RET_S)
ld_d <- len_data(V4_PRE, 240, 260,                                # window applied in the analysed V4 run
                 keep = function(s) s %in% RET_D)
p_f1 <- len_row(ld_s, 240, 300, c("A", "B"), "Specimen-matrix/site (V1–V2)") /
        len_row(ld_d, 240, 260, c("C", "D"), "DNA–RNA (V4)") +
  plot_annotation(caption = "Analysed samples only (V1–V2: 90 specimens; V4: 60 samples). Blue: ASVs within the expected length range (retained); red: ASVs outside it (set aside).")
save_fig(p_f1, "Figure_S1_ASV_length", 13, 8)
figs$S1 <- list(file = "Figure_S1_ASV_length.png", title = "ASV length distribution before the length filter.",
  legend = paste("Length of merged, chimera-free ASVs in the analysed samples of (A, B) the specimen-matrix/site dataset (V1–V2;",
                 "90 specimens) and (C, D) the DNA–RNA dataset (V4; 60 samples from 30 complete pairs): number of ASVs (A, C;",
                 "square-root scale) and number of reads (B, D; log scale) per length. ASVs outside the expected range (240–300 bp",
                 "for V1–V2, 240–260 bp for V4; grey band) were set aside for diagnostic inspection (red). By BLAST, set-aside",
                 "V1–V2 reads were human nuclear genomic sequences (41%) and MS2 phage coat-protein sequences (59%, almost all",
                 "from a single specimen); set-aside V4 reads were predominantly human mitochondrial 12S rRNA gene sequences,",
                 "most of them from three samples of two patients. The V4 amplicon peaks at",
                 "252–254 bp. Retained counts include chloroplast and mitochondrial ASVs, which were removed afterwards."))

# --- S3 Read depth and rarefaction curves -------------------------------------
ps_site <- readRDS(file.path(SITE, "phyloseq", "phyloseq_silva.rds"))
ps_s <- prune_samples(!sample_names(ps_site) %in% SITE_EXCL, ps_site)
sample_data(ps_s)$grp <- sub("_group$", "", as.character(sample_data(ps_s)$sample_group))
ps_d <- readRDS(file.path(DNARNA, "phyloseq", "phyloseq_silva.rds"))
ps_d <- prune_samples(!sample_names(ps_d) %in% CONTROLS, ps_d)
sample_data(ps_d)$grp <- ifelse(grepl("-DNA$", sample_names(ps_d)), "DNA", "RNA")

depth_panel <- function(ps, thr, lev, title, analysed) {
  d <- data.frame(reads = sample_sums(ps), grp = factor(sample_data(ps)$grp, rev(lev))) %>%
    mutate(kept = ifelse(sample_names(ps) %in% analysed, "Analysed", "Excluded"))
  md <- d %>% filter(kept == "Analysed") %>% group_by(grp) %>% summarise(m = median(reads), n = n(), .groups = "drop")
  ylab <- setNames(sprintf("%s\nmedian %s\n(n = %d)", md$grp, format(round(md$m), big.mark = ","), md$n), md$grp)
  set.seed(1)
  ggplot(d, aes(reads, grp, colour = grp)) +
    geom_vline(xintercept = thr, linetype = 2, colour = "grey30") +
    geom_jitter(aes(shape = kept), height = 0.18, width = 0, size = 2, alpha = 0.8, stroke = 0.7) +
    geom_point(data = md, aes(m, grp), inherit.aes = FALSE, shape = "|", size = 9, colour = "black") +
    scale_y_discrete(labels = ylab) +
    scale_x_log10(labels = scales::label_comma()) + scale_colour_manual(values = COLS, guide = "none") +
    scale_shape_manual(values = c("Analysed" = 16, "Excluded" = 4), name = NULL) +
    labs(x = "Reads per sample (log scale)", y = NULL, title = title) + theme_s(10)
}
rare_panel <- function(ps, thr, step, title) {
  ps <- prune_samples(sample_sums(ps) >= thr, ps)
  m <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) m <- t(m)
  rc <- vegan::rarecurve(m, step = step, tidy = TRUE)
  rc$grp <- sample_data(ps)[as.character(rc$Site), ]$grp
  ggplot(rc, aes(Sample, Species, group = Site, colour = grp)) +
    geom_line(alpha = 0.55, linewidth = 0.35) + geom_vline(xintercept = thr, linetype = 2, colour = "grey30") +
    scale_colour_manual(values = COLS, name = NULL) + scale_x_continuous(labels = scales::label_comma()) +
    guides(colour = guide_legend(override.aes = list(linewidth = 1.2, alpha = 1))) +
    labs(x = "Reads sampled", y = "Observed ASVs", title = title) + theme_s(10)
}
site_an <- sample_names(ps_s)[sample_sums(ps_s) >= 5000]
dr_ok   <- sample_names(ps_d)[sample_sums(ps_d) >= 15000]
sw      <- sub("-(DNA|RNA)$", "", dr_ok)
dr_an   <- dr_ok[sw %in% names(which(table(sw) == 2))]               # complete DNA–RNA pairs only
p_f2 <- (depth_panel(ps_s, 5000, c("BC", "SC", "SR"), "A  Specimen-matrix/site (V1–V2): read depth", site_an) +
         rare_panel(prune_samples(site_an, ps_s), 5000, 500, "B  Specimen-matrix/site (V1–V2): rarefaction curves")) /
        (depth_panel(ps_d, 15000, c("DNA", "RNA"), "C  DNA–RNA (V4): read depth", dr_an) +
         rare_panel(prune_samples(dr_an, ps_d), 15000, 2000, "D  DNA–RNA (V4): rarefaction curves")) +
  plot_annotation(caption = paste("Dashed lines: rarefaction depths (5,000 and 15,000 reads). Crosses: excluded samples",
                                  "(below the rarefaction depth or, in the DNA–RNA dataset, without a complete pair)."))
save_fig(p_f2, "Figure_S3_read_depth_rarefaction", 12, 8.5)
figs$S3 <- list(file = "Figure_S3_read_depth_rarefaction.png", title = "Sequencing depth and rarefaction curves.",
  legend = paste("(A, C) Final read counts per sample after quality filtering, by specimen type (A; BC, colonic biopsy; SC,",
                 "intraoperative colonic mucosal swab; SR, preoperative rectal swab) or template (C). Vertical ticks mark medians of",
                 "the analysed samples; crosses mark excluded samples (below the rarefaction depth or, in the DNA–RNA dataset,",
                 "without a complete DNA–RNA pair). (B, D) Rarefaction curves (vegan) of the analysed samples. Dashed lines indicate the rarefaction depths of 5,000 (V1–V2) and 15,000",
                 "(V4) reads, chosen where most curves approach a plateau while retaining the majority of samples."))

# --- S4 Aitchison PCA, both branches -------------------------------------------
beta <- rd("Table_S5_beta_diversity_tests.csv")
pca_panel <- function(ps, keep, lev, title, sub) {
  ps <- prune_samples(keep, ps); ps <- prune_taxa(taxa_sums(ps) > 0, ps)
  m  <- as(otu_table(microbiome::transform(ps, "clr")), "matrix"); if (taxa_are_rows(ps)) m <- t(m)
  pc <- prcomp(m, center = TRUE, scale. = FALSE)
  ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  d  <- data.frame(pc$x[, 1:2], grp = factor(sample_data(ps)$grp, lev), patient = sample_data(ps)$patient)
  ggplot(d, aes(PC1, PC2)) +
    geom_path(aes(group = patient), colour = "grey70", linewidth = 0.35) +
    stat_ellipse(aes(colour = grp), linetype = 2, linewidth = 0.6, level = 0.95, show.legend = FALSE) +
    geom_point(aes(fill = grp), shape = 21, size = 2.6, colour = "white", stroke = 0.4) +
    scale_fill_manual(values = COLS, name = NULL) + scale_colour_manual(values = COLS) +
    guides(fill = guide_legend(override.aes = list(size = 4))) +
    labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]), title = title, subtitle = sub) +
    coord_equal() + theme_s(10)
}
bsub <- function(br, cmp) with(beta[beta$branch == br & beta$distance == "Aitchison" & beta$comparison == cmp, ],
  sprintf("PERMANOVA R² = %.3f, p %s; PERMDISP p = %.3f\n(permutations within patient; %d samples, %d patients)",
          R2_specimen_type, ifelse(PERMANOVA_p < 0.001, "< 0.001", sprintf("= %.3f", PERMANOVA_p)), PERMDISP_p, n_samples, n_patients))
sd_s <- data.frame(sample_data(ps_s)); sd_s$patient <- sub("-.*$", "", rownames(sd_s))
ok_s <- rownames(sd_s)[sample_sums(ps_s) >= 5000]
multi <- names(which(table(sd_s[ok_s, "patient"]) >= 2))
sample_data(ps_s)$patient <- sd_s$patient
sample_data(ps_d)$patient <- sub("-(DNA|RNA)$", "", sample_names(ps_d))
p_f3 <- pca_panel(ps_s, sample_names(ps_s) %in% ok_s & sd_s$patient %in% multi, c("BC", "SC", "SR"),
                  "A  Specimen-matrix/site (V1–V2)", bsub("specimen-matrix/site (V1–V2)", "BC/SC/SR")) +
        pca_panel(ps_d, sample_names(ps_d) %in% dr_an, c("DNA", "RNA"),
                  "B  DNA–RNA (V4)", bsub("DNA–RNA (V4)", "DNA vs RNA"))
save_fig(p_f3, "Figure_S4_Aitchison_PCA", 13, 6.5)
figs$S4 <- list(file = "Figure_S4_Aitchison_PCA.png", title = "Principal component analysis of Aitchison distances.",
  legend = paste("PCA of CLR-transformed unrarefied ASV counts (0.5 pseudocount) for (A) the specimen-matrix/site dataset",
                 "(patients with at least two specimen types) and (B) the DNA–RNA dataset (complete pairs). Grey lines connect",
                 "specimens from the same patient; dashed ellipses are 95% normal-theory ellipses. PERMANOVA and PERMDISP results",
                 "(Table S7) are given above each panel; patient identity explained most of the variation."))

# --- S5 DA panel heatmaps (existing) ------------------------------------------
da_src <- c(a = file.path(PROJECT_ROOT, "study", "da_panel", "sampling_arm", "da_heatmap_BC_vs_SC.png"),
            b = file.path(PROJECT_ROOT, "study", "da_panel", "sampling_arm", "da_heatmap_BC_vs_SR.png"),
            c = file.path(PROJECT_ROOT, "study", "da_panel", "sampling_arm", "da_heatmap_SC_vs_SR.png"),
            d = file.path(PROJECT_ROOT, "study", "da_panel", "dnarna_arm", "da_heatmap_DNA_vs_RNA.png"))
da_out <- sprintf("Figure_S5%s_DA_panel_%s.png", names(da_src), c("BC_vs_SC", "BC_vs_SR", "SC_vs_SR", "DNA_vs_RNA"))
invisible(file.copy(da_src, file.path(FIG, da_out), overwrite = TRUE))
figs$S5 <- list(file = da_out, title = "Genus-level differential abundance across seven methods.",
  legend = paste("Calls of LinDA, ALDEx2, DESeq2, fastANCOM, MaAsLin3, ZicoSeq and the paired Wilcoxon signed-rank test for",
                 "(a) BC vs SC, (b) BC vs SR, (c) SC vs SR and (d) DNA vs RNA. Each row is a genus called significant by at least",
                 "one method (adjusted p < 0.05); colours give the direction. Numbers in parentheses are the methods agreeing in",
                 "direction; dashed lines separate the most probable (6–7/7), possible (4–5/7) and probably-not (1–3/7) tiers.",
                 "Matched pairs only; genera present in ≥ 10% of patients. Underlying calls in Table S9."))

# --- S6 Permutation null --------------------------------------------------------
nd <- s10_m %>% mutate(panel = paste0(ifelse(Branch == BR_SITE, "V1–V2: ", "V4: "), ctr(contrast)),
                       panel = factor(panel, unique(panel)), primary = ifelse(method == "LinDA", "LinDA (primary)", "Other methods"))
pc5 <- c("LinDA (primary)" = "#B2182B", "Other methods" = "grey55")
p_a <- ggplot(filter(nd, !is.na(null_frac_p05)), aes(method, 100 * null_frac_p05, fill = primary)) +
  geom_col(width = 0.7) + geom_hline(yintercept = 5, linetype = 2) +
  geom_text(aes(label = sprintf("%.1f", 100 * null_frac_p05)), vjust = -0.4, size = 2.8) +
  facet_wrap(~panel, nrow = 1) + scale_fill_manual(values = pc5, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Genera with p < 0.05 (%)", title = "A  P-value calibration under the null (dashed line = nominal 5%)") +
  theme_s(10) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
p_b <- ggplot(nd, aes(method, null_mean, fill = primary)) +
  geom_col(width = 0.7) + geom_errorbar(aes(ymin = null_mean, ymax = null_q95), width = 0.25, colour = "grey30") +
  geom_text(aes(y = pmax(null_q95, null_mean), label = paste0("obs ", observed)), vjust = -0.5, size = 2.5, colour = "grey20") +
  facet_wrap(~panel, nrow = 1) + scale_fill_manual(values = pc5, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "False calls per permutation", title = "B  Genera called significant after FDR correction under the null (mean, whisker = 95th percentile)") +
  theme_s(10) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
p_f5 <- p_a / p_b + plot_annotation(caption = "obs = genera called significant in the observed (unpermuted) data. MaAsLin3 in A: abundance model.")
save_fig(p_f5, "Figure_S6_permutation_null", 13, 8.5)
figs$S6 <- list(file = "Figure_S6_permutation_null.png", title = "Permutation null experiment.",
  legend = paste("Specimen-type labels were permuted within each matched pair (100 permutations) and the seven methods were",
                 "rerun. (A) Percentage of genera with unadjusted p < 0.05; a calibrated test gives about 5% (dashed line).",
                 "(B) Mean number of genera called significant per permutation after multiple-testing correction (whiskers, 95th",
                 "percentile), with the number called in the observed data (obs). LinDA, the primary method, is shown in red.",
                 "Values are given in Table S4."))

# --- S2 SILVA vs Greengenes2 (existing) ---------------------------------------
gg_src <- c(a = file.path(SITE, "figures", "paired", "linda_gg2_prev10", "linda_silva_vs_gg2_scatter.png"),
            b = file.path(DNARNA, "figures", "paired", "linda_gg2_prev10", "linda_silva_vs_gg2_scatter.png"))
gg_out <- sprintf("Figure_S2%s_SILVA_vs_GG2_%s.png", names(gg_src), c("V1V2", "DNA_RNA"))
invisible(file.copy(gg_src, file.path(FIG, gg_out), overwrite = TRUE))
figs$S2 <- list(file = gg_out, title = "Genus-level LinDA log2 fold changes with SILVA 138.2 and Greengenes2 2024.09.",
  legend = paste("(a) Specimen-matrix/site and (b) DNA–RNA datasets. Each point is a genus present in both databases after",
                 "harmonisation of labels; colours show genera significant (adjusted p < 0.05 and |log2 fold change| > 1) with both",
                 "databases or with only one. Dashed line, identity. Spearman ρ and the Jaccard overlap of significant genera are",
                 "given for each contrast (Table S10)."))

# --- S7 decontam ----------------------------------------------------------------
dca <- read.csv(file.path(DNARNA, "decontam", "decontam_results_SDonly.csv")) %>%
  mutate(label = sprintf("%s  %s", ASV_ID, ifelse(is.na(Genus) | Genus == "", "unclassified", Genus)))
n_ctrl <- 3; n_smp <- 63                       # controls passing QC; swab samples in the scored object
set.seed(2)
p_7a <- ggplot(dca, aes(100 * n_samples_present / n_smp, factor(n_controls_present, 0:n_ctrl))) +
  geom_jitter(data = filter(dca, !contaminant_any), colour = "grey70", width = 0, height = 0.22, size = 1, alpha = 0.6) +
  geom_jitter(data = filter(dca, contaminant_any), colour = "#B2182B", width = 0, height = 0.22, size = 2.6) +
  scale_y_discrete(drop = FALSE, labels = function(x) sprintf("%s of %d", x, n_ctrl)) +
  labs(x = "Prevalence in swab samples (%)", y = "Negative controls containing the ASV",
       title = "A  All ASVs", subtitle = sprintf("%s ASVs; red = flagged as contaminants (n = %d)",
                                                 format(nrow(dca), big.mark = ","), sum(dca$contaminant_any))) + theme_s(10)
fl <- dca %>% filter(contaminant_any) %>% arrange(n_samples_present) %>%
  mutate(label = factor(label, label), ctrl = 100 * n_controls_present / n_ctrl, smp = 100 * n_samples_present / n_smp)
p_7b <- ggplot(fl, aes(y = label)) +
  geom_segment(aes(x = smp, xend = ctrl, yend = label), colour = "grey70", linewidth = 0.8) +
  geom_point(aes(x = smp, colour = "Swab samples"), size = 3) + geom_point(aes(x = ctrl, colour = "Negative controls"), size = 3) +
  geom_text(aes(x = 104, label = format(reads_samples, big.mark = ",")), hjust = 0, size = 3, colour = "grey25") +
  annotate("text", x = 104, y = nrow(fl) + 0.8, label = "reads in\nsamples", hjust = 0, size = 3, fontface = "bold", lineheight = 0.9) +
  scale_colour_manual(values = c("Swab samples" = "#4C78A8", "Negative controls" = "#B2182B"), name = NULL) +
  scale_x_continuous(limits = c(0, 118), breaks = seq(0, 100, 25)) + coord_cartesian(clip = "off") +
  labs(x = "Prevalence (%)", y = NULL, title = "B  Flagged contaminant ASVs") +
  theme_s(10) + theme(axis.text.y = element_text(face = "italic"), plot.margin = margin(5, 20, 5, 5))
p_f7 <- p_7a + p_7b + plot_layout(widths = c(1, 1.1)) +
  plot_annotation(title = "Contaminant identification, DNA–RNA dataset (V4)",
                  subtitle = "decontam, prevalence method, threshold 0.1; controls = 1 extraction blank and 2 PCR no-template controls",
                  theme = theme(plot.title = element_text(face = "bold", size = 13)))
save_fig(p_f7, "Figure_S7_decontam_DNA_RNA", 12, 5.5)
figs$S7 <- list(file = "Figure_S7_decontam_DNA_RNA.png", title = "Identification of contaminant ASVs in the DNA–RNA dataset.",
  legend = paste("(A) Prevalence of every ASV in the rectal-swab samples (DNA and RNA) and the number of negative controls",
                 "(one extraction blank, two PCR no-template controls) in which it was detected. (B) Prevalence of the 10 ASVs",
                 "flagged by decontam (prevalence method, threshold 0.1) in swab samples and controls, with their total reads in",
                 "biological samples. The flagged ASVs accounted for < 0.1% of reads and were removed (Table S3)."))

# ================================================================================
# Word document: tables S3–S11 and figures S1–S7 with legends
# ================================================================================
stamp("Word document")
figs <- figs[sprintf("S%d", 1:7)]                 # document order = manuscript citation order
FONT <- "Arial"
ft_make <- function(t) {
  d <- t$docx
  num <- function(cc) cc %in% names(d) && is.numeric(d[[cc]])         # text columns arrive pre-formatted
  for (cc in t$int)  if (num(cc)) d[[cc]] <- ifelse(is.na(d[[cc]]), "–", format(d[[cc]], big.mark = ",", trim = TRUE))
  for (cc in t$dec3) if (num(cc)) d[[cc]] <- ifelse(is.na(d[[cc]]), "–", sprintf("%.3f", d[[cc]]))
  d[] <- lapply(d, function(x) { x <- as.character(x); x[is.na(x) | x == ""] <- "–"; x })
  gd <- as_grouped_data(d, groups = t$group)
  ft <- as_flextable(gd, hide_grouplabel = TRUE) |>
    theme_booktabs() |> font(fontname = FONT, part = "all") |> fontsize(size = 7.5, part = "all") |>
    bold(part = "header") |> bold(i = ~ !is.na(Branch), part = "body") |>
    bg(i = ~ !is.na(Branch), bg = "#F0F0F0", part = "body") |>
    padding(padding.top = 1, padding.bottom = 1, part = "all") |> valign(valign = "top", part = "all")
  for (cc in t$italic) if (cc %in% names(d)) ft <- italic(ft, i = ~ is.na(Branch), j = cc, part = "body")
  for (cc in t$center) ft <- align(ft, j = cc, align = "center", part = "all")
  ft <- autofit(ft)
  if (flextable_dim(ft)$widths > 9.4) ft <- fit_to_width(ft, 9.4)
  ft
}
cap <- function(label, title) fpar(ftext(paste0(label, ". "), fp_text(bold = TRUE, font.family = FONT, font.size = 11)),
                                   ftext(title, fp_text(bold = TRUE, font.family = FONT, font.size = 11)))
leg <- function(txt) fpar(ftext(txt, fp_text(font.family = FONT, font.size = 8.5)), fp_p = fp_par(padding.top = 4))

doc <- read_docx() |>
  body_add_fpar(fpar(ftext("Supplementary Tables S3–S10 and Figures S1–S7", fp_text(bold = TRUE, font.family = FONT, font.size = 14)))) |>
  body_add_fpar(leg(paste("Tables S1 (clinical data) and S2a/S2b (primers) are in the main supplementary document.",
                          "Full versions of the long tables are provided in Supplementary_Tables.xlsx. BC, colonic biopsy;",
                          "SC, intraoperative colonic mucosal swab; SR, preoperative rectal swab; BH, Benjamini–Hochberg."))) |>
  body_add_break()
for (k in names(tabs)) {
  t <- tabs[[k]]; if (is.null(t$docx)) next
  lab <- sub("b$", "b", paste0("Table ", k))
  doc <- doc |> body_add_fpar(cap(lab, t$title)) |> body_add_flextable(ft_make(t), align = "left") |>
    body_add_fpar(leg(t$legend)) |> body_add_break()
}
img_dims <- function(f, maxw = 9.4, maxh = 5.9) {
  d <- dim(png::readPNG(f, native = TRUE)); r <- d[2] / d[1]
  if (maxw / r <= maxh) c(maxw, maxw / r) else c(maxh * r, maxh)
}
for (k in names(figs)) {
  f <- figs[[k]]
  for (i in seq_along(f$file)) {
    path <- file.path(FIG, f$file[i]); wh <- img_dims(path)
    sub_lab <- if (length(f$file) > 1) letters[i] else ""
    doc <- doc |> body_add_fpar(cap(paste0("Figure ", k, sub_lab), f$title)) |>
      body_add_img(path, width = wh[1], height = wh[2])
    if (i == length(f$file)) doc <- body_add_fpar(doc, leg(f$legend))
    doc <- body_add_break(doc)
  }
}
doc <- body_set_default_section(doc, prop_section(page_size = page_size(orient = "landscape"),
                                                  page_margins = page_mar(top = 0.6, bottom = 0.6, left = 0.7, right = 0.7)))
print(doc, target = file.path(OUT, "Supplementary_Tables_and_Figures.docx"))
stamp("  Supplementary_Tables_and_Figures.docx")

# ================================================================================
# Tables S2a/S2b (primers): complete oligonucleotides from data/primers.csv
# (the same sequences as in the published Supplementary Tables S2a/S2b).
# ================================================================================
primers <- read.csv(file.path(PROJECT_ROOT, "data", "primers.csv"), check.names = FALSE, stringsAsFactors = FALSE)
leg_pr <- paste("Complete oligonucleotides, 5′→3′: Illumina flow-cell adaptor, index, pad/linker and gene-specific primer for",
                "the amplification primers, and the custom read-1, read-2 and index-read sequencing primers. IUPAC ambiguity codes.")
xl_extra <- list(
  S2a = list(title = "V1–V2 primers (specimen-matrix/site branch).", legend = leg_pr,
             full = primers %>% filter(tab == "S2a") %>% select(-tab)),
  S2b = list(title = "V4 primers (DNA–RNA branch).", legend = leg_pr,
             full = primers %>% filter(tab == "S2b") %>% select(-tab)))
stamp("  primers: S2a %d, S2b %d oligos", nrow(xl_extra$S2a$full), nrow(xl_extra$S2b$full))
xl_tabs <- c(xl_extra, tabs)

# ================================================================================
# Excel workbook: complete tables, one sheet each, with title and legend
# ================================================================================
stamp("Excel workbook")
# openxlsx2: openxlsx 4.2.9 with zip 3.0.2 writes workbooks that reference missing drawing parts
contents <- data.frame(Sheet = names(xl_tabs), Title = vapply(xl_tabs, `[[`, "", "title"))
wb <- openxlsx2::wb_workbook()$add_worksheet("Contents")$add_data(x = contents)$
  add_font(dims = "A1:B1", bold = TRUE)$set_col_widths(cols = 1:2, widths = c(10, 100))
for (k in names(xl_tabs)) {
  t  <- xl_tabs[[k]]; nc <- ncol(t$full)
  hd <- openxlsx2::wb_dims(rows = 4, cols = seq_len(nc))
  wb$add_worksheet(k)$
    add_data(x = paste0("Table ", k, ". ", t$title), dims = "A1")$add_font(dims = "A1", bold = TRUE, size = 12)$
    add_data(x = t$legend, dims = "A2")$merge_cells(dims = openxlsx2::wb_dims(rows = 2, cols = 1:max(8, nc)))$
    add_cell_style(dims = "A2", wrap_text = TRUE, vertical = "top")$add_font(dims = "A2", size = 9)$set_row_heights(rows = 2, heights = 75)$
    add_data(x = t$full, start_row = 4, na.strings = "")$
    add_font(dims = hd, bold = TRUE)$add_fill(dims = hd, color = openxlsx2::wb_color("FFF0F0F0"))$
    freeze_pane(first_active_row = 5)$set_col_widths(cols = seq_len(nc), widths = "auto")$set_col_widths(cols = 1, widths = 28)
}
TABDIR <- file.path(OUT, "tables")
dir.create(TABDIR, recursive = TRUE, showWarnings = FALSE)
wb$save(file.path(OUT, "Supplementary_Tables.xlsx"))
wb$save(file.path(TABDIR, "Supplementary_Tables.xlsx"))
stamp("  Supplementary_Tables.xlsx (supplementary/ and supplementary/tables/)")

# ================================================================================
# One CSV per table (complete version) in supplementary/tables/, manuscript numbering
# ================================================================================
tab_files <- c(S2a = "primers_V1V2", S2b = "primers_V4", S3 = "excluded_ASVs", S4 = "permutation_null_methods", S4b = "permutation_null_consensus",
               S5 = "sample_overview", S6 = "alpha_diversity", S7 = "beta_diversity",
               S8 = "LinDA_phylum_family_genus", S9 = "genus_DA_consensus",
               S10 = "SILVA_vs_GG2_summary", S10b = "SILVA_vs_GG2_genus")
stopifnot(setequal(names(tab_files), names(xl_tabs)))
for (k in names(xl_tabs)) {
  f <- sprintf("Table_%s_%s.csv", k, tab_files[[k]])
  readr::write_excel_csv(xl_tabs[[k]]$full, file.path(TABDIR, f), na = "")   # UTF-8 with BOM, opens correctly in Excel
  stamp("  tables/%s", f)
}
stamp("Done -> %s", OUT)
