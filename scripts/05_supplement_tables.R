#!/usr/bin/env Rscript
# ================================================================================
# Supplementary tables and figures for the manuscript (both branches)
#
# Collects the current results (paired analyses, 10% prevalence filter, SILVA)
# into study/supplement/, builds the tables that do not exist yet (sample
# overview, excluded ASVs) and the figures for read depth / rarefaction, ASV
# length and decontam. Sample IDs are the manuscript IDs (P01.., R01.., EB, NTC).
#
# Usage:  Rscript scripts/05_supplement_tables.R
# Output: study/supplement/tables/*.csv, study/supplement/figures/*.png
#         (xlsx workbook: 05_supplement_document.R)
# ================================================================================

PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())   # repository root (see README)
SITE   <- file.path(PROJECT_ROOT, "results_240419")
DNARNA <- file.path(PROJECT_ROOT, "results_250430")
OUT    <- file.path(PROJECT_ROOT, "study", "supplement")
TAB    <- file.path(OUT, "tables"); FIG <- file.path(OUT, "figures")
DA_DIR <- "da_methods_prev10"
ALPHA_METRICS <- c("Observed", "Shannon", "Simpson")        # the study reports these three only

invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
suppressPackageStartupMessages({ library(phyloseq); library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
dir.create(TAB, recursive = TRUE, showWarnings = FALSE); dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
stamp <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), sprintf(...)))
wcsv  <- function(x, name) { write.csv(x, file.path(TAB, name), row.names = FALSE, na = ""); stamp("  %s (%d rows)", name, nrow(x)) }
copyfig <- function(from, name) { ok <- file.copy(from, file.path(FIG, name), overwrite = TRUE); if (!ok) warning("missing: ", from); stamp("  %s", name) }

# --- sample sets (same exclusions as the analysis scripts) -----------------------
SITE_EXCL <- c("P05-sC", "P12-sR", "P06-sC", "P35-sC", "P07-bC", "P34-sC")
CONTROLS  <- c("EB1-DNA", "EB1-RNA", "EB2-DNA", "EB2-RNA", "NTC1-DNA", "NTC1-RNA", "NTC2-DNA", "NTC2-RNA")
# ================================================================================
# Sample lists (all sequenced samples, including those excluded before denoising)
# ================================================================================
site_track <- read.table(file.path(SITE, "tables", "read_tracking.tsv"), header = TRUE, sep = "\t")
site_pre   <- read.table(file.path(SITE, "tables", "excluded_samples.txt"), header = TRUE, sep = "\t")
site_all   <- sort(unique(c(site_track$sample, site_pre$sample)))

dr_track <- read.table(file.path(DNARNA, "tables", "read_tracking.tsv"), header = TRUE, sep = "\t")
dr_pre   <- read.table(file.path(DNARNA, "tables", "excluded_samples.txt"), header = TRUE, sep = "\t")
dr_all   <- sort(unique(c(dr_track$sample, dr_pre$sample)))

# ================================================================================
# Tables
# ================================================================================
stamp("Tables")

# S1 Primers (gene-specific primers from the cutadapt settings; V1–V2 custom sequencing/index
# primers from the methods draft; V4 custom primers to be added by the lab)
s1 <- data.frame(
  branch  = c(rep("specimen-matrix/site (V1–V2)", 6), rep("DNA–RNA (V4)", 4)),
  name    = c("68F (forward, gene-specific)", "338R (reverse, gene-specific)", "bR1SP (read 1 sequencing primer)",
              "bR2SP (read 2 sequencing primer)", "bI1INDEX (index 1 primer)", "bI2INDEX (index 2 primer)",
              "515F (forward, gene-specific; Parada et al.)", "806R (reverse, gene-specific; Apprill et al.)",
              "read 1 / read 2 sequencing primers", "index primers"),
  sequence_5to3 = c("TNANACATGCAAGTCGRRCG", "GCTGCCTCCCGTAGGAGT", "AGTCAGCCAGCCGTNANACATGCAAGTC",
                    "TATGGTAATTAAGCTGCCTCCCGTAGGAGT", "ACTCCTACGGGAGGCAGCTTAATTACCATA", "GACTTGCATGTNTNACGGCTGGCTGACT",
                    "GTGYCAGCMGCCGCGGTAA", "GGACTACNVGGGTWTCTAAT", "[to be completed by the lab]", "[to be completed by the lab]"),
  pad_linker = c("", "", "AGTCAGCCAG + CCG", "TATGGTAATT + AA", "", "", "", "", "", ""))
wcsv(s1, "Table_S1_primers.csv")

# S2 Sample overview (read tracking, final reads, inclusion)
final_reads <- function(rdir) { p <- readRDS(file.path(rdir, "phyloseq", "phyloseq_silva.rds")); sample_sums(p) }
site_final <- final_reads(SITE)
site_pairs <- { k <- names(site_final)[!names(site_final) %in% SITE_EXCL & site_final >= 5000]
                pt <- sub("-.*$", "", k); k[pt %in% names(which(table(pt) >= 2))] }
s2a <- data.frame(sample = site_all) %>%
  left_join(site_track, by = "sample") %>% left_join(site_pre, by = "sample") %>%
  mutate(final_reads = unname(site_final[sample]),
         specimen_type = sub("^[^-]+-", "", sample),
         status = case_when(!is.na(reason) & grepl("manual", reason) ~ "excluded: failed library (primer-dimer reads)",
                            !is.na(reason) ~ paste("excluded before denoising:", reason),
                            is.na(final_reads) ~ "excluded: < 100 reads",
                            final_reads < 5000 ~ "excluded: below rarefaction depth (5,000)",
                            sample %in% site_pairs ~ "included (paired analyses)",
                            TRUE ~ "included (QC dataset; no paired specimen)"))
dr_final <- final_reads(DNARNA)
dr_ok    <- names(dr_final)[!names(dr_final) %in% CONTROLS & dr_final >= 15000]
dr_pairs <- { sw <- sub("-(DNA|RNA)$", "", dr_ok); dr_ok[sw %in% names(which(table(sw) == 2))] }
s2b <- data.frame(sample = dr_all) %>%
  left_join(dr_track, by = "sample") %>% left_join(dr_pre, by = "sample") %>%
  mutate(final_reads = unname(dr_final[sample]),
         specimen_type = ifelse(sample %in% CONTROLS, ifelse(grepl("^EB", sample), "extraction blank", "PCR no-template control"),
                                ifelse(grepl("-DNA$", sample), "DNA", "RNA (cDNA)")),
         status = case_when(sample %in% CONTROLS & (!is.na(reason) | is.na(final_reads)) ~ "control: < 100 reads (not used)",
                            sample %in% CONTROLS ~ "control: used for decontam",
                            !is.na(reason) ~ paste("excluded before denoising:", reason),
                            sample %in% dr_pairs ~ "included (paired analyses)",
                            is.na(final_reads) ~ "excluded: < 100 reads",
                            final_reads < 15000 ~ "excluded: below rarefaction depth (15,000)",
                            TRUE ~ "excluded: pair incomplete"))
s2 <- bind_rows(mutate(s2a, branch = "specimen-matrix/site (V1–V2)"), mutate(s2b, branch = "DNA–RNA (V4)")) %>%
  transmute(branch, sample_id = sample, specimen_type, reads_input = input, reads_filtered = filtered,
            reads_merged = merged, reads_nonchimeric = nonchim, reads_final = final_reads, status)
wcsv(s2, "Table_S2_sample_overview.csv")

# S3 Alpha-diversity tests
a_site <- read.csv(file.path(SITE, "tables", "paired", "alpha_paired_wilcoxon.csv")) %>% mutate(branch = "specimen-matrix/site (V1–V2)")
a_dr   <- read.csv(file.path(DNARNA, "tables", "paired", "alpha_paired_wilcoxon.csv")) %>% mutate(branch = "DNA–RNA (V4)")
fr     <- read.csv(file.path(SITE, "tables", "paired", "alpha_friedman_omnibus.csv"))
s3 <- bind_rows(a_site, a_dr) %>% filter(metric %in% ALPHA_METRICS) %>%
  transmute(branch, test = "Wilcoxon signed-rank (paired)", metric, comparison = paste(group1, "vs", group2), n = n_pairs,
            median_group1, median_group2, median_paired_difference = median_paired_diff, statistic = V, p = p_raw, p_adjusted_BH = p_BH) %>%
  bind_rows(fr %>% filter(metric %in% ALPHA_METRICS) %>%
              transmute(branch = "specimen-matrix/site (V1–V2)", test = "Friedman (omnibus)", metric, comparison = "BC / SC / SR",
                        n = n_patients, statistic = chi2, p))
wcsv(s3, "Table_S3_alpha_diversity_tests.csv")

# S4 Excluded ASVs
# (a) decontam (DNA–RNA, scored on swabs + controls)
dc <- read.csv(file.path(DNARNA, "decontam", "decontam_results_SDonly.csv")) %>% filter(contaminant_any)
s4a <- dc %>% transmute(branch = "DNA–RNA (V4)", ASV = ASV_ID, family = Family, genus = Genus,
                        reason = "decontam (prevalence, threshold 0.1)", decontam_score_extraction_blank = p_izol,
                        decontam_score_PCR_blank = p_voda, n_samples_present = n_samples_present,
                        n_controls_present = n_controls_present, reads_in_samples = reads_samples)
# (b) Acidithiobacillus (site; known reagent contaminant, no controls sequenced)
acid <- read.csv(file.path(SITE, "tables", "removed_asvs_acidithiobacillus.csv"), check.names = FALSE)  # written by 01_reads_site.R
smp_cols <- names(acid)[vapply(acid, is.numeric, TRUE)]           # per-sample count columns
s4b <- data.frame(branch = "specimen-matrix/site (V1–V2)", ASV = acid$ASV_ID,
                  family = acid$Family, genus = acid$Genus,
                  reason = "taxon implausible in human samples; known reagent contaminant",
                  n_samples_present = rowSums(acid[, smp_cols] > 0), reads_in_samples = rowSums(acid[, smp_cols]))
# (c) chloroplast / mitochondria and (d) length outliers (site; ASV table saved before these filters)
ps_site <- readRDS(file.path(SITE, "phyloseq", "phyloseq_silva.rds"))
inr <- readRDS(file.path(SITE, "tables", "seqtab_nochim_inrange.rds"))
gone <- setdiff(colnames(inr), c(as.character(refseq(ps_site)), acid$sequence))
tx <- dada2::assignTaxonomy(gone, file.path(SITE, "taxonomy", "silva_nr99_v138.2_toGenus_trainset.fa.gz"),
                            minBoot = 80, tryRC = TRUE, multithread = 4)
s4c <- data.frame(branch = "specimen-matrix/site (V1–V2)", ASV = sprintf("removed_%02d", seq_along(gone)),
                  family = tx[, "Family"], genus = tx[, "Genus"],
                  reason = ifelse(!is.na(tx[, "Order"]) & tx[, "Order"] == "Chloroplast", "chloroplast",
                                  ifelse(!is.na(tx[, "Family"]) & tx[, "Family"] == "Mitochondria", "mitochondria", "chloroplast/mitochondria filter")),
                  n_samples_present = colSums(inr[, gone, drop = FALSE] > 0), reads_in_samples = colSums(inr[, gone, drop = FALSE]))
kingdom <- function(seqs) {                                      # SILVA kingdom of set-aside sequences (host DNA -> Eukaryota)
  set.seed(100)                                                   # bootstrap is random; keep labels stable between runs
  k <- dada2::assignTaxonomy(seqs, file.path(SITE, "taxonomy", "silva_nr99_v138.2_toGenus_trainset.fa.gz"),
                             minBoot = 50, tryRC = TRUE, multithread = 4)[, "Kingdom"]
  ifelse(is.na(k), "unassigned", k)
}
out <- readRDS(file.path(SITE, "tables", "seqtab_nochim_outliers.rds"))
s4d <- data.frame(branch = "specimen-matrix/site (V1–V2)", ASV = sprintf("length_%02d", seq_len(ncol(out))),
                  kingdom = kingdom(colnames(out)),
                  reason = sprintf("length outside 240–300 bp (%d bp)", nchar(colnames(out))),
                  n_samples_present = colSums(out > 0), reads_in_samples = colSums(out))
# (e) V4 length outliers and (f) V4 chloroplast/mitochondria, from the table saved by
# 01_reads_dnarna.R before the length filter. The analysed table contains 240–260 bp ASVs.
v4pre <- readRDS(file.path(DNARNA, "tables", "seqtab_nochim_prelenfilter.rds"))
v4fin <- readRDS(file.path(DNARNA, "tables", "seqtab_nochim.rds"))      # analysed table (after length + organelle filters)
v4len <- nchar(colnames(v4pre)); v4in <- v4len >= 240 & v4len <= 260
if (!all(colnames(v4fin) %in% colnames(v4pre)[v4in])) stop("recreated V4 table does not contain all analysed ASVs")
v4smp <- rownames(v4pre)[!rownames(v4pre) %in% CONTROLS]   # swabs, as in decontam
v4ctl <- rownames(v4pre)[rownames(v4pre) %in% CONTROLS]
v4row <- function(sq) data.frame(n_samples_present = colSums(v4pre[v4smp, sq, drop = FALSE] > 0),
                                 n_controls_present = colSums(v4pre[v4ctl, sq, drop = FALSE] > 0),
                                 reads_in_samples = colSums(v4pre[v4smp, sq, drop = FALSE]))
lo <- colnames(v4pre)[!v4in]; lo <- lo[order(nchar(lo), -colSums(v4pre[, lo]))]
s4e <- data.frame(branch = "DNA–RNA (V4)", ASV = sprintf("length_V4_%03d", seq_along(lo)), kingdom = kingdom(lo),
                  reason = sprintf("length outside 240–260 bp (%d bp)", nchar(lo)), v4row(lo))
org <- setdiff(colnames(v4pre)[v4in], colnames(v4fin))
txo <- dada2::assignTaxonomy(org, file.path(DNARNA, "taxonomy", "silva_nr99_v138.2_toGenus_trainset.fa.gz"),
                             minBoot = 80, tryRC = TRUE, multithread = 4)
is_chl <- !is.na(txo[, "Order"]) & txo[, "Order"] == "Chloroplast"
is_mit <- !is.na(txo[, "Family"]) & txo[, "Family"] == "Mitochondria"
if (!all(is_chl | is_mit)) warning(sum(!(is_chl | is_mit)), " in-range V4 ASVs missing from the analysed table are not chloroplast/mitochondria")
s4f <- data.frame(branch = "DNA–RNA (V4)", ASV = sprintf("removed_V4_%02d", seq_along(org)),
                  family = txo[, "Family"], genus = txo[, "Genus"],
                  reason = ifelse(is_chl, "chloroplast", ifelse(is_mit, "mitochondria", "not in analysed table (unexplained)")),
                  v4row(org))
s4e <- s4e[s4e$reads_in_samples > 0, ]; s4f <- s4f[s4f$reads_in_samples > 0, ]   # drop ASVs seen only in SR swabs / controls
s4 <- bind_rows(s4a, s4b, s4c, s4d, s4e, s4f)
wcsv(s4, "Table_S4_excluded_ASVs.csv")

# S5 Beta diversity (PERMANOVA / PERMDISP, permutations within patient)
s5 <- bind_rows(read.csv(file.path(SITE, "tables", "paired", "beta_permanova_permdisp_blocked.csv")) %>% mutate(branch = "specimen-matrix/site (V1–V2)"),
                read.csv(file.path(DNARNA, "tables", "paired", "beta_permanova_permdisp_blocked.csv")) %>% mutate(branch = "DNA–RNA (V4)")) %>%
  transmute(branch, distance, comparison, n_samples, n_patients, R2_specimen_type = R2, F, R2_patient,
            PERMANOVA_p = permanova_p, PERMANOVA_p_adjusted_BH = p_BH, PERMDISP_p = permdisp_p, permutations)
wcsv(s5, "Table_S5_beta_diversity_tests.csv")

# S6 Genus-level DA, 7-method consensus
s6 <- bind_rows(read.csv(file.path(SITE, "tables", "paired", DA_DIR, "da_consensus.csv")) %>% mutate(branch = "specimen-matrix/site (V1–V2)"),
                read.csv(file.path(DNARNA, "tables", "paired", DA_DIR, "da_consensus.csv")) %>% mutate(branch = "DNA–RNA (V4)")) %>%
  filter(tier != "none") %>%
  dplyr::select(branch, contrast, genus, LinDA, ALDEx2, DESeq2, fastANCOM, MaAsLin3, ZicoSeq, Wilcoxon,
                n_up, n_down, direction, score, tier) %>%
  arrange(branch, contrast, factor(tier, c("most probable", "possible", "probably not", "conflicting")), genus)
wcsv(s6, "Table_S6_genus_DA_consensus.csv")

# S7 LinDA at phylum, family and genus level
lv <- function(rdir, br) { f <- list.files(file.path(rdir, "tables", "paired", DA_DIR, "linda_levels"), "^linda_(Phylum|Family|Genus)_.*\\.csv$", full.names = TRUE)
  bind_rows(lapply(f, read.csv)) %>% mutate(branch = br) }
s7 <- bind_rows(lv(SITE, "specimen-matrix/site (V1–V2)"), lv(DNARNA, "DNA–RNA (V4)")) %>%
  transmute(branch, rank = factor(rank, c("Phylum", "Family", "Genus")), contrast, n_pairs, taxon, log2FC, p, q, significant, direction) %>%
  arrange(branch, contrast, rank, q)
wcsv(s7, "Table_S7_LinDA_phylum_family_genus.csv")

# S8 SILVA vs Greengenes2 (LinDA, genus)
g8 <- function(rdir, br, f) read.csv(file.path(rdir, "tables", "paired", DA_DIR, "linda_gg2", f)) %>% mutate(branch = br)
s8a <- bind_rows(g8(SITE, "specimen-matrix/site (V1–V2)", "linda_silva_vs_gg2_summary.csv"), g8(DNARNA, "DNA–RNA (V4)", "linda_silva_vs_gg2_summary.csv")) %>% relocate(branch)
s8b <- bind_rows(g8(SITE, "specimen-matrix/site (V1–V2)", "linda_silva_vs_gg2_genus.csv"), g8(DNARNA, "DNA–RNA (V4)", "linda_silva_vs_gg2_genus.csv")) %>% relocate(branch)
wcsv(s8a, "Table_S8a_SILVA_vs_GG2_summary.csv"); wcsv(s8b, "Table_S8b_SILVA_vs_GG2_genus.csv")

# S9 Prevalence-filter sensitivity (0 / 10 / 20 %)
s9 <- bind_rows(read.csv(file.path(SITE, "tables", "paired", "prevalence_cutoff_summary.csv")) %>% mutate(branch = "specimen-matrix/site (V1–V2)"),
                read.csv(file.path(DNARNA, "tables", "paired", "prevalence_cutoff_summary.csv")) %>% mutate(branch = "DNA–RNA (V4)")) %>% relocate(branch)
wcsv(s9, "Table_S9_prevalence_sensitivity.csv")

# S10 Permutation null (100 within-pair label permutations)
nl <- function(rdir, br, f) read.csv(file.path(rdir, "tables", "paired", "permutation_null_prev10", f)) %>% mutate(branch = br)
s10a <- bind_rows(nl(SITE, "specimen-matrix/site (V1–V2)", "null_summary.csv"), nl(DNARNA, "DNA–RNA (V4)", "null_summary.csv")) %>% relocate(branch)
s10b <- bind_rows(nl(SITE, "specimen-matrix/site (V1–V2)", "null_consensus.csv"), nl(DNARNA, "DNA–RNA (V4)", "null_consensus.csv")) %>% relocate(branch)
wcsv(s10a, "Table_S10a_permutation_null_methods.csv"); wcsv(s10b, "Table_S10b_permutation_null_consensus.csv")

# ================================================================================
# Figures
# ================================================================================
stamp("Figures")
COLS <- c(BC = "#F8766D", SC = "#00BA38", SR = "#619CFF", DNA = "#F8766D", RNA = "#00BFC4")

# S1 Read depth and rarefaction curves
depth_panel <- function(d, thr, title) ggplot(d, aes(reads, fill = group)) +
  geom_histogram(bins = 30, colour = "white") + geom_vline(xintercept = thr, linetype = 2) +
  scale_x_log10(labels = scales::comma) + scale_fill_manual(values = COLS, name = NULL) +
  theme_minimal(base_size = 10) + labs(x = "Reads per sample (log scale)", y = "Samples", title = title)
rare_panel <- function(ps, thr, step, title) {
  m <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) m <- t(m)
  rc <- vegan::rarecurve(m, step = step, tidy = TRUE)
  rc$group <- sub("_group$", "", as.character(sample_data(ps)[rc$Site, ]$sample_group))
  ggplot(rc, aes(Sample, Species, group = Site, colour = group)) + geom_line(alpha = 0.6, linewidth = 0.4) +
    geom_vline(xintercept = thr, linetype = 2) + scale_colour_manual(values = COLS, name = NULL) +
    scale_x_continuous(labels = scales::comma) + theme_minimal(base_size = 10) +
    labs(x = "Sequencing depth (reads)", y = "Observed ASVs", title = title)
}
ps_s <- prune_samples(!sample_names(ps_site) %in% SITE_EXCL, ps_site)
d_s  <- data.frame(reads = sample_sums(ps_s), group = sub("_group$", "", as.character(sample_data(ps_s)$sample_group)))
ps_d <- readRDS(file.path(DNARNA, "phyloseq", "phyloseq_silva.rds"))
ps_d <- prune_samples(!sample_names(ps_d) %in% CONTROLS, ps_d)
sample_data(ps_d)$sample_group <- ifelse(grepl("-DNA$", sample_names(ps_d)), "DNA", "RNA")
d_d  <- data.frame(reads = sample_sums(ps_d), group = sample_data(ps_d)$sample_group)
p_s1 <- (depth_panel(d_s, 5000, "A  Specimen-matrix/site (V1–V2): read depth") |
         rare_panel(prune_samples(sample_sums(ps_s) >= 5000, ps_s), 5000, 500, "B  Specimen-matrix/site: rarefaction")) /
        (depth_panel(d_d, 15000, "C  DNA–RNA (V4): read depth") |
         rare_panel(prune_samples(sample_sums(ps_d) >= 15000, ps_d), 15000, 2000, "D  DNA–RNA: rarefaction")) +
  plot_annotation(caption = "Dashed lines = rarefaction depths (5,000 and 15,000 reads). Read depth shown for all samples after denoising; curves for retained samples.")
ggsave(file.path(FIG, "Figure_S1_read_depth_rarefaction.png"), p_s1, width = 12, height = 8.5, dpi = 300, bg = "white")
stamp("  Figure_S1_read_depth_rarefaction.png")

# S2 ASV length distribution (specimen-matrix/site; the V4 pre-filter table was not retained)
pre <- readRDS(file.path(SITE, "tables", "seqtab_nochim_prelenfilter.rds"))
ld <- data.frame(len = nchar(colnames(pre)), reads = colSums(pre)) %>% group_by(len) %>% summarise(asvs = n(), reads = sum(reads), .groups = "drop") %>%
  mutate(status = ifelse(len >= 240 & len <= 300, "retained (240–300 bp)", "set aside"))
p_s2 <- ggplot(ld, aes(len, reads, fill = status)) + geom_col(width = 1) + scale_y_log10(labels = scales::comma) +
  scale_fill_manual(values = c("retained (240–300 bp)" = "steelblue", "set aside" = "tomato"), name = NULL) +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom") +
  labs(x = "Merged ASV length (bp)", y = "Reads (log scale)", title = "ASV length distribution, specimen-matrix/site branch (V1–V2)")
ggsave(file.path(FIG, "Figure_S2_ASV_length_V1V2.png"), p_s2, width = 8, height = 4.5, dpi = 300, bg = "white")
stamp("  Figure_S2_ASV_length_V1V2.png")

# S3–S8 existing figures
copyfig(file.path(SITE, "figures", "paired", "alpha_sampling_paired.png"), "Figure_S3a_alpha_V1V2.png")
copyfig(file.path(DNARNA, "figures", "paired", "alpha_dnarna_paired.png"), "Figure_S3b_alpha_DNA_RNA.png")
copyfig(file.path(SITE, "figures", "paired", "beta_sampling_bray_paired.png"), "Figure_S4a_beta_BrayCurtis_V1V2.png")
copyfig(file.path(SITE, "figures", "paired", "beta_sampling_aitchison_paired.png"), "Figure_S4b_beta_Aitchison_V1V2.png")
copyfig(file.path(DNARNA, "figures", "paired", "beta_dnarna_bray_paired.png"), "Figure_S4c_beta_BrayCurtis_DNA_RNA.png")
copyfig(file.path(DNARNA, "figures", "paired", "beta_dnarna_aitchison_paired.png"), "Figure_S4d_beta_Aitchison_DNA_RNA.png")
for (cn in c("BC_vs_SC", "BC_vs_SR", "SC_vs_SR"))
  copyfig(file.path(PROJECT_ROOT, "study", "da_panel", "sampling_arm", sprintf("da_heatmap_%s.png", cn)), sprintf("Figure_S5_DA_panel_%s.png", cn))
copyfig(file.path(PROJECT_ROOT, "study", "da_panel", "dnarna_arm", "da_heatmap_DNA_vs_RNA.png"), "Figure_S5_DA_panel_DNA_vs_RNA.png")
copyfig(file.path(SITE, "figures", "paired", "linda_gg2_prev10", "linda_silva_vs_gg2_scatter.png"), "Figure_S6a_SILVA_vs_GG2_V1V2.png")
copyfig(file.path(DNARNA, "figures", "paired", "linda_gg2_prev10", "linda_silva_vs_gg2_scatter.png"), "Figure_S6b_SILVA_vs_GG2_DNA_RNA.png")
copyfig(file.path(SITE, "figures", "paired", "permutation_null_prev10", "null_pvalue_calibration.png"), "Figure_S7a_null_calibration_V1V2.png")
copyfig(file.path(SITE, "figures", "paired", "permutation_null_prev10", "null_counts.png"), "Figure_S7b_null_counts_V1V2.png")
copyfig(file.path(DNARNA, "figures", "paired", "permutation_null_prev10", "null_pvalue_calibration.png"), "Figure_S7c_null_calibration_DNA_RNA.png")
copyfig(file.path(DNARNA, "figures", "paired", "permutation_null_prev10", "null_counts.png"), "Figure_S7d_null_counts_DNA_RNA.png")

# S8 decontam: prevalence in negative controls vs analysed swabs
dca <- read.csv(file.path(DNARNA, "decontam", "decontam_results_SDonly.csv"))
n_ctrl <- 3; n_smp <- 63                       # control samples passing QC; SD samples in the scored object
p_s8 <- ggplot(dca, aes(100 * n_samples_present / n_smp, 100 * n_controls_present / n_ctrl)) +
  geom_jitter(data = filter(dca, !contaminant_any), colour = "grey75", width = 0.4, height = 0, size = 1) +
  geom_jitter(data = filter(dca, contaminant_any), colour = "#B2182B", width = 0.4, height = 0, size = 2.4) +
  ggrepel::geom_text_repel(data = filter(dca, contaminant_any), aes(label = ifelse(is.na(Genus), "unclassified", Genus)),
                           size = 3, fontface = "italic", colour = "#B2182B", seed = 1, max.overlaps = 20) +
  theme_minimal(base_size = 11) +
  labs(x = "Prevalence in swab samples (%)", y = "Prevalence in negative-control samples (%)",
       title = "decontam (prevalence method, threshold 0.1), DNA–RNA branch",
       subtitle = "Red = ASVs flagged as contaminants (n = 10); controls = 1 extraction-blank and 2 PCR-blank samples")
ggsave(file.path(FIG, "Figure_S8_decontam_DNA_RNA.png"), p_s8, width = 8, height = 6, dpi = 300, bg = "white")
stamp("  Figure_S8_decontam_DNA_RNA.png")
stamp("Done -> %s", OUT)
