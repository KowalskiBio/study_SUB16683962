#!/usr/bin/env Rscript
# ================================================================================
# Pairwise Beta Diversity + Within-Patient Distance Analysis
# Study: 250430 (DNA vs RNA — same swab, different template molecule)
#
# WHAT THIS SCRIPT DOES (and why):
#
# This study has only 2 groups (DNA and RNA), so the analysis differs from
# the 3-group study (240419):
#
#   1. Pairwise PERMANOVA — with only 2 groups, this is identical to the
#      global PERMANOVA already computed in statistics.R. We recompute it
#      here for completeness and to have all results in one place.
#
#   2. Within-patient vs between-patient distances — since each patient
#      has both a DNA and RNA sample, we compute:
#        - Within-patient distance: Bray-Curtis(DNA_i, RNA_i) for each patient
#        - Between-patient distances: DNA_i to RNA_j where i != j
#      Then test whether within-patient distances are smaller than
#      between-patient distances (Wilcoxon rank-sum test).
#
#      This directly tests: "Does matching by patient matter? Are the DNA
#      and RNA profiles from the same patient more similar than those from
#      different patients?"
#
#      A Friedman test is NOT applicable here because there are only 2
#      sample types (DNA, RNA), giving just 1 within-patient distance per
#      patient. Friedman requires 3+ conditions.
#
#   3. We also compare within-patient DNA-RNA distances to:
#        - Between-patient DNA-DNA distances (different patients, same template)
#        - Between-patient RNA-RNA distances (different patients, same template)
#      This contextualizes whether DNA-RNA within-patient is closer than
#      same-template between-patient distances.
#
# All plots go to plots/additional/, all tables go to tables/additional/.
# ================================================================================

# ================================================================================
# PARAMETERS
# ================================================================================

PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())   # repository root (see README)
RESULTS_DIR  <- file.path(PROJECT_ROOT, "results_250430")
TABLES_DIR   <- file.path(RESULTS_DIR, "tables", "additional")
PLOTS_DIR    <- file.path(RESULTS_DIR, "plots", "additional")
PHYLOSEQ_DIR <- file.path(RESULTS_DIR, "phyloseq")

# Same exclusions as the original statistics.R — must match exactly
RAREFY_DEPTH       <- 15000
RAREFY_SEED        <- 123
SAMPLES_TO_EXCLUDE <- c("NTC2-DNA", "NTC1-DNA", "NTC1-RNA", "NTC2-RNA",
                        "EB2-RNA", "EB1-RNA",
                        "EB2-DNA", "EB1-DNA",
                        "R20-RNA", "R20-DNA", "R11-RNA", "R11-DNA")

# Group colors (same palette as original statistics.R)
GROUP_COLORS <- c("DNA" = "#F8766D", "RNA" = "#00BFC4")

dir.create(TABLES_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PLOTS_DIR,  recursive = TRUE, showWarnings = FALSE)

# ================================================================================
# PHASE 1: LOAD DATA AND APPLY EXCLUSIONS
# ================================================================================
# This replicates the exclusion logic from statistics.R exactly, so that
# the sample set matches what was used for the original global PERMANOVA.

cat("\n========================================\n")
cat("Phase 1: Loading data and applying exclusions\n")
cat("========================================\n\n")

library(phyloseq)
library(vegan)
library(ggplot2)
library(dplyr)
# Load the SILVA phyloseq object (same one used in statistics.R)
ps_silva <- readRDS(file.path(PHYLOSEQ_DIR, "phyloseq_silva.rds"))

# Clean group labels: "DNA_group" -> "DNA", etc.
sample_data(ps_silva)$sample_group <- gsub("_group$", "", sample_data(ps_silva)$sample_group)

cat("Loaded phyloseq object:\n")
cat("  Samples (before exclusion):", nsamples(ps_silva), "\n")
cat("  ASVs:", ntaxa(ps_silva), "\n")
cat("  Group counts:\n")
print(table(sample_data(ps_silva)$sample_group))

# --- Apply manual exclusions ---
manual_exclude_mask <- sample_names(ps_silva) %in% SAMPLES_TO_EXCLUDE
ps_silva <- prune_samples(!manual_exclude_mask, ps_silva)
cat("\nExcluded (manual):", sum(manual_exclude_mask), "samples\n")

# --- Apply low-depth exclusions ---
low_depth_mask <- sample_sums(ps_silva) < RAREFY_DEPTH
ps_silva <- prune_samples(!low_depth_mask, ps_silva)
cat("Excluded (low depth <", RAREFY_DEPTH, "):", sum(low_depth_mask), "samples\n")

cat("\nRetained samples:\n")
cat("  Total:", nsamples(ps_silva), "\n")
print(table(sample_data(ps_silva)$sample_group))

# ================================================================================
# PHASE 2: PREPARE DISTANCE MATRICES
# ================================================================================

cat("\n========================================\n")
cat("Phase 2: Preparing distance matrices\n")
cat("========================================\n\n")

# --- 2A: Bray-Curtis on relative abundance ---
ps_prop <- transform_sample_counts(
  prune_samples(sample_sums(ps_silva) > 0, ps_silva),
  function(x) x / sum(x)
)

otu_prop_mat <- as(otu_table(ps_prop), "matrix")
if (taxa_are_rows(ps_prop)) {
  otu_prop_mat <- t(otu_prop_mat)
}

bray_dist <- vegdist(otu_prop_mat, method = "bray")
cat("Bray-Curtis distance matrix computed\n")
cat("  Size:", nrow(as.matrix(bray_dist)), "x", ncol(as.matrix(bray_dist)), "\n")

# --- 2B: Aitchison (CLR + Euclidean) ---
# CLR (Centered Log-Ratio) transform: for each sample, take the log of
# counts (with pseudocount of 1 to handle zeros), then subtract the
# mean log value. This transforms compositional data into Euclidean
# space, giving Aitchison distance = Euclidean distance on CLR data.
# We do this manually instead of using the microbiome package.

ps_for_clr <- prune_samples(sample_sums(ps_silva) > 0, ps_silva)
otu_clr_input <- as(otu_table(ps_for_clr), "matrix")
if (taxa_are_rows(ps_for_clr)) {
  otu_clr_input <- t(otu_clr_input)  # now samples are rows, taxa are columns
}

# Add pseudocount of 1 (standard practice for microbiome data with zeros)
otu_clr_log <- log(otu_clr_input + 1)

# Subtract row means (center each sample's log values)
otu_clr_mat <- sweep(otu_clr_log, 1, rowMeans(otu_clr_log), "-")

aitchison_dist <- vegdist(otu_clr_mat, method = "euclidean")
cat("Aitchison (CLR + Euclidean) distance matrix computed\n")

# --- Metadata ---
meta_df <- data.frame(sample_data(ps_silva))
meta_df$sample_id <- rownames(meta_df)

# Extract patient ID: everything before -DNA / -RNA
# e.g. "R01-DNA" -> "R01"
meta_df$patient_id <- sub("-(DNA|RNA)$", "", meta_df$sample_id)

# ================================================================================
# PHASE 3: PAIRWISE PERMANOVA
# ================================================================================
# With only 2 groups (DNA, RNA), pairwise PERMANOVA = global PERMANOVA.
# We compute it on both Bray-Curtis and Aitchison distances for completeness.

cat("\n========================================\n")
cat("Phase 3: Pairwise PERMANOVA\n")
cat("========================================\n\n")

dna_samples <- meta_df$sample_id[meta_df$sample_group == "DNA"]
rna_samples <- meta_df$sample_id[meta_df$sample_group == "RNA"]

cat("Group sizes:", length(dna_samples), "DNA,", length(rna_samples), "RNA\n\n")

# Convert to matrices for subsetting
bray_dist_mat <- as.matrix(bray_dist)
aitchison_dist_mat <- as.matrix(aitchison_dist)

# --- 3A: Bray-Curtis ---
# With only 2 groups, the full distance matrix is the pairwise matrix
bray_dist_full <- as.dist(bray_dist_mat)
meta_full <- meta_df

set.seed(1)
permanova_bray <- adonis2(bray_dist_full ~ sample_group, data = meta_full)
cat("PERMANOVA DNA vs RNA (Bray-Curtis):\n")
print(permanova_bray)

permanova_bray_R2 <- as.data.frame(permanova_bray)$R2[1]
permanova_bray_p  <- as.data.frame(permanova_bray)$`Pr(>F)`[1]

# --- 3B: Aitchison ---
aitchison_dist_full <- as.dist(aitchison_dist_mat)

set.seed(1)
permanova_aitch <- adonis2(aitchison_dist_full ~ sample_group, data = meta_full)
cat("\nPERMANOVA DNA vs RNA (Aitchison):\n")
print(permanova_aitch)

permanova_aitch_R2 <- as.data.frame(permanova_aitch)$R2[1]
permanova_aitch_p  <- as.data.frame(permanova_aitch)$`Pr(>F)`[1]

# --- 3C: PERMDISP for both distances ---
set.seed(1)
bray_betadisp <- betadisper(bray_dist_full, meta_full$sample_group)
bray_permdisp <- permutest(bray_betadisp, permutations = 999)
bray_permdisp_p <- bray_permdisp$tab["Groups", "Pr(>F)"]

set.seed(1)
aitch_betadisp <- betadisper(aitchison_dist_full, meta_full$sample_group)
aitch_permdisp <- permutest(aitch_betadisp, permutations = 999)
aitch_permdisp_p <- aitch_permdisp$tab["Groups", "Pr(>F)"]

# Compile PERMANOVA + PERMDISP results
permanova_results <- data.frame(
  distance     = c("Bray-Curtis", "Aitchison (CLR)"),
  comparison   = c("DNA vs RNA", "DNA vs RNA"),
  R2           = c(permanova_bray_R2, permanova_aitch_R2),
  p_raw        = c(permanova_bray_p, permanova_aitch_p),
  permdisp_p   = c(bray_permdisp_p, aitch_permdisp_p)
)
# No BH adjustment needed (only 1 comparison), but add the column for consistency
permanova_results$p_BH_adj <- permanova_results$p_raw
permanova_results$significant <- permanova_results$p_BH_adj < 0.05

cat("\n--- PERMANOVA + PERMDISP summary ---\n")
print(permanova_results)

write.csv(permanova_results,
          file.path(TABLES_DIR, "pairwise_permanova_results.csv"),
          row.names = FALSE)

# ================================================================================
# PHASE 4: WITHIN-PATIENT vs BETWEEN-PATIENT DISTANCES
# ================================================================================
# Each patient has both a DNA and RNA sample. We compute:
#   - Within-patient: distance(DNA_i, RNA_i) for each patient i
#   - Between-patient DNA-RNA: distance(DNA_i, RNA_j) for i != j
#   - Between-patient DNA-DNA: distance(DNA_i, DNA_j) for i != j
#   - Between-patient RNA-RNA: distance(RNA_i, RNA_j) for i != j
#
# If within-patient < between-patient, the same patient's DNA and RNA are
# more similar than random pairs — i.e., patient identity drives similarity
# more than template choice. This is expected but quantifies the effect.

cat("\n========================================\n")
cat("Phase 4: Within-patient vs between-patient distances\n")
cat("========================================\n\n")

# Find patients with both DNA and RNA after exclusions
patient_group_lookup <- table(meta_df$patient_id, meta_df$sample_group)
paired_patients <- rownames(patient_group_lookup)[
  patient_group_lookup[, "DNA"] > 0 & patient_group_lookup[, "RNA"] > 0
]

cat("Patients with both DNA and RNA (after exclusion):", length(paired_patients), "\n")
print(paired_patients)

# Get the DNA and RNA sample IDs for each paired patient
# (If a patient has >1 sample per group, take the first)
patient_dna_ids <- sapply(paired_patients, function(pt) {
  ids <- meta_df$sample_id[meta_df$patient_id == pt & meta_df$sample_group == "DNA"]
  ids[1]
})
names(patient_dna_ids) <- paired_patients

patient_rna_ids <- sapply(paired_patients, function(pt) {
  ids <- meta_df$sample_id[meta_df$patient_id == pt & meta_df$sample_group == "RNA"]
  ids[1]
})
names(patient_rna_ids) <- paired_patients

# --- 4A: Bray-Curtis distances ---

# Within-patient: DNA_i to RNA_i
within_bray <- sapply(paired_patients, function(pt) {
  bray_dist_mat[patient_dna_ids[pt], patient_rna_ids[pt]]
})

# Between-patient DNA-RNA: DNA_i to RNA_j where i != j
between_dna_rna_bray <- c()
for (i in paired_patients) {
  for (j in paired_patients) {
    if (i != j) {
      between_dna_rna_bray <- c(between_dna_rna_bray,
                                 bray_dist_mat[patient_dna_ids[i], patient_rna_ids[j]])
    }
  }
}

# Between-patient DNA-DNA: DNA_i to DNA_j where i != j
between_dna_dna_bray <- c()
for (i in seq_along(paired_patients)) {
  for (j in seq_along(paired_patients)) {
    if (i < j) {
      between_dna_dna_bray <- c(between_dna_dna_bray,
                                 bray_dist_mat[patient_dna_ids[paired_patients[i]],
                                               patient_dna_ids[paired_patients[j]]])
    }
  }
}

# Between-patient RNA-RNA: RNA_i to RNA_j where i != j
between_rna_rna_bray <- c()
for (i in seq_along(paired_patients)) {
  for (j in seq_along(paired_patients)) {
    if (i < j) {
      between_rna_rna_bray <- c(between_rna_rna_bray,
                                 bray_dist_mat[patient_rna_ids[paired_patients[i]],
                                               patient_rna_ids[paired_patients[j]]])
    }
  }
}

# Compile into a data frame for plotting
dist_comparison_bray <- data.frame(
  distance_type = c(rep("Within-patient\n(DNA-RNA)", length(within_bray)),
                    rep("Between-patient\n(DNA-RNA)", length(between_dna_rna_bray)),
                    rep("Between-patient\n(DNA-DNA)", length(between_dna_dna_bray)),
                    rep("Between-patient\n(RNA-RNA)", length(between_rna_rna_bray))),
  distance = c(within_bray, between_dna_rna_bray, between_dna_dna_bray, between_rna_rna_bray),
  distance_metric = "Bray-Curtis"
)

# --- Wilcoxon rank-sum tests (Bray-Curtis) ---
# Test 1: within-patient DNA-RNA vs between-patient DNA-RNA
# This is the key test: does patient matching matter?
wilcox_within_vs_between_bray <- wilcox.test(within_bray, between_dna_rna_bray)

# Test 2: within-patient DNA-RNA vs between-patient DNA-DNA
# Is the DNA-RNA gap within a patient smaller than the DNA-DNA gap between patients?
wilcox_within_vs_dna_dna_bray <- wilcox.test(within_bray, between_dna_dna_bray)

# Test 3: within-patient DNA-RNA vs between-patient RNA-RNA
wilcox_within_vs_rna_rna_bray <- wilcox.test(within_bray, between_rna_rna_bray)

cat("\nWilcoxon rank-sum tests (Bray-Curtis):\n")
cat("  Within (DNA-RNA) vs Between (DNA-RNA): p =", wilcox_within_vs_between_bray$p.value, "\n")
cat("  Within (DNA-RNA) vs Between (DNA-DNA): p =", wilcox_within_vs_dna_dna_bray$p.value, "\n")
cat("  Within (DNA-RNA) vs Between (RNA-RNA): p =", wilcox_within_vs_rna_rna_bray$p.value, "\n")

# --- 4B: Aitchison distances ---

within_aitch <- sapply(paired_patients, function(pt) {
  aitchison_dist_mat[patient_dna_ids[pt], patient_rna_ids[pt]]
})

between_dna_rna_aitch <- c()
for (i in paired_patients) {
  for (j in paired_patients) {
    if (i != j) {
      between_dna_rna_aitch <- c(between_dna_rna_aitch,
                                   aitchison_dist_mat[patient_dna_ids[i], patient_rna_ids[j]])
    }
  }
}

between_dna_dna_aitch <- c()
for (i in seq_along(paired_patients)) {
  for (j in seq_along(paired_patients)) {
    if (i < j) {
      between_dna_dna_aitch <- c(between_dna_dna_aitch,
                                   aitchison_dist_mat[patient_dna_ids[paired_patients[i]],
                                                      patient_dna_ids[paired_patients[j]]])
    }
  }
}

between_rna_rna_aitch <- c()
for (i in seq_along(paired_patients)) {
  for (j in seq_along(paired_patients)) {
    if (i < j) {
      between_rna_rna_aitch <- c(between_rna_rna_aitch,
                                   aitchison_dist_mat[patient_rna_ids[paired_patients[i]],
                                                      patient_rna_ids[paired_patients[j]]])
    }
  }
}

dist_comparison_aitch <- data.frame(
  distance_type = c(rep("Within-patient\n(DNA-RNA)", length(within_aitch)),
                    rep("Between-patient\n(DNA-RNA)", length(between_dna_rna_aitch)),
                    rep("Between-patient\n(DNA-DNA)", length(between_dna_dna_aitch)),
                    rep("Between-patient\n(RNA-RNA)", length(between_rna_rna_aitch))),
  distance = c(within_aitch, between_dna_rna_aitch, between_dna_dna_aitch, between_rna_rna_aitch),
  distance_metric = "Aitchison (CLR)"
)

# Wilcoxon tests (Aitchison)
wilcox_within_vs_between_aitch <- wilcox.test(within_aitch, between_dna_rna_aitch)
wilcox_within_vs_dna_dna_aitch <- wilcox.test(within_aitch, between_dna_dna_aitch)
wilcox_within_vs_rna_rna_aitch <- wilcox.test(within_aitch, between_rna_rna_aitch)

cat("\nWilcoxon rank-sum tests (Aitchison):\n")
cat("  Within (DNA-RNA) vs Between (DNA-RNA): p =", wilcox_within_vs_between_aitch$p.value, "\n")
cat("  Within (DNA-RNA) vs Between (DNA-DNA): p =", wilcox_within_vs_dna_dna_aitch$p.value, "\n")
cat("  Within (DNA-RNA) vs Between (RNA-RNA): p =", wilcox_within_vs_rna_rna_aitch$p.value, "\n")

# ================================================================================
# PHASE 5: SAVE TABLES
# ================================================================================

cat("\n========================================\n")
cat("Phase 5: Saving tables\n")
cat("========================================\n\n")

# PERMANOVA results (already saved, re-save to be sure)
write.csv(permanova_results,
          file.path(TABLES_DIR, "pairwise_permanova_results.csv"),
          row.names = FALSE)

# Within-patient distances
within_patient_bray_df <- data.frame(
  patient_id = names(within_bray),
  within_patient_bray_curtis = within_bray,
  within_patient_aitchison = within_aitch[names(within_bray)]
)
write.csv(within_patient_bray_df,
          file.path(TABLES_DIR, "within_patient_distances.csv"),
          row.names = FALSE)

# Within vs between comparison results
within_between_results <- data.frame(
  distance_metric = rep(c("Bray-Curtis", "Aitchison (CLR)"), each = 3),
  comparison = rep(c("Within (DNA-RNA) vs Between (DNA-RNA)",
                     "Within (DNA-RNA) vs Between (DNA-DNA)",
                     "Within (DNA-RNA) vs Between (RNA-RNA)"), 2),
  p_value = c(wilcox_within_vs_between_bray$p.value,
              wilcox_within_vs_dna_dna_bray$p.value,
              wilcox_within_vs_rna_rna_bray$p.value,
              wilcox_within_vs_between_aitch$p.value,
              wilcox_within_vs_dna_dna_aitch$p.value,
              wilcox_within_vs_rna_rna_aitch$p.value)
)
within_between_results$p_BH_adj <- p.adjust(within_between_results$p_value, method = "BH")

cat("\n--- Within vs between patient summary ---\n")
print(within_between_results)

write.csv(within_between_results,
          file.path(TABLES_DIR, "within_vs_between_patient_distances.csv"),
          row.names = FALSE)

# Full distance comparison data (for plotting / inspection)
write.csv(dist_comparison_bray,
          file.path(TABLES_DIR, "within_vs_between_distances_bray_curtis.csv"),
          row.names = FALSE)
write.csv(dist_comparison_aitch,
          file.path(TABLES_DIR, "within_vs_between_distances_aitchison.csv"),
          row.names = FALSE)

# Median distances summary
median_summary <- data.frame(
  distance_metric = c("Bray-Curtis", "Aitchison (CLR)"),
  median_within_patient = c(median(within_bray), median(within_aitch)),
  median_between_dna_rna = c(median(between_dna_rna_bray), median(between_dna_rna_aitch)),
  median_between_dna_dna = c(median(between_dna_dna_bray), median(between_dna_dna_aitch)),
  median_between_rna_rna = c(median(between_rna_rna_bray), median(between_rna_rna_aitch)),
  n_paired_patients = length(paired_patients)
)
cat("\n--- Median distances summary ---\n")
print(median_summary)
write.csv(median_summary,
          file.path(TABLES_DIR, "median_distance_summary.csv"),
          row.names = FALSE)

cat("\nAll tables saved to:", TABLES_DIR, "\n")

# ================================================================================
# PHASE 6: PLOTS
# ================================================================================

cat("\n========================================\n")
cat("Phase 6: Generating plots\n")
cat("========================================\n\n")

# --- Plot 1: Within vs between distances (Bray-Curtis) ---
# Boxplot comparing within-patient DNA-RNA distance to the three
# between-patient distance distributions.
p_bray <- ggplot(dist_comparison_bray, aes(x = distance_type, y = distance, fill = distance_type)) +
  geom_boxplot(alpha = 0.8) +
  theme_minimal() +
  theme(legend.position = "none", axis.text.x = element_text(angle = 0, hjust = 0.5)) +
  labs(
    title = "Within-Patient vs Between-Patient Distances (Bray-Curtis)",
    subtitle = sprintf("Within (DNA-RNA) vs Between (DNA-RNA): Wilcoxon p = %.4f | n = %d patients",
                       wilcox_within_vs_between_bray$p.value, length(paired_patients)),
    x = NULL,
    y = "Bray-Curtis distance")

ggsave(file.path(PLOTS_DIR, "within_vs_between_distances_bray_curtis.png"),
       p_bray, width = 8, height = 6, dpi = 300)
cat("Saved: within_vs_between_distances_bray_curtis.png\n")

# --- Plot 2: Within vs between distances (Aitchison) ---
p_aitch <- ggplot(dist_comparison_aitch, aes(x = distance_type, y = distance, fill = distance_type)) +
  geom_boxplot(alpha = 0.8) +
  theme_minimal() +
  theme(legend.position = "none", axis.text.x = element_text(angle = 0, hjust = 0.5)) +
  labs(
    title = "Within-Patient vs Between-Patient Distances (Aitchison / CLR)",
    subtitle = sprintf("Within (DNA-RNA) vs Between (DNA-RNA): Wilcoxon p = %.4f | n = %d patients",
                       wilcox_within_vs_between_aitch$p.value, length(paired_patients)),
    x = NULL,
    y = "Aitchison (CLR) distance")

ggsave(file.path(PLOTS_DIR, "within_vs_between_distances_aitchison.png"),
       p_aitch, width = 8, height = 6, dpi = 300)
cat("Saved: within_vs_between_distances_aitchison.png\n")

# --- Plot 3: Combined (both metrics, faceted) ---
dist_comparison_combined <- rbind(dist_comparison_bray, dist_comparison_aitch)
p_combined <- ggplot(dist_comparison_combined, aes(x = distance_type, y = distance, fill = distance_type)) +
  geom_boxplot(alpha = 0.8) +
  facet_wrap(~distance_metric, scales = "free_y") +
  theme_minimal() +
  theme(legend.position = "none", axis.text.x = element_text(angle = 0, hjust = 0.5)) +
  labs(
    title = "Within-Patient vs Between-Patient Distances",
    subtitle = sprintf("n = %d paired patients", length(paired_patients)),
    x = NULL,
    y = "Distance")

ggsave(file.path(PLOTS_DIR, "within_vs_between_distances_combined.png"),
       p_combined, width = 14, height = 6, dpi = 300)
cat("Saved: within_vs_between_distances_combined.png\n")

cat("\n========================================\n")
cat("ALL ANALYSES COMPLETE\n")
cat("========================================\n")
cat("Tables saved to:", TABLES_DIR, "\n")
cat("Plots saved to:", PLOTS_DIR, "\n")
