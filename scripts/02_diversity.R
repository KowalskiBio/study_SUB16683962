#!/usr/bin/env Rscript
# ================================================================================
# Step 2: paired (within-patient) alpha/beta diversity, both study branches
#   site    specimen-matrix/site branch (BC / SC / SR, V1–V2), results_240419
#   dnarna  DNA vs RNA (cDNA) branch (SD swabs, V4), results_250430
# Engine: 02_diversity_functions.R (paired Wilcoxon + Friedman, PERMANOVA/PERMDISP
# with permutations restricted within patient, DESeq2, SILVA vs GG2).
# Outputs: results_*/tables/paired/, results_*/plots/paired/.
#
# Usage:  Rscript scripts/02_diversity.R              (both branches)
#         Rscript scripts/02_diversity.R site|dnarna
# ================================================================================

PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())   # repository root (see README)

source(file.path(PROJECT_ROOT, "scripts", "02_diversity_functions.R"))

arms <- list(
  site = list(
    label          = "Sampling-method arm (V1-V2)",
    results_dir    = file.path(PROJECT_ROOT, "results_240419"),
    exclude        = c("P05-sC", "P12-sR", "P06-sC", "P35-sC", "P07-bC", "P34-sC"),
    rarefy_depth   = 5000,
    rarefy_seed    = 123,
    groups         = c("BC", "SC", "SR"),
    contrasts      = list(c("BC", "SC"), c("BC", "SR"), c("SC", "SR")),
    # "P02-bC" -> "P02"
    patient_fun    = function(s) sub("-.*$", "", s),
    expected_pairs = c(24, 26, 23),
    nperm          = 9999,
    prevalence     = c(0, 0.10, 0.20),   # DESeq2 prevalence filters (fraction of patients); 0 = none
    padj           = 0.05,
    lfc            = 1,
    colors         = c(BC = "#F8766D", SC = "#00BA38", SR = "#619CFF")),
  dnarna = list(
    label          = "DNA vs RNA arm (V4)",
    results_dir    = file.path(PROJECT_ROOT, "results_250430"),
    exclude        = c("NTC2-DNA", "NTC1-DNA", "NTC1-RNA", "NTC2-RNA",
                       "EB2-RNA", "EB1-RNA",
                       "EB2-DNA", "EB1-DNA",
                       "R20-RNA", "R20-DNA", "R11-RNA", "R11-DNA"),
    rarefy_depth   = 15000,
    rarefy_seed    = 123,
    groups         = c("DNA", "RNA"),
    contrasts      = list(c("DNA", "RNA")),
    patient_fun    = function(s) sub("-(DNA|RNA)$", "", s),
    expected_pairs = c(30),
    nperm          = 9999,
    prevalence     = c(0, 0.10, 0.20),   # DESeq2 prevalence filters (fraction of patients); 0 = none
    padj           = 0.05,
    lfc            = 1,
    colors         = c(DNA = "#F8766D", RNA = "#00BFC4"))
)

which_arms <- commandArgs(trailingOnly = TRUE)
if (!length(which_arms)) which_arms <- names(arms)
res <- lapply(arms[which_arms], run_paired_analysis)
