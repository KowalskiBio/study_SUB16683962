#!/usr/bin/env Rscript
# ================================================================================
# Paired differential abundance with a seven-method panel
#   ALDEx2                   Dirichlet MC + CLR; paired Wilcoxon / paired t
#   fastANCOM                ANCOM log-ratio framework; patient as fixed effect;
#                            significant = fastANCOM REJECT (W statistic + q)
#   LinDA (MicrobiomeStat)   CLR linear mixed model; (1|patient_id)  [primary method]
#   MaAsLin3                 abundance AND prevalence models; (1|patient_id) in the
#                            abundance model, fixed patient effect in the prevalence model
#   ZicoSeq (GUniFrac)       permutations within patient; own permutation FDR (not BH);
#                            no signed effect -> direction = median paired CLR difference
#   DESeq2                   negative binomial; ~ patient_id + specimen_type
#   Wilcoxon (coin)          paired signed-rank test on relative abundances; zero
#                            differences kept (Pratt); Monte Carlo p (1e5 resamples); BH
# Not in the panel (functions kept; run separately with "rerun <method>"):
#   ANCOM-BC2  bias-corrected log-linear, (1|patient_id); ~1 call per contrast at
#              this sample size, replaced by fastANCOM (2026-10-15)
#   radEmu     robust score test, cluster = patient; with ~35 patients p >= ~6e-4,
#              so nothing passes BH (10% results: da_methods_prev10/radEmu_supplementary.csv)
#
# Same input for every method: genus-level SILVA counts (unrarefied), the sample
# exclusions/depth cut of statistics.R, and the same prevalence filter as
# 02_diversity_functions.R (genus detected in >= PREVALENCE of patients). Each contrast is
# run on its complete within-patient pairs, so every method sees the same
# matched samples.
#
# Effect sign: positive = higher in group1 of the contrast (e.g. BC in BC_vs_SR).
# Consensus tiers by the number of panel methods calling a genus significant in the
# same direction (any call in the opposite direction = "conflicting"):
#   6-7/7 most probable | 4-5/7 possible | 1-3/7 probably not
# Usage:  Rscript scripts/03_da.R [site|dnarna]     (default: both arms)
#         DA_PREVALENCE=0 Rscript scripts/03_da.R     (other prevalence filter; 10% is the default)
#         Rscript scripts/03_da.R rerun <Method> ...  (rerun only these methods, replace
#                                                        them in saved results, rebuild consensus;
#                                                        e.g. rerun fastANCOM ZicoSeq)
#         Rscript scripts/03_da.R consensus         (rebuild consensus only)
#         Rscript scripts/03_da.R levels [site|dnarna]  (LinDA only, at phylum, family
#                                                        and genus level -> linda_levels/)
#         Rscript scripts/03_da.R gg2 [site|dnarna]     (LinDA genus, SILVA vs Greengenes2:
#                                                        table -> linda_gg2/, scatter -> figures)
# Output: results_*/tables/paired/da_methods_prevNN/ (20% -> da_methods/)
# ================================================================================

PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())   # repository root (see README)
# Prevalence filter (fraction of patients). Default 0.10 = study standard (2026-10-15;
# the 20% filter is no longer used). Results for 0.20 would go to tables/paired/da_methods/,
# any other value to tables/paired/da_methods_prevNN/.
PREVALENCE   <- as.numeric(Sys.getenv("DA_PREVALENCE", "0.10"))
DA_DIR       <- if (abs(PREVALENCE - 0.20) < 1e-9) "da_methods" else sprintf("da_methods_prev%02d", round(100 * PREVALENCE))
ALPHA        <- 0.05      # q-value cutoff for "significant" (all methods)
CONSENSUS_METHODS <- c("ALDEx2", "DESeq2", "fastANCOM", "LinDA", "MaAsLin3", "Wilcoxon", "ZicoSeq")
TIERS        <- c(most_probable = 6, possible = 4)   # min methods agreeing; below = "probably not"
tier_of <- function(n_up, n_down) case_when(
  n_up > 0 & n_down > 0       ~ "conflicting",
  pmax(n_up, n_down) >= TIERS[["most_probable"]] ~ "most probable",
  pmax(n_up, n_down) >= TIERS[["possible"]]      ~ "possible",
  pmax(n_up, n_down) >= 1     ~ "probably not",
  TRUE                        ~ "none")
N_CORES      <- max(1, parallel::detectCores() - 2)

suppressPackageStartupMessages({
  library(phyloseq); library(dplyr); library(tidyr)
  library(ANCOMBC); library(ALDEx2); library(MicrobiomeStat)
  library(GUniFrac); library(maaslin3); library(radEmu)
})

arms <- list(
  site = list(
    label = "Sampling-method arm (V1-V2)", results_dir = file.path(PROJECT_ROOT, "results_240419"),
    exclude = c("P05-sC", "P12-sR", "P06-sC", "P35-sC", "P07-bC", "P34-sC"),
    depth = 5000, groups = c("BC", "SC", "SR"),
    contrasts = list(c("BC", "SC"), c("BC", "SR"), c("SC", "SR")),
    patient_fun = function(s) sub("-.*$", "", s)),
  dnarna = list(
    label = "DNA vs RNA arm (V4)", results_dir = file.path(PROJECT_ROOT, "results_250430"),
    exclude = c("NTC2-DNA", "NTC1-DNA", "NTC1-RNA", "NTC2-RNA", "EB2-RNA", "EB1-RNA",
                "EB2-DNA", "EB1-DNA",
                "R20-RNA", "R20-DNA", "R11-RNA", "R11-DNA"),
    depth = 15000, groups = c("DNA", "RNA"),
    contrasts = list(c("DNA", "RNA")),
    patient_fun = function(s) sub("-(DNA|RNA)$", "", s))
)

stamp <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), sprintf(...)))
safely <- function(method, expr) tryCatch(expr, error = function(e) {
  stamp("  %s FAILED: %s", method, conditionMessage(e)); NULL })

# ------------------------------------------------------------------------------
# Data: counts at one taxonomic rank (taxa x samples) + metadata, filtered as in
# 02_diversity_functions.R. The prevalence filter is applied once per arm (all its patients).
# ------------------------------------------------------------------------------
load_rank <- function(a, rank = "Genus", db = "silva") {
  # samples are always selected on the SILVA object, so both databases see the same samples
  ps_s <- readRDS(file.path(a$results_dir, "phyloseq", "phyloseq_silva.rds"))  # read-only
  keep_smp <- sample_names(ps_s)[!sample_names(ps_s) %in% a$exclude & sample_sums(ps_s) >= a$depth]
  ps <- if (db == "silva") ps_s else readRDS(file.path(a$results_dir, "phyloseq", sprintf("phyloseq_%s.rds", db)))
  sample_data(ps)$sample_group <- gsub("_group$", "", sample_data(ps)$sample_group)
  ps <- prune_samples(sample_names(ps) %in% keep_smp, ps)
  meta <- data.frame(sample_id = sample_names(ps),
                     patient_id = a$patient_fun(sample_names(ps)),
                     specimen_type = as.character(sample_data(ps)$sample_group),
                     row.names = sample_names(ps))
  multi <- names(which(table(meta$patient_id) >= 2))
  ps <- prune_samples(meta$patient_id %in% multi, ps)
  meta <- meta[sample_names(ps), ]
  ps <- tax_glom(prune_taxa(taxa_sums(ps) > 0, ps), taxrank = rank)

  counts <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) counts <- t(counts)
  present <- rowsum(t(counts > 0) * 1, meta[colnames(counts), "patient_id"]) > 0
  keep <- colMeans(present) >= PREVALENCE
  counts <- counts[keep, , drop = FALSE]
  tax <- as.data.frame(tax_table(ps))[rownames(counts), ]
  stamp("%s [%s]: %d samples, %d patients, %d %s taxa after %d%% patient-prevalence filter",
        a$label, db, ncol(counts), length(multi), nrow(counts), tolower(rank), round(100 * PREVALENCE))
  list(counts = counts, meta = meta, tax = tax)
}
load_genus <- function(a) load_rank(a, "Genus")

# complete pairs for a contrast, ordered group1 then group2 with matching patients
pair_subset <- function(d, cn) {
  m <- d$meta
  pts <- sort(intersect(m$patient_id[m$specimen_type == cn[1]], m$patient_id[m$specimen_type == cn[2]]))
  s1 <- rownames(m)[m$specimen_type == cn[1]][match(pts, m$patient_id[m$specimen_type == cn[1]])]
  s2 <- rownames(m)[m$specimen_type == cn[2]][match(pts, m$patient_id[m$specimen_type == cn[2]])]
  smp <- c(s1, s2)
  cnt <- d$counts[, smp, drop = FALSE]
  cnt <- cnt[rowSums(cnt > 0) > 0, , drop = FALSE]
  meta <- m[smp, ]
  meta$specimen_type <- factor(meta$specimen_type, levels = c(cn[2], cn[1]))   # group2 = reference
  meta$patient_id <- factor(meta$patient_id)
  list(counts = cnt, meta = meta, n_pairs = length(pts))
}

# Reference direction for methods without a signed effect: median within-patient
# CLR difference (group1 - group2), pseudocount 0.5.
clr_paired_diff <- function(s) {
  clr <- apply(log(s$counts + 0.5), 2, function(x) x - mean(x))
  n <- s$n_pairs
  apply(clr[, 1:n, drop = FALSE] - clr[, n + 1:n, drop = FALSE], 1, median)
}

# ------------------------------------------------------------------------------
# Methods — each returns data.frame(taxon, effect, p, q[, note])
# ------------------------------------------------------------------------------
run_ancombc2 <- function(s, cn) {
  set.seed(123)
  out <- ancombc2(data = s$counts, meta_data = s$meta, taxa_are_rows = TRUE,
                  fix_formula = "specimen_type", rand_formula = "(1 | patient_id)",
                  group = "specimen_type", struc_zero = TRUE, neg_lb = FALSE,   # absent = never observed in a group
                  pseudo_sens = TRUE, prv_cut = 0, lib_cut = 0, p_adj_method = "BH",
                  alpha = ALPHA, n_cl = N_CORES, verbose = FALSE)
  term <- paste0("specimen_type", cn[1])
  r <- out$res
  res <- data.frame(taxon = r$taxon, effect = r[[paste0("lfc_", term)]],
                    p = r[[paste0("p_", term)]], q = r[[paste0("q_", term)]],
                    note = ifelse(r[[paste0("passed_ss_", term)]], "", "fails pseudocount sensitivity"))
  # Structural zeros: absent from one group entirely -> not tested, report direction
  z <- out$zero_ind
  if (!is.null(z) && nrow(z)) {
    zc <- grep("structural_zero", names(z), value = TRUE)
    col_for <- function(g) grep(paste0("= ", g, ")"), zc, fixed = TRUE, value = TRUE)
    absent1 <- z$taxon[z[[col_for(cn[1])]]]
    absent2 <- z$taxon[z[[col_for(cn[2])]]]
    sz <- setdiff(union(absent1, absent2), res$taxon)
    if (length(sz)) res <- rbind(res, data.frame(
      taxon = sz, effect = ifelse(sz %in% absent2, Inf, -Inf), p = NA, q = NA,
      note = ifelse(sz %in% absent2, paste("structural zero: absent in", cn[2]),
                                     paste("structural zero: absent in", cn[1]))))
  }
  res
}

run_aldex2 <- function(s, cn) {
  set.seed(123)
  cond <- as.character(s$meta$specimen_type)          # pairs: first n = group1, next n = group2
  x <- aldex(as.data.frame(s$counts), cond, mc.samples = 256, test = "t",
             paired.test = TRUE, effect = TRUE, denom = "all", verbose = FALSE)
  # sign from the per-condition medians so it does not depend on ALDEx2's level order
  eff <- x[[paste0("rab.win.", cn[1])]] - x[[paste0("rab.win.", cn[2])]]
  data.frame(taxon = rownames(x), effect = sign(eff) * abs(x$effect), p = x$wi.ep, q = x$wi.eBH,
             note = sprintf("paired t BH q = %.3g; effect size (not log-fold)", x$we.eBH))
}

run_linda <- function(s, cn) {
  out <- linda(feature.dat = s$counts, meta.dat = s$meta,
               formula = "~ specimen_type + (1 | patient_id)",
               feature.dat.type = "count", p.adj.method = "BH", alpha = ALPHA, verbose = FALSE)
  r <- out$output[[paste0("specimen_type", cn[1])]]
  data.frame(taxon = rownames(r), effect = r$log2FoldChange, p = r$pvalue, q = r$padj, note = "")
}

run_zicoseq <- function(s, cn) {
  set.seed(123)
  zs <- function(winsor) ZicoSeq(meta.dat = s$meta, feature.dat = s$counts, grp.name = "specimen_type",
                                 feature.dat.type = "count", strata = s$meta$patient_id,
                                 perm.no = 999, is.winsor = winsor, verbose = FALSE, return.feature.dat = FALSE)
  out <- tryCatch(zs(TRUE), error = function(e) {
    stamp("  ZicoSeq: winsorisation failed (%s); rerunning without it", conditionMessage(e)); zs(FALSE) })
  d <- clr_paired_diff(s)
  data.frame(taxon = names(out$p.raw), effect = d[names(out$p.raw)], p = out$p.raw,
             q = out$p.adj.fdr, note = "effect = median paired CLR difference (direction only)")
}

# radEmu: one fit, then the slow robust score tests (one per genus) in parallel,
# reusing the fitted model (the parallelisation recommended in the radEmu vignette).
run_rademu <- function(s, cn, n_cores = N_CORES) {
  Y   <- t(s$counts)                                   # samples x genera
  dat <- s$meta[, c("specimen_type", "patient_id")]   # reference = group2, coefficient = group1
  fit <- emuFit(Y = Y, formula = ~ specimen_type, data = dat, cluster = dat$patient_id,
                run_score_tests = FALSE, compute_cis = FALSE)
  k <- which(colnames(fit$B) == paste0("specimen_type", cn[1]))
  if (!length(k)) k <- 2
  pv <- unlist(parallel::mclapply(seq_len(ncol(Y)), function(j) tryCatch({
    r <- emuFit(Y = Y, formula = ~ specimen_type, data = dat, cluster = dat$patient_id,
                fitted_model = fit, refit = FALSE, test_kj = data.frame(k = k, j = j), compute_cis = FALSE)
    r$coef$pval[j]
  }, error = function(e) NA_real_), mc.cores = n_cores, mc.preschedule = FALSE))
  est <- fit$coef$estimate[fit$coef$covariate == paste0("specimen_type", cn[1])]
  data.frame(taxon = colnames(Y), effect = est / log(2), p = pv, q = p.adjust(pv, "BH"),
             note = "robust score test, cluster = patient; effect = log2 fold difference vs typical genus")
}

# fastANCOM: same call as 03_da_method_versions.R; the method's own REJECT decision
# (W statistic + q) defines significance (column `sig`, used by assemble_long).
run_fastancom <- function(s, cn) {
  Y <- t(s$counts)                                                        # samples x genera
  x <- as.numeric(s$meta$specimen_type == cn[1])                          # 1 = group1
  Z <- model.matrix(~ patient_id, data = s$meta)[, -1, drop = FALSE]      # patient as fixed effect
  fit <- fastANCOM::fastANCOM(Y = Y, x = x, Z = Z, zero_cut = 1, lib_cut = 0,
                              struc_zero = FALSE, sig = ALPHA)
  r <- fit$results$final
  data.frame(taxon = rownames(r), effect = r$log2FC, p = r$log2FC.pval, q = r$log2FC.qval,
             note = "significant = fastANCOM REJECT", sig = r$REJECT)
}

# Paired Wilcoxon signed-rank on relative abundances (coin). Zeros are common
# (often > half of the within-patient differences), so zero differences stay in the
# ranking (Pratt) and p comes from 1e5 Monte Carlo resamples, floored at
# (k + 1) / (B + 1). Effect = standardized signed-rank statistic Z (+ = higher in group1).
run_wilcoxon <- function(s, cn, nresample = 1e5) {
  rel <- sweep(s$counts, 2, colSums(s$counts), "/")
  n <- s$n_pairs
  r <- t(sapply(rownames(rel), function(g) {
    x <- rel[g, 1:n]; y <- rel[g, n + 1:n]
    if (all(x == y)) return(c(z = 0, p = NA))
    set.seed(123)
    w <- coin::wilcoxsign_test(x ~ y, zero.method = "Pratt",
                               distribution = coin::approximate(nresample = nresample))
    c(z = unname(coin::statistic(w)), p = (coin::pvalue(w) * nresample + 1) / (nresample + 1))
  }))
  data.frame(taxon = rownames(r), effect = r[, "z"], p = r[, "p"], q = p.adjust(r[, "p"], "BH"),
             note = "effect = signed-rank Z on relative abundance")
}

run_deseq2 <- function(s, cn) {
  # Same model as 02_diversity_functions.R, but on this contrast's matched pairs and with the
  # same q < ALPHA rule as the other methods (no |log2FC| > 1 cutoff here).
  dds <- DESeq2::DESeqDataSetFromMatrix(countData = round(s$counts), colData = s$meta,
                                        design = ~ patient_id + specimen_type)
  dds <- tryCatch(
    DESeq2::DESeq(dds, test = "Wald", fitType = "parametric", sfType = "poscounts", quiet = TRUE),
    error = function(e) DESeq2::DESeq(dds, test = "Wald", fitType = "local", sfType = "poscounts", quiet = TRUE))
  r <- as.data.frame(DESeq2::results(dds, contrast = c("specimen_type", cn[1], cn[2])))
  data.frame(taxon = rownames(r), effect = r$log2FoldChange, p = r$pvalue, q = r$padj, note = "")
}

run_maaslin3 <- function(s, cn, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  m <- s$meta; m$specimen_type <- as.character(m$specimen_type)
  fit <- maaslin3(input_data = as.data.frame(t(s$counts)), input_metadata = m, output = out_dir,
                  formula = "~ specimen_type + (1 | patient_id)",
                  reference = paste0("specimen_type,", cn[2]),
                  normalization = "TSS", transform = "LOG", min_prevalence = 0,
                  max_significance = ALPHA, standardize = FALSE, correction = "BH",
                  # 2 samples per patient: a random intercept in the logistic prevalence
                  # model inflates effects and deflates p-values -> use a fixed effect there
                  small_random_effects = TRUE,
                  plot_summary_plot = FALSE, plot_associations = FALSE, verbosity = "ERROR")
  pick <- function(r, model) {
    r <- r[r$metadata == "specimen_type" & r$value == cn[1], ]
    data.frame(taxon = r$feature, effect = r$coef, p = r$pval_individual, q = r$qval_individual,
               note = paste(model, "model"), model = model)
  }
  rbind(pick(fit$fit_data_abundance$results, "abundance"),
        pick(fit$fit_data_prevalence$results, "prevalence"))
}

assemble_long <- function(res, cname, cn, genus_of) {
  bind_rows(lapply(names(res), function(mth) {
    if (is.null(res[[mth]])) return(NULL)
    r <- res[[mth]]; if (!"sig" %in% names(r)) r$sig <- NA         # method's own decision (fastANCOM)
    r %>% mutate(method = mth, contrast = cname, genus = genus_of[taxon])
  })) %>% mutate(significant = ifelse(!is.na(sig), sig,
                                      (!is.na(q) & q < ALPHA) & !grepl("fails pseudocount", note)),  # ANCOM-BC2: robust calls only
                 structural_zero = grepl("^structural zero", note),             # listed, not counted
                 direction = ifelse(significant, ifelse(effect > 0, paste("up in", cn[1]),
                                                        paste("up in", cn[2])), "")) %>%
    dplyr::select(-sig)
}

# ------------------------------------------------------------------------------
# Consensus across the CONSENSUS_METHODS panel: one row per genus x contrast.
# MaAsLin3 counts as ONE method (significant in its abundance OR prevalence model).
# Methods outside the panel that are still in the long tables (e.g. ANCOM-BC2) are
# ignored. Tier = tier_of(n_up, n_down): most probable / possible / probably not. Rebuilt from the saved long tables,
# so it can be rerun alone:  Rscript scripts/03_da.R consensus
# ------------------------------------------------------------------------------
build_consensus <- function(out_dir) {
  files <- list.files(out_dir, "^da_all_methods_long_.*\\.csv$", full.names = TRUE)
  long <- bind_rows(lapply(files, read.csv)) %>%
    mutate(method = sub("_(abundance|prevalence)$", "", method)) %>%
    filter(method %in% CONSENSUS_METHODS)
  calls <- long %>% filter(significant) %>% group_by(contrast, taxon, genus, method) %>%
    summarise(call = ifelse(effect[which.min(replace(q, is.na(q), Inf))] > 0, "+", "-"), .groups = "drop")
  methods <- intersect(CONSENSUS_METHODS, unique(long$method))
  if (length(methods) < length(CONSENSUS_METHODS))
    stamp("WARNING %s: missing panel methods %s", out_dir,
          paste(setdiff(CONSENSUS_METHODS, methods), collapse = ", "))
  cons <- long %>% distinct(contrast, taxon, genus) %>%
    left_join(tidyr::pivot_wider(calls, names_from = method, values_from = call), by = c("contrast", "taxon", "genus"))
  for (m in methods) { if (!m %in% names(cons)) cons[[m]] <- NA; cons[[m]][is.na(cons[[m]])] <- "." }
  cons <- cons %>%
    mutate(n_up = rowSums(across(all_of(methods), ~ .x == "+")),
           n_down = rowSums(across(all_of(methods), ~ .x == "-")),
           n_agree = pmax(n_up, n_down),
           group1 = sub("_vs_.*", "", contrast), group2 = sub(".*_vs_", "", contrast),
           direction = case_when(n_up > 0 & n_down > 0 ~ "conflicting",
                                 n_up > 0 ~ paste("up in", group1),
                                 n_down > 0 ~ paste("up in", group2),
                                 TRUE ~ ""),
           score = ifelse(n_agree > 0, sprintf("%d/%d", n_agree, length(methods)), ""),
           tier = tier_of(n_up, n_down)) %>%
    dplyr::select(-group1, -group2) %>%
    arrange(contrast, desc(n_agree), genus)
  write.csv(cons, file.path(out_dir, "da_consensus.csv"), row.names = FALSE, na = "")

  # significant genera per method + genera per tier
  summ <- long %>% group_by(contrast, method) %>%
    summarise(n_significant = n_distinct(taxon[significant]), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = method, values_from = n_significant) %>%
    left_join(cons %>% group_by(contrast) %>%
                summarise(most_probable = sum(tier == "most probable"), possible = sum(tier == "possible"),
                          probably_not = sum(tier == "probably not"), conflicting = sum(tier == "conflicting")),
              by = "contrast")
  write.csv(summ, file.path(out_dir, "da_method_summary.csv"), row.names = FALSE)
  print(as.data.frame(summ))

  # overlap of every method with DESeq2
  if ("DESeq2" %in% methods) {
    ov <- bind_rows(lapply(setdiff(methods, "DESeq2"), function(k) cons %>% group_by(contrast) %>%
      summarise(method = k, n_significant = sum(.data[[k]] != "."), n_deseq2 = sum(DESeq2 != "."),
                shared_with_deseq2 = sum(.data[[k]] != "." & DESeq2 != "."),
                same_direction = sum(.data[[k]] != "." & .data[[k]] == DESeq2), .groups = "drop")))
    write.csv(ov, file.path(out_dir, "da_overlap_with_deseq2.csv"), row.names = FALSE)
  }
  invisible(cons)
}

# ------------------------------------------------------------------------------
# Driver
# ------------------------------------------------------------------------------
run_arm <- function(a) {
  out_dir <- file.path(a$results_dir, "tables", "paired", DA_DIR)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  d <- load_genus(a)
  genus_of <- setNames(as.character(d$tax$Genus), rownames(d$tax))

  for (cn in a$contrasts) {
    cname <- paste(cn, collapse = "_vs_")
    s <- pair_subset(d, cn)
    stamp("%s: %d pairs, %d genera", cname, s$n_pairs, nrow(s$counts))

    res <- list(
      ALDEx2    = safely("ALDEx2",    run_aldex2(s, cn)),
      fastANCOM = safely("fastANCOM", run_fastancom(s, cn)),
      LinDA     = safely("LinDA",     run_linda(s, cn)),
      ZicoSeq   = safely("ZicoSeq",   run_zicoseq(s, cn)),
      Wilcoxon  = safely("Wilcoxon",  run_wilcoxon(s, cn)),
      DESeq2    = safely("DESeq2",    run_deseq2(s, cn)))
    m3 <- safely("MaAsLin3", run_maaslin3(s, cn, file.path(out_dir, paste0("maaslin3_", cname))))
    if (!is.null(m3)) {
      res$MaAsLin3_abundance  <- m3[m3$model == "abundance",  1:5]
      res$MaAsLin3_prevalence <- m3[m3$model == "prevalence", 1:5]
    }

    long <- assemble_long(res, cname, cn, genus_of)
    write.csv(long, file.path(out_dir, sprintf("da_all_methods_long_%s.csv", cname)), row.names = FALSE)
    stamp("%s done: %s", cname, paste(sprintf("%s=%d", names(res),
          sapply(names(res), function(m) sum(long$significant[long$method == m]))), collapse = ", "))
  }

  cons <- build_consensus(out_dir)
  sink(file.path(out_dir, "sessionInfo.txt")); print(sessionInfo()); sink()
  stamp("%s finished -> %s", a$label, out_dir)
  invisible(cons)
}

# Rerun only the named methods and replace their rows in the saved long tables
# (avoids rerunning everything), then rebuild the consensus.
rerun_methods <- function(a, which) {
  out_dir <- file.path(a$results_dir, "tables", "paired", DA_DIR)
  d <- load_genus(a)
  genus_of <- setNames(as.character(d$tax$Genus), rownames(d$tax))
  for (cn in a$contrasts) {
    cname <- paste(cn, collapse = "_vs_")
    s <- pair_subset(d, cn)
    res <- list()
    if ("ANCOMBC2" %in% which) res$ANCOMBC2 <- safely("ANCOM-BC2", run_ancombc2(s, cn))
    if ("ALDEx2"   %in% which) res$ALDEx2   <- safely("ALDEx2",    run_aldex2(s, cn))
    if ("fastANCOM" %in% which) res$fastANCOM <- safely("fastANCOM", run_fastancom(s, cn))
    if ("Wilcoxon" %in% which) res$Wilcoxon <- safely("Wilcoxon", run_wilcoxon(s, cn))
    if ("LinDA"    %in% which) res$LinDA    <- safely("LinDA",     run_linda(s, cn))
    if ("ZicoSeq"  %in% which) res$ZicoSeq  <- safely("ZicoSeq",   run_zicoseq(s, cn))
    if ("radEmu"   %in% which) res$radEmu   <- safely("radEmu",    run_rademu(s, cn))
    if ("DESeq2"   %in% which) res$DESeq2   <- safely("DESeq2",    run_deseq2(s, cn))
    if ("MaAsLin3" %in% which) {
      m3_dir <- file.path(out_dir, paste0("maaslin3_", cname))
      unlink(m3_dir, recursive = TRUE)
      m3 <- safely("MaAsLin3", run_maaslin3(s, cn, m3_dir))
      if (!is.null(m3)) {
        res$MaAsLin3_abundance  <- m3[m3$model == "abundance",  1:5]
        res$MaAsLin3_prevalence <- m3[m3$model == "prevalence", 1:5]
      }
    }
    f <- file.path(out_dir, sprintf("da_all_methods_long_%s.csv", cname))
    replaced <- sub("_(abundance|prevalence)$", "", names(res))
    old <- read.csv(f) %>% filter(!sub("_(abundance|prevalence)$", "", method) %in% replaced)
    new <- assemble_long(res, cname, cn, genus_of)
    write.csv(bind_rows(old, new), f, row.names = FALSE)
    stamp("%s: reran %s", cname, paste(sprintf("%s=%d", names(res),
          sapply(names(res), function(m) sum(new$significant[new$method == m]))), collapse = ", "))
  }
  build_consensus(out_dir)
}

# LinDA (the primary method) at several ranks, same samples, pairs and filter as
# the panel; the Genus rank reproduces the panel's LinDA results. Phylum results
# rest on ~12 features, so LinDA's compositional bias correction is less reliable
# there; treat phylum calls as supportive. Significance = q < ALPHA and |log2FC| > LFC_CUT.
LEVEL_RANKS <- c("Phylum", "Family", "Genus")
LFC_CUT     <- 1
run_levels <- function(a) {
  out_dir <- file.path(a$results_dir, "tables", "paired", DA_DIR, "linda_levels")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  all <- list()
  for (rank in LEVEL_RANKS) {
    d <- load_rank(a, rank)
    name_of <- setNames(as.character(d$tax[[rank]]), rownames(d$tax))
    for (cn in a$contrasts) {
      cname <- paste(cn, collapse = "_vs_")
      s <- pair_subset(d, cn)
      r <- run_linda(s, cn) %>%
        transmute(rank = rank, contrast = cname, n_pairs = s$n_pairs, taxon_id = taxon,
                  taxon = name_of[taxon], log2FC = effect, p, q,
                  significant = !is.na(q) & q < ALPHA & abs(log2FC) > LFC_CUT,
                  direction = ifelse(significant, paste("higher in", ifelse(log2FC > 0, cn[1], cn[2])), "")) %>%
        arrange(q)
      write.csv(r, file.path(out_dir, sprintf("linda_%s_%s.csv", rank, cname)), row.names = FALSE)
      stamp("%s %s: %d pairs, %d taxa, %d significant", cname, rank, s$n_pairs, nrow(r), sum(r$significant))
      all[[length(all) + 1]] <- r
    }
  }
  summ <- bind_rows(all) %>% group_by(contrast, rank) %>%
    summarise(n_pairs = first(n_pairs), n_tested = n(), n_q05 = sum(!is.na(q) & q < ALPHA),
              n_significant = sum(significant),
              significant_taxa = paste(sprintf("%s (%+.2f)", taxon[significant], log2FC[significant]), collapse = "; "),
              .groups = "drop") %>%
    mutate(rank = factor(rank, LEVEL_RANKS)) %>% arrange(contrast, rank)
  write.csv(summ, file.path(out_dir, "linda_levels_summary.csv"), row.names = FALSE)
  stamp("%s LinDA levels -> %s", a$label, out_dir)
  invisible(summ)
}

# SILVA vs Greengenes2: LinDA at genus level on the same samples, pairs and filter.
# GG2 (GTDB-based) names carry suffixes (g__Peptoniphilus_B_226159); they are stripped
# for matching, and split genera are collapsed to their strongest entry. Overlap of
# significant genera (q < ALPHA and |log2FC| > LFC_CUT) is summarised as counts and Jaccard.
gg2_name <- function(x) sub("(_[A-Z]+)?(_[0-9]+)?$", "", sub("^g__", "", x))
run_gg2_compare <- function(a) {
  suppressPackageStartupMessages({ library(ggplot2); library(ggrepel) })
  invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))   # Rscript may start in a C locale -> "ρ" renders as ".."
  out_dir <- file.path(a$results_dir, "tables", "paired", DA_DIR, "linda_gg2")
  fig_dir <- file.path(a$results_dir, "figures", "paired", sprintf("linda_gg2_prev%02d", round(100 * PREVALENCE)))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE); dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  fit_db <- function(db) {
    d <- load_rank(a, "Genus", db)
    name_of <- setNames(as.character(d$tax$Genus), rownames(d$tax))
    bind_rows(lapply(a$contrasts, function(cn) {
      s <- pair_subset(d, cn)
      run_linda(s, cn) %>% transmute(contrast = paste(cn, collapse = "_vs_"), name = name_of[taxon],
                                     log2FC = effect, q, sig = !is.na(q) & q < ALPHA & abs(log2FC) > LFC_CUT)
    }))
  }
  sv <- fit_db("silva") %>% rename(genus = name, lfc_silva = log2FC, q_silva = q, sig_silva = sig)
  gg <- fit_db("gg2") %>% mutate(genus = gg2_name(name)) %>% group_by(contrast, genus) %>%
    slice_max(abs(log2FC), n = 1, with_ties = FALSE) %>% ungroup() %>%
    rename(gg2_name = name, lfc_gg2 = log2FC, q_gg2 = q, sig_gg2 = sig)
  m <- full_join(sv, gg, by = c("contrast", "genus")) %>%
    mutate(sig_silva = sig_silva %in% TRUE, sig_gg2 = sig_gg2 %in% TRUE,
           status = case_when(sig_silva & sig_gg2 ~ "Significant in both", sig_silva ~ "SILVA only",
                              sig_gg2 ~ "Greengenes2 only", TRUE ~ "Not significant"))
  write.csv(m, file.path(out_dir, "linda_silva_vs_gg2_genus.csv"), row.names = FALSE)
  summ <- m %>% group_by(contrast) %>% summarise(
    n_silva = sum(!is.na(lfc_silva)), n_gg2 = sum(!is.na(lfc_gg2)), n_matched = sum(!is.na(lfc_silva) & !is.na(lfc_gg2)),
    spearman_rho = suppressWarnings(cor(lfc_silva, lfc_gg2, method = "spearman", use = "complete.obs")),
    # n_* names: reusing sig_silva/sig_gg2 here would overwrite the per-genus flags used below
    same_direction = sum(sig_silva & sig_gg2 & sign(lfc_silva) == sign(lfc_gg2), na.rm = TRUE),
    silva_only = paste(genus[sig_silva & !sig_gg2], collapse = "; "), gg2_only = paste(genus[sig_gg2 & !sig_silva], collapse = "; "),
    jaccard = ifelse(sum(sig_silva | sig_gg2) > 0, sum(sig_silva & sig_gg2) / sum(sig_silva | sig_gg2), NA),
    n_sig_both = sum(sig_silva & sig_gg2), n_sig_silva = sum(sig_silva), n_sig_gg2 = sum(sig_gg2), .groups = "drop")
  write.csv(summ, file.path(out_dir, "linda_silva_vs_gg2_summary.csv"), row.names = FALSE)
  for (i in seq_len(nrow(summ))) stamp("%s: matched %d, rho %.2f, significant SILVA %d / GG2 %d / both %d, Jaccard %s",
    summ$contrast[i], summ$n_matched[i], summ$spearman_rho[i], summ$n_sig_silva[i], summ$n_sig_gg2[i], summ$n_sig_both[i],
    ifelse(is.na(summ$jaccard[i]), "NA", sprintf("%.2f", summ$jaccard[i])))

  pd <- m %>% filter(!is.na(lfc_silva), !is.na(lfc_gg2)) %>%
    left_join(summ %>% dplyr::select(contrast, spearman_rho, jaccard), by = "contrast") %>%
    mutate(panel = sprintf("%s\nSpearman ρ = %.2f, Jaccard = %s", sub("_vs_", " vs ", contrast), spearman_rho,
                           ifelse(is.na(jaccard), "n/a", sprintf("%.2f", jaccard))),
           status = factor(status, c("Significant in both", "SILVA only", "Greengenes2 only", "Not significant")))
  lim <- range(c(pd$lfc_silva, pd$lfc_gg2))
  p <- ggplot(pd, aes(lfc_silva, lfc_gg2)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60") +
    geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
    geom_point(data = filter(pd, status == "Not significant"), colour = "grey75", size = 1.4) +
    geom_point(data = filter(pd, status != "Not significant"), aes(colour = status), size = 2.2) +
    geom_text_repel(data = filter(pd, status != "Not significant"), aes(label = genus, colour = status),
                    size = 2.6, fontface = "italic", max.overlaps = 30, show.legend = FALSE, seed = 1) +
    facet_wrap(~ panel, nrow = 1) + coord_equal(xlim = lim, ylim = lim) +
    scale_colour_manual(values = c("Significant in both" = "#B2182B", "SILVA only" = "#2166AC",
                                   "Greengenes2 only" = "#E08214"), name = NULL, drop = FALSE) +
    theme_minimal(base_size = 11) + theme(legend.position = "bottom", strip.text = element_text(face = "bold")) +
    labs(x = "log2 fold change (SILVA 138.2)", y = "log2 fold change (Greengenes2 2024.09)",
         title = "Genus-level differential abundance: SILVA vs Greengenes2 (LinDA, paired)",
         subtitle = sprintf("Genera present in both databases; significant = q < %.2f and |log2FC| > %g; dashed line = identity",
                            ALPHA, LFC_CUT))
  ggsave(file.path(fig_dir, "linda_silva_vs_gg2_scatter.png"), p, width = max(9, 1.5 + 4.6 * length(a$contrasts)), height = 6.5, dpi = 300, bg = "white")
  ggsave(file.path(fig_dir, "linda_silva_vs_gg2_scatter.pdf"), p, width = max(9, 1.5 + 4.6 * length(a$contrasts)), height = 6.5)
  stamp("%s SILVA vs GG2 -> %s, %s", a$label, out_dir, fig_dir)
  invisible(summ)
}

if (sys.nframe() == 0) {          # run only when executed, not when source()d
  which_arms <- commandArgs(trailingOnly = TRUE)
  if (identical(which_arms, "consensus")) {            # rebuild consensus only
    for (a in arms) build_consensus(file.path(a$results_dir, "tables", "paired", DA_DIR))
  } else if (length(which_arms) && which_arms[1] == "rerun") {   # selected methods only
    for (a in arms) rerun_methods(a, which_arms[-1])
  } else if (length(which_arms) && which_arms[1] == "levels") {  # LinDA at several ranks
    for (w in if (length(which_arms) > 1) which_arms[-1] else names(arms)) run_levels(arms[[w]])
  } else if (length(which_arms) && which_arms[1] == "gg2") {     # SILVA vs Greengenes2 (LinDA)
    for (w in if (length(which_arms) > 1) which_arms[-1] else names(arms)) run_gg2_compare(arms[[w]])
  } else {
    if (!length(which_arms)) which_arms <- names(arms)
    for (w in which_arms) run_arm(arms[[w]])
  }
}
