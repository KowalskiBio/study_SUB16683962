#!/usr/bin/env Rscript
# ================================================================================
# Comparison of differential-abundance method versions (paired design, 10% prevalence)
#
#   ANCOM family
#     ANCOM            original ANCOM (log-ratio tests of all genus pairs, W statistic);
#                      patient as fixed effect; significant = detected_0.7
#     ANCOM-BC         version 1: bias-corrected log-linear model; patient as
#                      fixed effect (version 1 does not support random effects);
#                      conserve = TRUE (more conservative variance estimate)
#     fastANCOM        fast ANCOM (Zhou et al. 2022, github ZRChao/fastANCOM);
#                      patient as fixed effect; significant = REJECT
#     (ANCOM-BC2 is in the main analysis, 03_da.R)
#   MaAsLin family
#     LM log (MaAsLin2) log-linear model as in MaAsLin2 (default): TSS -> log2 (zeros
#                      replaced by half the smallest non-zero value) -> lmer
#                      y ~ specimen_type + (1 | patient_id), BH
#     MaAsLin3         abundance model only (settings from 03_da.R)
#   Reference
#     LinDA
#     ZicoSeq          permutation within patient (settings from 03_da.R);
#                      q = ZicoSeq permutation FDR, direction = median paired CLR difference
#
# Input is identical to 03_da.R (loaded with source): genera (SILVA), same
# excluded samples, >= 10 % of patients filter, complete pairs only for each contrast.
# Effect sign: + = higher in group1 of the contrast (e.g. BC in BC_vs_SR).
# Usage:    Rscript scripts/03_da_method_versions.R [site|dnarna]     (default: site)
#           Rscript scripts/03_da_method_versions.R plots [site]      (redraw from saved tables only)
#           Rscript scripts/03_da_method_versions.R add-zicoseq [site|dnarna]  (add only ZicoSeq to saved results)
# Output:   results_*/tables/paired/da_versions_prev10/, results_*/figures/paired/da_versions_prev10/
# ================================================================================

Sys.setenv(DA_PREVALENCE = "0.10")
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))   # UTF-8 labels in figures
source(file.path(Sys.getenv("PROJECT_ROOT", getwd()), "scripts", "03_da.R"))   # data, pairing, ANCOM-BC2, MaAsLin3, LinDA
suppressPackageStartupMessages({ library(ggplot2); library(lmerTest) })

OUT_TAG <- "da_versions_prev10"
COLUMNS <- c("ANCOM", "ANCOM-BC", "fastANCOM", "LM log (MaAsLin2)", "MaAsLin3 abundance", "LinDA", "ZicoSeq")
FAMILY  <- c(rep("ANCOM family", 3), rep("MaAsLin family", 2), "Reference", "Reference")

# ------------------------------------------------------------------------------
# Methods that are not in 03_da.R
# ------------------------------------------------------------------------------
run_ancom <- function(s, cn) {
  out <- ancom(data = s$counts, meta_data = s$meta, taxa_are_rows = TRUE,
               p_adj_method = "BH", prv_cut = 0, lib_cut = 0,
               main_var = "specimen_type", adj_formula = "patient_id",
               struc_zero = FALSE, alpha = ALPHA, n_cl = N_CORES, verbose = FALSE)
  r <- out$res
  d <- clr_paired_diff(s)                          # ANCOM gives only W; direction from the paired CLR difference
  data.frame(taxon = r$taxon, effect = d[r$taxon], W = r$W,
             significant = r$detected_0.7, note = "W statistic; detected_0.7")
}

run_ancombc1 <- function(s, cn) {
  out <- ancombc(data = s$counts, meta_data = s$meta, taxa_are_rows = TRUE,
                 formula = "specimen_type + patient_id", p_adj_method = "BH",
                 prv_cut = 0, lib_cut = 0, group = "specimen_type",
                 struc_zero = TRUE, neg_lb = FALSE, conserve = TRUE, alpha = ALPHA,
                 n_cl = N_CORES, verbose = FALSE)
  r <- out$res
  term <- grep("^specimen_type", names(r$lfc), value = TRUE)     # the one specimen-type contrast
  if (length(term) != 1) stop("ANCOM-BC: specimen_type term not found; columns: ",
                              paste(names(r$lfc), collapse = ", "))
  # sign: term is group1 vs the reference group2 (factor levels set in pair_subset)
  sgn <- if (term == paste0("specimen_type", cn[1])) 1 else -1
  # with struc_zero = TRUE these columns come back as 1-column matrices -> as.numeric()
  data.frame(taxon = r$lfc$taxon, effect = sgn * as.numeric(r$lfc[[term]]),
             p = as.numeric(r$p_val[[term]]), q = as.numeric(r$q_val[[term]]))
}

run_fastancom <- function(s, cn) {
  Y <- t(s$counts)                                                        # samples x genera
  x <- as.numeric(s$meta$specimen_type == cn[1])                          # 1 = group1 -> log2FC = group1 vs group2
  Z <- model.matrix(~ patient_id, data = s$meta)[, -1, drop = FALSE]      # patient as fixed effect
  fit <- fastANCOM::fastANCOM(Y = Y, x = x, Z = Z, zero_cut = 1, lib_cut = 0,
                              struc_zero = FALSE, sig = ALPHA)
  r <- fit$results$final
  data.frame(taxon = rownames(r), effect = r$log2FC, p = r$log2FC.pval, q = r$log2FC.qval,
             significant = r$REJECT)
}

run_lm_log <- function(s, cn) {
  rel <- sweep(s$counts, 2, colSums(s$counts), "/")                      # TSS
  rel[rel == 0] <- min(rel[rel > 0]) / 2                                 # as in MaAsLin2 LOG
  y <- log2(rel)
  res <- t(sapply(rownames(y), function(tx) {
    dat <- data.frame(y = y[tx, ], s$meta)
    fit <- tryCatch(suppressMessages(suppressWarnings(
      lmerTest::lmer(y ~ specimen_type + (1 | patient_id), data = dat))), error = function(e) NULL)
    if (is.null(fit)) return(c(NA, NA))
    co <- summary(fit)$coefficients[paste0("specimen_type", cn[1]), ]
    c(co[["Estimate"]], co[["Pr(>|t|)"]])
  }))
  data.frame(taxon = rownames(res), effect = res[, 1], p = res[, 2], q = p.adjust(res[, 2], "BH"))
}

# ------------------------------------------------------------------------------
# Run
# ------------------------------------------------------------------------------
# All 6 methods on one paired subset; returns a long table
# (taxon, effect, p, q, significant, method). Also used by 03_da_permutation_null.R.
run_all_methods <- function(s, cn, m3_dir) {
  sig_q <- function(x) !is.na(x$q) & x$q < ALPHA
  res <- list()
  x <- safely("ANCOM", run_ancom(s, cn))
  if (!is.null(x)) res[["ANCOM"]] <- transmute(x, taxon, effect, p = NA_real_, q = NA_real_, significant)
  x <- safely("ANCOM-BC", run_ancombc1(s, cn))
  if (!is.null(x)) res[["ANCOM-BC"]] <- mutate(x, significant = sig_q(x))
  x <- safely("fastANCOM", run_fastancom(s, cn))
  if (!is.null(x)) res[["fastANCOM"]] <- x
  x <- safely("LM log", run_lm_log(s, cn))
  if (!is.null(x)) res[["LM log (MaAsLin2)"]] <- mutate(x, significant = sig_q(x))
  unlink(m3_dir, recursive = TRUE)
  x <- safely("MaAsLin3", run_maaslin3(s, cn, m3_dir))
  if (!is.null(x)) {
    res[["MaAsLin3 abundance"]] <- x %>% filter(model == "abundance") %>% transmute(taxon, effect, p, q, significant = sig_q(.))
  }
  x <- safely("LinDA", run_linda(s, cn))
  if (!is.null(x)) res[["LinDA"]] <- mutate(x, significant = sig_q(x))
  x <- run_zicoseq_only(s, cn)
  if (!is.null(x)) res[["ZicoSeq"]] <- x
  bind_rows(lapply(names(res), function(m) mutate(res[[m]], method = m))) %>%
    mutate(significant = significant %in% TRUE)
}

# ZicoSeq on its own (same output format as run_all_methods); also used by 03_da_permutation_null.R
run_zicoseq_only <- function(s, cn) {
  x <- safely("ZicoSeq", run_zicoseq(s, cn))
  if (is.null(x)) return(NULL)
  transmute(x, taxon, effect, p, q, significant = !is.na(q) & q < ALPHA, method = "ZicoSeq")
}

# Adds ZicoSeq to saved results without rerunning the other (slow) methods
add_zicoseq_versions <- function(a) {
  tab_dir <- file.path(a$results_dir, "tables", "paired", OUT_TAG)
  long <- read.csv(file.path(tab_dir, "da_versions_long.csv"), check.names = FALSE) %>% filter(method != "ZicoSeq")
  d <- load_genus(a)
  genus_of <- setNames(as.character(d$tax$Genus), rownames(d$tax))
  z <- bind_rows(lapply(a$contrasts, function(cn) {
    run_zicoseq_only(pair_subset(d, cn), cn) %>% mutate(contrast = paste(cn, collapse = "_vs_"), genus = genus_of[taxon])
  }))
  long <- bind_rows(long, z[names(z) %in% names(long)])
  write.csv(long, file.path(tab_dir, "da_versions_long.csv"), row.names = FALSE)
  tables_and_plots(a, long)
}

run_versions <- function(a) {
  tab_dir <- file.path(a$results_dir, "tables", "paired", OUT_TAG)
  fig_dir <- file.path(a$results_dir, "figures", "paired", OUT_TAG)
  dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  d <- load_genus(a)
  genus_of <- setNames(as.character(d$tax$Genus), rownames(d$tax))

  long <- bind_rows(lapply(a$contrasts, function(cn) {
    cname <- paste(cn, collapse = "_vs_")
    s <- pair_subset(d, cn)
    stamp("%s: %d pairs, %d genera", cname, s$n_pairs, nrow(s$counts))
    out <- run_all_methods(s, cn, file.path(tab_dir, paste0("maaslin3_", cname))) %>%
      mutate(contrast = cname, genus = genus_of[taxon])
    res <- split(out, out$method)
    stamp("%s hotovo: %s", cname, paste(sprintf("%s=%d", names(res),
          sapply(names(res), function(m) sum(out$significant[out$method == m]))), collapse = ", "))
    out
  }))
  write.csv(long, file.path(tab_dir, "da_versions_long.csv"), row.names = FALSE)
  tables_and_plots(a, long)
}

# Tables and figures from saved results (can be run on its own: ... plots)
tables_and_plots <- function(a, long = NULL) {
  tab_dir <- file.path(a$results_dir, "tables", "paired", OUT_TAG)
  fig_dir <- file.path(a$results_dir, "figures", "paired", OUT_TAG)
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  if (is.null(long)) long <- read.csv(file.path(tab_dir, "da_versions_long.csv"), check.names = FALSE)

  # --- table: genus x method (+ / - / .) -----------------------------------------
  calls <- long %>% mutate(call = ifelse(significant, ifelse(effect > 0, "+", "-"), ".")) %>%
    dplyr::select(contrast, taxon, genus, method, call) %>%
    tidyr::pivot_wider(names_from = method, values_from = call, values_fill = "not tested")
  meth <- intersect(COLUMNS, names(calls))
  calls$n_significant <- rowSums(calls[meth] == "+" | calls[meth] == "-")
  calls <- arrange(calls, contrast, desc(n_significant), genus)
  write.csv(calls, file.path(tab_dir, "da_versions_calls.csv"), row.names = FALSE)

  summ <- long %>% group_by(contrast, method) %>% summarise(n_significant = sum(significant), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = method, values_from = n_significant)
  summ <- summ[c("contrast", intersect(COLUMNS, names(summ)))]
  write.csv(summ, file.path(tab_dir, "da_versions_summary.csv"), row.names = FALSE)
  print(as.data.frame(summ))

  # --- heatmaps -----------------------------------------------------------------
  for (cn in a$contrasts) {
    cname <- paste(cn, collapse = "_vs_")
    t <- filter(calls, contrast == cname, n_significant > 0)
    if (!nrow(t)) {
      p <- ggplot() + theme_void() +
        annotate("text", x = 0, y = 0, size = 6, label = sprintf("%s vs %s: no method found a differentially abundant genus", cn[1], cn[2]))
      ggsave(file.path(fig_dir, sprintf("versions_heatmap_%s.png", cname)), p, width = 8, height = 2, dpi = 300)
      next
    }
    t <- arrange(t, n_significant, genus)
    t$label <- factor(sprintf("%s  (%d/%d)", t$genus, t$n_significant, length(meth)),
                      levels = unique(sprintf("%s  (%d/%d)", t$genus, t$n_significant, length(meth))))
    hl <- t %>% dplyr::select(label, all_of(meth)) %>%
      tidyr::pivot_longer(-label, names_to = "method", values_to = "call") %>%
      mutate(family = factor(FAMILY[match(method, COLUMNS)], levels = unique(FAMILY)),
             method = factor(method, levels = COLUMNS),
             fill = case_when(call == "+" ~ paste("Higher in", cn[1]), call == "-" ~ paste("Higher in", cn[2]),
                              call == "not tested" ~ "Not tested", TRUE ~ "Not significant"))
    cols <- c(BC = "#F8766D", SC = "#00BA38", SR = "#619CFF", DNA = "#F8766D", RNA = "#00BFC4")
    fills <- c(setNames(cols[cn], paste("Higher in", cn)), "Not significant" = "grey92", "Not tested" = "white")
    p <- ggplot(hl, aes(method, label, fill = fill)) +
      geom_tile(colour = "white", linewidth = 0.6) +
      geom_text(data = filter(hl, call == "not tested"), label = "×", colour = "grey60", size = 3) +
      facet_grid(. ~ family, scales = "free_x", space = "free_x") +
      scale_fill_manual(values = fills, name = NULL) +
      theme_minimal(base_size = 10) +
      theme(panel.grid = element_blank(), axis.text.x = element_text(face = "bold", angle = 40, hjust = 1),
            strip.text = element_text(face = "bold", size = 11), legend.position = "bottom",
            panel.spacing.x = unit(8, "pt")) +
      labs(x = NULL, y = NULL,
           title = sprintf("Method versions: %s vs %s (genera, paired)", cn[1], cn[2]),
           subtitle = paste0("(n/", length(meth), ") = number of methods with a significant result; ",
                             "genera in >= 10% of patients; q < 0.05 (ANCOM: detected_0.7)"))
    ggsave(file.path(fig_dir, sprintf("versions_heatmap_%s.png", cname)), p,
           width = 11, height = 2.6 + 0.22 * nrow(t), dpi = 300, limitsize = FALSE)
  }

  # --- counts --------------------------------------------------------------------
  cnt <- long %>% group_by(contrast, method) %>% summarise(n = sum(significant), .groups = "drop") %>%
    mutate(family = factor(FAMILY[match(method, COLUMNS)], levels = unique(FAMILY)),
           method = factor(method, levels = COLUMNS), contrast = sub("_vs_", " vs ", contrast))
  p <- ggplot(cnt, aes(method, n, fill = family)) +
    geom_col(width = 0.7) + geom_text(aes(label = n), vjust = -0.3, size = 3) +
    facet_wrap(~ contrast, nrow = 1) +
    scale_fill_manual(values = c("ANCOM family" = "#8c6bb1", "MaAsLin family" = "#41ae76", "Reference" = "grey40"), name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major.x = element_blank(), legend.position = "bottom") +
    labs(x = NULL, y = "Significant genera", title = "Significant genera per method version (10% prevalence, paired)")
  ggsave(file.path(fig_dir, "versions_counts.png"), p, width = 3 + 3.5 * length(a$contrasts), height = 5.5, dpi = 300)
  stamp("Done -> %s", fig_dir)
}

if (sys.nframe() == 0) {
  w <- commandArgs(trailingOnly = TRUE)
  if (length(w) && w[1] == "plots") {                    # tables and figures from saved results only
    for (k in if (length(w) > 1) w[-1] else "site") tables_and_plots(arms[[k]])
  } else if (length(w) && w[1] == "add-zicoseq") {
    for (k in if (length(w) > 1) w[-1] else "site") add_zicoseq_versions(arms[[k]])
  } else {
    if (!length(w)) w <- "site"
    for (k in w) run_versions(arms[[k]])
  }
}
