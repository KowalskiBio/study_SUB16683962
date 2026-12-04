#!/usr/bin/env Rscript
# ================================================================================
# Permutation test of false-positive results (empirical null model)
#
# In each permutation, the sample labels within each pair (one patient, two sample
# types) are swapped with probability 1/2. This removes any real difference between
# sample types but keeps the paired structure and the differences between patients.
# Every genus that a method calls significant in permuted data is a false positive.
# Same methods, data and settings as 03_da_method_versions.R
# (10 % prevalence, complete pairs), run N_PERM times for each contrast.
#
# Outputs (results_*/tables|figures/paired/permutation_null_prev10/):
#   null_long.csv.gz         every permutation x method x genus: p, q, significant
#   null_summary.csv         per contrast x method: observed hits, null hits
#                            (mean, median, 95th percentile), P(>= 1 false hit),
#                            estimated FDR = mean null hits / observed hits,
#                            share of p < 0.05 under the null (ideal = 5 %)
#   genus_null_frequency.csv how often each genus that was significant in the real data
#                            was also significant in the permutations
#   null_counts.png, null_pvalue_calibration.png, null_heatmap_<contrast>.png
#
# Usage:   N_PERM=100 N_WORKERS=6 Rscript scripts/03_da_permutation_null.R [site]
#          Rscript scripts/03_da_permutation_null.R plots [site|dnarna]   (tables and figures only)
#          Rscript scripts/03_da_permutation_null.R add-panel [site|dnarna]
#              adds the remaining methods of the 7-method panel (03_da.R):
#              ALDEx2, DESeq2, Wilcoxon, ZicoSeq and MaAsLin3 in the panel version
#              (abundance OR prevalence); same seeds -> same swapped data;
#              also null_consensus.csv = how many genera reach each panel tier by chance
#          Rscript scripts/03_da_permutation_null.R add-zicoseq [site|dnarna]
#              adds ZicoSeq to finished permutations: same seeds -> same swapped
#              data, only ZicoSeq is run and the result is appended to the checkpoint
# Intermediate results are saved after each permutation (checkpoints/), so an
# interrupted run can be restarted and continues where it stopped.
# ================================================================================

source(file.path(Sys.getenv("PROJECT_ROOT", getwd()), "scripts", "03_da_method_versions.R"))   # methods + data (10 %)
suppressPackageStartupMessages({ library(parallel); library(ggplot2) })

N_PERM    <- as.integer(Sys.getenv("N_PERM", "100"))
N_WORKERS <- as.integer(Sys.getenv("N_WORKERS", "6"))
N_CORES   <- 1                     # single-threaded within a permutation (permutations run in parallel)
PERM_TAG  <- "permutation_null_prev10"

# Panel methods that are not in 03_da_method_versions.R (extend COLUMNS/FAMILY for the summary and plots)
M3_PANEL  <- "MaAsLin3 (abundance + prevalence)"
PANEL_ADD <- c("ALDEx2", "DESeq2", "Wilcoxon", "ZicoSeq", M3_PANEL)
COLUMNS   <- c(COLUMNS, M3_PANEL, "ALDEx2", "DESeq2", "Wilcoxon")
FAMILY    <- c(FAMILY, "MaAsLin family", rep("Other panel methods", 3))
# Method names in the null test -> names in the panel (CONSENSUS_METHODS in 03_da.R)
PANEL_MAP <- c(ALDEx2 = "ALDEx2", DESeq2 = "DESeq2", fastANCOM = "fastANCOM", LinDA = "LinDA",
               Wilcoxon = "Wilcoxon", ZicoSeq = "ZicoSeq")
PANEL_MAP[M3_PANEL] <- "MaAsLin3"

# Swap samples within randomly chosen pairs. The data move, the labels
# (position = sample type, patient) stay -> the methods see the same structure.
permute_pairs <- function(s, seed) {
  set.seed(seed)
  n <- s$n_pairs
  flip <- which(runif(n) < 0.5)
  idx <- seq_len(2 * n)
  idx[c(flip, n + flip)] <- c(n + flip, flip)
  p <- s
  p$counts <- s$counts[, idx, drop = FALSE]
  colnames(p$counts) <- colnames(s$counts)
  p$counts <- p$counts[rowSums(p$counts > 0) > 0, , drop = FALSE]
  p
}

run_null <- function(a) {
  tab_dir <- file.path(a$results_dir, "tables", "paired", PERM_TAG)
  ck_dir  <- file.path(tab_dir, "checkpoints")
  dir.create(ck_dir, recursive = TRUE, showWarnings = FALSE)
  d <- load_genus(a)
  jobs <- expand.grid(k = seq_len(N_PERM), ci = seq_along(a$contrasts))
  jobs <- jobs[!file.exists(file.path(ck_dir, sprintf("perm_%d_%03d.rds", jobs$ci, jobs$k))), ]
  stamp("%d permutations left (%d contrasts x %d), %d in parallel", nrow(jobs), length(a$contrasts), N_PERM, N_WORKERS)
  t0 <- Sys.time()
  invisible(mclapply(seq_len(nrow(jobs)), function(j) {
    ci <- jobs$ci[j]; k <- jobs$k[j]; cn <- a$contrasts[[ci]]
    s <- pair_subset(d, cn)
    ps <- permute_pairs(s, seed = 10000 * ci + k)
    m3 <- file.path(tempdir(), sprintf("m3_%d_%d", ci, k))
    out <- tryCatch(run_all_methods(ps, cn, m3), error = function(e) NULL)
    unlink(m3, recursive = TRUE)
    if (!is.null(out)) {
      out <- dplyr::select(out, method, taxon, p, q, significant)
      out$contrast <- paste(cn, collapse = "_vs_"); out$perm <- k
      saveRDS(out, file.path(ck_dir, sprintf("perm_%d_%03d.rds", ci, k)))
    }
    if (j %% 10 == 0) stamp("  %d/%d hotovo (%.0f min)", j, nrow(jobs), as.numeric(difftime(Sys.time(), t0, units = "mins")))
    NULL
  }, mc.cores = N_WORKERS, mc.preschedule = FALSE))
  stamp("Permutations done in %.0f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))
  summarise_null(a)
}

# Panel methods on one permuted subset; only those in `which`, output in checkpoint format
run_panel_methods <- function(s, cn, which, m3_dir) {
  sig_q <- function(x) !is.na(x$q) & x$q < ALPHA
  res <- list()
  if ("ALDEx2" %in% which)   { x <- safely("ALDEx2", run_aldex2(s, cn));     if (!is.null(x)) res$ALDEx2   <- x }
  if ("DESeq2" %in% which)   { x <- safely("DESeq2", run_deseq2(s, cn));     if (!is.null(x)) res$DESeq2   <- x }
  if ("Wilcoxon" %in% which) { x <- safely("Wilcoxon", run_wilcoxon(s, cn)); if (!is.null(x)) res$Wilcoxon <- x }
  if ("ZicoSeq" %in% which)  { x <- safely("ZicoSeq", run_zicoseq(s, cn));   if (!is.null(x)) res$ZicoSeq  <- x }
  out <- bind_rows(lapply(names(res), function(m) transmute(res[[m]], taxon, effect, p, q,
                                                            significant = sig_q(res[[m]]), method = m)))
  if (M3_PANEL %in% which) {                   # panel rule: significant in abundance OR prevalence model
    unlink(m3_dir, recursive = TRUE)
    x <- safely("MaAsLin3", run_maaslin3(s, cn, m3_dir))
    unlink(m3_dir, recursive = TRUE)
    if (!is.null(x)) out <- bind_rows(out, x %>% mutate(sig = !is.na(q) & q < ALPHA) %>%
      group_by(taxon) %>%
      summarise(effect = if (any(sig)) effect[sig][which.min(q[sig])] else effect[which.min(replace(q, is.na(q), Inf))],
                p = NA_real_, q = suppressWarnings(min(q, na.rm = TRUE)), significant = any(sig), .groups = "drop") %>%
      mutate(q = ifelse(is.finite(q), q, NA_real_), method = M3_PANEL))
  }
  out
}

add_panel_null <- function(a) {
  ck_dir <- file.path(a$results_dir, "tables", "paired", PERM_TAG, "checkpoints")
  d <- load_genus(a)
  files <- list.files(ck_dir, "^perm_\\d+_\\d+\\.rds$", full.names = TRUE)
  missing <- lapply(files, function(f) setdiff(PANEL_ADD, unique(readRDS(f)$method)))
  todo <- which(lengths(missing) > 0)
  stamp("Panel: %d of %d permutations to complete, %d in parallel", length(todo), length(files), N_WORKERS)
  t0 <- Sys.time()
  invisible(mclapply(seq_along(todo), function(j) {
    f <- files[todo[j]]
    ix <- as.integer(regmatches(basename(f), gregexpr("\\d+", basename(f)))[[1]])   # ci, k
    cn <- a$contrasts[[ix[1]]]
    ps <- permute_pairs(pair_subset(d, cn), seed = 10000 * ix[1] + ix[2])            # same seed as run_null
    z <- tryCatch(run_panel_methods(ps, cn, missing[[todo[j]]],
                                    file.path(tempdir(), sprintf("m3p_%d_%d", ix[1], ix[2]))),
                  error = function(e) { stamp("  %s: %s", basename(f), conditionMessage(e)); NULL })
    if (!is.null(z) && nrow(z)) {
      old <- readRDS(f)
      z$contrast <- old$contrast[1]; z$perm <- old$perm[1]
      saveRDS(bind_rows(old, z), f)
    }
    if (j %% 10 == 0) stamp("  %d/%d hotovo (%.0f min)", j, length(todo), as.numeric(difftime(Sys.time(), t0, units = "mins")))
    NULL
  }, mc.cores = N_WORKERS, mc.preschedule = FALSE))
  stamp("Panel completed in %.0f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))
  summarise_null(a)
}

add_zicoseq_null <- function(a) {
  ck_dir <- file.path(a$results_dir, "tables", "paired", PERM_TAG, "checkpoints")
  d <- load_genus(a)
  files <- list.files(ck_dir, "^perm_\\d+_\\d+\\.rds$", full.names = TRUE)
  todo <- files[!vapply(files, function(f) "ZicoSeq" %in% readRDS(f)$method, TRUE)]
  stamp("ZicoSeq: %d of %d permutations missing, %d in parallel", length(todo), length(files), N_WORKERS)
  t0 <- Sys.time()
  invisible(mclapply(seq_along(todo), function(j) {
    f <- todo[j]
    ix <- as.integer(regmatches(basename(f), gregexpr("\\d+", basename(f)))[[1]])   # ci, k
    cn <- a$contrasts[[ix[1]]]
    ps <- permute_pairs(pair_subset(d, cn), seed = 10000 * ix[1] + ix[2])          # same seed as run_null
    z <- tryCatch(run_zicoseq_only(ps, cn), error = function(e) NULL)
    if (!is.null(z)) {
      old <- readRDS(f)
      z <- dplyr::select(z, method, taxon, p, q, significant)
      z$contrast <- old$contrast[1]; z$perm <- old$perm[1]
      saveRDS(bind_rows(old, z), f)
    }
    if (j %% 10 == 0) stamp("  %d/%d hotovo (%.0f min)", j, length(todo), as.numeric(difftime(Sys.time(), t0, units = "mins")))
    NULL
  }, mc.cores = N_WORKERS, mc.preschedule = FALSE))
  stamp("ZicoSeq completed in %.0f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))
  summarise_null(a)
}

summarise_null <- function(a) {
  tab_dir <- file.path(a$results_dir, "tables", "paired", PERM_TAG)
  fig_dir <- file.path(a$results_dir, "figures", "paired", PERM_TAG)
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  null <- bind_rows(lapply(list.files(file.path(tab_dir, "checkpoints"), "\\.rds$", full.names = TRUE), readRDS))
  d <- load_genus(a); genus_of <- setNames(as.character(d$tax$Genus), rownames(d$tax))
  null$genus <- genus_of[null$taxon]
  write.csv(null, gzfile(file.path(tab_dir, "null_long.csv.gz")), row.names = FALSE)

  obs <- read.csv(file.path(a$results_dir, "tables", "paired", OUT_TAG, "da_versions_long.csv"), check.names = FALSE)
  # observed results of panel methods that are not in da_versions (03_da.R, 10 %)
  pl <- bind_rows(lapply(list.files(file.path(a$results_dir, "tables", "paired", "da_methods_prev10"),
                                    "^da_all_methods_long_.*\\.csv$", full.names = TRUE), read.csv))
  obs <- bind_rows(
    obs %>% dplyr::select(contrast, method, taxon, genus, effect, significant),
    pl %>% filter(method %in% c("ALDEx2", "DESeq2", "Wilcoxon")) %>%
      dplyr::select(contrast, method, taxon, genus, effect, significant),
    pl %>% filter(grepl("^MaAsLin3_", method)) %>% group_by(contrast, taxon, genus) %>%
      summarise(effect = effect[which.min(replace(q, is.na(q), Inf))], significant = any(significant),
                .groups = "drop") %>% mutate(method = M3_PANEL))
  obs_n <- obs %>% group_by(contrast, method) %>% summarise(observed = sum(significant), .groups = "drop")

  per_perm <- null %>% group_by(contrast, method, perm) %>%
    summarise(n_sig = sum(significant), frac_p05 = mean(p < 0.05, na.rm = TRUE), .groups = "drop")
  summ <- per_perm %>% group_by(contrast, method) %>%
    summarise(n_perm = n(), null_mean = mean(n_sig), null_median = median(n_sig),
              null_q95 = quantile(n_sig, 0.95), p_any_false_hit = mean(n_sig >= 1),
              null_frac_p05 = mean(frac_p05), .groups = "drop") %>%
    left_join(obs_n, by = c("contrast", "method")) %>%
    mutate(est_FDR = ifelse(observed > 0, pmin(1, null_mean / observed), NA),
           method = factor(method, levels = COLUMNS)) %>% arrange(contrast, method)
  write.csv(summ, file.path(tab_dir, "null_summary.csv"), row.names = FALSE)
  print(as.data.frame(summ), digits = 3)

  # Panel tiers under the null: how many genera in one permutation are called by >= k panel methods.
  # LinDA and fastANCOM keep only p/q in the checkpoints (no direction), so methods
  # are counted regardless of direction = upper estimate of false tiers (the real
  # panel requires agreement in direction).
  pn <- null %>% filter(method %in% names(PANEL_MAP), significant) %>%
    mutate(pm = PANEL_MAP[method]) %>% distinct(contrast, perm, taxon, pm) %>%
    count(contrast, perm, taxon, name = "n_methods")
  n_panel <- null %>% filter(method %in% names(PANEL_MAP)) %>% group_by(contrast, perm) %>%
    summarise(n_methods_run = n_distinct(PANEL_MAP[method]), .groups = "drop")
  perms <- distinct(null, contrast, perm) %>% left_join(n_panel, by = c("contrast", "perm"))
  tiers <- perms %>% left_join(pn %>% group_by(contrast, perm) %>%
      summarise(most_probable = sum(n_methods >= TIERS[["most_probable"]]),
                possible = sum(n_methods >= TIERS[["possible"]] & n_methods < TIERS[["most_probable"]]),
                probably_not = sum(n_methods < TIERS[["possible"]]), .groups = "drop"),
    by = c("contrast", "perm")) %>%
    mutate(across(c(most_probable, possible, probably_not), ~ ifelse(is.na(.x), 0L, .x)))
  write.csv(tiers, file.path(tab_dir, "null_consensus_per_perm.csv"), row.names = FALSE)
  tsum <- tiers %>% filter(n_methods_run == length(CONSENSUS_METHODS)) %>% group_by(contrast) %>%
    summarise(n_perm = n(), across(c(most_probable, possible, probably_not),
                                   list(mean = mean, max = max, p_any = ~ mean(.x >= 1))), .groups = "drop")
  write.csv(tsum, file.path(tab_dir, "null_consensus.csv"), row.names = FALSE)
  cat("\nPanel tiers under the null (upper estimate, ignoring direction):\n"); print(as.data.frame(tsum), digits = 3)

  freq <- null %>% group_by(contrast, method, taxon, genus) %>%
    summarise(null_hit_freq = mean(significant), .groups = "drop")
  gf <- obs %>% filter(significant) %>% dplyr::select(contrast, method, taxon, genus, effect) %>%
    left_join(freq, by = c("contrast", "method", "taxon", "genus")) %>%
    mutate(null_hit_freq = ifelse(is.na(null_hit_freq), 0, null_hit_freq)) %>%
    arrange(contrast, method, desc(null_hit_freq))
  write.csv(gf, file.path(tab_dir, "genus_null_frequency.csv"), row.names = FALSE)

  fam_cols <- c("ANCOM family" = "#8c6bb1", "MaAsLin family" = "#41ae76", "Reference" = "grey40",
                "Other panel methods" = "#e6a141")
  fam <- function(m) factor(FAMILY[match(m, COLUMNS)], levels = unique(FAMILY))

  # 1) Counts: null distribution vs observed count ------------------------------
  pp <- per_perm %>% mutate(method = factor(method, levels = COLUMNS), family = fam(method),
                            contrast = sub("_vs_", " vs ", contrast))
  ob <- obs_n %>% mutate(method = factor(method, levels = COLUMNS), contrast = sub("_vs_", " vs ", contrast))
  p1 <- ggplot(pp, aes(method, n_sig, fill = family)) +
    geom_boxplot(outlier.size = 0.6, alpha = 0.6, width = 0.6) +
    geom_point(data = ob, aes(method, observed), inherit.aes = FALSE, shape = 23, size = 3, fill = "red") +
    facet_wrap(~ contrast, nrow = 1, scales = "free_y") +
    scale_fill_manual(values = fam_cols, name = NULL) +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom") +
    labs(x = NULL, y = "Number of significant genera",
         title = "False positives: within-patient permutations (boxes) vs observed data (red)",
         subtitle = sprintf("%d permutations per contrast; in permuted data every hit is a false positive",
                            max(summ$n_perm)))
  ggsave(file.path(fig_dir, "null_counts.png"), p1, width = 3 + 3.5 * length(a$contrasts), height = 5.5, dpi = 300)

  # 2) p-value calibration: share of p < 0.05 under the null (ideal 5 %) ---------
  pc <- summ %>% filter(!is.na(null_frac_p05)) %>%
    mutate(family = fam(as.character(method)), contrast = sub("_vs_", " vs ", contrast))
  p2 <- ggplot(pc, aes(method, 100 * null_frac_p05, fill = family)) +
    geom_col(width = 0.7) + geom_hline(yintercept = 5, linetype = 2) +
    geom_text(aes(label = sprintf("%.1f", 100 * null_frac_p05)), vjust = -0.3, size = 3) +
    facet_wrap(~ contrast, nrow = 1) +
    scale_fill_manual(values = fam_cols, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom") +
    labs(x = NULL, y = "% of genera with p < 0.05 in permuted data",
         title = "P-value calibration: with no true difference, only 5% of genera should have p < 0.05 (dashed)",
         subtitle = "Well above 5% = the method underestimates p values (ANCOM has no p values and is not shown)")
  ggsave(file.path(fig_dir, "null_pvalue_calibration.png"), p2, width = 3 + 3.5 * length(a$contrasts), height = 5, dpi = 300)

  # 3) Heatmap as in da_method_versions + % of permutations where the genus was "significant"
  calls <- read.csv(file.path(a$results_dir, "tables", "paired", OUT_TAG, "da_versions_calls.csv"), check.names = FALSE)
  meth <- intersect(COLUMNS, names(calls))
  for (cn in a$contrasts) {
    cname <- paste(cn, collapse = "_vs_")
    t <- calls %>% filter(contrast == cname, n_significant > 0)
    if (!nrow(t)) next
    t <- arrange(t, n_significant, genus)
    t$label <- factor(sprintf("%s  (%d/%d)", t$genus, t$n_significant, length(meth)),
                      levels = unique(sprintf("%s  (%d/%d)", t$genus, t$n_significant, length(meth))))
    hl <- t %>% dplyr::select(taxon, label, all_of(meth)) %>%
      tidyr::pivot_longer(all_of(meth), names_to = "method", values_to = "call") %>%
      left_join(filter(freq, contrast == cname) %>% dplyr::select(method, taxon, null_hit_freq), by = c("method", "taxon")) %>%
      mutate(family = fam(method), method = factor(method, levels = COLUMNS),
             fill = case_when(call == "+" ~ paste("Higher in", cn[1]), call == "-" ~ paste("Higher in", cn[2]),
                              call == "not tested" ~ "Not tested", TRUE ~ "Not significant"),
             txt = ifelse(call %in% c("+", "-") & !is.na(null_hit_freq), sprintf("%.0f%%", 100 * null_hit_freq), ""))
    cols <- c(BC = "#F8766D", SC = "#00BA38", SR = "#619CFF", DNA = "#F8766D", RNA = "#00BFC4")
    fills <- c(setNames(cols[cn], paste("Higher in", cn)), "Not significant" = "grey92", "Not tested" = "white")
    p3 <- ggplot(hl, aes(method, label, fill = fill)) +
      geom_tile(colour = "white", linewidth = 0.6) +
      geom_text(aes(label = txt), size = 2.6) +
      facet_grid(. ~ family, scales = "free_x", space = "free_x") +
      scale_fill_manual(values = fills, name = NULL) +
      theme_minimal(base_size = 10) +
      theme(panel.grid = element_blank(), axis.text.x = element_text(face = "bold", angle = 40, hjust = 1),
            strip.text = element_text(face = "bold", size = 11), legend.position = "bottom",
            panel.spacing.x = unit(8, "pt")) +
      labs(x = NULL, y = NULL,
           title = sprintf("Method versions: %s vs %s, with permutation control", cn[1], cn[2]),
           subtitle = paste0("Cell value = % of permutations (no true difference) in which the method called the same genus;\n",
                             "0% = the hit never appears under the null model, high % = suspicious hit"))
    ggsave(file.path(fig_dir, sprintf("null_heatmap_%s.png", cname)), p3,
           width = 11, height = 2.8 + 0.22 * nrow(t), dpi = 300, limitsize = FALSE)
  }
  stamp("Done -> %s", fig_dir)
}

if (sys.nframe() == 0) {
  w <- commandArgs(trailingOnly = TRUE)
  arm <- function(i) arms[[if (length(w) >= i) w[i] else "site"]]
  if (length(w) && w[1] == "plots") summarise_null(arm(2))
  else if (length(w) && w[1] == "add-zicoseq") add_zicoseq_null(arm(2))
  else if (length(w) && w[1] == "add-panel") add_panel_null(arm(2))
  else run_null(arm(1))
}
