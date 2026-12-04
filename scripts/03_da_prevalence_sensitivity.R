#!/usr/bin/env Rscript
# ================================================================================
# Sensitivity of the multi-method consensus to the prevalence filter
# Compares 03_da.R runs at 0%, 10% and 20%.
# Run first:  DA_PREVALENCE=0    Rscript scripts/03_da.R <arm>
#             Rscript scripts/03_da.R <arm>                     (10%, default)
#             DA_PREVALENCE=0.20 Rscript scripts/03_da.R <arm>
# Usage:  Rscript scripts/03_da_prevalence_sensitivity.R [site|dnarna]       (default: site)
# Output: results_*/tables/paired/prevalence_cutoff_comparison.csv
#   one row per contrast x genus reaching >= MIN_AGREE methods (= "possible" or
#   better) at any cutoff; cells = methods agreeing + direction (+ = higher in
#   group1), or "not tested". robust_all_cutoffs = "most probable" (>= ROBUST_AGREE)
#   at every cutoff.
# ================================================================================

PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())   # repository root (see README)
ARM          <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "site"
TAB_DIR      <- file.path(PROJECT_ROOT, c(site = "results_240419", dnarna = "results_250430")[[ARM]], "tables", "paired")
RUNS         <- c(`0%` = "da_methods_prev00", `10%` = "da_methods_prev10", `20%` = "da_methods")
MIN_AGREE    <- 4      # "possible" tier in 03_da.R
ROBUST_AGREE <- 6      # "most probable" tier

suppressPackageStartupMessages(library(dplyr))

cons <- bind_rows(lapply(names(RUNS), function(k) {
  read.csv(file.path(TAB_DIR, RUNS[[k]], "da_consensus.csv")) %>%
    transmute(cutoff = k, contrast, genus, n = pmax(n_up, n_down),
              call = ifelse(n_up > 0 & n_down > 0, "conflict",
                            paste0(n, ifelse(n_up > n_down, "+", ifelse(n_down > 0, "-", "")))))
}))

core <- cons %>% filter(n >= MIN_AGREE, call != "conflict") %>% distinct(contrast, genus)
out <- core %>%
  left_join(tidyr::pivot_wider(dplyr::select(cons, contrast, genus, cutoff, call),
                               names_from = cutoff, values_from = call), by = c("contrast", "genus")) %>%
  mutate(across(all_of(names(RUNS)), ~ ifelse(is.na(.x), "not tested", .x)),
         robust_all_cutoffs = rowSums(across(all_of(names(RUNS)), ~ suppressWarnings(as.integer(sub("[+-]$", "", .x))) >= ROBUST_AGREE), na.rm = TRUE) == length(RUNS)) %>%
  arrange(contrast, desc(robust_all_cutoffs), genus)
write.csv(out, file.path(TAB_DIR, "prevalence_cutoff_comparison.csv"), row.names = FALSE)

summ <- cons %>% group_by(contrast, cutoff) %>%
  summarise(genera_tested = n(), most_probable = sum(n >= ROBUST_AGREE & call != "conflict"),
            possible = sum(n >= MIN_AGREE & n < ROBUST_AGREE & call != "conflict"),
            conflicts = sum(call == "conflict"), .groups = "drop")
write.csv(summ, file.path(TAB_DIR, "prevalence_cutoff_summary.csv"), row.names = FALSE)
print(as.data.frame(summ)); print(as.data.frame(out))
