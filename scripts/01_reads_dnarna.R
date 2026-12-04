#!/usr/bin/env Rscript
# ================================================================================
# DADA2 pipeline, DNA-RNA branch (16S V4)
# Input:  fastq/nucleic_fastq/ (32 rectal swabs x DNA + RNA-derived cDNA, plus
#         extraction blanks and PCR no-template controls; 2x150 bp; SRA file names,
#         e.g. dna1_R1.fastq.gz = R01-DNA, rna_neg_eb1_R1.fastq.gz = EB1-RNA)
# Output: results_250430/ (tables, taxonomy, phyloseq, decontam, plots)
# R Version: 4.6.0+
# ================================================================================

# ================================================================================
# PARAMETERS — edit these freely
# ================================================================================

PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())   # repository root (see README)

FASTQ_DIR <- file.path(PROJECT_ROOT, "fastq", "nucleic_fastq")
RESULTS_DIR  <- file.path(PROJECT_ROOT, "results_250430")
SCRIPTS_DIR  <- file.path(PROJECT_ROOT, "scripts")

FILTERED_DIR <- file.path(RESULTS_DIR, "filtered")
TABLES_DIR   <- file.path(RESULTS_DIR, "tables")
TAXONOMY_DIR <- file.path(RESULTS_DIR, "taxonomy")
PHYLOSEQ_DIR <- file.path(RESULTS_DIR, "phyloseq")
PLOTS_DIR    <- file.path(RESULTS_DIR, "plots")

FWD_PRIMER  <- "GTGYCAGCMGCCGCGGTAA"   # 515F (19 bp), V4
REV_PRIMER  <- "GGACTACNVGGGTWTCTAAT"  # 806R (20 bp), V4

MANUAL_EXCLUDE_PATTERNS <- character(0)   # none; samples are excluded by MIN_READS only

MIN_READS   <- 100        # Minimum reads to keep sample
MAX_EE      <- c(2, 2)   # Maximum expected errors (forward, reverse)
TRUNC_Q     <- 2          # Truncate at first Q <= 2
MIN_OVERLAP <- 20         # Minimum overlap for paired-end merging
MIN_BOOT    <- 80         # Minimum bootstrap for taxonomy assignment
V4_MIN_LEN  <- 220        # Minimum V4 amplicon length (bp)
V4_MAX_LEN  <- 310        # Maximum V4 amplicon length (bp)
TRUNC_LEN   <- c(150, 150)  # Forward, Reverse truncation

SILVA_URL         <- "https://zenodo.org/records/14169026/files/silva_nr99_v138.2_toGenus_trainset.fa.gz?download=1"
SILVA_SPECIES_URL <- "https://zenodo.org/records/14169026/files/silva_v138.2_assignSpecies.fa.gz?download=1"
GG2_URL           <- "https://zenodo.org/records/14169078/files/gg2_2024_09_toGenus_trainset.fa.gz?download=1"

# ================================================================================
# PHASE 0: SETUP — directories and packages
# ================================================================================

cat("\n========================================\n")
cat("Setting up directories\n")
cat("========================================\n")

dirs <- c(RESULTS_DIR, FILTERED_DIR, TABLES_DIR, TAXONOMY_DIR, PHYLOSEQ_DIR, PLOTS_DIR)
for (d in dirs) {
  if (!dir.exists(d)) {
    ok <- dir.create(d, recursive = TRUE, showWarnings = TRUE)
    if (!ok && !dir.exists(d)) stop(paste("Failed to create directory:", d))
    message(sprintf("[%s] Created: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), d))
  } else {
    message(sprintf("[%s] Exists: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), d))
  }
}

cat("\n========================================\n")
cat("Installing / loading packages\n")
cat("========================================\n")

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cran.r-project.org")
}

pkgs <- c("dada2", "phyloseq", "ggplot2", "ggrepel", "ggpubr", "dplyr", "tidyr",
          "readr", "Biostrings", "biomformat", "decontam")
for (pkg in pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message(sprintf("[%s] Installing: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), pkg))
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
  }
}

library(dada2)
library(phyloseq)
library(ggplot2)
library(dplyr)
library(tidyr)
library(readr)
library(Biostrings)
library(biomformat)
library(ggrepel)
library(ggpubr)
library(jsonlite)
library(decontam)
library(vegan)

cat("\n========================================\n")
cat("Checking disk space\n")
cat("========================================\n")

if (Sys.info()["sysname"] == "Darwin") {
  disk_cmd <- sprintf("df -g '%s' 2>/dev/null | tail -1 | awk '{print $4}'", RESULTS_DIR)
} else {
  disk_cmd <- sprintf("df -BG '%s' 2>/dev/null | tail -1 | awk '{print $4}'", RESULTS_DIR)
}
free_gb <- as.numeric(gsub("G", "", system(disk_cmd, intern = TRUE)))
message(sprintf("[%s] Free disk space: %s GB", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), free_gb))
if (is.na(free_gb) || free_gb < 2) stop("Insufficient disk space: need at least 2GB free")

cat("\n========================================\n")
cat("Downloading taxonomic databases\n")
cat("========================================\n")

clean_basename <- function(url) sub("\\?.*$", "", basename(url))

db_paths <- list(
  silva         = file.path(TAXONOMY_DIR, clean_basename(SILVA_URL)),
  silva_species = file.path(TAXONOMY_DIR, clean_basename(SILVA_SPECIES_URL)),
  gg2           = file.path(TAXONOMY_DIR, clean_basename(GG2_URL))
)
db_urls <- list(silva = SILVA_URL, silva_species = SILVA_SPECIES_URL, gg2 = GG2_URL)

for (db_name in names(db_paths)) {
  dest <- db_paths[[db_name]]
  url  <- db_urls[[db_name]]
  if (file.exists(dest) && file.info(dest)$size > 1e6) {
    message(sprintf("[%s] Skipping (exists): %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), db_name))
  } else {
    if (requireNamespace("curl", quietly = TRUE)) {
      message(sprintf("[%s] Downloading %s via curl...", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), db_name))
      curl::curl_download(url, dest, quiet = FALSE)
    } else {
      old_timeout <- getOption("timeout")
      on.exit(options(timeout = old_timeout), add = TRUE)
      options(timeout = 3600)
      message(sprintf("[%s] Downloading %s via download.file...", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), db_name))
      status <- download.file(url, dest, mode = "wb", quiet = FALSE)
      if (!is.null(status) && status != 0) stop(sprintf("download.file returned status %d for %s", status, db_name))
    }
    if (!file.exists(dest) || file.info(dest)$size < 1e6) stop(sprintf("Download failed for %s", db_name))
    message(sprintf("[%s] Downloaded: %s (%.1f MB)", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), db_name, file.info(dest)$size / 1e6))
  }
}

# ================================================================================
# PHASE 1: PRE-FLIGHT — find files, filter empties, check cutadapt
# ================================================================================

cat("\n========================================\n")
cat("Validating input data\n")
cat("========================================\n")

# SRA file names: dna1_R1.fastq.gz -> R01-DNA, rna1_R1.fastq.gz -> R01-RNA,
# dna_neg_eb1_R1.fastq.gz -> EB1-DNA (extraction blank), dna_neg_ntc1_R1.fastq.gz -> NTC1-DNA
# (PCR no-template control)
fastq_sample <- function(f) {
  b <- sub("_R[12]\\.fastq\\.gz(\\.filt\\.gz)?$", "", basename(f))
  tmpl <- toupper(sub("_.*$|[0-9]+$", "", b))
  ifelse(grepl("_neg_", b),
         sprintf("%s-%s", toupper(sub("^.*_neg_", "", b)), tmpl),
         sprintf("R%02d-%s", suppressWarnings(as.integer(sub("^(dna|rna)", "", b))), tmpl))
}
# processing order of the original run: swabs by patient number, extraction blanks
# between R20 and R21, PCR controls between R29 and R30, DNA before RNA
fastq_order <- function(f) {
  s <- fastq_sample(f)
  pos <- ifelse(grepl("^EB", s), 20.5, ifelse(grepl("^NTC", s), 29.5, suppressWarnings(as.numeric(sub("^R([0-9]+)-.*", "\\1", s)))))
  order(pos, s)
}
fnFs <- list.files(FASTQ_DIR, pattern = "_R1\\.fastq\\.gz$", full.names = TRUE)
fnRs <- list.files(FASTQ_DIR, pattern = "_R2\\.fastq\\.gz$", full.names = TRUE)
fnFs <- fnFs[fastq_order(fnFs)]
fnRs <- fnRs[fastq_order(fnRs)]
message(sprintf("[%s] Found %d R1 files and %d R2 files", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), length(fnFs), length(fnRs)))

sample.names.fwd <- fastq_sample(fnFs)
sample.names.rev <- fastq_sample(fnRs)

# Keep only samples containing DNA or RNA
S_mask_fwd <- grepl("DNA|RNA", sample.names.fwd, ignore.case = TRUE)
S_mask_rev <- grepl("DNA|RNA", sample.names.rev, ignore.case = TRUE)
fnFs <- fnFs[S_mask_fwd]
fnRs <- fnRs[S_mask_rev]
sample.names.fwd <- sample.names.fwd[S_mask_fwd]
sample.names.rev <- sample.names.rev[S_mask_rev]
message(sprintf("[%s] After DNA/RNA filter: %d R1 files and %d R2 files", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), length(fnFs), length(fnRs)))

if (!identical(sample.names.fwd, sample.names.rev)) stop("R1/R2 sample names do not match! Check file naming.")
sample.names <- sample.names.fwd

cat("\n========================================\n")
cat("Filtering empty/low-read samples\n")
cat("========================================\n")

excluded_list <- list()
keep_mask <- rep(TRUE, length(sample.names))

for (i in seq_along(sample.names)) {
  fn <- fnFs[i]
  
  if (grepl("^Undetermined", sample.names[i])) {
    excluded_list <- c(excluded_list, list(data.frame(sample = sample.names[i], reason = "undetermined", stringsAsFactors = FALSE)))
    keep_mask[i] <- FALSE
    next
  }
  
  if (any(sapply(MANUAL_EXCLUDE_PATTERNS, function(p) grepl(p, sample.names[i], fixed = TRUE)))) {
    excluded_list <- c(excluded_list, list(data.frame(sample = sample.names[i], reason = "manual exclusion", stringsAsFactors = FALSE)))
    keep_mask[i] <- FALSE
    next
  }
  
  if (file.info(fn)$size < 1024) {
    excluded_list <- c(excluded_list, list(data.frame(sample = sample.names[i], reason = "empty (<1KB)", stringsAsFactors = FALSE)))
    keep_mask[i] <- FALSE
    next
  }
  
  if (Sys.info()["sysname"] == "Darwin") {
    lines_cmd <- sprintf("gunzip -c '%s' | wc -l", fn)
  } else {
    lines_cmd <- sprintf("zcat '%s' | wc -l", fn)
  }
  n_lines <- tryCatch(as.numeric(system(lines_cmd, intern = TRUE)), error = function(e) NA)
  
  if (is.na(n_lines)) {
    excluded_list <- c(excluded_list, list(data.frame(sample = sample.names[i], reason = "corrupted/unreadable", stringsAsFactors = FALSE)))
    keep_mask[i] <- FALSE
    next
  }
  
  if (n_lines / 4 < MIN_READS) {   # applies to controls too
    excluded_list <- c(excluded_list, list(data.frame(sample = sample.names[i],
                                                      reason = sprintf("below MIN_READS (%d < %d)", as.integer(n_lines / 4), MIN_READS), stringsAsFactors = FALSE)))
    keep_mask[i] <- FALSE
  }
}

excluded <- if (length(excluded_list) > 0) do.call(rbind, excluded_list) else
  data.frame(sample = character(), reason = character(), stringsAsFactors = FALSE)

excl_path <- file.path(TABLES_DIR, "excluded_samples.txt")
write.table(excluded, excl_path, sep = "\t", quote = FALSE, row.names = FALSE)
message(sprintf("[%s] Excluded %d samples. Kept %d. Log: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), nrow(excluded), sum(keep_mask), excl_path))

fnFs         <- fnFs[keep_mask]
fnRs         <- fnRs[keep_mask]
sample.names <- sample.names[keep_mask]

cat("\n========================================\n")
cat("Checking cutadapt availability\n")
cat("========================================\n")

cutadapt_path <- Sys.which("cutadapt")
if (cutadapt_path == "") {
  for (p in c("/opt/homebrew/bin/cutadapt", "/usr/local/bin/cutadapt", "/usr/bin/cutadapt",
              "~/.local/bin/cutadapt", "~/micromamba/bin/cutadapt",
              "~/anaconda3/bin/cutadapt", "~/miniconda3/bin/cutadapt")) {
    p_expanded <- path.expand(p)
    if (file.exists(p_expanded)) { cutadapt_path <- p_expanded; break }
  }
}
if (cutadapt_path == "") stop("cutadapt not found. Install with: pip install cutadapt")
message(sprintf("[%s] cutadapt: %s (%s)", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), cutadapt_path,
                system(sprintf("%s --version", cutadapt_path), intern = TRUE)[1]))

# ================================================================================
# PHASE 2: SAMPLE METADATA
# ================================================================================

cat("\n========================================\n")
cat("Generating sample metadata\n")
cat("========================================\n")

samdf <- data.frame(
  sample_id     = sample.names,
  sample_group  = character(length(sample.names)),
  original_name = sample.names,
  stringsAsFactors = FALSE
)

for (i in seq_len(nrow(samdf))) {
  name <- samdf$original_name[i]
  
  # 1. Catch controls first so they get their own group in plots
  if (grepl("^(EB|NTC)[0-9]", name)) {
    samdf$sample_group[i] <- "Control"
  } 
  # 2. Then assign real samples to DNA or RNA
  else if (grepl("DNA", name, ignore.case = TRUE)) {
    samdf$sample_group[i] <- "DNA"
  } 
  else if (grepl("RNA", name, ignore.case = TRUE)) {
    samdf$sample_group[i] <- "RNA"
  } 
  else {
    samdf$sample_group[i] <- "other" # Fallback
  }
}

# Generate the boolean flags needed specifically for the decontam step
samdf$is_neg_izol <- grepl("^EB[0-9]", samdf$original_name)    # extraction blanks
samdf$is_neg_voda <- grepl("^NTC[0-9]", samdf$original_name)   # PCR no-template controls
samdf$is_neg_control <- samdf$is_neg_izol | samdf$is_neg_voda

message(sprintf("[%s] Extraction blanks: %d | PCR no-template controls: %d",
                format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                sum(samdf$is_neg_izol), sum(samdf$is_neg_voda)))

rownames(samdf) <- samdf$sample_id
message(sprintf("[%s] Sample metadata generated for %d samples", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), nrow(samdf)))
print(table(samdf$sample_group))

# ================================================================================
# PHASE 3: PRIMER REMOVAL WITH CUTADAPT
# ================================================================================

cat("\n========================================\n")
cat("Generating raw quality profiles (Pre-Cutadapt)\n")
cat("========================================\n")

# Sample up to 5 files to aggregate for a representative profile
n_samples_qc_raw <- min(5, length(fnFs))
qc_indices_raw   <- seq(1, length(fnFs), length.out = n_samples_qc_raw)

# Plot Forward raw reads
p_qc_raw_fwd <- plotQualityProfile(fnFs[qc_indices_raw], aggregate = TRUE)
ggsave(file.path(PLOTS_DIR, "quality_profiles_raw_F.png"), p_qc_raw_fwd, width = 10, height = 7)

# Plot Reverse raw reads
p_qc_raw_rev <- plotQualityProfile(fnRs[qc_indices_raw], aggregate = TRUE)
ggsave(file.path(PLOTS_DIR, "quality_profiles_raw_R.png"), p_qc_raw_rev, width = 10, height = 7)

message(sprintf("[%s] Saved pre-cutadapt quality profiles", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

cat("\n========================================\n")
cat("Removing primers with cutadapt\n")
cat("========================================\n")

CUTADAPT_DIR <- file.path(FILTERED_DIR, "cutadapt")
dir.create(CUTADAPT_DIR, recursive = TRUE, showWarnings = FALSE)

fnFs.cut <- file.path(CUTADAPT_DIR, basename(fnFs))
fnRs.cut <- file.path(CUTADAPT_DIR, basename(fnRs))

FWD.RC <- dada2:::rc(FWD_PRIMER)
REV.RC <- dada2:::rc(REV_PRIMER)

R1.flags     <- c("-g", FWD_PRIMER, "-a", REV.RC)
R2.flags     <- c("-G", REV_PRIMER, "-A", FWD.RC)
common.flags <- c("-n", "2", "--minimum-length", "50", "--cores", "0",
                  "--json", file.path(CUTADAPT_DIR, paste0(sample.names[i],
                                                           "_cutadapt.json")))

failed_cutadapt <- character()
for (i in seq_along(fnFs)) {
  tryCatch({
    args   <- c(R1.flags, R2.flags, common.flags, "-o", fnFs.cut[i], "-p", fnRs.cut[i], fnFs[i], fnRs[i])
    result <- system2(cutadapt_path, args = args, stdout = TRUE, stderr = TRUE)
    writeLines(result, file.path(CUTADAPT_DIR, paste0(sample.names[i], "_cutadapt.log")))
    status <- attr(result, "status")
    if (!is.null(status) && status != 0) {
      warning(sprintf("cutadapt status %d for sample '%s'", status, basename(fnFs[i])))
      failed_cutadapt <- c(failed_cutadapt, basename(fnFs[i]))
    }
  }, error = function(e) {
    warning(sprintf("cutadapt failed for '%s': %s", basename(fnFs[i]), e$message))
    failed_cutadapt <<- c(failed_cutadapt, basename(fnFs[i]))
  })
  if (i %% 10 == 0 || i == length(fnFs))
    message(sprintf("[%s] cutadapt: %d/%d samples", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), i, length(fnFs)))
}

missing_cut <- c(fnFs.cut, fnRs.cut)[!file.exists(c(fnFs.cut, fnRs.cut))]
if (length(missing_cut) > 0) stop(sprintf("cutadapt missing outputs: %s", paste(basename(missing_cut), collapse = ", ")))

names(fnFs.cut) <- sample.names
names(fnRs.cut) <- sample.names

cat("\n========================================\n")
cat("Summarizing cutadapt trimming statistics\n")
cat("========================================\n")

cutadapt_json_files <- list.files(CUTADAPT_DIR, pattern = "_cutadapt\\.json$", full.names = TRUE)

cutadapt_summary <- do.call(rbind, lapply(cutadapt_json_files, function(f) {
  j <- fromJSON(f)
  data.frame(
    sample = gsub("_cutadapt\\.json$", "", basename(f)),
    reads_total = j$read_counts$input,
    reads_with_adapter_r1 = j$read_counts$read1_with_adapter,
    reads_with_adapter_r2 = j$read_counts$read2_with_adapter,
    pct_with_adapter_r1 = round(j$read_counts$read1_with_adapter / j$read_counts$input * 100, 1),
    reads_output = j$read_counts$output
  )
}))

write.csv(cutadapt_summary, file.path(TABLES_DIR, "cutadapt_trimming_report.csv"), row.names = FALSE)
message(sprintf("[%s] Mean %% reads with primer found (R1): %.1f%%",
                format(Sys.time(), "%Y-%m-%d %H:%M:%S"), mean(cutadapt_summary$pct_with_adapter_r1)))

p_cutadapt <- ggplot(cutadapt_summary, aes(x = reorder(sample, pct_with_adapter_r1), y = pct_with_adapter_r1)) +
  geom_col(fill = "steelblue") +
  geom_hline(yintercept = 50, linetype = 2, color = "red") +
  coord_flip() +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 6)) +
  labs(title = "Primer detection rate per sample (R1)",
       x = NULL, y = "% reads with primer found")

n_samp_cut <- nrow(cutadapt_summary)
ggsave(file.path(PLOTS_DIR, "cutadapt_primer_detection.png"), p_cutadapt,
       width = 10, height = max(6, n_samp_cut * 0.15), dpi = 300, limitsize = FALSE)
message(sprintf("[%s] Saved cutadapt primer detection plot", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

low_primer_samples <- cutadapt_summary$sample[cutadapt_summary$pct_with_adapter_r1 < 50]
if (length(low_primer_samples) > 0) {
  warning(sprintf("Low primer detection (<50%%) in %d samples: %s",
                  length(low_primer_samples), paste(low_primer_samples, collapse = ", ")))
}

# ================================================================================
# PHASE 4: QUALITY PROFILING AND TRUNCATION VALIDATION
# ================================================================================

cat("\n========================================\n")
cat("Generating quality profiles (Post-Cutadapt)\n")
cat("========================================\n")

n_samples_qc <- min(5, length(fnFs.cut))
qc_indices   <- seq(1, length(fnFs.cut), length.out = n_samples_qc)

# Plot Forward trimmed reads
p_qc_fwd <- plotQualityProfile(fnFs.cut[qc_indices], aggregate = TRUE)
ggsave(file.path(PLOTS_DIR, "quality_profiles_F.png"), p_qc_fwd, width = 10, height = 7)

# Plot Reverse trimmed reads
p_qc_rev <- plotQualityProfile(fnRs.cut[qc_indices], aggregate = TRUE)
ggsave(file.path(PLOTS_DIR, "quality_profiles_R.png"), p_qc_rev, width = 10, height = 7)

message(sprintf("[%s] Saved post-cutadapt quality profiles", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

cat("\n========================================\n")
cat("Validating truncation parameters\n")
cat("========================================\n")

amplicon_length <- 292  # V4 with 515F/806R
primer_total    <- 39   # 19 + 20 bp
insert_length   <- amplicon_length - primer_total
required_total  <- insert_length + MIN_OVERLAP  # 253 + 20 = 273
current_total   <- sum(TRUNC_LEN)
overlap         <- current_total - insert_length # 300 - 253 = 47 bp

message(sprintf("[%s] Insert: ~%d bp | TruncLen: F=%d R=%d (total=%d) | Overlap: %d bp",
                format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                insert_length, TRUNC_LEN[1], TRUNC_LEN[2], current_total, overlap))
if (current_total < required_total) stop(sprintf("TRUNC_LEN invalid: total %d < %d required for %d bp overlap.", current_total, required_total, MIN_OVERLAP))
if (overlap < 30) warning(sprintf("Conservative overlap: %d bp (<30 bp recommended)", overlap))

# ================================================================================
# PHASE 5: DADA2 CORE PIPELINE
# ================================================================================

# Initialize read tracking
track <- data.frame(
  sample    = sample.names,
  input     = 0, filtered  = 0,
  denoisedF = 0, denoisedR = 0,
  merged    = 0, nonchim   = 0,
  stringsAsFactors = FALSE
)
rownames(track) <- sample.names

# --- Step 1: filterAndTrim ---
cat("\n========================================\n")
cat("Step 1: filterAndTrim\n")
cat("========================================\n")

filtFs <- file.path(FILTERED_DIR, paste0(basename(fnFs.cut), ".filt.gz"))
filtRs <- file.path(FILTERED_DIR, paste0(basename(fnRs.cut), ".filt.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names

out <- filterAndTrim(fnFs.cut, filtFs, fnRs.cut, filtRs,
                     truncLen  = TRUNC_LEN,
                     maxN      = 0,
                     maxEE     = MAX_EE,
                     truncQ    = TRUNC_Q,
                     rm.phix   = TRUE,
                     compress  = TRUE,
                     multithread = 7)

message(sprintf("[%s] filterAndTrim: %d samples processed", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), nrow(out)))
zero_out <- rownames(out)[out[, "reads.out"] == 0]
if (length(zero_out) > 0) warning(sprintf("Zero reads after filter for: %s", paste(zero_out, collapse = ", ")))

for (s in rownames(out)) {
  sname <- fastq_sample(s)
  if (sname %in% track$sample) {
    track[sname, "input"]    <- out[s, "reads.in"]
    track[sname, "filtered"] <- out[s, "reads.out"]
  }
}

# --- Step 2: learnErrors ---
cat("\n========================================\n")
cat("Step 2: learnErrors\n")
cat("========================================\n")

set.seed(42)
errF <- learnErrors(filtFs, nbases = 1e8, multithread = 7, randomize = TRUE)
errR <- learnErrors(filtRs, nbases = 1e8, multithread = 7, randomize = TRUE)

saveRDS(errF, file.path(FILTERED_DIR, "errF.rds"))
saveRDS(errR, file.path(FILTERED_DIR, "errR.rds"))
ggsave(file.path(PLOTS_DIR, "error_rates_forward.png"),  plotErrors(errF, nominalQ = TRUE), width = 10, height = 7, dpi = 300)
ggsave(file.path(PLOTS_DIR, "error_rates_reverse.png"),  plotErrors(errR, nominalQ = TRUE), width = 10, height = 7, dpi = 300)
message(sprintf("[%s] Error models saved", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

# --- Step 3: dada denoising ---
cat("\n========================================\n")
cat("Step 3: dada denoising\n")
cat("========================================\n")

dadaFs <- dada(filtFs, err = errF, multithread = 7, pool = "pseudo")
dadaRs <- dada(filtRs, err = errR, multithread = 7, pool = "pseudo")

denoisedF_counts <- vapply(dadaFs, function(x) sum(x$denoised), FUN.VALUE = numeric(1))
denoisedR_counts <- vapply(dadaRs, function(x) sum(x$denoised), FUN.VALUE = numeric(1))
for (s in names(denoisedF_counts)) {
  if (s %in% track$sample) {
    track[s, "denoisedF"] <- denoisedF_counts[s]
    track[s, "denoisedR"] <- denoisedR_counts[s]
  }
}

# --- Step 4: mergePairs ---
cat("\n========================================\n")
cat("Step 4: mergePairs\n")
cat("========================================\n")

mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose = TRUE)

merged_counts <- vapply(mergers, function(x) sum(x$abundance), FUN.VALUE = numeric(1))
for (s in names(merged_counts)) {
  if (s %in% track$sample) track[s, "merged"] <- merged_counts[s]
}

merge_rate <- ifelse(sum(denoisedF_counts) > 0, sum(merged_counts) / sum(denoisedF_counts) * 100, NA)
message(sprintf("[%s] Merge rate: %.1f%%", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), merge_rate))
if (!is.na(merge_rate) && merge_rate < 50) warning("Low merge rate (<50%) — check truncLen/overlap settings")

# --- Step 5: makeSequenceTable ---
cat("\n========================================\n")
cat("Step 5: makeSequenceTable\n")
cat("========================================\n")

seqtab <- makeSequenceTable(mergers)
message(sprintf("[%s] Sequence table: %d samples x %d ASVs", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), nrow(seqtab), ncol(seqtab)))

# --- Step 6: removeBimeraDenovo ---
cat("\n========================================\n")
cat("Step 6: removeBimeraDenovo\n")
cat("========================================\n")

seqtab.nochim <- removeBimeraDenovo(seqtab, method = "consensus", minFoldParentOverAbundance = 4, multithread = 7, verbose = TRUE)

nonchim_counts <- rowSums(seqtab.nochim)
for (s in names(nonchim_counts)) {
  if (s %in% track$sample) track[s, "nonchim"] <- nonchim_counts[s]
}

chimera_rate <- ifelse(sum(merged_counts) > 0, (1 - sum(nonchim_counts) / sum(merged_counts)) * 100, NA)
message(sprintf("[%s] Chimera rate: %.1f%%", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), chimera_rate))
if (!is.na(chimera_rate) && chimera_rate > 25) warning("High chimera rate (>25%) — possible primer contamination")

# --- Diagnostic: inspect length distribution before filtering ---
len_dist <- table(nchar(colnames(seqtab.nochim)))
print(len_dist)

len_df <- data.frame(
  length    = as.integer(names(len_dist)),
  n_asvs    = as.integer(len_dist)
)
p_len <- ggplot(len_df, aes(x = length, y = n_asvs)) +
  geom_col() +
  theme_minimal() +
  labs(title = "ASV length distribution (post-merge, pre-length-filter)",
       x = "Merged sequence length (bp)", y = "Number of ASVs")
ggsave(file.path(PLOTS_DIR, "asv_length_distribution.png"), p_len, width = 10, height = 6)

# Save the unfiltered table so you don't lose it
saveRDS(seqtab.nochim, file.path(TABLES_DIR, "seqtab_nochim_prelenfilter.rds"))

# --- Step 7: V4 length filter (split in-range vs outliers) ---
cat("\n========================================\n")
cat("Step 7: V4 length filter\n")
cat("========================================\n")

asv_lens  <- nchar(colnames(seqtab.nochim))
V4_mask <- asv_lens >= V4_MIN_LEN & asv_lens <= V4_MAX_LEN

seqtab.inrange  <- seqtab.nochim[, V4_mask, drop = FALSE]
seqtab.outliers <- seqtab.nochim[, !V4_mask, drop = FALSE]

message(sprintf("[%s] In-range: %d ASVs (%d reads) | Outliers: %d ASVs (%d reads)",
                format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                ncol(seqtab.inrange), sum(seqtab.inrange),
                ncol(seqtab.outliers), sum(seqtab.outliers)))

saveRDS(seqtab.inrange,  file.path(TABLES_DIR, "seqtab_nochim_inrange.rds"))
saveRDS(seqtab.outliers, file.path(TABLES_DIR, "seqtab_nochim_outliers.rds"))

len_split_df <- data.frame(
  length = asv_lens,
  status = ifelse(V4_mask, "in-range", "outlier")
)
len_split_summary <- as.data.frame(table(len_split_df$length, len_split_df$status))
names(len_split_summary) <- c("length", "status", "n_asvs")
len_split_summary$length <- as.integer(as.character(len_split_summary$length))

p_len_split <- ggplot(len_split_summary, aes(x = length, y = n_asvs, fill = status)) +
  geom_col() +
  geom_vline(xintercept = c(V4_MIN_LEN, V4_MAX_LEN), linetype = 2, color = "red") +
  theme_minimal() +
  scale_fill_manual(values = c("in-range" = "steelblue", "outlier" = "tomato")) +
  labs(title = "ASV length distribution: in-range vs outliers",
       x = "Merged sequence length (bp)", y = "Number of ASVs", fill = "Status")
ggsave(file.path(PLOTS_DIR, "asv_length_distribution_split.png"), p_len_split,
       width = 10, height = 6)

# Downstream phases continue with in-range ASVs only
seqtab.nochim <- seqtab.inrange

# ================================================================================
# PHASE 6: TAXONOMY ASSIGNMENT
# ================================================================================

cat("\n========================================\n")
cat("Assigning taxonomy — Silva 138.2\n")
cat("========================================\n")

tax_silva <- assignTaxonomy(seqtab.nochim, db_paths$silva, multithread = 7, minBoot = MIN_BOOT, tryRC = TRUE)
tax_silva <- addSpecies(tax_silva, db_paths$silva_species, allowMultiple = TRUE)

n_genus_s   <- sum(!is.na(tax_silva[, "Genus"]))
n_species_s <- sum(!is.na(tax_silva[, "Species"]))
n_asv       <- ncol(seqtab.nochim)
message(sprintf("[%s] Silva genus: %d/%d (%.1f%%)  species: %d/%d (%.1f%%)",
                format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                n_genus_s, n_asv, n_genus_s/n_asv*100,
                n_species_s, n_asv, n_species_s/n_asv*100))

cat("\n========================================\n")
cat("Assigning taxonomy — GreenGenes2 2024.09\n")
cat("========================================\n")

tax_gg2   <- assignTaxonomy(seqtab.nochim, db_paths$gg2, multithread = 7, minBoot = MIN_BOOT, tryRC = TRUE)
n_genus_g <- sum(!is.na(tax_gg2[, "Genus"]))
message(sprintf("[%s] GreenGenes2 genus: %d/%d (%.1f%%)",
                format(Sys.time(), "%Y-%m-%d %H:%M:%S"), n_genus_g, n_asv, n_genus_g/n_asv*100))

# Orientation checks
bact_pct_silva <- mean(tax_silva[, "Kingdom"] == "Bacteria", na.rm = TRUE)
bact_pct_gg2   <- mean(tax_gg2[,   "Kingdom"] == "Bacteria", na.rm = TRUE)
message(sprintf("[%s] Bacteria%%: Silva=%.1f%%  GG2=%.1f%%", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), bact_pct_silva*100, bact_pct_gg2*100))
if (bact_pct_silva < 0.5) warning("Silva: <50%% Bacteria — possible orientation mismatch")
if (bact_pct_gg2   < 0.5) warning("GG2:   <50%% Bacteria — possible orientation mismatch")

# ================================================================================
# PHASE 6b: CONTAMINANT REMOVAL (Chloroplast / Mitochondria)
# ================================================================================

cat("\n========================================\n")
cat("Removing contaminant ASVs\n")
cat("========================================\n")

keep_asvs <- rep(TRUE, ncol(seqtab.nochim))

if ("Order" %in% colnames(tax_silva)) {
  chloro_mask <- !is.na(tax_silva[, "Order"]) & tax_silva[, "Order"] == "Chloroplast"
  if (any(chloro_mask)) {
    keep_asvs <- keep_asvs & !chloro_mask
    message(sprintf("[%s] Removed %d Chloroplast ASVs", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), sum(chloro_mask)))
  }
}

if ("Family" %in% colnames(tax_silva)) {
  mito_mask <- !is.na(tax_silva[, "Family"]) & tax_silva[, "Family"] == "Mitochondria"
  if (any(mito_mask)) {
    keep_asvs <- keep_asvs & !mito_mask
    message(sprintf("[%s] Removed %d Mitochondria ASVs", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), sum(mito_mask)))
  }
}

reads_before <- sum(seqtab.nochim)
seqtab.clean <- seqtab.nochim[, keep_asvs, drop = FALSE]
tax_silva.clean <- tax_silva[keep_asvs, , drop = FALSE]
tax_gg2.clean   <- tax_gg2[keep_asvs,   , drop = FALSE]
reads_after  <- sum(seqtab.clean)
message(sprintf("[%s] Contaminant removal: %d ASVs removed. Reads: %d → %d",
                format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                sum(!keep_asvs), reads_before, reads_after))

# ================================================================================
# TAXONOMY AGREEMENT REPORT + PLOT — Silva vs GG2 unique taxa per rank
# ================================================================================

tax_ranks <- c("Phylum", "Class", "Order", "Family", "Genus", "Species")

tax_silva <- tax_silva.clean
tax_gg2   <- tax_gg2.clean
n_asv     <- ncol(seqtab.clean)

count_unique_taxa <- function(tax_table, rank) {
  if (!(rank %in% colnames(tax_table))) return(NA_integer_)
  length(unique(na.omit(tax_table[, rank])))
}

agreement_report <- data.frame(
  rank = tax_ranks,
  silva_classified_pct = sapply(tax_ranks, function(r) {
    if (r %in% colnames(tax_silva)) round(mean(!is.na(tax_silva[, r])) * 100, 1) else NA
  }),
  gg2_classified_pct = sapply(tax_ranks, function(r) {
    if (r %in% colnames(tax_gg2)) round(mean(!is.na(tax_gg2[, r])) * 100, 1) else NA
  }),
  silva_n_unique = sapply(tax_ranks, function(r) count_unique_taxa(tax_silva, r)),
  gg2_n_unique   = sapply(tax_ranks, function(r) count_unique_taxa(tax_gg2, r))
)

agreement_report$bacteria_pct_silva <- round(bact_pct_silva * 100, 1)
agreement_report$bacteria_pct_gg2   <- round(bact_pct_gg2 * 100, 1)
agreement_report$n_asvs             <- n_asv
agreement_report$run_date           <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")

report_path <- file.path(TABLES_DIR, "taxonomy_agreement_report.csv")
write.csv(agreement_report, report_path, row.names = FALSE)
message(sprintf("[%s] Wrote taxonomy agreement report: %s",
                format(Sys.time(), "%Y-%m-%d %H:%M:%S"), report_path))

# --- Plot: unique taxa per rank, Silva vs GG2, focused on Phylum/Genus/Species ---
plot_ranks <- c("Phylum", "Family", "Genus")
plot_df <- agreement_report[agreement_report$rank %in% plot_ranks, c("rank", "silva_n_unique", "gg2_n_unique")]
plot_df_long <- tidyr::pivot_longer(plot_df, cols = c(silva_n_unique, gg2_n_unique),
                                    names_to = "database", values_to = "n_unique")
plot_df_long$database <- ifelse(plot_df_long$database == "silva_n_unique", "SILVA", "GreenGenes2")
plot_df_long$rank <- factor(plot_df_long$rank, levels = plot_ranks)

p_db_compare <- ggplot(plot_df_long, aes(x = rank, y = n_unique, fill = database)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  geom_text(aes(label = n_unique), position = position_dodge(width = 0.7),
            vjust = -0.4, size = 3.5) +
  theme_minimal() +
  scale_fill_manual(values = c("SILVA" = "steelblue", "GreenGenes2" = "darkorange")) +
  labs(title = "Unique taxa recovered: SILVA vs GreenGenes2",
       x = NULL, y = "Number of unique taxa", fill = "Database")

ggsave(file.path(PLOTS_DIR, "taxonomy_database_comparison.png"), p_db_compare,
       width = 8, height = 6, dpi = 300)
message(sprintf("[%s] Saved database comparison plot", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

# ================================================================================
# PHASE 7: PHYLOSEQ AND PLOTS
# ================================================================================

cat("\n========================================\n")
cat("Building phyloseq objects\n")
cat("========================================\n")

ps_silva <- phyloseq(
  otu_table(seqtab.clean, taxa_are_rows = FALSE),
  sample_data(samdf),
  tax_table(tax_silva.clean)
)

cat("\n========================================\n")
cat("Continuing building phyloseq objects\n")
cat("========================================\n")

dna_silva <- Biostrings::DNAStringSet(taxa_names(ps_silva))
names(dna_silva) <- taxa_names(ps_silva)
ps_silva <- merge_phyloseq(ps_silva, dna_silva)
taxa_names(ps_silva) <- paste0("ASV", seq(ntaxa(ps_silva)))

ps_gg2 <- phyloseq(
  otu_table(seqtab.clean, taxa_are_rows = FALSE),
  sample_data(samdf),
  tax_table(tax_gg2.clean)
)
dna_gg2 <- Biostrings::DNAStringSet(taxa_names(ps_gg2))
names(dna_gg2) <- taxa_names(ps_gg2)
ps_gg2 <- merge_phyloseq(ps_gg2, dna_gg2)
taxa_names(ps_gg2) <- paste0("ASV", seq(ntaxa(ps_gg2)))

# ================================================================================
# PHASE 7b: DECONTAM (extraction vs PCR blanks)
# ================================================================================
# Contaminants are scored on the rectal swabs + controls.
# Prevalence method, threshold 0.1, separately against extraction (EB) and PCR
# (NTC) blanks; an ASV flagged by either is removed from both taxonomies. Done after
# ASV numbering, so the IDs match the pre-decontam objects saved below. Controls stay in
# the saved objects (downstream scripts drop them); ASVs left with no reads are pruned.
cat("\n========================================\n")
cat("decontam\n")
cat("========================================\n")

DECONTAM_DIR <- file.path(RESULTS_DIR, "decontam")
dir.create(file.path(PHYLOSEQ_DIR, "pre_decontam"), recursive = TRUE, showWarnings = FALSE)
dir.create(DECONTAM_DIR, showWarnings = FALSE)
saveRDS(ps_silva, file.path(PHYLOSEQ_DIR, "pre_decontam", "phyloseq_silva.rds"))
saveRDS(ps_gg2,   file.path(PHYLOSEQ_DIR, "pre_decontam", "phyloseq_gg2.rds"))

neg_izol <- grepl("^EB[0-9]",  sample_names(ps_silva))   # extraction blanks
neg_voda <- grepl("^NTC[0-9]", sample_names(ps_silva))   # PCR no-template controls
contam_izol <- isContaminant(ps_silva, method = "prevalence", neg = neg_izol, threshold = 0.1)
contam_voda <- isContaminant(ps_silva, method = "prevalence", neg = neg_voda, threshold = 0.1)

cnt <- as(otu_table(ps_silva), "matrix"); if (taxa_are_rows(ps_silva)) cnt <- t(cnt)
is_ctrl <- neg_izol | neg_voda
contam_combined <- data.frame(
  ASV_ID = taxa_names(ps_silva),
  Genus  = as.character(tax_table(ps_silva)[, "Genus"]),
  Family = as.character(tax_table(ps_silva)[, "Family"]),
  contaminant_izol = contam_izol$contaminant, p_izol = contam_izol$p,
  contaminant_voda = contam_voda$contaminant, p_voda = contam_voda$p,
  n_samples_present  = colSums(cnt[!is_ctrl, , drop = FALSE] > 0),
  n_controls_present = colSums(cnt[is_ctrl, , drop = FALSE] > 0),
  reads_samples      = colSums(cnt[!is_ctrl, , drop = FALSE])
)
contam_combined$contaminant_any <- contam_combined$contaminant_izol | contam_combined$contaminant_voda
write.csv(contam_combined, file.path(DECONTAM_DIR, "decontam_results_SDonly.csv"), row.names = FALSE)
write.csv(subset(contam_combined, contaminant_any), file.path(DECONTAM_DIR, "decontam_removed_asvs_SDonly.csv"), row.names = FALSE)
message(sprintf("[%s] Flagged: %d (extraction) | %d (PCR) | %d (either)",
                format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                sum(contam_combined$contaminant_izol, na.rm = TRUE),
                sum(contam_combined$contaminant_voda, na.rm = TRUE),
                sum(contam_combined$contaminant_any, na.rm = TRUE)))

p_decontam <- ggplot(contam_combined, aes(x = p_izol, y = p_voda, color = contaminant_any)) +
  geom_point(alpha = 0.6) +
  geom_hline(yintercept = 0.1, linetype = 2, color = "grey40") +
  geom_vline(xintercept = 0.1, linetype = 2, color = "grey40") +
  theme_minimal() +
  labs(title = "decontam scores: extraction (EB) vs PCR (NTC) controls",
       x = "Contaminant score vs EB", y = "Contaminant score vs NTC", color = "Flagged (either)")
ggsave(file.path(PLOTS_DIR, "decontam_score_comparison.png"), p_decontam, width = 8, height = 7)

contam_ids <- contam_combined$ASV_ID[contam_combined$contaminant_any]
ps_silva <- prune_taxa(!taxa_names(ps_silva) %in% contam_ids, ps_silva)
ps_silva <- prune_taxa(taxa_sums(ps_silva) > 0, ps_silva)
ps_gg2   <- prune_taxa(taxa_names(ps_silva), ps_gg2)
message(sprintf("[%s] Post-decontam: %d samples, %d ASVs",
                format(Sys.time(), "%Y-%m-%d %H:%M:%S"), nsamples(ps_silva), ntaxa(ps_silva)))

saveRDS(ps_silva, file.path(PHYLOSEQ_DIR, "phyloseq_silva.rds"))
saveRDS(ps_gg2,   file.path(PHYLOSEQ_DIR, "phyloseq_gg2.rds"))

message(sprintf("[%s] Phyloseq built: %d samples, %d ASVs",
                format(Sys.time(), "%Y-%m-%d %H:%M:%S"), nsamples(ps_silva), ntaxa(ps_silva)))

# --- Alpha diversity ---
cat("\n========================================\n")
cat("Plotting alpha diversity\n")
cat("========================================\n")

alpha_div <- estimate_richness(ps_silva, measures = c("Shannon", "Simpson"))
alpha_div$sample_group <- sample_data(ps_silva)$sample_group

p_shannon <- ggplot(alpha_div, aes(x = sample_group, y = Shannon, fill = sample_group)) +
  geom_boxplot() + geom_jitter(width = 0.2, alpha = 0.5) +
  stat_compare_means(method = "kruskal.test", label.y.npc = "top", label.x.npc = "center") +
  theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Alpha Diversity (Shannon)", x = "Sample Group", y = "Shannon Index")

p_simpson <- ggplot(alpha_div, aes(x = sample_group, y = Simpson, fill = sample_group)) +
  geom_boxplot() + geom_jitter(width = 0.2, alpha = 0.5) +
  stat_compare_means(method = "kruskal.test", label.y.npc = "top", label.x.npc = "center") +
  theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Alpha Diversity (Simpson)", x = "Sample Group", y = "Simpson Index")

ggsave(file.path(PLOTS_DIR, "alpha_diversity_shannon.png"), p_shannon, width = 10, height = 5, dpi = 300)
ggsave(file.path(PLOTS_DIR, "alpha_diversity_simpson.png"), p_simpson, width = 10, height = 5, dpi = 300)

# --- Beta diversity (NMDS) ---
cat("\n========================================\n")
cat("Plotting beta diversity (NMDS)\n")
cat("========================================\n")

ps.prop_beta <- transform_sample_counts(prune_samples(sample_sums(ps_silva) > 0, ps_silva), function(x) x / sum(x))
ord_nmds     <- ordinate(ps.prop_beta, method = "NMDS", distance = "bray")

# Extract ordination coordinates and flag per-group outliers via Mahalanobis distance
ord_data_nmds <- plot_ordination(ps.prop_beta, ord_nmds, color = "sample_group", justDF = TRUE)
ord_data_nmds <- ord_data_nmds |>
  dplyr::group_by(sample_group) |>
  dplyr::mutate(
    mah_dist   = mahalanobis(
      cbind(NMDS1, NMDS2),
      colMeans(cbind(NMDS1, NMDS2)),
      cov(cbind(NMDS1, NMDS2))
    ),
    is_outlier = pchisq(mah_dist, df = 2, lower.tail = FALSE) < 0.40
  ) |>
  dplyr::ungroup()

nmds_outliers <- dplyr::filter(ord_data_nmds, is_outlier)

set.seed(1)
permanova_nmds <- adonis2(phyloseq::distance(ps.prop_beta, method = "bray") ~ sample_group,
                           data = data.frame(sample_data(ps.prop_beta)))

p_nmds <- plot_ordination(ps.prop_beta, ord_nmds, color = "sample_group") +
  geom_point(size = 4) +
  stat_ellipse(type = "t", linetype = 2) +
  geom_label_repel(
    data        = nmds_outliers,
    aes(x = NMDS1, y = NMDS2, label = sample_id, color = sample_group),
    show.legend = FALSE,
    size        = 3,
    max.overlaps = Inf
  ) +
  theme_minimal() +
  labs(title = "Beta Diversity (NMDS Bray-Curtis)", color = "Sample Group",
       subtitle = sprintf("PERMANOVA: R² = %.3f, p = %s",
                          permanova_nmds["sample_group", "R2"],
                          ifelse(permanova_nmds["sample_group", "Pr(>F)"] < 0.001, "< 0.001",
                                 sprintf("%.3f", permanova_nmds["sample_group", "Pr(>F)"]))))

message(sprintf("[%s] NMDS outliers flagged: %d samples", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), nrow(nmds_outliers)))
ggsave(file.path(PLOTS_DIR, "beta_diversity.png"), p_nmds, width = 10, height = 7)

# --- PCA (Euclidean) ---
cat("\n========================================\n")
cat("Plotting PCA (Euclidean)\n")
cat("========================================\n")

ps.prop_pca <- transform_sample_counts(prune_samples(sample_sums(ps_silva) > 0, ps_silva), function(x) x / sum(x))
ord_pca     <- ordinate(ps.prop_pca, method = "MDS", distance = "euclidean")

# Extract PCA coordinates and flag per-group outliers via Mahalanobis distance
ord_data_pca <- plot_ordination(ps.prop_pca, ord_pca, color = "sample_group", justDF = TRUE)
ord_data_pca <- ord_data_pca |>
  dplyr::group_by(sample_group) |>
  dplyr::mutate(
    mah_dist   = mahalanobis(
      cbind(Axis.1, Axis.2),
      colMeans(cbind(Axis.1, Axis.2)),
      cov(cbind(Axis.1, Axis.2))
    ),
    is_outlier = pchisq(mah_dist, df = 2, lower.tail = FALSE) < 0.40
  ) |>
  dplyr::ungroup()

pca_outliers <- dplyr::filter(ord_data_pca, is_outlier)

set.seed(1)
permanova_pca <- adonis2(distance(ps.prop_pca, method = "euclidean") ~ sample_group,
                          data = data.frame(sample_data(ps.prop_pca)))

p_pca <- plot_ordination(ps.prop_pca, ord_pca, color = "sample_group") +
  geom_point(size = 4) +
  stat_ellipse(type = "t", linetype = 2) +
  geom_label_repel(
    data        = pca_outliers,
    aes(x = Axis.1, y = Axis.2, label = sample_id, color = sample_group),
    show.legend = FALSE,
    size        = 3,
    max.overlaps = Inf
  ) +
  theme_minimal() +
  labs(title = "PCA — Euclidean on Relative Abundance",
       color = "Sample Group",
       x = sprintf("PC1 [%.1f%%]", ord_pca$values$Relative_eig[1] * 100),
       y = sprintf("PC2 [%.1f%%]", ord_pca$values$Relative_eig[2] * 100),
       subtitle = sprintf("PERMANOVA: R² = %.3f, p = %s",
                          permanova_pca["sample_group", "R2"],
                          ifelse(permanova_pca["sample_group", "Pr(>F)"] < 0.001, "< 0.001",
                                 sprintf("%.3f", permanova_pca["sample_group", "Pr(>F)"]))))

message(sprintf("[%s] PCA outliers flagged: %d samples", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), nrow(pca_outliers)))
ggsave(file.path(PLOTS_DIR, "pca_euclidean.png"), p_pca, width = 10, height = 7)

# --- Abundance barplot: Silva ---
cat("\n========================================\n")
cat("Plotting abundance barplot (Silva)\n")
cat("========================================\n")

ps_genus_silva     <- tax_glom(ps_silva, taxrank = "Genus")
ps_genus_silva.rel <- transform_sample_counts(ps_genus_silva, function(x) x / sum(x))
df_silva           <- psmelt(ps_genus_silva.rel)
genus_means_silva  <- aggregate(Abundance ~ Genus, data = df_silva, FUN = mean)
top20_silva        <- head(genus_means_silva[order(-genus_means_silva$Abundance), "Genus"], 20)
df_silva_top20     <- df_silva[df_silva$Genus %in% top20_silva, ]

p_bar_silva <- ggplot(df_silva_top20, aes(x = Sample, y = Abundance, fill = Genus)) +
  geom_bar(stat = "identity") +
  facet_wrap(~sample_group, scales = "free_x") +
  theme_minimal() + theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 6)) +
  labs(title = "Top 20 Genera (Silva 138.2)", x = "Sample", y = "Relative Abundance")
ggsave(file.path(PLOTS_DIR, "abundance_barplot_silva.png"), p_bar_silva, width = 14, height = 8)

# --- Abundance barplot: GG2 ---
cat("\n========================================\n")
cat("Plotting abundance barplot (GreenGenes2)\n")
cat("========================================\n")

ps_genus_gg2     <- tax_glom(ps_gg2, taxrank = "Genus")
ps_genus_gg2.rel <- transform_sample_counts(ps_genus_gg2, function(x) x / sum(x))
df_gg2           <- psmelt(ps_genus_gg2.rel)
genus_means_gg2  <- aggregate(Abundance ~ Genus, data = df_gg2, FUN = mean)
top20_gg2        <- head(genus_means_gg2[order(-genus_means_gg2$Abundance), "Genus"], 20)
df_gg2_top20     <- df_gg2[df_gg2$Genus %in% top20_gg2, ]

p_bar_gg2 <- ggplot(df_gg2_top20, aes(x = Sample, y = Abundance, fill = Genus)) +
  geom_bar(stat = "identity") +
  facet_wrap(~sample_group, scales = "free_x") +
  theme_minimal() + theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 6)) +
  labs(title = "Top 20 Genera (GreenGenes2 2024.09)", x = "Sample", y = "Relative Abundance")
ggsave(file.path(PLOTS_DIR, "abundance_barplot_gg2.png"), p_bar_gg2, width = 14, height = 8)

message(sprintf("[%s] All plots saved to %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), PLOTS_DIR))

# ================================================================================
# PHASE 8: EXPORTS
# ================================================================================

cat("\n========================================\n")
cat("Exporting taxonomy tables\n")
cat("========================================\n")

# Merged taxonomy + count CSVs (ASV_ID as key, actual sequence as 2nd column)
tseqtab_silva <- as.data.frame(t(otu_table(ps_silva))) %>% tibble::rownames_to_column(var = "ASV_ID")
tax_df_silva  <- as.data.frame(phyloseq::tax_table(ps_silva)) %>% tibble::rownames_to_column(var = "ASV_ID")
seq_df_silva  <- data.frame(
  ASV_ID   = taxa_names(ps_silva),
  sequence = as.character(phyloseq::refseq(ps_silva)),
  stringsAsFactors = FALSE
)
total_silva <- merge(seq_df_silva, tax_df_silva, by = "ASV_ID")
total_silva <- merge(total_silva, tseqtab_silva, by = "ASV_ID")
write.csv(total_silva, file.path(TABLES_DIR, "total_silva.csv"), row.names = FALSE)

tseqtab_gg2 <- as.data.frame(t(otu_table(ps_gg2))) %>% tibble::rownames_to_column(var = "ASV_ID")
tax_df_gg2  <- as.data.frame(phyloseq::tax_table(ps_gg2)) %>% tibble::rownames_to_column(var = "ASV_ID")
seq_df_gg2  <- data.frame(
  ASV_ID   = taxa_names(ps_gg2),
  sequence = as.character(phyloseq::refseq(ps_gg2)),
  stringsAsFactors = FALSE
)
total_gg2 <- merge(seq_df_gg2, tax_df_gg2, by = "ASV_ID")
total_gg2 <- merge(total_gg2, tseqtab_gg2, by = "ASV_ID")
write.csv(total_gg2, file.path(TABLES_DIR, "total_gg2.csv"), row.names = FALSE)
message(sprintf("[%s] Wrote total_silva.csv and total_gg2.csv", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

cat("\n========================================\n")
cat("Exporting ASV table, FASTA, BIOM\n")
cat("========================================\n")

# ASV table TSV
asv_tab     <- t(seqtab.clean)
asv_ids     <- paste0("ASV", seq_len(nrow(asv_tab)))
rownames(asv_tab) <- asv_ids
asv_tsv_path <- file.path(TABLES_DIR, "asv_table.tsv")
write.table(asv_tab, asv_tsv_path, sep = "\t", quote = FALSE, col.names = NA)
message(sprintf("[%s] Wrote ASV table: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), asv_tsv_path))

# seqtab checkpoint
saveRDS(seqtab.clean, file.path(TABLES_DIR, "seqtab_nochim.rds"))

# FASTA
asv_seqs    <- colnames(seqtab.clean)
fasta_lines <- c(rbind(paste0(">", paste0("ASV", seq_along(asv_seqs))), asv_seqs))
fasta_path  <- file.path(TABLES_DIR, "asv_sequences.fasta")
writeLines(fasta_lines, fasta_path)
message(sprintf("[%s] Wrote FASTA: %s (%d sequences)", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), fasta_path, length(asv_seqs)))

# BIOM
tryCatch({
  biom_obj  <- biomformat::make_biom(data = asv_tab, observation_metadata = as.data.frame(tax_silva.clean))
  biom_path <- file.path(TABLES_DIR, "asv_table.biom")
  biomformat::write_biom(biom_obj, biom_path)
  message(sprintf("[%s] Wrote BIOM: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), biom_path))
}, error = function(e) {
  warning(sprintf("BIOM export failed (non-critical): %s", e$message))
})

# ================================================================================
# PHASE 9: READ TRACKING AND FINAL REPORT
# ================================================================================

cat("\n========================================\n")
cat("Finalizing read tracking\n")
cat("========================================\n")

track$retained_pct <- ifelse(track$input > 0, round(track$nonchim / track$input * 100, 1), 0)
track_path <- file.path(TABLES_DIR, "read_tracking.tsv")
write.table(track, track_path, sep = "\t", quote = FALSE, row.names = FALSE)
message(sprintf("[%s] Wrote read tracking: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), track_path))

cat("\n========================================\n")
cat("DADA2 PIPELINE COMPLETE\n")
cat("========================================\n")

cat(sprintf("Date: %s\n", Sys.time()))
n_excl <- nrow(excluded)
cat(sprintf("Input samples: %d total, %d passed filtering, %d excluded\n",
            length(sample.names) + n_excl, length(sample.names), n_excl))

cat("\nREAD TRACKING SUMMARY:\n")
stages <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
for (stage in stages) {
  vals <- track[[stage]]
  pct  <- round(mean(vals) / mean(track$input) * 100, 1)
  cat(sprintf("  %-12s mean=%8.0f  min=%8.0f  max=%8.0f  (%.1f%%)\n",
              stage, mean(vals), min(vals), max(vals), pct))
}

merge_rate_final   <- ifelse(sum(track$denoisedF) > 0, sum(track$merged) / sum(track$denoisedF) * 100, NA)
chimera_rate_final <- ifelse(sum(track$merged) > 0, (1 - sum(track$nonchim) / sum(track$merged)) * 100, NA)
cat(sprintf("\n  Merge rate:   %.1f%%\n", merge_rate_final))
cat(sprintf("  Chimera rate: %.1f%%\n", chimera_rate_final))
if (!is.na(merge_rate_final)   && merge_rate_final < 50)   cat("  WARNING: Low merge rate (<50%%)\n")
if (!is.na(chimera_rate_final) && chimera_rate_final > 25) cat("  WARNING: High chimera rate (>25%%)\n")

cat("\nTAXONOMY SUMMARY:\n")
for (rank in c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")) {
  if (rank %in% colnames(tax_silva.clean)) {
    cat(sprintf("  Silva  %-10s %.1f%%\n", rank, mean(!is.na(tax_silva.clean[, rank])) * 100))
  }
}
for (rank in c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus")) {
  if (rank %in% colnames(tax_gg2.clean)) {
    cat(sprintf("  GG2    %-10s %.1f%%\n", rank, mean(!is.na(tax_gg2.clean[, rank])) * 100))
  }
}

cat("\nOUTPUT FILES:\n")
for (dir in c(TABLES_DIR, TAXONOMY_DIR, PHYLOSEQ_DIR, PLOTS_DIR)) {
  if (dir.exists(dir)) {
    for (f in list.files(dir, recursive = TRUE, full.names = TRUE)) {
      cat(sprintf("  %-60s %8.1f KB\n", f, file.info(f)$size / 1024))
    }
  }
}

cat("\n========================================\n")
cat("PIPELINE FINISHED SUCCESSFULLY\n")
cat("========================================\n")

