# Specimen choice and DNA- versus rRNA-derived 16S profiling in perioperative colorectal microbiome research

Analysis code for the manuscript of the same title. The scripts take the raw
reads from SRA and produce every result, figure and supplementary table in the
paper, except Supplementary Figure S9 (qPCR Cq values), which was not made with
these scripts.

The study has two independent branches:

| Branch | Specimens | Amplicon | Results folder |
|---|---|---|---|
| Specimen comparison | 100 specimens from 38 patients: colonic biopsies (bC), intraoperative mucosal swabs (sC), preoperative rectal swabs (sR) | 16S V1-V2 | `results_240419/` |
| Template comparison | 32 preoperative rectal swabs, each with a DNA and an RNA-derived (cDNA) library, plus extraction blanks and PCR no-template controls | 16S V4 | `results_250430/` |

The two datasets were sequenced and processed separately, and they share no patients.

## Data

Raw reads are in the NCBI Sequence Read Archive under BioProject
[PRJNAxxxxxx](https://www.ncbi.nlm.nih.gov/bioproject/PRJNAxxxxxx). Put the
FASTQ files in this layout:

```
fastq/
  site_fastq/      bc1_R1.fastq.gz, bc1_R2.fastq.gz, sc1_..., sr1_..., ...
  nucleic_fastq/   dna1_R1.fastq.gz, rna1_R1.fastq.gz, dna_neg_eb1_R1.fastq.gz, ...
```

File names map to the sample IDs used in the paper (Supplementary Table S5):

| File prefix | Sample ID | Meaning |
|---|---|---|
| `bc3` / `sc3` / `sr3` | P03-bC / P03-sC / P03-sR | biopsy / mucosal swab / rectal swab of patient P03 |
| `dna1` / `rna1` | R01-DNA / R01-RNA | DNA and RNA-derived library from the rectal swab of patient R01 |
| `dna_neg_eb1` / `rna_neg_eb1` | EB1-DNA / EB1-RNA | extraction blank 1 |
| `dna_neg_ntc1` / `rna_neg_ntc1` | NTC1-DNA / NTC1-RNA | PCR no-template control 1 |

Patient numbers are independent between the branches: P01 and R01 are different people.

`data/primers.csv` holds the complete primer and sequencing-primer oligonucleotides
(Supplementary Tables S2a and S2b).

## Requirements

- R 4.6.0
- cutadapt 5.2 (found on `PATH` or in the usual conda locations)
- CRAN and Bioconductor packages: dada2 1.40.0, phyloseq 1.56.0, decontam 1.32.0,
  Biostrings, biomformat, vegan 2.7.5, microbiome 1.34.0, DESeq2 1.52.0, ALDEx2 1.44.0,
  ANCOMBC 2.14.0, maaslin3 1.4.0, MicrobiomeStat 1.4 (LinDA), GUniFrac 1.9 (ZicoSeq),
  radEmu 2.3.2.0, lmerTest, coin, permute, dplyr, tidyr, readr, tibble, ggplot2,
  ggpubr, ggrepel, ggsignif, patchwork, circlize, gridGraphics, png, scales,
  flextable, officer, openxlsx2, jsonlite, curl
- fastANCOM 0.0.4 from GitHub (`ZRChao/fastANCOM`)

The read-processing scripts install missing packages themselves. SILVA 138.2 and
Greengenes2 2024.09 training sets are downloaded from Zenodo on the first run.

## Running

Run every script from the repository root. Paths are resolved against the
`PROJECT_ROOT` environment variable, which defaults to the current folder.

```
Rscript scripts/01_reads_site.R
Rscript scripts/01_reads_dnarna.R
Rscript scripts/02_diversity.R
Rscript scripts/02_diversity_distances_dnarna.R
Rscript scripts/03_da.R
DA_PREVALENCE=0    Rscript scripts/03_da.R
DA_PREVALENCE=0.20 Rscript scripts/03_da.R
Rscript scripts/03_da.R levels
Rscript scripts/03_da.R gg2
Rscript scripts/03_da_prevalence_sensitivity.R site
Rscript scripts/03_da_prevalence_sensitivity.R dnarna
Rscript scripts/03_da_method_versions.R site
Rscript scripts/03_da_method_versions.R dnarna
Rscript scripts/03_da_permutation_null.R site
Rscript scripts/03_da_permutation_null.R dnarna
Rscript scripts/04_fig1_diversity.R
Rscript scripts/04_fig2ab_composition_chord.R
Rscript scripts/04_fig2cd_volcano.R
Rscript scripts/04_fig2_composite.R
Rscript scripts/05_supplement_tables.R
Rscript scripts/05_supplement_document.R
```

Each script reads only the outputs of earlier steps, so after a change you rerun
that script and the ones that depend on it. The permutation test is the slowest
step; it saves checkpoints and continues where it stopped if interrupted.
`N_PERM` and `N_WORKERS` set the number of permutations (default 100) and
parallel workers.

## Scripts

| Step | Script | What it does |
|---|---|---|
| 1 | `01_reads_site.R` | cutadapt, DADA2, SILVA and Greengenes2 taxonomy, phyloseq object for the V1-V2 branch. Removes chloroplast, mitochondria and *Acidithiobacillus* ASVs. |
| 1 | `01_reads_dnarna.R` | The same for the V4 branch, plus decontam (prevalence method) against extraction blanks and PCR controls. |
| 2 | `02_diversity.R` | Paired alpha and beta diversity for both branches (functions in `02_diversity_functions.R`). |
| 2 | `02_diversity_distances_dnarna.R` | Within- and between-patient distances in the V4 branch. |
| 3 | `03_da.R` | Genus-level differential abundance with seven methods (LinDA, ALDEx2, DESeq2, fastANCOM, MaAsLin3, ZicoSeq, Wilcoxon), LinDA at phylum and family level, and SILVA versus Greengenes2. |
| 3 | `03_da_prevalence_sensitivity.R` | Consensus results at 0, 10 and 20 % prevalence filters. |
| 3 | `03_da_method_versions.R` | ANCOM, ANCOM-BC, MaAsLin and ZicoSeq variants used by the permutation test. |
| 3 | `03_da_permutation_null.R` | Within-pair label permutation to count false-positive calls per method. |
| 4 | `04_fig1_diversity.R` | Figure 1. |
| 4 | `04_fig2ab_composition_chord.R` | Figure 2A and 2B. |
| 4 | `04_fig2cd_volcano.R` | Figure 2C and 2D. |
| 4 | `04_fig2_composite.R` | Assembles Figure 2 from the saved panels. |
| 5 | `05_supplement_tables.R` | Supplementary tables and figures as CSV and PNG in `study/supplement/`. |
| 5 | `05_supplement_document.R` | Supplementary Word document and Excel workbook in `supplement/`. |

## Supplementary figure numbers

`05_supplement_document.R` numbers the figures in the order of an earlier draft.
The published numbering is:

| Published | Script output |
|---|---|
| Figure S1 to S4 (cross-method concordance) | Figure S5a to S5d |
| Figure S5 (permutation null) | Figure S6 |
| Figure S6 (ASV and read length) | Figure S1 |
| Figure S7 (sequencing depth and rarefaction) | Figure S3 |
| Figure S8 (decontam) | Figure S7 |
| Figure S9 (qPCR) | not produced by these scripts |
| Figure S10 (SILVA versus Greengenes2) | Figure S2a and S2b |
| not in the published supplement | Figure S4 (Aitchison PCA) |

Supplementary table numbers in the script output match the published tables.

## Citation

If you use this code, please cite the paper (citation to be added on publication).

## License

MIT. See LICENSE.
