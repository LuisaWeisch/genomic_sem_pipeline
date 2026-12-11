# Shared genetic architecture of migraine, ischemic stroke and TIA (Genomic SEM)

Code, configuration and results for the report on the shared genetics of
migraine with aura (MA), migraine without aura (MO), ischemic stroke (IS) and
its TOAST subtypes, and transient ischemic attack (TIA). The analyses use LD
score regression (LDSC) and Genomic structural equation modelling
(Genomic SEM), followed by a multivariate GWAS of the selected model and gene
mapping in FUMA/MAGMA.

## Input GWAS (European ancestry)

| Trait | Label | Cases | Controls | Source |
|---|---|---|---|---|
| Migraine with aura | MA | 16,603 | 1,336,517 | Björnsdóttir et al. 2023 |
| Migraine without aura | MO | 11,718 | 1,330,747 | Björnsdóttir et al. 2023 |
| Ischemic stroke | IS | 62,100 | 1,234,808 | Mishra et al. 2022 (GCST90104540) |
| Cardioembolic stroke | CES | 10,804 | 1,234,804 | Mishra et al. 2022 (GCST90104541) |
| Small vessel stroke | SVS | 6,811 | 1,234,808 | Mishra et al. 2022 (GCST90104543) |
| Large artery stroke | LAS | 6,399 | 1,234,808 | Mishra et al. 2022 (GCST90104542) |
| Transient ischemic attack | TIA | 58,976 | 1,273,477 | Hu et al. 2026, stage 1 EUR |

Sample sizes and population prevalences (for the liability scale) are set in
[config/project.yaml](config/project.yaml).

The summary statistics are **not** included in this repository. Download them
from the original publications / GWAS Catalog and place them in `data/raw/`
under the file names given in `config/project.yaml`.

## External tools (not included, used unchanged)

- **LDSC** (munging): <https://github.com/bulik/ldsc>, cloned into `ldsc/`
  and run in a Python 2.7 environment ([envs/environment.yml](envs/environment.yml)).
- **GenomicSEM** R package (v0.0.5, with lavaan 0.6-19, R 4.1.2):
  `devtools::install_github("GenomicSEM/GenomicSEM")`
- Other R packages: `data.table`, `ggplot2`, `qqman`, `yaml`.
- Python 3 packages for preprocessing and figures: see [requirements.txt](requirements.txt).
- Reference files in `data/reference/`: European LD scores (`eur_w_ld_chr/`,
  including `w_hm3.snplist`), regression weights (`wieghts_hm3_no_MHC/`) and
  the 1000 Genomes MAF reference `reference.1000G.maf.0.005.txt`
  (all from the GenomicSEM / LDSC resources).
- FUMA (<https://fuma.ctglab.nl>), SNP2GENE web jobs, for gene mapping and MAGMA.

## Repository layout

```
config/       project.yaml (traits, N, prevalence, reference files)
              gsem*.yaml   (trait set + lavaan models for each Genomic SEM analysis)
envs/         conda environments (ldsc: Python 2.7)
scripts/      all analysis code (run order below)
data/         small intermediate files only: munging logs, LDSC S/V matrices,
              ldsc() logs, Q_SNP check of top SNPs
outputs/      per-model parameter estimates and fit tables (one folder per analysis)
results/      tables and figures used in the report
```

## Pipeline and run order

All scripts are run from the repository root.

### 1. Preprocessing and munging

| Script | What it does |
|---|---|
| `scripts/prepare_tia_ldsc.py` | Adds rsIDs to the TIA GWAS (matched on GRCh37 CHR:BP to the LDSC reference) |
| `scripts/validate.py` | Harmonises column names, rescales MA/MO allele frequencies, adds N from `project.yaml` → `data/preprocessed/` |
| `scripts/run_pipeline.py` | Runs `validate.py` and `ldsc/munge_sumstats.py` (HapMap3 SNPs) → `data/munging/` |
| `scripts/gwas_liftover.ipynb` | Lifts TIA to GRCh38 for the Manhattan plots only |

### 2. Descriptive analysis and LDSC

| Script | Output |
|---|---|
| `scripts/plotting/01_Manhatten.R` | `results/01_manhattan/` (Manhattan plots, λ_GC, shared loci) |
| `scripts/plotting/02_ldsc_regression_plot.R` | `results/02_ldsc/` (binned χ² vs LD score) |
| `scripts/ldsc_all_traits.R` | `data/gsem/all_traits/` (multivariate LDSC on all traits) |
| `scripts/ldsc_summary.R data/gsem/all_traits/ldsc_output_all_traits.rds results/ldsc_all_traits` | h², r_g heatmap, eigenvalues, EFA |
| `scripts/ldsc_trait_table.R` | `results/ldsc_all_traits/ldsc_trait_table.csv` (h², intercept, ratio per trait) |
| `scripts/ldsc_summary.R` | `results/ldsc/` (the same for the four core traits) |
| `scripts/plotting/03_eigenvalues.R` | scree plot |

### 3. Genomic SEM

`scripts/genomicSEM.R` runs `ldsc()` for the traits in a config file and fits
every `modelN` in it with `usermodel()` (DWLS, `std.lv = TRUE`).

```bash
Rscript scripts/genomicSEM.R config/gsem.yaml                          # A: primary analysis (MA, MO, IS, TIA), models 1-8
Rscript scripts/genomicSEM.R config/gsem_tia_crossload.yaml            # B: TIA cross-loading on Migraine (core traits)
Rscript scripts/genomicSEM.R config/gsem_subtypes.yaml                 # C: IS replaced by CES, SVS, LAS
Rscript scripts/genomicSEM.R config/gsem_subtypes_tia_crossload.yaml   # D: as B, subtype set
Rscript scripts/genomicSEM.R config/gsem_subtypes_noTIA.yaml           # E: subtypes without TIA
Rscript scripts/genomicSEM.R config/gsem_subtypes_altmodels.yaml       # F: alternative MA-vascular architectures
python  scripts/collect_gsem_results.py                                # all sets -> results/gsem_summary/gsem_all_models.xlsx
```

Each run writes S, V and the log to `data/gsem/<set>/` and the estimates and
fit table to `outputs/gsem_models_<set>/`. The workbook
`results/gsem_summary/gsem_all_models.xlsx` has one fit table across all
sets, including admissibility checks (negative residuals, standardized
values above 1, estimates at a bound).

### 4. Multivariate GWAS (selected model: primary model 5)

| Script | What it does |
|---|---|
| `scripts/mvgwas/01_prepare_snp_sumstats.R` | Cleans the four GWAS and runs `sumstats()` |
| `scripts/mvgwas/02_test_run_userGWAS.R` | Test run on 5,000 SNPs |
| `scripts/mvgwas/03_top_snps_and_QSNP.R` | Common vs independent pathway on top SNPs, Q_SNP |
| `scripts/mvgwas/04_full_run_userGWAS.R` | Full run per chromosome (~40 h; resumable) |
| `scripts/mvgwas/05_combine_results.R` | Combines chromosomes, Q_SNP |
| `scripts/mvgwas/06_filter_loci_plots.R` | QC filter, loci, Manhattan/QQ → `results/03_mvgwas/` |
| `scripts/mvgwas/07_fuma_input_and_ldsc_intercept.R` | N_hat, FUMA input files, LDSC intercept per factor |

### 5. Gene mapping and report figures

| Script | Output |
|---|---|
| FUMA SNP2GENE (web) | `results/04_fuma/FUMA_*` (downloaded results) |
| `scripts/fuma_significant_genes.py` | `results/04_fuma/summary/` |
| `scripts/plotting/04_mvgwas_report_figures.py` | `results/05_report_figures/` |

## Not included

- Raw, preprocessed and munged summary statistics, reference panels (licence and size).
- Full multivariate GWAS output (`data/mvgwas/full_run/`, `mvgwas_*.tsv`),
  FUMA upload files and factor sumstats in `results/03_mvgwas/`, and
  `magma.genes.raw` in the FUMA folders (all > 5 MB; regenerated by the
  scripts above).
