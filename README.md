# Shared genetic architecture of migraine subtypes, ischemic stroke and transient ischemic attack (Genomic SEM)

This repository collects scripts, configuration and results for the project which investigates the shared genetic architecture of migraine with aura (MA), migraine without aura (MO), ischemic stroke (IS) and its subtypes (CES, LAS, SVS) and transient ischemic attack (TIA). The analyses use linkage desiquilibrium score regression ([LDSC](https://github.com/bulik/LDSC)), and genomic structural modeling ([Genomic SEM](https://github.com/GenomicSEM/GenomicSEM)), followed by multivariate GWAS of the selected model.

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

Sample sizes and population prevalences (for the liability scale) are set in [config/project.yaml](config/project.yaml).

The summary statistics are **not** included in this repository. Download them from the original publications / GWAS Catalog and place them in `data/raw/` under the file names given in `config/project.yaml`.

TIA summary statistic needed to be transformed from GRCh37 -> GRCh38 using pyliftover, and SNP IDs needed to be matched to Chr:Pos.


## External tools (not included, used unchanged)

- **LDSC** (munging): <https://github.com/bulik/ldsc>, cloned into `ldsc/` and run in a Python 2.7 environment ([envs/environment.yml](envs/environment.yml)).
- **GenomicSEM** R package (v0.0.5, with lavaan 0.6-19, R 4.1.2): `devtools::install_github("GenomicSEM/GenomicSEM")`
- Other R packages: `data.table`, `ggplot2`, `qqman`, `yaml`.
- Python 3 packages for preprocessing and figures: see [requirements.txt](requirements.txt).
- Reference files in `data/reference/`: European LD scores (`eur_w_ld_chr/`, including `w_hm3.snplist`), regression weights (`wieghts_hm3_no_MHC/`) and the 1000 Genomes MAF reference `reference.1000G.maf.0.005.txt` (all from the GenomicSEM / LDSC resources).

## Folder structure

```
final_report/
├── README.md
├── GenomicSEM_Report.pdf              final report
├── requirements.txt                   Python 3 packages
├── config/
│   ├── project.yaml                   traits, file names, N, prevalences, reference files
│   └── gsem*.yaml                     trait set + lavaan models per Genomic SEM analysis (A–F)
├── envs/
│   ├── environment.yml                LDSC (Python 2.7)
│   └── gsem.yaml                      older Python 2.7 env (pandas)
├── scripts/                           all analysis code (run order below)
│   ├── 00_helpers_plotting/
│   │   ├── 01_Manhatten.R             Manhattan plots, λ_GC, shared loci
│   │   ├── 02_ldsc_regression_plot.R  binned χ² vs LD score
│   │   ├── 03_eigenvalues.R           scree plot
│   │   └── 04_mvgwas_report_figures.py
│   ├── 01_preprocessing_munging/
│   │   ├── prepare_tia_ldsc.py        rsIDs for the TIA GWAS
│   │   ├── validate.py                harmonise columns, allele frequencies, N
│   │   └── run_pipeline.py            validate.py + LDSC munge_sumstats.py
│   ├── 02_ldsc/
│   │   ├── ldsc_all_traits.R          multivariate LDSC on all traits
│   │   ├── ldsc_summary.R             h², r_g heatmap, eigenvalues, EFA
│   │   └── ldsc_trait_table.R         h², intercept, ratio per trait
│   ├── 03_genomicSEM/
│   │   ├── genomicSEM.R               ldsc() + usermodel() for one config
│   │   └── collect_gsem_results.py    all fit tables → one workbook
│   └── 04_mvGWAS/
│       └── 01_prepare_snp_sumstats.R … 06_filter_loci_plots.R
├── data/                              small intermediate files only
│   ├── munging/                       munge_sumstats logs
│   ├── gsem/<set>/                    S and V matrices, ldsc() logs per analysis
│   └── mvgwas/                        Q_SNP check of top SNPs
└── outputs/                           all tables and figures (figures/ = plots)
    ├── 01_manhattan/                  Manhattan plot, λ_GC, shared significant SNPs
    ├── 02_ldsc/                       LDSC regression check (+ figures/)
    │   ├── core_traits/               h², r_g, EFA for MA, MO, IS, TIA (+ figures/)
    │   └── all_traits/                the same for all seven traits (+ figures/)
    ├── 03_gsem/
    │   ├── gsem_all_models.xlsx       fit table across all analyses
    │   └── <set>/                     estimates and fit table per analysis
    └── 04_mvgwas/                     loci, N_hat, lead SNPs, factor LDSC logs (+ figures/)
```

`<set>` is listed in Section 3. [Genomic SEM](https://github.com/LuisaWeisch/genomic_sem_pipeline#3-genomic-sem) 
## Pipeline and run order

All scripts are run from the repository root.

### 1. Preprocessing and munging

| Script | What it does | Output |
|---|---|---|
| `scripts/01_preprocessing_munging/prepare_tia_ldsc.py` | Adds rsIDs to the TIA GWAS (matched on GRCh37 CHR:BP to the LDSC reference) | `data/preprocessed/TIA_Stage1_EUR_ldsc.tsv.gz` |
| `scripts/01_preprocessing_munging/validate.py` | Harmonises column names, rescales MA/MO allele frequencies, adds N from `project.yaml` | `data/preprocessed/` |
| `scripts/01_preprocessing_munging/run_pipeline.py` | Preprocess step for LDSC - Runs `validate.py` and `ldsc/munge_sumstats.py` on `data/preprocessed` files (HapMap3 SNPs) | `data/munging/` |

### 2. Descriptive analysis and LDSC

| Script | Output |
|---|---|
| `scripts/00_helpers_plotting/01_Manhatten.R` | `outputs/01_manhattan/` (Manhattan plots, λ_GC, shared loci) |
| `scripts/00_helpers_plotting/02_ldsc_regression_plot.R` | `outputs/02_ldsc/` (binned χ² vs LD score) |
| `scripts/02_ldsc/ldsc_all_traits.R` | `data/gsem/all_traits/` (multivariate LDSC on all traits) |
| `scripts/02_ldsc/ldsc_summary.R data/gsem/all_traits/ldsc_output_all_traits.rds outputs/02_ldsc/all_traits` | h², r_g heatmap, eigenvalues, EFA |
| `scripts/02_ldsc/ldsc_trait_table.R` | `outputs/02_ldsc/all_traits/ldsc_trait_table.csv` (h², intercept, ratio per trait) |
| `scripts/02_ldsc/ldsc_summary.R` | `outputs/02_ldsc/core_traits/` (the same for the four core traits) |
| `scripts/00_helpers_plotting/03_eigenvalues.R` | scree plot |

### 3. Genomic SEM

`scripts/03_genomicSEM/genomicSEM.R` runs `ldsc()` for the traits in a config file and fits
every `modelN` in it with `usermodel()` (DWLS, `std.lv = TRUE`).

```bash
Rscript scripts/03_genomicSEM/genomicSEM.R config/gsem.yaml                          # A: primary analysis (MA, MO, IS, TIA), models 1-8
Rscript scripts/03_genomicSEM/genomicSEM.R config/gsem_tia_crossload.yaml            # B: TIA cross-loading on Migraine (core traits)
Rscript scripts/03_genomicSEM/genomicSEM.R config/gsem_subtypes.yaml                 # C: IS replaced by CES, SVS, LAS
Rscript scripts/03_genomicSEM/genomicSEM.R config/gsem_subtypes_tia_crossload.yaml   # D: as B, subtype set
Rscript scripts/03_genomicSEM/genomicSEM.R config/gsem_subtypes_noTIA.yaml           # E: subtypes without TIA
Rscript scripts/03_genomicSEM/genomicSEM.R config/gsem_subtypes_altmodels.yaml       # F: alternative MA-vascular architectures
python  scripts/03_genomicSEM/collect_gsem_results.py                                # all sets -> outputs/03_gsem/gsem_all_models.xlsx
```

Each run writes S, V and the log to `data/gsem/<set>/` and the estimates and
fit table to `outputs/03_gsem/<set>/`. The workbook
`outputs/03_gsem/gsem_all_models.xlsx` has one fit table across all
sets, including admissibility checks (negative residuals, standardized
values above 1, estimates at a bound).

### 4. Multivariate GWAS (selected model: primary model 5)

| Script | What it does |
|---|---|
| `scripts/04_mvGWAS/01_prepare_snp_sumstats.R` | Cleans the four GWAS and runs `sumstats()` |
| `scripts/04_mvGWAS/02_test_run_userGWAS.R` | Test run on 5,000 SNPs |
| `scripts/04_mvGWAS/03_top_snps_and_QSNP.R` | Common vs independent pathway on top SNPs, Q_SNP |
| `scripts/04_mvGWAS/04_full_run_userGWAS.R` | Full run per chromosome (~40 h; resumable) |
| `scripts/04_mvGWAS/05_combine_results.R` | Combines chromosomes, Q_SNP |
| `scripts/04_mvGWAS/06_filter_loci_plots.R` | QC filter, loci, Manhattan/QQ → `outputs/04_mvgwas/` |
| `scripts/00_helpers_plotting/04_mvgwas_report_figures.py` | Plots for mvGWAS -> `outputs/04_mvgwas/figures/` |

## Not included

- Raw, preprocessed and munged summary statistics, reference panels (licence and size).
- Full multivariate GWAS output (`data/mvgwas/full_run/`, `mvgwas_*.tsv`) and factor sumstats in `outputs/04_mvgwas/`.
