#!/usr/bin/env Rscript
# =============================================================================
# Multivariate GWAS, step 4: FULL run, all SNPs, both models, per chromosome
# =============================================================================
# Same two models as script 03:
#   COMMON pathway:      SNP -> Migraine, SNP -> Vascular   (the GWAS results)
#   INDEPENDENT pathway: SNP -> ma, mo, is, tia             (only for Q_SNP)
#
# Why per chromosome:
#   The full run takes ~40 h on the laptop. Each chromosome is saved as soon
#   as it finishes, and finished chromosomes are SKIPPED when you restart.
#   So a crash, a sleeping laptop or a reboot only costs the chromosome that
#   was running. Just start the script again.
#
# Usage:
#   Rscript scripts/04_mvGWAS/04_full_run_userGWAS.R              # laptop
#   Rscript scripts/04_mvGWAS/04_full_run_userGWAS.R /path/to/project 32
#                                                 ^ project root  ^ cores (server)
#
# Output: data/mvgwas/full_run/chr<N>_common.rds and chr<N>_indep.rds
#         Then run 05_combine_results.R
# =============================================================================

library(GenomicSEM)

args  <- commandArgs(trailingOnly = TRUE)
root  <- if (length(args) >= 1) args[1] else getwd()
cores <- if (length(args) >= 2) as.integer(args[2]) else max(1, parallel::detectCores() - 1)

out_dir <- file.path(root, "data/mvgwas/full_run")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

LDSCoutput   <- readRDS(file.path(root, "data/gsem/ldsc_output.rds"))
snp_sumstats <- readRDS(file.path(root, "data/mvgwas/snp_sumstats.rds"))
message("Total SNPs: ", nrow(snp_sumstats), " | cores: ", cores)

# --- Models (model 5 measurement part, identical to scripts 02 and 03) -------
measurement <- '
  Migraine =~ a*ma + a*mo
  Vascular =~ is + tia + ma
  Migraine ~~ 0*Vascular
  tia ~~ r*tia
  r > 0.001
'
common_model <- paste0(measurement, '
  Migraine ~ SNP
  Vascular ~ SNP
')
indep_model <- paste0(measurement, '
  ma  ~ SNP
  mo  ~ SNP
  is  ~ SNP
  tia ~ SNP
')

# --- Loop over chromosomes, skip those already done --------------------------
for (chr in 1:22) {
  f_common <- file.path(out_dir, paste0("chr", chr, "_common.rds"))
  f_indep  <- file.path(out_dir, paste0("chr", chr, "_indep.rds"))
  snps_chr <- snp_sumstats[snp_sumstats$CHR == chr, ]

  if (!file.exists(f_common)) {
    message(format(Sys.time()), "  chr", chr, " COMMON model, ", nrow(snps_chr), " SNPs")
    res <- userGWAS(covstruc = LDSCoutput, SNPs = snps_chr, model = common_model,
                    estimation = "DWLS", std.lv = TRUE,
                    sub = c("Migraine~SNP", "Vascular~SNP"),
                    parallel = TRUE, cores = cores)
    saveRDS(res, f_common)
  }

  if (!file.exists(f_indep)) {
    message(format(Sys.time()), "  chr", chr, " INDEPENDENT model")
    res <- userGWAS(covstruc = LDSCoutput, SNPs = snps_chr, model = indep_model,
                    estimation = "DWLS", std.lv = TRUE,
                    sub = c("ma~SNP"),   # chisq is identical on every row
                    parallel = TRUE, cores = cores)
    saveRDS(res, f_indep)
  }
}
message(format(Sys.time()), "  All chromosomes done. Next: 05_combine_results.R")
