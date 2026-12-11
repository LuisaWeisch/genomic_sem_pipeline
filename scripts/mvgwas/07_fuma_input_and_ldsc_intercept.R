#!/usr/bin/env Rscript
# =============================================================================
# Multivariate GWAS, step 7: FUMA input + LDSC intercept per factor
# =============================================================================
# A. Effective sample size (N_hat) per factor
#    A factor has no "real" N, but FUMA and LDSC need one. GenomicSEM's
#    recommended estimate uses SNPs with MAF 10-40%:
#        N_hat = mean( 1 / (2 * MAF * (1 - MAF) * SE^2) )
#
# B. FUMA input files (upload at https://fuma.ctglab.nl, SNP2GENE)
#    Same QC as script 06 (migraine MAF > 1%), plus SNPs with genome-wide
#    significant Q_SNP removed: they do not act through the factor, so they
#    should not be annotated as factor loci (standard in Genomic SEM papers).
#
# C. LDSC intercept per factor
#    lambda_GC mixes true polygenic signal and bias. The LDSC intercept
#    separates them: intercept ~1 means the inflation is polygenic signal;
#    clearly > 1 would point to bias (e.g. stratification).
#
# Output: results/03_mvgwas/fuma_<factor>.txt.gz, ldsc logs, N_hat.tsv
# =============================================================================

library(data.table)
library(GenomicSEM)

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[1] else getwd()
out_dir <- file.path(root, "results/03_mvgwas")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
setwd(out_dir)   # munge() and ldsc() write their files/logs to the working dir

hm3 <- fread(file.path(root, "data/reference/eur_w_ld_chr/w_hm3.snplist"))$SNP
ok_in <- function(file) {                      # same QC as script 06
  dt <- fread(file, select = c("rsID", "EAFrq"))[rsID %in% hm3]
  dt[pmin(EAFrq / 100, 1 - EAFrq / 100) > 0.01, rsID]
}
ok_snps <- intersect(ok_in(file.path(root, "data/raw/Migraine_with_aura.cl.txt.gz")),
                     ok_in(file.path(root, "data/raw/Migraine_without_aura.cl.txt.gz")))

n_table <- data.table()
for (factor in c("Migraine", "Vascular")) {
  dt <- fread(file.path(root, "data/mvgwas", paste0("mvgwas_", factor, ".tsv")))
  dt <- dt[SNP %in% ok_snps & error == 0]

  # --- A. effective N ---
  common <- dt[MAF >= 0.10 & MAF <= 0.40]
  N_hat  <- round(mean(1 / (2 * common$MAF * (1 - common$MAF) * common$SE^2)))
  n_table <- rbind(n_table, data.table(factor = factor, N_hat = N_hat))
  message(factor, ": N_hat = ", N_hat)

  # --- B. FUMA file (heterogeneous SNPs removed) ---
  n_het <- sum(dt$Q_SNP_p < 5e-8)
  fuma  <- dt[Q_SNP_p >= 5e-8,
              .(SNP, CHR, BP, A1, A2, BETA = est, SE, P = Pval_Estimate, N = N_hat)]
  fwrite(fuma, paste0("fuma_", factor, ".txt.gz"), sep = "\t")
  message(factor, ": ", nrow(fuma), " SNPs written for FUMA (", n_het, " heterogeneous SNPs removed)")

  # --- C. LDSC intercept ---
  # munge needs a signed statistic and N; the factor 'est' is the effect.
  ldsc_in <- dt[, .(SNP, A1, A2, effect = est, SE, P = Pval_Estimate, N = N_hat)]
  fwrite(ldsc_in, paste0("ldsc_in_", factor, ".txt"), sep = "\t")
  munge(files = paste0("ldsc_in_", factor, ".txt"),
        hm3 = file.path(root, "data/reference/eur_w_ld_chr/w_hm3.snplist"),
        trait.names = paste0("factor_", factor))
  # single-trait LDSC: the log reports h2, lambda_GC, mean chi2, intercept and ratio
  ldsc(traits = paste0("factor_", factor, ".sumstats.gz"),
       sample.prev = NA, population.prev = NA,
       ld = file.path(root, "data/reference/eur_w_ld_chr"),
       wld = file.path(root, "data/reference/eur_w_ld_chr"),
       trait.names = paste0("factor_", factor),
       ldsc.log = paste0("ldsc_factor_", factor))
  file.remove(paste0("ldsc_in_", factor, ".txt"))
}
fwrite(n_table, "N_hat.tsv", sep = "\t")
message("\nDone. Look for 'Intercept' and 'Ratio' in results/03_mvgwas/ldsc_factor_*_ldsc.log")
