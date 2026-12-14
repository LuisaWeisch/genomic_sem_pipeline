#!/usr/bin/env Rscript
# =============================================================================
# Multivariate GWAS, step 2: TEST run of userGWAS() with model 5
# =============================================================================
# Model 5 (chosen model):
#   - Migraine factor: MA and MO, equal loadings
#   - Vascular factor: IS, TIA, plus a cross-loading from MA
#   - factors uncorrelated, TIA residual kept above 0.001
# Here each SNP is added as a predictor of both factors, so for every SNP we
# get: "does this SNP act on shared migraine liability / shared vascular
# liability?"
#
# fix_measurement = TRUE (default): loadings and residuals are fixed at their
# genome-wide model 5 values; only the SNP effects are estimated per SNP.
#
# This is a TEST on 5,000 SNPs: check for errors and measure run time before
# the full run (~1.1M SNPs, roughly 220x longer).
# =============================================================================

library(GenomicSEM)

root <- getwd()
LDSCoutput   <- readRDS(file.path(root, "data/gsem/ldsc_output.rds"))
snp_sumstats <- readRDS(file.path(root, "data/mvgwas/snp_sumstats.rds"))

gwas_model <- '
  Migraine =~ a*ma + a*mo
  Vascular =~ is + tia + ma
  Migraine ~~ 0*Vascular
  tia ~~ r*tia
  r > 0.001

  Migraine ~ SNP
  Vascular ~ SNP
'

timing <- system.time(
  test <- userGWAS(
    covstruc   = LDSCoutput,
    SNPs       = snp_sumstats[1:5000, ],
    model      = gwas_model,
    estimation = "DWLS",
    std.lv     = TRUE,
    sub        = c("Migraine~SNP", "Vascular~SNP")
  )
)

# With `sub`, the result is a list: one data frame per requested path
migraine_snp <- test[[1]]
vascular_snp <- test[[2]]

print(head(migraine_snp))
print(timing)

# Quality checks: nearly all SNPs should have error == 0 and warning == 0
print(table(error = migraine_snp$error))
print(table(warning = migraine_snp$warning))

saveRDS(test, file.path(root, "data/mvgwas/test_userGWAS_5000.rds"))
