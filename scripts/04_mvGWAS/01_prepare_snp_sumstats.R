#!/usr/bin/env Rscript
# =============================================================================
# Multivariate GWAS, step 1: prepare SNP-level summary statistics
# =============================================================================
# Why this step exists:
#   LDSC (genome-wide) only needed Z scores, so the munged files were enough.
#   The multivariate GWAS estimates an effect PER SNP, so GenomicSEM needs the
#   effect size (BETA = log odds) and its standard error (SE) for every trait.
#
# What it does:
#   1. Reads the four GWAS files and writes a clean version of each with the
#      same columns: SNP, A1 (effect allele), A2, BETA, SE, P.
#      - MA and MO only report OR and P, so SE is recovered from them:
#          BETA = log(OR),  Z = qnorm(P/2),  SE = |BETA| / |Z|
#   2. Keeps HapMap3 SNPs only. The TIA file only contains HapMap3 SNPs, and
#      sumstats() keeps SNPs present in ALL traits, so reading the other
#      ~80M SNPs would only cost time.
#   3. Runs GenomicSEM::sumstats(), which aligns all traits to the same
#      reference allele and puts effects on a common scale.
#
# Output: data/mvgwas/snp_sumstats.rds  (input for step 2)
#
# NOTE: data/preprocessed/migraine_*.tsv.gz are truncated (gzip CRC error),
#       so the migraine files are read from data/raw instead.
# =============================================================================

library(data.table)
library(GenomicSEM)

root    <- getwd()
out_dir <- file.path(root, "data", "mvgwas")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# HapMap3 SNP list (same one used for munging)
hm3 <- fread(file.path(root, "data/reference/eur_w_ld_chr/w_hm3.snplist"))$SNP

# 1000 Genomes reference with MAF, required by sumstats().
# Download "reference.1000G.maf.0.005.txt" from the GenomicSEM GitHub wiki
# (section on sumstats / multivariate GWAS) and place it here:
ref_file <- file.path(root, "data/reference/reference.1000G.maf.0.005.txt")
if (!file.exists(ref_file)) stop("Missing reference file: ", ref_file)

# --- helper: keep HapMap3 SNPs, standard columns, drop unusable rows ---------
clean_and_write <- function(dt, name) {
  dt <- dt[SNP %in% hm3 & is.finite(BETA) & is.finite(SE) & SE > 0]
  dt <- dt[!duplicated(SNP)]
  path <- file.path(out_dir, paste0(name, "_clean.tsv"))
  fwrite(dt[, .(SNP, A1, A2, BETA, SE, P)], path, sep = "\t")
  message(name, ": ", nrow(dt), " SNPs written to ", path)
  path
}

# --- MA and MO: OR + P only -> compute BETA and SE --------------------------
read_migraine <- function(file) {
  dt <- fread(file, select = c("rsID", "OA", "EA", "EAFrq", "OR", "P"))
  setnames(dt, c("rsID", "EA", "OA"), c("SNP", "A1", "A2"))
  dt <- dt[SNP %in% hm3]                      # filter early to save memory
  # Drop variants that are (nearly) monomorphic IN THIS STUDY. Some HapMap3 SNPs
  # have EAFrq 0.00 to 0.01 in the migraine meta analysis (often only one cohort
  # contributed). Their OR and SE are meaningless (e.g. OR = 0.018, SE = 7.6),
  # but they pass sumstats()' MAF filter because that uses the 1000G frequency.
  # Added 2026-10-17 after they produced false "hits" (p ~ 1e-228) in the full run.
  # EAFrq is a PERCENTAGE in these files (56.5 = 56.5%), so divide by 100.
  dt <- dt[pmin(EAFrq / 100, 1 - EAFrq / 100) > 0.01]
  dt[, BETA := log(OR)]
  dt[, SE := abs(BETA) / abs(qnorm(P / 2))]   # undefined when P = 1 or OR = 1
  dt
}
ma_file <- clean_and_write(read_migraine(file.path(root, "data/raw/Migraine_with_aura.cl.txt.gz")), "ma")
mo_file <- clean_and_write(read_migraine(file.path(root, "data/raw/Migraine_without_aura.cl.txt.gz")), "mo")

# --- IS: has BETA and SE -----------------------------------------------------
is_dt <- fread(file.path(root, "data/preprocessed/ischemic_stroke.tsv.gz"),
               select = c("SNP", "A1", "A2", "BETA", "standard_error", "P"))
setnames(is_dt, "standard_error", "SE")
is_file <- clean_and_write(is_dt, "is")

# --- TIA: has BETA and SE ----------------------------------------------------
tia_dt <- fread(file.path(root, "data/preprocessed/transient_ischemic_attack.tsv.gz"),
                select = c("SNP", "A1", "A2", "BETA", "SE", "P"))
tia_file <- clean_and_write(tia_dt, "tia")

# --- GenomicSEM::sumstats ----------------------------------------------------
# Order and names must match the ldsc() run: ma, mo, is, tia.
# All four are case/control GWAS from logistic regression, so effects are
# log odds:  se.logit = TRUE, OLS = FALSE, linprob = FALSE.
snp_sumstats <- sumstats(
  files       = c(ma_file, mo_file, is_file, tia_file),
  ref         = ref_file,
  trait.names = c("ma", "mo", "is", "tia"),
  se.logit    = c(TRUE, TRUE, TRUE, TRUE),
  OLS         = c(FALSE, FALSE, FALSE, FALSE),
  linprob     = c(FALSE, FALSE, FALSE, FALSE),
  info.filter = 0.6,
  maf.filter  = 0.01,
  keep.indel  = FALSE
)

message("SNPs available for the multivariate GWAS: ", nrow(snp_sumstats))
saveRDS(snp_sumstats, file.path(out_dir, "snp_sumstats.rds"))
