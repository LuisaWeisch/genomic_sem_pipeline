#!/usr/bin/env Rscript
# =============================================================================
# Multivariate GWAS, step 6: QC filter, loci, Manhattan and QQ plots
# =============================================================================
# 1. QC filter: remove SNPs that are (nearly) monomorphic in the migraine GWAS
#    (MAF <= 1% in the study's own EAFrq, which is given in percent). Their OR/SE are meaningless and
#    created false hits. Filtering AFTER the run is equivalent to rerunning
#    without them, because userGWAS fits every SNP separately.
#    (Script 01 now applies the same filter, so future runs are clean.)
# 2. lambda_GC per factor
# 3. Loci: genome-wide significant SNPs (p < 5e-8) grouped into loci with a
#    simple distance rule (+/- 500 kb around the strongest SNP). This is a
#    first pass; proper LD clumping (PLINK) comes next.
#    Each locus is flagged as heterogeneous if its lead SNP has Q_SNP p < 5e-8
#    (the SNP does not act through the factor).
# 4. Manhattan + QQ plot per factor
#
# Output: outputs/04_mvgwas/
# =============================================================================

library(data.table)
library(qqman)

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[1] else getwd()
out_dir <- file.path(root, "outputs/04_mvgwas")
dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)

gw_p      <- 5e-8   # genome-wide significance
window_bp <- 5e5    # +/- 500 kb defines one locus

# --- 1. SNPs with MAF > 0.01 in BOTH migraine GWAS ---------------------------
hm3 <- fread(file.path(root, "data/reference/eur_w_ld_chr/w_hm3.snplist"))$SNP
ok_in <- function(file) {
  dt <- fread(file, select = c("rsID", "EAFrq"))
  dt <- dt[rsID %in% hm3]
  # NOTE: EAFrq in the raw Bjornsdottir files is a PERCENTAGE (56.5 = 56.5%),
  # so convert to a proportion before applying the MAF > 1% filter.
  dt[, EAF := EAFrq / 100]
  dt[pmin(EAF, 1 - EAF) > 0.01, rsID]
}
ok_snps <- intersect(ok_in(file.path(root, "data/raw/Migraine_with_aura.cl.txt.gz")),
                     ok_in(file.path(root, "data/raw/Migraine_without_aura.cl.txt.gz")))

# --- helper: distance based loci ----------------------------------------------
define_loci <- function(sig) {
  sig <- sig[order(Pval_Estimate)]
  loci <- sig[0]
  for (i in seq_len(nrow(sig))) {
    s <- sig[i]
    if (!any(loci$CHR == s$CHR & abs(loci$BP - s$BP) < window_bp)) loci <- rbind(loci, s)
  }
  loci[, n_sig_snps := sapply(seq_len(.N), function(i)
    sum(sig$CHR == CHR[i] & abs(sig$BP - BP[i]) < window_bp))]
  loci[, heterogeneous := Q_SNP_p < gw_p]
  loci[order(CHR, BP)]
}

for (factor in c("Migraine", "Vascular")) {
  dt <- fread(file.path(root, "data/mvgwas", paste0("mvgwas_", factor, ".tsv")))
  n_before <- nrow(dt)
  dt <- dt[SNP %in% ok_snps]

  # --- 2. lambda_GC ---
  lambda <- median(dt$Z_Estimate^2) / qchisq(0.5, df = 1)

  # --- 3. loci ---
  loci <- define_loci(dt[Pval_Estimate < gw_p])
  fwrite(loci[, .(CHR, BP, lead_SNP = SNP, A1, A2, est, SE, P = Pval_Estimate,
                  Q_SNP, Q_SNP_p, heterogeneous, n_sig_snps)],
         file.path(out_dir, paste0("loci_", factor, ".tsv")), sep = "\t")

  message(sprintf("%s: %d -> %d SNPs after QC | lambda_GC = %.3f | sig SNPs = %d | loci = %d (heterogeneous: %d)",
                  factor, n_before, nrow(dt), lambda, sum(dt$Pval_Estimate < gw_p),
                  nrow(loci), sum(loci$heterogeneous)))
  print(loci[, .(CHR, BP, SNP, est, P = signif(Pval_Estimate, 3), Q_p = signif(Q_SNP_p, 3), heterogeneous)])

  # --- 4. plots ---
  # Manhattan: lead SNPs of heterogeneous loci are highlighted
  png(file.path(out_dir, "figures", paste0("manhattan_", factor, ".png")), width = 2400, height = 1000, res = 200)
  manhattan(dt, chr = "CHR", bp = "BP", p = "Pval_Estimate", snp = "SNP",
            highlight = loci[heterogeneous == TRUE, SNP],
            suggestiveline = FALSE, genomewideline = -log10(gw_p),
            main = paste0(factor, " factor (multivariate GWAS, model 5)"))
  dev.off()

  png(file.path(out_dir, "figures", paste0("qq_", factor, ".png")), width = 1200, height = 1200, res = 200)
  qq(dt$Pval_Estimate, main = sprintf("%s factor, lambda_GC = %.3f", factor, lambda))
  dev.off()
}
message("Results in ", out_dir)
