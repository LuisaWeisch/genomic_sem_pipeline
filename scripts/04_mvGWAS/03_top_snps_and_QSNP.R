#!/usr/bin/env Rscript
# =============================================================================
# Multivariate GWAS, step 3: validation on top SNPs + Q_SNP
# =============================================================================
# Why: the 5,000 SNP test only showed the code runs (those SNPs are null).
# Here we take the SNPs with real signal in at least one input GWAS and check
# that the results make biological sense, and we compute Q_SNP.
#
# Two models per SNP:
#   COMMON pathway:      SNP -> Migraine factor, SNP -> Vascular factor
#   INDEPENDENT pathway: SNP -> ma, mo, is, tia directly
# Both keep the model 5 measurement part fixed (fix_measurement = TRUE).
#
# Q_SNP = chisq(common) - chisq(independent),  df = 4 - 2 = 2
#   Large Q_SNP (small p): the SNP does NOT act through the factors, it has
#   trait specific effects. The baseline misfit of model 5 is in both chisq
#   values, so it cancels in the difference.
# =============================================================================

library(GenomicSEM)

root <- getwd()
LDSCoutput   <- readRDS(file.path(root, "data/gsem/ldsc_output.rds"))
snp_sumstats <- readRDS(file.path(root, "data/mvgwas/snp_sumstats.rds"))

# --- 1. Select SNPs with signal in at least one trait --------------------------
# sumstats() stores per trait columns beta.<trait> and se.<trait>
traits <- c("ma", "mo", "is", "tia")
p_mat <- sapply(traits, function(t) {
  z <- snp_sumstats[[paste0("beta.", t)]] / snp_sumstats[[paste0("se.", t)]]
  2 * pnorm(-abs(z))
})
snp_sumstats$min_p      <- apply(p_mat, 1, min)
snp_sumstats$best_trait <- traits[apply(p_mat, 1, which.min)]

top <- snp_sumstats[snp_sumstats$min_p < 1e-6, ]
message(nrow(top), " SNPs with p < 1e-6 in at least one trait")
print(table(top$best_trait))

# --- 2. Common pathway model (= model 5 + SNP on the factors) ------------------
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

common <- userGWAS(covstruc = LDSCoutput, SNPs = top, model = common_model,
                   estimation = "DWLS", std.lv = TRUE,
                   sub = c("Migraine~SNP", "Vascular~SNP"))

# --- 3. Independent pathway model (SNP on each trait directly) -----------------
indep_model <- paste0(measurement, '
  ma  ~ SNP
  mo  ~ SNP
  is  ~ SNP
  tia ~ SNP
')

indep <- userGWAS(covstruc = LDSCoutput, SNPs = top, model = indep_model,
                  estimation = "DWLS", std.lv = TRUE,
                  sub = c("ma~SNP"))   # chisq is the same on every row; one is enough

# --- 4. Combine into one results table -----------------------------------------
mig <- common[[1]]
vas <- common[[2]]
res <- data.frame(
  SNP         = mig$SNP,
  CHR         = mig$CHR,
  BP          = mig$BP,
  best_trait  = top$best_trait[match(mig$SNP, top$SNP)],
  min_p_input = top$min_p[match(mig$SNP, top$SNP)],
  est_Migraine = mig$est,
  p_Migraine   = mig$Pval_Estimate,
  est_Vascular = vas$est[match(mig$SNP, vas$SNP)],
  p_Vascular   = vas$Pval_Estimate[match(mig$SNP, vas$SNP)],
  chisq_common = mig$chisq,
  chisq_indep  = indep[[1]]$chisq[match(mig$SNP, indep[[1]]$SNP)]
)
res$Q_SNP    <- res$chisq_common - res$chisq_indep
res$Q_SNP_df <- 2
res$Q_SNP_p  <- pchisq(res$Q_SNP, df = 2, lower.tail = FALSE)
res <- res[order(res$min_p_input), ]

print(head(res, 20))

# Quick summary: which factor picks up the hits from each input trait?
message("\nMedian -log10 p on each factor, by trait the SNP was a hit for:")
print(aggregate(cbind(Migraine = -log10(p_Migraine),
                      Vascular = -log10(p_Vascular),
                      Q_SNP    = -log10(Q_SNP_p)) ~ best_trait,
                data = res, FUN = median))

write.csv(res, file.path(root, "data/mvgwas/top_snps_QSNP.csv"), row.names = FALSE)
message("Saved to data/mvgwas/top_snps_QSNP.csv")
