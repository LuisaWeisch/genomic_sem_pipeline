#!/usr/bin/env Rscript
# =============================================================================
# Multivariate GWAS, step 5: combine chromosomes, compute Q_SNP, save tables
# =============================================================================
# Output (data/mvgwas/):
#   mvgwas_Migraine.tsv  SNP effects on the migraine factor  (+ Q_SNP)
#   mvgwas_Vascular.tsv  SNP effects on the vascular factor  (+ Q_SNP)
# Q_SNP is the same for both files: it tests whether the SNP acts through the
# factors at all (common vs independent pathway, df = 2).
# =============================================================================

library(data.table)

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[1] else getwd()
run_dir <- file.path(root, "data/mvgwas/full_run")

missing <- unlist(lapply(1:22, function(chr) {
  f <- file.path(run_dir, paste0("chr", chr, c("_common.rds", "_indep.rds")))
  f[!file.exists(f)]
}))
if (length(missing)) stop("Not finished yet, missing:\n  ", paste(basename(missing), collapse = "\n  "))

read_part <- function(chr, model, element) {
  as.data.table(readRDS(file.path(run_dir, paste0("chr", chr, "_", model, ".rds")))[[element]])
}
mig   <- rbindlist(lapply(1:22, read_part, model = "common", element = 1))
vas   <- rbindlist(lapply(1:22, read_part, model = "common", element = 2))
indep <- rbindlist(lapply(1:22, read_part, model = "indep",  element = 1))

# Q_SNP = chisq(common) - chisq(independent), df = 4 - 2 = 2
q <- merge(mig[, .(SNP, chisq_common = chisq)], indep[, .(SNP, chisq_indep = chisq)], by = "SNP")
q[, Q_SNP := chisq_common - chisq_indep]
q[, Q_SNP_p := pchisq(Q_SNP, df = 2, lower.tail = FALSE)]

keep <- c("SNP", "CHR", "BP", "MAF", "A1", "A2", "est", "SE", "Z_Estimate", "Pval_Estimate", "error", "warning")
for (x in list(list(mig, "Migraine"), list(vas, "Vascular"))) {
  dt <- merge(x[[1]][, ..keep], q[, .(SNP, Q_SNP, Q_SNP_p)], by = "SNP")
  setorder(dt, CHR, BP)
  fwrite(dt, file.path(root, "data/mvgwas", paste0("mvgwas_", x[[2]], ".tsv")), sep = "\t")

  message(x[[2]], ": ", nrow(dt), " SNPs | errors: ", sum(dt$error != 0),
          " | warnings: ", sum(dt$warning != 0),
          " | p < 5e-8: ", sum(dt$Pval_Estimate < 5e-8),
          " | of these with Q_SNP p < 5e-8: ", sum(dt$Pval_Estimate < 5e-8 & dt$Q_SNP_p < 5e-8))
}
