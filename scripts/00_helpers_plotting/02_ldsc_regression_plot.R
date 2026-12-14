# =============================================================================
# 02_ldsc_regression_plot.R
#
# STEP 2: See the LD score regression with your own eyes.
#
# The idea
#   For every SNP we have a chi^2 (= Z^2, from the munged file) and an
#   LD score (how much other variation it tags, from the reference panel).
#   Under a polygenic model:
#
#       E[chi^2_j] = (N * h2 / M) * LDscore_j  +  (1 + N*a)
#                    \___ slope ___/              \_ intercept _/
#
#   slope     -> polygenic signal  -> SNP heritability
#   intercept -> inflation that does NOT depend on LD (confounding, overlap)
#
# What this script does
#   1. Reads the European LD scores (chr 1-22) and M (number of SNPs)
#   2. Reads the munged sumstats for MA, MO, IS and TIA
#   3. Sorts SNPs into 50 bins of equal size by LD score
#   4. Plots mean chi^2 per bin against mean LD score, plus a fitted line
#
# Note: the line here is a plain least-squares fit, for intuition only.
#       Real LDSC uses weighted regression + block jackknife, so its numbers
#       (from ldsc() in genomicSEM) are the ones to report.
#
# Packages (CRAN): data.table
#   install.packages("data.table")
# Run from the project root (genomic_sem_pipeline/).
# =============================================================================
library(data.table)


# -----------------------------------------------------------------------------
# 1. Configuration
# -----------------------------------------------------------------------------
work_dir <- getwd()
ld_dir   <- file.path(work_dir, "data/reference/eur_w_ld_chr")
out_dir  <- file.path(work_dir, "outputs/02_ldsc")
dir.create(file.path(out_dir, "figures"), showWarnings = FALSE, recursive = TRUE)

traits <- c(
  MA  = "data/munging/migraine_aura.sumstats.gz",
  MO  = "data/munging/migraine_without_aura.sumstats.gz",
  IS  = "data/munging/ischemic_stroke.sumstats.gz",
  TIA = "data/munging/transient_ischemic_attack.sumstats.gz"
)

n_bins <- 50   # number of LD score bins (each holds ~1/50 of the SNPs)


# -----------------------------------------------------------------------------
# 2. LD scores and M
# -----------------------------------------------------------------------------
# One file per chromosome; we only need the SNP id and its LD score (L2).
ld <- rbindlist(lapply(1:22, function(chr) {
  fread(file.path(ld_dir, paste0(chr, ".l2.ldscore.gz")), select = c("SNP", "L2"))
}))

# M = number of common SNPs (MAF > 5%) the LD scores were computed over.
# heritability is spread over these M SNPs, so h2 = slope * M / N
M <- sum(sapply(1:22, function(chr) {
  scan(file.path(ld_dir, paste0(chr, ".l2.M_5_50")), quiet = TRUE)
}))
cat("M =", M, "\n")


# -----------------------------------------------------------------------------
# 3. One panel per trait
# -----------------------------------------------------------------------------
png(file.path(out_dir, "figures", "ldsc_regression_plot.png"), width = 1600, height = 1400, res = 160)
par(mfrow = c(2, 2))

summary_table <- list()

for (tr in names(traits)) {

  # munged file: SNP, A1, A2, Z, N
  ss <- fread(file.path(work_dir, traits[[tr]]), select = c("SNP", "Z", "N"))
  ss <- ss[!is.na(Z)]

  # keep SNPs that have an LD score, then compute chi^2
  d <- merge(ss, ld, by = "SNP")
  d[, chi2 := Z^2]

  # LDSC also drops extreme chi^2 values so single huge hits can't dominate
  d <- d[chi2 < max(80, 0.001 * median(N))]

  # bin SNPs by LD score (quantiles -> equal number of SNPs per bin)
  breaks <- unique(quantile(d$L2, probs = seq(0, 1, length.out = n_bins + 1)))
  d[, bin := cut(L2, breaks = breaks, include.lowest = TRUE, labels = FALSE)]
  binned <- d[, .(L2 = mean(L2), chi2 = mean(chi2)), by = bin]

  # rough regression on all SNPs (unweighted!)
  fit       <- lm(chi2 ~ L2, data = d)
  intercept <- coef(fit)[1]
  slope     <- coef(fit)[2]
  N         <- median(d$N)
  h2_rough  <- slope * M / N   # observed-scale h2, rough

  plot(binned$L2, binned$chi2, pch = 19, col = "steelblue",
       xlim = c(0, max(binned$L2)),
       ylim = range(c(1, binned$chi2, intercept)),
       xlab = "LD score (bin mean)", ylab = expression("Mean " * chi^2),
       main = tr)
  abline(fit, col = "firebrick", lwd = 2)       # regression line
  abline(h = 1, lty = 2, col = "grey40")         # null expectation
  legend("topleft", bty = "n", cex = 0.8,
         legend = c(sprintf("intercept = %.3f", intercept),
                    sprintf("slope = %.2e", slope),
                    sprintf("rough h2 (obs) = %.4f", h2_rough)))

  summary_table[[tr]] <- data.table(trait = tr, n_snps = nrow(d),
                                    mean_chi2 = mean(d$chi2),
                                    intercept = intercept, slope = slope,
                                    N = N, h2_obs_rough = h2_rough)
}

dev.off()

summary_table <- rbindlist(summary_table)
print(summary_table)
fwrite(summary_table, file.path(out_dir, "ldsc_regression_rough.csv"))