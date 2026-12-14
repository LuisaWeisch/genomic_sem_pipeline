#!/usr/bin/env Rscript
# =============================================================================
# ldsc_summary.R
#
# Turns the output of GenomicSEM::ldsc() into tables and figures you can read,
# instead of scrolling through the terminal / log file.
#
# INPUT
#   data/gsem/ldsc_output.rds   (saved by scripts/03_genomicSEM/genomicSEM.R, needs stand = TRUE)
#
# OUTPUT (all in outputs/02_ldsc/core_traits/ (figures in figures/))
#   h2_table.csv          SNP heritability per trait (liability scale) + LDSC intercept
#   rg_table.csv          one row per trait pair: rg, SE, Z, P, FDR, cross-trait intercept
#   rg_matrix.csv         the same rg values as a square matrix
#   rg_heatmap.png/.pdf   lower-triangle heatmap of rg
#   efa_eigenvalues.csv   eigenvalues of the rg matrix (how many factors?)
#   efa_loadings_kF.csv   exploratory factor loadings for k = 1, 2, 3 factors
#   efa_factor_cor_kF.csv factor correlations for k = 2, 3 factors (promax)
#
# RUN (from the project root)
#   Rscript scripts/02_ldsc/ldsc_summary.R
#
# This script does NOT rerun LDSC. It only reads the saved object, so you can
# tweak the plot as often as you like in a few seconds.
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)   # plotting
  library(yaml)      # read config/gsem.yaml for pretty trait labels
})

# ---- 1. Paths ---------------------------------------------------------------
# Everything is relative to the project root, so the script works on both the
# Mac and the Linux machine as long as you run it from the project folder.
# Optional arguments: Rscript scripts/02_ldsc/ldsc_summary.R [ldsc_output.rds] [out_dir]
# e.g. for the all-traits run from scripts/02_ldsc/ldsc_all_traits.R:
#   Rscript scripts/02_ldsc/ldsc_summary.R data/gsem/all_traits/ldsc_output_all_traits.rds outputs/02_ldsc/all_traits
args     <- commandArgs(trailingOnly = TRUE)
rds_path <- if (length(args) >= 1) args[1] else "data/gsem/ldsc_output.rds"
out_dir  <- if (length(args) >= 2) args[2] else "outputs/02_ldsc/core_traits"
dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)

if (!file.exists(rds_path)) {
  stop("Cannot find ", rds_path, ". Run scripts/03_genomicSEM/genomicSEM.R first (it saves this file).")
}
ldsc_out <- readRDS(rds_path)

# ---- 2. Trait names and labels ----------------------------------------------
# ldsc() stores the gsem_name (ma, mo, is, ...) as column names of S.
traits <- colnames(ldsc_out$S)
k      <- length(traits)

# Nicer labels (MA, MO, IS, ...) from config/gsem.yaml if available.
# gsem.yaml maps trait_id -> label; project.yaml maps trait_id -> gsem_name.
labels <- setNames(toupper(traits), traits)
if (file.exists("config/gsem.yaml") && file.exists("config/project.yaml")) {
  gsem_cfg <- yaml::read_yaml("config/gsem.yaml")$genomic_sem
  proj_cfg <- yaml::read_yaml("config/project.yaml")$traits
  for (id in names(gsem_cfg$trait_labels)) {
    g <- proj_cfg[[id]]$gsem_name
    if (!is.null(g) && g %in% traits) labels[[g]] <- gsem_cfg$trait_labels[[id]]
  }
}

# ---- 3. Where the numbers live inside the ldsc() object ----------------------
# S        genetic covariance matrix, liability scale. Diagonal = h2.
# V        sampling covariance of S. It is NOT k x k: it has one row per UNIQUE
#          element of S, taken column by column from the lower triangle
#          (for 7 traits: 7*8/2 = 28 elements). sqrt(diag(V)) = standard errors.
# S_Stand  S rescaled to correlations: off-diagonal = rg, diagonal = 1.
# V_Stand  sampling covariance of S_Stand -> gives the SE of each rg.
# I        LDSC intercepts: diagonal = univariate intercept (inflation from
#          confounding), off-diagonal = cross-trait intercept (sample overlap).
if (is.null(ldsc_out$S_Stand) || is.null(ldsc_out$V_Stand)) {
  stop("ldsc_output.rds has no S_Stand/V_Stand. Set `stand: true` in config/gsem.yaml and rerun genomicSEM.R.")
}

# This index matrix tells us which row of V belongs to which cell of S.
# lower.tri(..., diag = TRUE) walks the lower triangle column by column,
# which is exactly the order GenomicSEM uses for V.
vech_index <- matrix(NA_integer_, k, k)
vech_index[lower.tri(vech_index, diag = TRUE)] <- seq_len(k * (k + 1) / 2)
se_S       <- sqrt(diag(ldsc_out$V))        # SEs on the covariance scale
se_S_stand <- sqrt(diag(ldsc_out$V_Stand))  # SEs on the correlation scale

# ---- 4. Heritability table --------------------------------------------------
h2_table <- data.frame(
  trait     = labels[traits],
  h2_liab   = diag(ldsc_out$S),
  h2_se     = se_S[diag(vech_index)],
  intercept = diag(ldsc_out$I),
  row.names = NULL
)
h2_table$h2_z <- h2_table$h2_liab / h2_table$h2_se
# Rule of thumb from the LDSC authors: h2 Z < 4 means rg estimates for this
# trait are noisy, and it can destabilise a SEM.
h2_table$h2_z_ok <- h2_table$h2_z >= 4

# ---- 5. Genetic correlation table -------------------------------------------
pairs <- which(lower.tri(ldsc_out$S_Stand), arr.ind = TRUE)  # every pair once
rg_table <- data.frame(
  trait1 = labels[traits[pairs[, "col"]]],
  trait2 = labels[traits[pairs[, "row"]]],
  rg     = ldsc_out$S_Stand[pairs],
  rg_se  = se_S_stand[vech_index[pairs]],
  cross_trait_intercept = ldsc_out$I[pairs],
  row.names = NULL
)
rg_table$rg_z <- rg_table$rg / rg_table$rg_se
rg_table$p    <- 2 * pnorm(-abs(rg_table$rg_z))
# Benjamini-Hochberg FDR across all pairs tested
rg_table$p_fdr <- p.adjust(rg_table$p, method = "BH")
rg_table <- rg_table[order(rg_table$p), ]

rg_matrix <- ldsc_out$S_Stand
dimnames(rg_matrix) <- list(labels[traits], labels[traits])

# ---- 6. Save the tables -----------------------------------------------------
write.csv(h2_table,  file.path(out_dir, "h2_table.csv"), row.names = FALSE)
write.csv(rg_table,  file.path(out_dir, "rg_table.csv"), row.names = FALSE)
write.csv(round(rg_matrix, 4), file.path(out_dir, "rg_matrix.csv"))

cat("\n== SNP heritability (liability scale) ==\n")
print(transform(h2_table, h2_liab = round(h2_liab, 4), h2_se = round(h2_se, 4),
                intercept = round(intercept, 3), h2_z = round(h2_z, 1)), row.names = FALSE)
cat("\n== Genetic correlations (sorted by P) ==\n")
print(transform(rg_table, rg = round(rg, 3), rg_se = round(rg_se, 3),
                cross_trait_intercept = round(cross_trait_intercept, 3),
                rg_z = round(rg_z, 2), p = signif(p, 2), p_fdr = signif(p_fdr, 2)),
      row.names = FALSE)

# ---- 7. Heatmap -------------------------------------------------------------
# Lower triangle only (the matrix is symmetric). Colour = rg on a fixed -1..1
# scale: blue = negative, grey = 0, red = positive. Each cell also prints rg and
# its SE; bold text = significant after FDR correction.
# rg can be estimated slightly above 1 (e.g. IS vs its own subtypes); the colour
# is capped at 1 but the printed number is the real estimate.
lvl <- labels[traits]
plot_df <- rbind(
  data.frame(x = rg_table$trait1, y = rg_table$trait2, rg = rg_table$rg,
             se = rg_table$rg_se, sig = rg_table$p_fdr < 0.05)
)
# put the pair in the lower triangle according to the config order
swap <- match(plot_df$x, lvl) > match(plot_df$y, lvl)
tmp  <- plot_df$x[swap]; plot_df$x[swap] <- plot_df$y[swap]; plot_df$y[swap] <- tmp
plot_df$x <- factor(plot_df$x, levels = lvl)
plot_df$y <- factor(plot_df$y, levels = rev(lvl))
plot_df$label <- sprintf("%.2f\n(%.2f)", plot_df$rg, plot_df$se)
plot_df$ink   <- ifelse(abs(plot_df$rg) > 0.6, "#ffffff", "#1f1f1e")  # readable on dark cells

diag_df <- data.frame(x = factor(lvl, levels = lvl), y = factor(lvl, levels = rev(lvl)),
                      label = sprintf("h2 = %.3f", h2_table$h2_liab))

p <- ggplot(plot_df, aes(x, y)) +
  geom_tile(aes(fill = pmax(pmin(rg, 1), -1)), colour = "#fcfcfb", linewidth = 1.2) +
  geom_text(aes(label = label, colour = ink, fontface = ifelse(sig, "bold", "plain")),
            size = 3.1, lineheight = 0.9) +
  geom_text(data = diag_df, aes(label = label), size = 2.8, colour = "#6b6b68") +
  scale_colour_identity() +
  scale_fill_gradient2(low = "#2a78d6", mid = "#f0efec", high = "#e34948",
                       midpoint = 0, limits = c(-1, 1), name = expression(r[g])) +
  scale_x_discrete(position = "top") +
  coord_fixed() +
  labs(x = NULL, y = NULL,
       title = "Genetic correlations (LDSC)",
       subtitle = "rg (SE); bold = FDR < 0.05; grey diagonal = liability-scale h2") +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(),
        plot.background = element_rect(fill = "#fcfcfb", colour = NA),
        axis.text = element_text(colour = "#1f1f1e", face = "bold"),
        plot.subtitle = element_text(colour = "#6b6b68", size = 9),
        legend.title = element_text(colour = "#1f1f1e"))

ggsave(file.path(out_dir, "figures", "rg_heatmap.png"), p, width = 7, height = 6.2, dpi = 200)
ggsave(file.path(out_dir, "figures", "rg_heatmap.pdf"), p, width = 7, height = 6.2)

# ---- 8. Exploratory factor analysis: which models to propose? ---------------
# Same idea as the GenomicSEM tutorial: look at the rg matrix before you write
# confirmatory models.
#  * Eigenvalues: each eigenvalue > 1 is (roughly) one factor worth keeping.
#  * factanal loadings: which traits group together on which factor.
# The matrix is first nudged to the nearest positive-definite matrix, because
# LDSC estimates (e.g. rg > 1) can make it non-PD, which factanal refuses.
S_pd <- as.matrix(Matrix::nearPD(ldsc_out$S_Stand, corr = TRUE)$mat)
dimnames(S_pd) <- list(labels[traits], labels[traits])

eig <- eigen(S_pd, symmetric = TRUE)$values
efa_eigen <- data.frame(factor = seq_along(eig), eigenvalue = round(eig, 3),
                        prop_variance = round(eig / sum(eig), 3))
write.csv(efa_eigen, file.path(out_dir, "efa_eigenvalues.csv"), row.names = FALSE)
cat("\n== Eigenvalues of the rg matrix ==\n"); print(efa_eigen, row.names = FALSE)

# The number of factors must leave positive degrees of freedom:
# ((k - f)^2 - (k + f)) / 2 > 0
max_f <- max(which(sapply(1:k, function(f) ((k - f)^2 - (k + f)) / 2 > 0)))
for (f in 1:min(3, max_f)) {
  fa <- tryCatch(
    factanal(covmat = S_pd, factors = f, rotation = if (f > 1) "promax" else "none"),
    error = function(e) { message("factanal with ", f, " factor(s) failed: ", conditionMessage(e)); NULL })
  if (is.null(fa)) next
  load <- unclass(fa$loadings)
  colnames(load) <- paste0("F", seq_len(f))
  write.csv(round(load, 3), file.path(out_dir, sprintf("efa_loadings_%dF.csv", f)))
  cat(sprintf("\n== EFA loadings, %d factor(s)%s ==\n", f, if (f > 1) " (promax)" else ""))
  print(round(load, 2))

  # Promax is an oblique rotation, so the factors may correlate. factanal()
  # keeps the rotation matrix; the factor correlations are solve(t(R) %*% R)
  # (the same "Factor Correlations" that print(fa) shows).
  if (f > 1) {
    phi <- solve(crossprod(fa$rotmat))
    dimnames(phi) <- list(colnames(load), colnames(load))
    write.csv(round(phi, 3), file.path(out_dir, sprintf("efa_factor_cor_%dF.csv", f)))
    cat(sprintf("\n== Factor correlations, %d factors (promax) ==\n", f))
    print(round(phi, 2))
  }
}

message("\nDone. Tables and figures written to ", normalizePath(out_dir))
