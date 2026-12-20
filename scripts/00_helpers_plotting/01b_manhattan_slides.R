# =============================================================================
# Manhattan plots for presentation slides (16:9)
# =============================================================================
# Redraws the Manhattan plots of 01_Manhatten.R in slide formats. Nothing is
# recomputed: lambda_GC and the shared loci are read from the CSVs that
# 01_Manhatten.R wrote to outputs/01_manhattan/.
#
# The first run reads the four GWAS (a few minutes) and caches the thinned
# plot data in data/plot_cache/manhattan_thinned.rds. Later runs only read
# that cache, so changing sizes or colours below takes seconds.
#
# Usage (from final_report/):
#   Rscript scripts/00_helpers_plotting/01b_manhattan_slides.R [gwas_root]
#   gwas_root = folder that contains data/raw/ and data/lifted/ (default "..")
#
# Output: outputs/01_manhattan/figures/
#   manhattan_slide_2x2.png       all four traits on one 16:9 slide
#   manhattan_slide_<trait>.png   one wide panel per trait
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(qqman)
})

args      <- commandArgs(trailingOnly = TRUE)
gwas_root <- if (length(args) >= 1) args[1] else ".."
in_dir    <- "outputs/01_manhattan"
fig_dir   <- file.path(in_dir, "figures")
cache     <- "data/plot_cache/manhattan_thinned.rds"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(cache), recursive = TRUE, showWarnings = FALSE)

gw_threshold <- 5e-8

# Same files and columns as 01_Manhatten.R
traits <- list(
  MA  = list(file = "data/raw/Migraine_with_aura.cl.txt.gz",
             cols = c(SNP = "rsID", CHR = "Chr", BP = "PosB38", P = "P")),
  MO  = list(file = "data/raw/Migraine_without_aura.cl.txt.gz",
             cols = c(SNP = "rsID", CHR = "Chr", BP = "PosB38", P = "P")),
  IS  = list(file = "data/raw/GCST90104540_IS_EU.h.tsv.gz",
             cols = c(SNP = "rsid", CHR = "chromosome", BP = "base_pair_location", P = "p_value")),
  TIA = list(file = "data/lifted/TIA_lifted_GRCh38.cl.txt.gz",
             cols = c(SNP = "SNP", CHR = "Chr_38", BP = "bp_38", P = "P"))
)

# ---- 1. Thinned plot data (cached) ------------------------------------------
if (file.exists(cache)) {
  gwas <- readRDS(cache)
} else {
  load_thinned <- function(file, cols) {
    dt <- fread(file, select = unname(cols))
    setnames(dt, old = unname(cols), new = names(cols))
    dt[, CHR := suppressWarnings(as.integer(sub("^chr", "", CHR, ignore.case = TRUE)))]
    dt[, BP  := as.integer(BP)]
    dt[, P   := as.numeric(P)]
    dt <- dt[!is.na(CHR) & !is.na(BP) & !is.na(P) & grepl("^rs[0-9]+$", SNP)]
    dt <- unique(dt, by = "SNP")
    dt[P == 0, P := .Machine$double.xmin]
    set.seed(1)                                   # same thinning as 01_Manhatten.R
    dt[P < 0.01 | runif(.N) < 0.10]
  }
  gwas <- lapply(traits, function(t) load_thinned(file.path(gwas_root, t$file), t$cols))
  saveRDS(gwas, cache)
}

lambda <- fread(file.path(in_dir, "lambda_gc.csv"))
lambda <- setNames(lambda$lambda_gc, lambda$trait)
shared <- fread(file.path(in_dir, "shared_significant_snps.csv"))

# ---- 2. Plot settings: change these for other slide sizes -------------------
slide_w <- 13.33; slide_h <- 7.5     # inches, 16:9 (PowerPoint/Keynote default)
dpi     <- 300
pt_cex  <- 0.6                       # point size
txt_cex <- 1.3                       # axis labels, tick labels, titles

draw <- function(tr) {
  manhattan(gwas[[tr]],
            main = sprintf("%s  (λ_GC = %.2f)", tr, lambda[[tr]]),
            genomewideline = -log10(gw_threshold), suggestiveline = FALSE,
            highlight = shared[trait == tr, SNP],          # green = shared locus
            col = c("grey30", "grey65"), cex = pt_cex,
            cex.axis = txt_cex, cex.lab = txt_cex, cex.main = txt_cex * 1.15,
            las = 1)
}

# ---- 3. All four traits on one slide ----------------------------------------
png(file.path(fig_dir, "manhattan_slide_2x2.png"),
    width = slide_w, height = slide_h, units = "in", res = dpi)
par(mfrow = c(2, 2), mar = c(4.2, 5, 3, 1), mgp = c(3, 0.8, 0))
for (tr in names(gwas)) draw(tr)
dev.off()

# ---- 4. One wide panel per trait (e.g. for a stacked or single-trait slide) --
for (tr in names(gwas)) {
  png(file.path(fig_dir, sprintf("manhattan_slide_%s.png", tr)),
      width = slide_w, height = slide_h / 2, units = "in", res = dpi)
  par(mar = c(4.2, 5, 3, 1), mgp = c(3, 0.8, 0))
  draw(tr)
  dev.off()
}

cat("Slide figures in", fig_dir, "\n")
