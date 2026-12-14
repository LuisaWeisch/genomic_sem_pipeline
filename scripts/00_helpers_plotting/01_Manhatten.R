# =============================================================================
# 01_manhattan_plots.R
#
# STEP 1: Look at each GWAS on its own, then ask which loci show up in more
#         than one trait.
#
# What this script does
#   1. Reads the RAW summary statistics for MA, MO and IS
#      (munged files cannot be used: munging drops CHR, BP and P)
#   2. Checks that all files use the same genome build
#   3. Computes lambda_GC (genomic inflation) per trait
#   4. Finds genome-wide significant SNPs that sit in a locus that is also
#      significant in another trait (+/- 500 kb window)
#   5. Draws one stacked Manhattan plot, with the shared loci highlighted
#
# Packages (all on CRAN, nothing custom):
#   data.table : fast reading of large files + interval overlaps (foverlaps)
#   qqman      : the standard Manhattan plot function
#
#   install.packages(c("data.table", "qqman"))
# =============================================================================
#install.packages(c("data.table", "qqman"))
library(data.table)
library(qqman)


# -----------------------------------------------------------------------------
# 1. Configuration: the only section you should need to edit
# -----------------------------------------------------------------------------
# Every GWAS names its columns differently. Inspect each file first:
#     fread("path/to/file.gz", nrows = 5)
# then map YOUR column names onto the four standard names on the left.
#
# SNP must be rsIDs (rs123...), because we compare traits by rsID.

work_dir <- getwd()
traits <- list(
  MA = list(
    file = paste0(work_dir,"/data/raw/Migraine_with_aura.cl.txt.gz"),                      # <-- edit
    cols = c(SNP = "rsID", CHR = "Chr", BP = "PosB38", P = "P") # <-- edit
  ),
  MO = list(
    file = paste0(work_dir, "/data/raw/Migraine_without_aura.cl.txt.gz"),                      # <-- edit
    cols = c(SNP = "rsID", CHR = "Chr", BP = "PosB38", P = "P") # <-- edit
  ),
  IS = list(
    file = paste0(work_dir, "/data/raw/GCST90104540_IS_EU.h.tsv.gz"),         # <-- edit
    cols = c(SNP = "rsid", CHR = "chromosome",
             BP  = "base_pair_location", P = "p_value")         # <-- check
#   ),
#   CES = list(
#     file = paste0(work_dir, "/data/raw/GCST90104541_CES_EU.h.tsv.gz"),         # <-- edit
#     cols = c(SNP = "rsid", CHR = "chromosome",
#              BP  = "base_pair_location", P = "p_value")         # <-- check
#   ),
#   SVS = list(
#     file = paste0(work_dir, "/data/raw/GCST90104543_SVS_EU.h.tsv.gz"),         # <-- edit
#     cols = c(SNP = "rsid", CHR = "chromosome",
#              BP  = "base_pair_location", P = "p_value")         # <-- check
#   ),
#   LAS = list(
#     file = paste0(work_dir, "/data/raw/GCST90104542_LAS_EU.h.tsv.gz"),         # <-- edit
#     cols = c(SNP = "rsid", CHR = "chromosome",
#              BP  = "base_pair_location", P = "p_value")         # <-- check
  ),
  TIA = list(
    file = paste0(work_dir, "/data/lifted/TIA_lifted_GRCh38.cl.txt.gz"),         # <-- edit
    cols = c(SNP = "SNP", CHR = "Chr_38",
             BP  = "bp_38", P = "P")         # <-- check
  )
)

gw_threshold <- 5e-8    # conventional genome-wide significance
window_kb    <- 500     # two hits closer than this count as the same locus
out_dir      <- "outputs/01_manhattan"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# -----------------------------------------------------------------------------
# 2. Load and standardise each file
# -----------------------------------------------------------------------------
load_sumstats <- function(file, cols) {
  # read only the four columns we need (much faster, much less memory)
  dt <- fread(file, select = unname(cols))
  setnames(dt, old = unname(cols), new = names(cols))
 
  # "chr1" -> 1. Sex chromosomes become NA and are dropped:
  # qqman needs numeric chromosomes, and LDSC uses autosomes only anyway.
  dt[, CHR := suppressWarnings(as.integer(sub("^chr", "", CHR, ignore.case = TRUE)))]
  dt[, BP  := as.integer(BP)]
  dt[, P   := as.numeric(P)]
  dt <- dt[!is.na(CHR) & !is.na(BP) & !is.na(P)]
 
  # Keep only real rsIDs, once each. Variants without an rsID are often
  # stored as "." or "" and share that value across millions of rows; any
  # join on SNP would then pair every such row with every other one.
  dt <- dt[grepl("^rs[0-9]+$", SNP)]
  dt <- unique(dt, by = "SNP")
 
  # Extremely strong signals can be stored as P = 0; -log10(0) is Inf.
  # Replace with the smallest positive number R can represent.
  dt[P == 0, P := .Machine$double.xmin]
  dt
}
 
gwas <- lapply(traits, function(t) load_sumstats(t$file, t$cols))
sapply(gwas, nrow)   # quick sanity check: number of SNPs per trait
 
 
# -----------------------------------------------------------------------------
# 3. Genome build check
# -----------------------------------------------------------------------------
# Comparing positions only makes sense if all files use the same build
# (GRCh37 vs GRCh38 positions differ). Simple test: for rsIDs present in two
# files, how often are CHR and BP identical? ~100% = same build, low = different.
 
for (pair in combn(names(gwas), 2, simplify = FALSE)) {
  m <- merge(gwas[[pair[1]]][, .(SNP, CHR, BP)],
             gwas[[pair[2]]][, .(SNP, CHR, BP)], by = "SNP")
  same_pos <- mean(m$CHR.x == m$CHR.y & m$BP.x == m$BP.y)
  cat(sprintf("%s vs %s: %.1f%% of %d shared rsIDs have identical positions\n",
              pair[1], pair[2], 100 * same_pos, nrow(m)))
}
# If a pair is far below 100%, stop and lift one file over before continuing.
 
 
# -----------------------------------------------------------------------------
# 4. Genomic inflation (lambda_GC): a bridge to LDSC
# -----------------------------------------------------------------------------
# lambda = median observed chi-square / median expected chi-square under the null.
# lambda > 1 can mean confounding (e.g. population stratification) OR simply
# true polygenic signal. LDSC (step 2) is the tool that separates the two.
 
lambda_gc <- sapply(gwas, function(dt) {
  median(qchisq(dt$P, df = 1, lower.tail = FALSE)) / qchisq(0.5, df = 1)
})
print(round(lambda_gc, 3))
fwrite(data.table(trait = names(lambda_gc), lambda_gc = lambda_gc),
       file.path(out_dir, "lambda_gc.csv"))
 
 
# -----------------------------------------------------------------------------
# 5. Find loci that are significant in more than one trait
# -----------------------------------------------------------------------------
# Why a window and not exact rsIDs? Because of linkage disequilibrium, two GWAS
# can find the SAME locus but report DIFFERENT lead SNPs. Matching exact rsIDs
# would miss most real overlaps.
 
# 5a. all genome-wide significant SNPs, one table, with a window around each
sig <- rbindlist(lapply(names(gwas), function(tr) {
  gwas[[tr]][P < gw_threshold, .(trait = tr, SNP, CHR, BP, P)]
}))
sig[, `:=`(start = BP - window_kb * 1000L, end = BP + window_kb * 1000L)]
setkey(sig, CHR, start, end)
 
# 5b. the same SNPs as single points, to test "does this point fall inside
#     a window of another trait?"
points <- sig[, .(other_trait = trait, CHR, start = BP, end = BP)]
 
# 5c. interval overlap: every (window, point) pair on the same chromosome
hits <- foverlaps(points, sig, by.x = c("CHR", "start", "end"),
                  type = "within", nomatch = 0L)
hits <- hits[trait != other_trait]   # drop a trait overlapping itself
 
# 5d. one row per significant SNP that is shared, and with which trait(s)
shared <- hits[, .(shared_with = paste(sort(unique(other_trait)), collapse = ",")),
               by = .(trait, SNP, CHR, BP, P)]
setorder(shared, CHR, BP)
fwrite(shared, file.path(out_dir, "shared_significant_snps.csv"))
 
cat("\nSignificant SNPs per trait:\n");      print(sig[, .N, by = trait])
cat("\nOf those, in a shared locus:\n");     print(shared[, .N, by = .(trait, shared_with)])
 
 
# -----------------------------------------------------------------------------
# 6. Stacked Manhattan plot with shared loci highlighted
# -----------------------------------------------------------------------------
# Plotting ~10 million points is slow and the non-significant ones overlap
# into a solid band anyway. We keep every SNP with P < 0.01 and a random 10%
# of the rest. The plot looks identical; nothing significant is removed.
# (Only for plotting: lambda and overlaps above use the full data.)
 
thin_for_plot <- function(dt, p_keep_all = 0.01, frac_rest = 0.10) {
  set.seed(1)   # reproducible thinning
  dt[P < p_keep_all | runif(.N) < frac_rest]
}
 
png(file.path(out_dir, "manhattan_stacked.png"),
    width = 14, height = 4 * length(gwas), units = "in", res = 150)
par(mfrow = c(length(gwas), 1), mar = c(4, 5, 3, 1))
 
for (tr in names(gwas)) {
  manhattan(thin_for_plot(gwas[[tr]]),
            main = sprintf("%s  (lambda_GC = %.2f)", tr, lambda_gc[[tr]]),
            genomewideline = -log10(gw_threshold),
            suggestiveline = FALSE,
            highlight = shared[trait == tr, SNP],   # green = shared locus
            col = c("grey30", "grey65"),
            cex = 0.5)
}
dev.off()
 
cat("\nDone. Outputs in", out_dir, "\n")