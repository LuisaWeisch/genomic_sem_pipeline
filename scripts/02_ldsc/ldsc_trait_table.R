#!/usr/bin/env Rscript
# =============================================================================
# ldsc_trait_table.R
#
# One row per trait with the univariate LDSC results: Mean Chi^2, Lambda GC,
# intercept, ratio, observed- and liability-scale h2.
#
# GenomicSEM::ldsc() only PRINTS Mean Chi^2 / Lambda GC / intercept / ratio to
# its log file; they are not stored in the returned object. So this script
# parses the log, and takes liability h2 (+ SE) from the saved .rds.
#
# RUN (from the project root)
#   Rscript scripts/02_ldsc/ldsc_trait_table.R [ldsc_dir] [rds] [out_csv]
# Defaults are the all-traits run from scripts/02_ldsc/ldsc_all_traits.R:
#   ldsc_dir = data/gsem/all_traits
#   rds      = data/gsem/all_traits/ldsc_output_all_traits.rds
#   out_csv  = outputs/02_ldsc/all_traits/ldsc_trait_table.csv
# =============================================================================

suppressPackageStartupMessages(library(yaml))
`%||%` <- function(a, b) if (is.null(a)) b else a

args     <- commandArgs(trailingOnly = TRUE)
ldsc_dir <- if (length(args) >= 1) args[1] else "data/gsem/all_traits"
rds_path <- if (length(args) >= 2) args[2] else file.path(ldsc_dir, "ldsc_output_all_traits.rds")
out_csv  <- if (length(args) >= 3) args[3] else "outputs/02_ldsc/all_traits/ldsc_trait_table.csv"

log_file <- list.files(ldsc_dir, pattern = "_ldsc\\.log$", full.names = TRUE)
if (length(log_file) != 1) stop("Expected exactly one *_ldsc.log in ", ldsc_dir, ", found ", length(log_file))
log <- readLines(log_file)

# ---- 1. Parse the univariate blocks of the log ------------------------------
# Each trait has a block like:
#   Heritability Results for trait: <path>.sumstats.gz
#   Mean Chi^2 across remaining SNPs: 1.1245
#   Lambda GC: 1.1081
#   Intercept: 1.0123 (0.0069)
#   Ratio: 0.0985 (0.0556)
#   Total Observed Scale h2: 0.0042 (5e-04)
value_after <- function(line, key) trimws(substring(line, regexpr(key, line, fixed = TRUE) + nchar(key)))
est <- function(x) as.numeric(sub("\\s*\\(.*$", "", x))
se  <- function(x) as.numeric(sub("^.*\\((.*)\\).*$", "\\1", x))

# "Removing 0 SNPs with Chi^2 > ...; N remain" comes right after each file is
# read in, in the same order as the traits.
n_snps <- as.numeric(sub("^.*; (\\d+) remain.*$", "\\1",
                         grep("^Removing .* SNPs with Chi\\^2", log, value = TRUE)))

starts <- grep("^Heritability Results for trait:", log)
rows <- lapply(seq_along(starts), function(j) {
  block <- log[starts[j]:(starts[j] + 6)]
  get   <- function(key) value_after(grep(key, block, value = TRUE, fixed = TRUE)[1], key)
  # Ratio is printed as "NA" (or a note) when Mean Chi^2 <= 1
  ratio <- get("Ratio:")
  data.frame(
    munged_file  = basename(trimws(value_after(block[1], "trait:"))),
    n_snps       = n_snps[j],
    mean_chi2    = as.numeric(get("Mean Chi^2 across remaining SNPs:")),
    lambda_gc    = as.numeric(get("Lambda GC:")),
    intercept    = est(get("Intercept:")),
    intercept_se = se(get("Intercept:")),
    ratio        = suppressWarnings(est(ratio)),
    ratio_se     = suppressWarnings(se(ratio)),
    h2_obs       = est(get("Total Observed Scale h2:")),
    h2_obs_se    = se(get("Total Observed Scale h2:"))
  )
})
tab <- do.call(rbind, rows)

# ---- 2. Trait metadata from project.yaml / labels from config/gsem*.yaml -----
proj <- yaml::read_yaml("config/project.yaml")$traits
labels <- list()
for (f in list.files("config", pattern = "^gsem.*\\.yaml$", full.names = TRUE)) {
  labels <- modifyList(labels, as.list(yaml::read_yaml(f)$genomic_sem$trait_labels))
}

ids <- names(proj)[match(tab$munged_file,
                         vapply(proj, function(tr) basename(tr$munged_file %||% NA_character_), character(1)))]
meta <- do.call(rbind, lapply(ids, function(id) {
  tr <- proj[[id]]
  data.frame(trait = id,
             label = labels[[id]] %||% toupper(tr$gsem_name),
             gsem_name = tr$gsem_name,
             ncase = tr$ncase, ncontrol = tr$ncontrol,
             sample_prev = tr$ncase / (tr$ncase + tr$ncontrol),
             pop_prev = tr$prevalence)
}))

# ---- 3. Liability-scale h2 from the saved ldsc() object ---------------------
# Diagonal of S = liability h2. V is ordered like the column-wise lower
# triangle of S, so map (i, i) to its row in V.
ldsc_out <- readRDS(rds_path)
k <- ncol(ldsc_out$S)
vech_index <- matrix(NA_integer_, k, k)
vech_index[lower.tri(vech_index, diag = TRUE)] <- seq_len(k * (k + 1) / 2)
liab <- data.frame(gsem_name  = colnames(ldsc_out$S),
                   h2_liab    = diag(ldsc_out$S),
                   h2_liab_se = sqrt(diag(ldsc_out$V)[diag(vech_index)]))
liab$h2_z <- liab$h2_liab / liab$h2_liab_se

# ---- 4. Combine and write --------------------------------------------------
out <- merge(cbind(meta, tab), liab, by = "gsem_name", sort = FALSE)
out <- out[, c("trait", "label", "ncase", "ncontrol", "sample_prev", "pop_prev",
               "n_snps", "mean_chi2", "lambda_gc", "intercept", "intercept_se",
               "ratio", "ratio_se", "h2_obs", "h2_obs_se",
               "h2_liab", "h2_liab_se", "h2_z")]

dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
write.csv(out, out_csv, row.names = FALSE)
print(format(out[, -1], digits = 4), row.names = FALSE)
message("\nWritten to ", out_csv)
