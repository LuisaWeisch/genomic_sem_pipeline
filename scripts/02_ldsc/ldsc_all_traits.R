#!/usr/bin/env Rscript
# =============================================================================
# ldsc_all_traits.R
#
# Runs GenomicSEM::ldsc() on EVERY trait in config/project.yaml that has a
# munged file, not only the four core traits listed in config/gsem.yaml.
# Used for the overview rg heatmap; the Genomic SEM models still use the
# 4-trait run from scripts/03_genomicSEM/genomicSEM.R (data/gsem/ldsc_output.rds).
#
# Output
#   data/gsem/all_traits/ldsc_output_all_traits.rds   (+ the ldsc() log)
#
# Then make the tables and heatmap with:
#   Rscript scripts/02_ldsc/ldsc_summary.R data/gsem/all_traits/ldsc_output_all_traits.rds outputs/02_ldsc/all_traits
#
# Run from the project root.
# =============================================================================

library(GenomicSEM)
library(yaml)

root    <- getwd()
project <- yaml::read_yaml(file.path(root, "config", "project.yaml"))

resolve_project_path <- function(path) {
  if (grepl("^(/|[A-Za-z]:[/\\\\])", path)) path else file.path(root, path)
}

# Same per-trait inputs as genomicSEM.R. Traits without a munged file
# (or missing N / prevalence) are skipped with a message.
required <- c("munged_file", "gsem_name", "ncase", "ncontrol", "prevalence")
keep <- vapply(names(project$traits), function(id) {
  tr <- project$traits[[id]]
  ok <- all(vapply(required, function(f) !is.null(tr[[f]]), logical(1))) &&
    file.exists(resolve_project_path(tr$munged_file))
  if (!ok) message("Skipping ", id, " (no munged file or missing N/prevalence)")
  ok
}, logical(1))
trait_config <- project$traits[keep]

traits          <- vapply(trait_config, function(tr) resolve_project_path(tr$munged_file), character(1))
trait_names     <- vapply(trait_config, `[[`, character(1), "gsem_name")
sample_prev     <- vapply(trait_config, function(tr) tr$ncase / (tr$ncase + tr$ncontrol), numeric(1))
population_prev <- vapply(trait_config, `[[`, numeric(1), "prevalence")

print(data.frame(trait = trait_names, sample_prev = round(sample_prev, 4),
                 population_prev = population_prev, row.names = NULL))

# ldsc() writes its log to the working directory, so run it inside the output dir
out_dir <- file.path(root, "data", "gsem", "all_traits")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
setwd(out_dir)

ldsc_out <- GenomicSEM::ldsc(
  traits          = traits,
  sample.prev     = sample_prev,
  population.prev = population_prev,
  ld              = resolve_project_path(project$reference$ld_scores),
  wld             = resolve_project_path(project$reference$regression_weights),
  trait.names     = trait_names,
  stand           = TRUE   # ldsc_summary.R needs S_Stand / V_Stand
)

setwd(root)
saveRDS(ldsc_out, file.path(out_dir, "ldsc_output_all_traits.rds"))
message("Saved ", file.path(out_dir, "ldsc_output_all_traits.rds"))
