#!/usr/bin/env Rscript
#install.packages("devtools")   # skip if using option B
#devtools::install_github("GenomicSEM/GenomicSEM")

library(GenomicSEM)
# if (!requireNamespace("GenomicSEM", quietly = TRUE)) {
#   stop("Package 'GenomicSEM' is required.", call. = FALSE)
# }
if (!requireNamespace("yaml", quietly = TRUE)) {
  stop("Package 'yaml' is required to read the configuration files.", call. = FALSE)
}

# Find the project root when this file is run with Rscript or loaded with
# source() from RStudio.  source() does not provide a --file= argument.
find_project_root <- function(start_dir) {
  candidate <- normalizePath(start_dir)
  repeat {
    if (file.exists(file.path(candidate, "config", "project.yaml"))) {
      return(candidate)
    }
    parent <- dirname(candidate)
    if (identical(parent, candidate)) break
    candidate <- parent
  }
  stop("Could not find config/project.yaml. Set the R working directory to the project directory.", call. = FALSE)
}

resolve_project_path <- function(path, root) {
  if (grepl("^(/|[A-Za-z]:[/\\\\])", path)) return(path)
  file.path(root, path)
}

command_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", command_args, value = TRUE)
start_dir <- if (length(file_arg)) dirname(sub("^--file=", "", file_arg[[1L]])) else getwd()
root <- find_project_root(start_dir)

# project.yaml: trait files, N and prevalences (always the same file)
project_path <- file.path(root, "config", "project.yaml")

# Which Genomic SEM config (traits + models) to use. Default: config/gsem.yaml
#   Rscript: pass it as first argument
#     Rscript scripts/03_genomicSEM/genomicSEM.R config/gsem_subtypes.yaml
#   RStudio / source(): set gsem_config_file first
#     gsem_config_file <- "config/gsem_subtypes.yaml"
#     source("scripts/03_genomicSEM/genomicSEM.R")
trailing_args <- commandArgs(trailingOnly = TRUE)
gsem_config_arg <- if (length(trailing_args)) {
  trailing_args[[1L]]
} else if (exists("gsem_config_file", envir = globalenv())) {
  get("gsem_config_file", envir = globalenv())
} else {
  NULL
}
gsem_config_path <- if (!is.null(gsem_config_arg)) {
  resolve_project_path(gsem_config_arg, root)
} else {
  file.path(root, "config", "gsem.yaml")
}
if (!is.null(gsem_config_arg) && !file.exists(gsem_config_path)) {
  stop("Genomic SEM config not found: ", gsem_config_path, call. = FALSE)
}
message("Using Genomic SEM config: ", gsem_config_path)
project <- yaml::read_yaml(project_path)
if (file.exists(gsem_config_path)) {
  gsem_config <- yaml::read_yaml(gsem_config_path)$genomic_sem
} else {
  # Backward compatibility for projects that keep these settings in project.yaml.
  gsem_config <- project$genomic_sem
}

# Send the complete analysis record to a log file. `split = TRUE` retains
# regular output in the terminal; messages and errors are also captured.
log_path <- if (!is.null(gsem_config$analysis$log_file)) {
  resolve_project_path(gsem_config$analysis$log_file, root)
} else {
  file.path(root, "data", "gsem", "genomicSEM.log")
}
dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
log_connection <- file(log_path, open = "wt")
sink(log_connection, type = "output", split = TRUE)
sink(log_connection, type = "message")
message("Writing Genomic SEM log to: ", log_path)

if (is.null(gsem_config$traits) || length(gsem_config$traits) < 2L) {
  stop("genomic_sem.traits must list at least two traits.", call. = FALSE)
}
if (is.null(gsem_config$model1) || !nzchar(trimws(gsem_config$model1))) {
  stop("genomic_sem.model1 must contain a lavaan model specification.", call. = FALSE)
}

trait_ids <- unlist(gsem_config$traits, use.names = FALSE)
trait_config <- project$traits[trait_ids]
print(trait_config)
print(trait_ids)
if (length(trait_config) != length(trait_ids) || any(vapply(trait_config, is.null, logical(1)))) {
  stop("Every entry in genomic_sem.traits must be defined in traits.", call. = FALSE)
}

required_trait_fields <- c("munged_file", "gsem_name", "ncase", "ncontrol", "prevalence")
for (trait_id in trait_ids) {
  missing_fields <- required_trait_fields[!vapply(required_trait_fields, function(field) {
    !is.null(project$traits[[trait_id]][[field]])
  }, logical(1))]
  if (length(missing_fields)) {
    stop("Trait '", trait_id, "' is missing: ", paste(missing_fields, collapse = ", "), call. = FALSE)
  }
}

traits <- vapply(trait_config, function(trait) {
  resolve_project_path(trait$munged_file, root)
}, character(1))
trait_names <- vapply(trait_config, `[[`, character(1), "gsem_name")
sample_prev <- vapply(trait_config, function(trait) {
  trait$ncase / (trait$ncase + trait$ncontrol)
}, numeric(1))
population_prev <- vapply(trait_config, `[[`, numeric(1), "prevalence")
ld <- resolve_project_path(project$reference$ld_scores, root)
wld <- resolve_project_path(project$reference$regression_weights, root)

if (anyDuplicated(trait_names)) stop("Trait gsem_name values must be unique.", call. = FALSE)

# Print the exact resolved paths before checking them. This makes differences
# in trait IDs, filenames, extensions, and working directories visible.
trait_paths <- data.frame(
  trait_id = trait_ids,
  gsem_name = trait_names,
  munged_file = traits,
  exists = file.exists(traits),
  row.names = NULL
)
message("Munged summary-statistic files:")
print(trait_paths, row.names = FALSE)

if (any(!trait_paths$exists)) {
  missing_paths <- paste0(
    trait_paths$trait_id[!trait_paths$exists],
    " -> ",
    trait_paths$munged_file[!trait_paths$exists]
  )
  stop(
    "Missing munged trait file(s):\n  ",
    paste(missing_paths, collapse = "\n  "),
    call. = FALSE
  )
}
if (any(sample_prev <= 0 | sample_prev >= 1) || any(population_prev <= 0 | population_prev >= 1)) {
  stop("All sample and population prevalences must be strictly between 0 and 1.", call. = FALSE)
}

LDSCoutput <- GenomicSEM::ldsc(
  traits = traits,
  sample.prev = sample_prev,
  population.prev = population_prev,
  ld = ld,
  wld = wld,
  trait.names = trait_names,
  stand = isTRUE(gsem_config$stand)
)

print(LDSCoutput)

print(LDSCoutput$S)

# Save the full LDSC object so it never has to be recomputed just to look at it.
# scripts/02_ldsc/ldsc_summary.R reads this file and writes the h2/rg tables, heatmap
# and exploratory factor analysis to outputs/02_ldsc/core_traits/ (figures in figures/).
gsem_dir <- if (!is.null(gsem_config$analysis$output_dir)) {
  resolve_project_path(gsem_config$analysis$output_dir, root)
} else {
  file.path(root, "data", "gsem")
}
dir.create(gsem_dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(LDSCoutput, file.path(gsem_dir, "ldsc_output.rds"))
write.csv(LDSCoutput$S, file.path(gsem_dir, "S.csv"))
write.csv(LDSCoutput$V, file.path(gsem_dir, "V.csv"))
message("Saved LDSC output to ", gsem_dir)

#------------------------------------------------------------
# Step 4: fit every modelN from gsem.yaml to S and V
#------------------------------------------------------------
# usermodel() compares the S matrix each model predicts with the observed S,
# weighting the differences by V (DWLS estimation).
# std.lv = TRUE fixes factor variances to 1, so standardized loadings read
# like correlations between trait and factor.

model_names <- grep("^model[0-9]+$", names(gsem_config), value = TRUE)
model_names <- model_names[vapply(model_names, function(name) {
  is.character(gsem_config[[name]]) && nzchar(trimws(gsem_config[[name]]))
}, logical(1))]

model_dir <- if (!is.null(gsem_config$analysis$model_dir)) {
  resolve_project_path(gsem_config$analysis$model_dir, root)
} else {
  file.path(root, "outputs", "03_gsem", "primary")
}
dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)

fits <- setNames(vector("list", length(model_names)), model_names)
for (model_name in model_names) {
  message("\n==== Fitting ", model_name, " ====")
  cat(gsem_config[[model_name]], "\n")

  # tryCatch: if one model fails (e.g. not identified), report it and
  # continue with the next model instead of stopping the whole script.
  fits[[model_name]] <- tryCatch(
    GenomicSEM::usermodel(
      covstruc   = LDSCoutput,
      estimation = "DWLS",
      model      = gsem_config[[model_name]],
      std.lv     = TRUE
    ),
    error = function(e) {
      message("  ", model_name, " FAILED: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(fits[[model_name]])) next

  print(fits[[model_name]]$modelfit)   # chisq, df, p, AIC, CFI, SRMR
  print(fits[[model_name]]$results)    # loadings etc. (STD_Genotype = standardized)

  # parameter estimates per model
  write.csv(fits[[model_name]]$results,
            file.path(model_dir, paste0(model_name, "_results.csv")),
            row.names = FALSE)
}

# One table comparing the fit of all models that ran
fit_table <- do.call(rbind, lapply(names(fits), function(model_name) {
  if (is.null(fits[[model_name]])) return(NULL)
  data.frame(model = model_name, fits[[model_name]]$modelfit, row.names = NULL)
}))
message("\n==== Model comparison ====")
print(fit_table)
write.csv(fit_table, file.path(model_dir, "model_fit_comparison.csv"), row.names = FALSE)
saveRDS(fits, file.path(model_dir, "model_fits.rds"))
message("Saved model results to ", model_dir)

# Close the log file
sink(type = "message")
sink(type = "output")
close(log_connection)
