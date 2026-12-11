
#!/usr/bin/env python
"""Step 3: validate trait metadata, check LDSC munging columns, and save a renamed processed file."""

import argparse
import os

import pandas as pd
import yaml


ALLOWED_COLUMN_ALIASES = {
    "SNP": ["snp", "markername", "snpid", "rs", "rsid", "rs_number", "rs_numbers"],
    "P": ["p", "pvalue", "p_value", "pval", "p_val", "gc_pvalue"],
    "A1": ["a1", "allele1", "allele_1", "effect_allele", "reference_allele", "inc_allele", "ea"],
    "A2": ["a2", "allele2", "allele_2", "other_allele", "non_effect_allele", "dec_allele", "nea", "oa"],
    "FRQ": ["eaf", "frq", "maf", "frq_u", "f_u", "EAFrq", "effect_allele_freq", "effect_allele_frq"],
    "OR": ["or", "odds_ratio"],
    "BETA": ["beta", "b", "effects", "effect"],
    "Z": ["zscore", "z_score", "gc_zscore", "z"],
    "INFO": ["info"],
}

REQUIRED_COLUMNS = ["SNP", "P", "A1", "A2", "FRQ"]
SAMPLE_COLUMNS = ["OR", "BETA", "Z"]
DEFAULT_OUTPUT_DIR = os.path.join("data", "preprocessed")

# Names LDSC recognizes for per-variant case/control sample sizes.  Preserve
# values supplied in the summary statistics rather than replacing them with
# the trait-level values from the YAML configuration.
CASE_SAMPLE_SIZE_COLUMNS = {"n_cas", "n_case", "n_cases", "ncase", "ncases"}
CONTROL_SAMPLE_SIZE_COLUMNS = {"n_con", "n_control", "n_controls", "ncontrol", "ncontrols"}

def parse_args():
    parser = argparse.ArgumentParser(
        description="Validate project YAML metadata and LDSC munging columns."
    )
    parser.add_argument(
        "--config",
        default="config/project.yaml",
        help="Path to the project YAML file (default: config/project.yaml)",
    )
    parser.add_argument(
        "--output-dir",
        default=DEFAULT_OUTPUT_DIR,
        help="Directory where preprocessed trait files will be written (default: data/preprocessed)",
    )
    parser.add_argument(
        "--skip-existing",
        action="store_true",
        help="Skip traits whose preprocessed output file already exists.",
    )
    return parser.parse_args()


def load_config(config_path):
    if not os.path.exists(config_path):
        raise IOError("Config file not found: {0}".format(config_path))

    with open(config_path, "r") as handle:
        config = yaml.safe_load(handle)

    if not config:
        raise ValueError("Config file is empty.")

    if "project" not in config or "traits" not in config:
        raise ValueError("Config must contain both 'project' and 'traits' sections.")

    return config


def normalize_header(header):
    header = header.strip().lower()
    header = header.replace("-", "_").replace(".", "_").replace(" ", "_")
    return header


def has_sample_size_column(columns, recognized_names):
    """Return whether *columns* already contain a recognized sample-size field."""
    return any(normalize_header(column) in recognized_names for column in columns)


def read_summary_file(file_path, chunksize=None):
    try:
        return pd.read_csv(
            file_path,
            sep=r"\s+",
            engine="python",
            compression="infer",
            chunksize=chunksize,
        )
    except Exception as exc:
        raise IOError("Could not read summary file '{0}': {1}".format(file_path, exc))


def read_header_names(file_path):
    try:
        df = pd.read_csv(
            file_path,
            sep=r"\s+",
            engine="python",
            compression="infer",
            nrows=0,
        )
    except Exception as exc:
        raise IOError("Could not read summary file '{0}': {1}".format(file_path, exc))
    return list(df.columns)


def read_header(file_path):
    return [normalize_header(name) for name in read_header_names(file_path)]


def parse_column_map(answer, header):
    # assigns column names to accepted column names - from config file
    mapping = {}
    normalized_header = set(header)
    parts = [part.strip() for part in answer.split(",") if part.strip()]
    for part in parts:
        if "=" not in part:
            raise ValueError(
                "Invalid mapping '{0}'. Expected format COLUMN=actual_name.".format(part)
            )
        canonical, actual = part.split("=", 1)
        canonical = canonical.strip().upper()
        actual = actual.strip()

        if normalize_header(actual) not in normalized_header:
            raise ValueError(
                "Column name '{0}' does not exist in the file header."
                .format(actual)
            )

        mapping[canonical] = actual
    return mapping


def build_alias_map(header):
    # returns a dictionary, with the change of column names
    alias_map = {}
    for canonical in REQUIRED_COLUMNS + SAMPLE_COLUMNS:
        for alias in ALLOWED_COLUMN_ALIASES[canonical]:
            if alias in header:
                alias_map[canonical] = alias
                break
    return alias_map


def validate_summary_values(df, trait_name, first_chunk=False):
    required_nonempty = ["SNP", "A1", "A2"]
    for column in required_nonempty:
        if column not in df.columns:
            raise ValueError("Trait '{0}' is missing required column '{1}'.".format(trait_name, column))
        values = df[column].astype(str)
        if values.isnull().any() or (values == "").any():
            raise ValueError("Trait '{0}' contains missing values in '{1}'.".format(trait_name, column))

    if "FRQ" in df.columns:
        frq_values = pd.to_numeric(df["FRQ"], errors="coerce")
        if frq_values.isnull().any():
            raise ValueError("Trait '{0}' contains non-numeric frequency values.".format(trait_name))
        if (frq_values < 0).any():
            raise ValueError("Trait '{0}' contains negative allele frequencies.".format(trait_name))
        if (frq_values > 100).any():
            raise ValueError("Trait '{0}' contains allele frequencies above 100, which is not valid.".format(trait_name))
        if (frq_values > 1).any():
            if first_chunk:
                print("Trait '{0}': FRQ appears to be in percent and will be scaled to 0-1.".format(trait_name))
            df["FRQ"] = frq_values / 100.0
        else:
            if first_chunk:
                print("Trait '{0}': FRQ is already on the 0-1 scale.".format(trait_name))
        if ((df["FRQ"] < 0) | (df["FRQ"] > 1)).any():
            raise ValueError("Trait '{0}' contains allele frequencies outside the [0, 1] range after scaling.".format(trait_name))


def rename_and_save_processed_file(trait_name, file_path, header_map, trait_cfg, output_dir):
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    output_path = os.path.join(output_dir, "{0}.tsv.gz".format(trait_name))
    chunk_iter = read_summary_file(file_path, chunksize=50000)
    first_chunk = True

    for chunk in chunk_iter:
        columns = list(chunk.columns)
        rename_map = {}

        for canonical, actual in header_map.items():
            match = None
            for column in columns:
                if normalize_header(column) == normalize_header(actual):
                    match = column
                    break
            if match is not None:
                rename_map[match] = canonical

        if rename_map:
            chunk.rename(columns=rename_map, inplace=True)

        if "ncase" in trait_cfg and not has_sample_size_column(
            chunk.columns, CASE_SAMPLE_SIZE_COLUMNS
        ):
            chunk["N_CAS"] = trait_cfg["ncase"]
        if "ncontrol" in trait_cfg and not has_sample_size_column(
            chunk.columns, CONTROL_SAMPLE_SIZE_COLUMNS
        ):
            chunk["N_CON"] = trait_cfg["ncontrol"]

        validate_summary_values(chunk, trait_name, first_chunk=first_chunk)

        if first_chunk:
            chunk.to_csv(output_path, sep="\t", index=False, compression="gzip")
            first_chunk = False
        else:
            chunk.to_csv(
                output_path,
                sep="\t",
                index=False,
                compression="gzip",
                mode="a",
                header=False,
            )

    print("Saved processed file for '{0}' to '{1}'.".format(trait_name, output_path))


def validate_trait_metadata(config, output_dir, skip_existing=False):
    project_cfg = config["project"]
    traits = config["traits"]

    if not isinstance(traits, dict) or not traits:
        raise ValueError("The 'traits' section must contain at least one trait entry.")

    if "ancestry" not in project_cfg and "ethnicity" not in project_cfg: ############################################################################### Why and? Shouldn't it be or?
        raise ValueError("The project-level config must define 'ancestry' or 'ethnicity'.")

    for trait_name, trait_cfg in traits.items():
        output_path = os.path.join(output_dir, "{0}.tsv.gz".format(trait_name))
        if skip_existing and os.path.exists(output_path):
            print("Skipping validation for trait '{0}'; output already exists: {1}".format(
                trait_name, output_path
            ))
            continue

        if "file" not in trait_cfg:
            raise ValueError("Trait '{0}' is missing a 'file' entry.".format(trait_name))

        file_path = trait_cfg["file"]
        if not os.path.exists(file_path):
            raise IOError(
                "Trait '{0}' file does not exist: {1}".format(trait_name, file_path)
            )

        required_fields = ["ncase", "ncontrol"]
        for field in required_fields:
            if field not in trait_cfg:
                raise ValueError(
                    "Trait '{0}' is missing required metadata field '{1}'.".format(
                        trait_name, field
                    )
                )
            
        if "prevalence" not in trait_cfg:
            ncase = trait_cfg.get("ncase")
            ncontrol = trait_cfg.get("ncontrol")
            trait_cfg["prevalence"] = ncase / (ncase + ncontrol)
            print("Trait '{0}' prevalence not provided. Calculated prevalence as {1:.4f} from ncase and ncontrol.".format(trait_name, trait_cfg["prevalence"]))


        if "ancestry" not in trait_cfg and "ethnicity" not in trait_cfg: #################################################################################################### Add warning, if ethnicity is not the same!, shold not be error, but just a warning!
            raise ValueError(
                "Trait '{0}' is missing 'ancestry' or 'ethnicity'.".format(trait_name)
            )

        print(
            "Trait '{0}' metadata looks complete: file, ncase, ncontrol, prevalence, ancestry/ethnicity.".format(
                trait_name
            )
        )

        header_names = read_header_names(file_path)
        header = read_header(file_path)
        print("-------------------------------------------------------------------------------------------")
        print("-------------------------------------------------------------------------------------------")
        print("Header for '{0}':\n"
              "{1}".format(trait_name, ", ".join(header_names)))
        print("-------------------------------------------------------------------------------------------")


        header_map = build_alias_map(header)

        missing_columns = []
        for canonical in REQUIRED_COLUMNS:
            if canonical not in header_map:
                missing_columns.append(canonical)

        effect_found = False
        for canonical in SAMPLE_COLUMNS:
            if canonical in header_map:
                effect_found = True
                break

        if not effect_found:
            missing_columns.append("OR or BETA or Z")

        trait_column_map = trait_cfg.get("column_map", {})
        print(trait_cfg)
        print(trait_column_map)
        if not isinstance(trait_column_map, dict):
            raise ValueError("Trait '{0}' has an invalid 'column_map' entry.".format(trait_name)) ########################################################################It should return which column is not correct!

        # Renaming of column names if needed
        for canonical in list(missing_columns):
            if canonical in trait_column_map:
                actual = trait_column_map[canonical]
                if normalize_header(actual) in set(normalize_header(name) for name in header_names):
                    header_map[canonical] = actual
                    missing_columns.remove(canonical)
                else:
                    print(
                        "WARNING: Trait '{0}' has a missing or incorrect column name for '{1}': '{2}'. "
                        "Specify the correct name under 'column_map' in the YAML file.".format(
                            trait_name, canonical, actual
                        )
                    )
                    raise ValueError(
                        "Trait '{0}' column_map entry for '{1}' points to missing header '{2}'.".format(
                            trait_name, canonical, actual
                        )
                    )

        if missing_columns:
            print(
                "WARNING: Trait '{0}' has missing or incorrect column name(s): {1}. "
                "Specify the correct name(s) under 'column_map' in the YAML file.".format(
                    trait_name, ", ".join(missing_columns)
                )
            )
            raise ValueError(
                "Trait '{0}' cannot be processed until the missing column mapping is specified in the YAML file.".format(
                    trait_name
                )
            )

        rename_and_save_processed_file(trait_name, file_path, header_map, trait_cfg, output_dir)


def main():
    args = parse_args()
    try:
        config = load_config(args.config)
        validate_trait_metadata(config, args.output_dir, args.skip_existing)
        print("All trait files listed in the project YAML exist, metadata checks passed, and processed files were generated where needed.")
        return 0
    except Exception as exc:
        print("Validation failed: {0}".format(exc))
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
