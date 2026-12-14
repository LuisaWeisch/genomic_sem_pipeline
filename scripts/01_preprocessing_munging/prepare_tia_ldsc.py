#!/usr/bin/env python3
# ============================================================
# prepare_tia_ldsc.py 

# Clean and prepare TIA Stage 1 European GWAS summary statistics for LDSC.
# Maps Chr + BP to rsID using LDSC LD-score files, removes palindromic SNPs,
# and ensures alleles are oriented to match HapMap3 reference.
# Check if it is in the same assembly format as the LDSC reference files (GRCh37/hg19).
# ============================================================

import gzip
import math
import os
import sys

import pandas as pd


# ============================================================
# Paths
# ============================================================

TIA_FILE = "data/raw/TIA_metaGWAS/TIA_Stage1_metaGWAS_EUR_maf0.01.gz"

LD_DIR = "data/reference/eur_w_ld_chr"

HM3_FILE = os.path.join(LD_DIR, "w_hm3.snplist")

OUTPUT_FILE = "data/preprocessed/TIA_Stage1_EUR_ldsc.tsv.gz"

QC_FILE = "data/preprocessed/TIA_Stage1_EUR_ldsc_QC.txt"

CHUNKSIZE = 500000


# ============================================================
# Helper functions
# ============================================================

def canonical_alleles(a1, a2):
    """
    Return alleles in uppercase.
    """
    return str(a1).upper(), str(a2).upper()


def is_palindromic(a1, a2):
    """
    A/T and C/G are palindromic SNPs.
    """
    pair = {a1, a2}
    return pair == {"A", "T"} or pair == {"C", "G"}


def valid_allele(a):
    return a in {"A", "C", "G", "T"}


# ============================================================
# Check input files
# ============================================================

if not os.path.exists(TIA_FILE):
    sys.exit("ERROR: TIA input file not found:\n{}".format(TIA_FILE))

if not os.path.exists(HM3_FILE):
    sys.exit("ERROR: HapMap3 SNP list not found:\n{}".format(HM3_FILE))

os.makedirs(os.path.dirname(OUTPUT_FILE), exist_ok=True)


# ============================================================
# 1. Read HapMap3 SNP list
# ============================================================

print("\n[1/4] Reading HapMap3 SNP list...")

hm3 = pd.read_csv(
    HM3_FILE,
    sep=r"\s+",
    dtype={"SNP": str, "A1": str, "A2": str}
)

hm3.columns = ["SNP", "HM3_A1", "HM3_A2"]

hm3["HM3_A1"] = hm3["HM3_A1"].str.upper()
hm3["HM3_A2"] = hm3["HM3_A2"].str.upper()

# Remove duplicate rsIDs if any
hm3 = hm3.drop_duplicates(subset="SNP")

print("HapMap3 SNPs: {:,}".format(len(hm3)))


# ============================================================
# 2. Build Chr + BP -> rsID mapping from LDSC LD scores
# ============================================================

print("\n[2/4] Building Chr + BP -> rsID mapping...")

mapping_parts = []

for chrom in range(1, 23):

    ld_file = os.path.join(
        LD_DIR,
        "{}.l2.ldscore.gz".format(chrom)
    )

    if not os.path.exists(ld_file):
        print("WARNING: Missing {}".format(ld_file))
        continue

    print("  Reading chromosome {}...".format(chrom))

    ld = pd.read_csv(
        ld_file,
        sep=r"\s+",
        usecols=["CHR", "SNP", "BP"],
        dtype={
            "CHR": str,
            "SNP": str,
            "BP": "int64"
        }
    )

    # Keep only HapMap3 SNPs
    ld = ld.merge(
        hm3[["SNP"]],
        on="SNP",
        how="inner"
    )

    mapping_parts.append(ld)

    del ld


if not mapping_parts:
    sys.exit("ERROR: No LDSC LD-score files could be read.")

mapping = pd.concat(mapping_parts, ignore_index=True)

# Standardize chromosome and position
mapping["CHR"] = mapping["CHR"].astype(str)
mapping["BP"] = mapping["BP"].astype("int64")

# Remove duplicate SNP IDs
mapping = mapping.drop_duplicates(subset="SNP")

# Check for duplicate Chr:BP positions
duplicate_positions = mapping.duplicated(
    subset=["CHR", "BP"],
    keep=False
)

n_duplicate_positions = duplicate_positions.sum()

print(
    "HapMap3 SNPs with LD-score positions: {:,}".format(
        len(mapping)
    )
)

print(
    "Chr:BP positions with multiple SNPs: {:,}".format(
        n_duplicate_positions
    )
)

# We cannot safely assign an rsID when multiple SNPs have
# exactly the same chromosome and position.
mapping_unique = mapping.loc[
    ~mapping.duplicated(
        subset=["CHR", "BP"],
        keep=False
    )
].copy()

print(
    "Unique Chr:BP -> rsID mappings: {:,}".format(
        len(mapping_unique)
    )
)


# ============================================================
# 3. Process TIA GWAS in chunks
# ============================================================

print("\n[3/4] Processing TIA GWAS...")

# Remove previous output if it exists
if os.path.exists(OUTPUT_FILE):
    os.remove(OUTPUT_FILE)

# Statistics
stats = {
    "input": 0,
    "invalid_alleles": 0,
    "invalid_numeric": 0,
    "mapped_position": 0,
    "unmapped_position": 0,
    "not_hm3": 0,
    "allele_match": 0,
    "allele_reverse": 0,
    "allele_complement": 0,
    "allele_complement_reverse": 0,
    "palindromic_removed": 0,
    "allele_mismatch": 0,
    "invalid_or": 0,
    "invalid_se": 0,
    "invalid_p": 0,
    "output": 0
}

first_output = True

usecols = [
    "Chr",
    "Pos",
    "Allele1",
    "Allele2",
    "Freq1",
    "StdErr",
    "OR",
    "P-value"
]

reader = pd.read_csv(
    TIA_FILE,
    sep=r"\s+",
    compression="gzip",
    usecols=usecols,
    chunksize=CHUNKSIZE,
    dtype={
        "Chr": str,
        "Pos": "Int64",
        "Allele1": str,
        "Allele2": str,
        "Freq1": float,
        "StdErr": float,
        "OR": float,
        "P-value": float
    }
)


for chunk_number, chunk in enumerate(reader, start=1):

    stats["input"] += len(chunk)

    print(
        "  Chunk {:,}: {:,} variants".format(
            chunk_number,
            len(chunk)
        )
    )

    # --------------------------------------------------------
    # Standardize alleles
    # --------------------------------------------------------

    chunk["Allele1"] = chunk["Allele1"].str.upper()
    chunk["Allele2"] = chunk["Allele2"].str.upper()

    valid = (
        chunk["Allele1"].isin(["A", "C", "G", "T"])
        & chunk["Allele2"].isin(["A", "C", "G", "T"])
    )

    stats["invalid_alleles"] += (~valid).sum()

    chunk = chunk.loc[valid].copy()

    # --------------------------------------------------------
    # Numeric QC
    # --------------------------------------------------------

    valid_numeric = (
        chunk["Pos"].notna()
        & chunk["OR"].notna()
        & chunk["StdErr"].notna()
        & chunk["P-value"].notna()
        & chunk["Freq1"].notna()
    )

    stats["invalid_numeric"] += (~valid_numeric).sum()

    chunk = chunk.loc[valid_numeric].copy()

    # OR must be > 0 because BETA = log(OR)
    valid_or = chunk["OR"] > 0

    stats["invalid_or"] += (~valid_or).sum()

    chunk = chunk.loc[valid_or].copy()

    # SE must be positive
    valid_se = chunk["StdErr"] > 0

    stats["invalid_se"] += (~valid_se).sum()

    chunk = chunk.loc[valid_se].copy()

    # P must be in (0, 1]
    valid_p = (
        (chunk["P-value"] > 0)
        & (chunk["P-value"] <= 1)
    )

    stats["invalid_p"] += (~valid_p).sum()

    chunk = chunk.loc[valid_p].copy()

    # --------------------------------------------------------
    # Remove palindromic SNPs
    # --------------------------------------------------------

    palindromic = (
        ((chunk["Allele1"] == "A") & (chunk["Allele2"] == "T"))
        | ((chunk["Allele1"] == "T") & (chunk["Allele2"] == "A"))
        | ((chunk["Allele1"] == "C") & (chunk["Allele2"] == "G"))
        | ((chunk["Allele1"] == "G") & (chunk["Allele2"] == "C"))
    )

    stats["palindromic_removed"] += palindromic.sum()

    chunk = chunk.loc[~palindromic].copy()

    # --------------------------------------------------------
    # Map Chr + Pos -> rsID
    # --------------------------------------------------------

    chunk["Chr"] = chunk["Chr"].astype(str)
    chunk["Pos"] = chunk["Pos"].astype("int64")

    chunk = chunk.merge(
        mapping_unique,
        left_on=["Chr", "Pos"],
        right_on=["CHR", "BP"],
        how="left"
    )

    mapped = chunk["SNP"].notna()

    stats["mapped_position"] += mapped.sum()
    stats["unmapped_position"] += (~mapped).sum()

    chunk = chunk.loc[mapped].copy()

    # --------------------------------------------------------
    # Keep only HapMap3 SNPs
    # --------------------------------------------------------

    # Because mapping was already restricted to HM3,
    # all mapped SNPs are HM3.
    stats["not_hm3"] += 0

    # --------------------------------------------------------
    # Add HapMap3 alleles
    # --------------------------------------------------------

    chunk = chunk.merge(
        hm3,
        on="SNP",
        how="left"
    )

    # --------------------------------------------------------
    # Determine allele orientation
    #
    # TIA:
    #   Allele1 = effect allele
    #   Allele2 = other allele
    #
    # HM3:
    #   HM3_A1 / HM3_A2 are reference alleles used by LDSC.
    #
    # We want output:
    #   A1 = effect allele
    #   A2 = other allele
    #   BETA = effect of A1
    #
    # Therefore:
    #
    # same:
    #   TIA A1/A2 == HM3 A1/A2
    #
    # reverse:
    #   TIA A1/A2 == HM3 A2/A1
    #
    # complement:
    #   TIA alleles are strand complement of HM3
    # --------------------------------------------------------

    complement = {
        "A": "T",
        "T": "A",
        "C": "G",
        "G": "C"
    }

    a1 = chunk["Allele1"]
    a2 = chunk["Allele2"]
    h1 = chunk["HM3_A1"]
    h2 = chunk["HM3_A2"]

    same = (a1 == h1) & (a2 == h2)

    reverse = (a1 == h2) & (a2 == h1)

    comp_a1 = a1.map(complement)
    comp_a2 = a2.map(complement)

    complement_match = (
        (comp_a1 == h1)
        & (comp_a2 == h2)
    )

    complement_reverse = (
        (comp_a1 == h2)
        & (comp_a2 == h1)
    )

    stats["allele_match"] += same.sum()
    stats["allele_reverse"] += reverse.sum()
    stats["allele_complement"] += complement_match.sum()
    stats["allele_complement_reverse"] += complement_reverse.sum()

    matched = (
        same
        | reverse
        | complement_match
        | complement_reverse
    )

    stats["allele_mismatch"] += (~matched).sum()

    chunk = chunk.loc[matched].copy()

    # --------------------------------------------------------
    # Calculate BETA
    # --------------------------------------------------------

    chunk["BETA"] = chunk["OR"].apply(math.log)

    # If the TIA alleles need to be reversed relative to HM3,
    # the effect allele changes, so flip BETA.
    #
    # This applies to:
    #   reverse
    #   complement_reverse
    #
    # Recalculate these masks after filtering.
    # --------------------------------------------------------

    a1 = chunk["Allele1"]
    a2 = chunk["Allele2"]
    h1 = chunk["HM3_A1"]
    h2 = chunk["HM3_A2"]

    reverse = (
        ((a1 == h2) & (a2 == h1))
    )

    comp_a1 = a1.map(complement)
    comp_a2 = a2.map(complement)

    complement_reverse = (
        (comp_a1 == h2)
        & (comp_a2 == h1)
    )

    flip = reverse | complement_reverse

    chunk.loc[flip, "BETA"] = -chunk.loc[flip, "BETA"]

    # --------------------------------------------------------
    # Set LDSC alleles
    # --------------------------------------------------------

    chunk["A1"] = chunk["HM3_A1"]
    chunk["A2"] = chunk["HM3_A2"]

    # --------------------------------------------------------
    # Create final output
    # --------------------------------------------------------

    output = chunk[
        ["SNP", "CHR", "BP", "A1", "A2", "Freq1", "BETA", "StdErr", "P-value"]
    ].copy()

    output.columns = [
        "SNP",
        "CHR",
        "BP",
        "A1",
        "A2",
        "FRQ",
        "BETA",
        "SE",
        "P"
    ]

    # Remove duplicate rsIDs within a chunk
    output = output.drop_duplicates(subset="SNP")

    stats["output"] += len(output)

    # --------------------------------------------------------
    # Write chunk
    # --------------------------------------------------------

    mode = "wt" if first_output else "at"

    with gzip.open(OUTPUT_FILE, mode) as f:
        output.to_csv(
            f,
            sep="\t",
            index=False,
            header=first_output
        )

    first_output = False


# ============================================================
# 4. Write QC report
# ============================================================

print("\n[4/4] Writing QC report...")

with open(QC_FILE, "w") as f:

    f.write("TIA Stage 1 European GWAS preprocessing QC\n")
    f.write("=" * 55 + "\n\n")

    f.write(
        "Input variants: {:,}\n".format(
            stats["input"]
        )
    )

    f.write(
        "Invalid alleles removed: {:,}\n".format(
            stats["invalid_alleles"]
        )
    )

    f.write(
        "Invalid numeric values removed: {:,}\n".format(
            stats["invalid_numeric"]
        )
    )

    f.write(
        "Invalid OR removed: {:,}\n".format(
            stats["invalid_or"]
        )
    )

    f.write(
        "Invalid SE removed: {:,}\n".format(
            stats["invalid_se"]
        )
    )

    f.write(
        "Invalid P removed: {:,}\n".format(
            stats["invalid_p"]
        )
    )

    f.write(
        "Palindromic SNPs removed: {:,}\n".format(
            stats["palindromic_removed"]
        )
    )

    f.write(
        "Variants mapped Chr:BP -> rsID: {:,}\n".format(
            stats["mapped_position"]
        )
    )

    f.write(
        "Variants without position mapping: {:,}\n".format(
            stats["unmapped_position"]
        )
    )

    f.write(
        "Allele matches: {:,}\n".format(
            stats["allele_match"]
        )
    )

    f.write(
        "Allele reverse matches: {:,}\n".format(
            stats["allele_reverse"]
        )
    )

    f.write(
        "Allele complement matches: {:,}\n".format(
            stats["allele_complement"]
        )
    )

    f.write(
        "Allele complement + reverse matches: {:,}\n".format(
            stats["allele_complement_reverse"]
        )
    )

    f.write(
        "Allele mismatches removed: {:,}\n".format(
            stats["allele_mismatch"]
        )
    )

    f.write(
        "Final LDSC variants: {:,}\n".format(
            stats["output"]
        )
    )


# ============================================================
# Finished
# ============================================================

print("\nDone!")
print("\nOutput:")
print(OUTPUT_FILE)

print("\nQC report:")
print(QC_FILE)

print("\nFinal variants: {:,}".format(stats["output"]))