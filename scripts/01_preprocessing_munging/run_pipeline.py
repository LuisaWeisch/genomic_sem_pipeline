#!/usr/bin/env python2

"""Run validation and LDSC munging, reusing existing output files."""

import os
import subprocess
import sys

import yaml # conda install pyyaml

with open("config/project.yaml") as f:
    cfg = yaml.safe_load(f)

traits = cfg["traits"]
hm3 = cfg["reference"]["hm3"]

preprocessed_files = [
    os.path.join("data", "preprocessed", "{}.tsv.gz".format(trait))
    for trait in traits
]
missing_preprocessed = [
    path for path in preprocessed_files if not os.path.exists(path)
]

if missing_preprocessed:
    print("Running validation for missing preprocessed file(s): {}".format(
        ", ".join(missing_preprocessed)
    ))

    # The validator processes every trait in the config and creates the
    # preprocessed files needed for munging.
    subprocess.check_call([
        sys.executable,
        "scripts/01_preprocessing_munging/validate.py",
        "--config",
        "config/project.yaml",
        "--output-dir",
        "data/preprocessed",
        "--skip-existing"
    ])
else:
    print("Skipping validation; all preprocessed files already exist.")


for trait, info in traits.items():

    input_file = info["file"]
    munged = os.path.join("data", "munging", "{}.sumstats.gz".format(trait))

    if os.path.exists(munged):
        print("Skipping munging for '{}'; output already exists: {}".format(
            trait, munged
        ))
        continue

    print("Munging trait: {}".format(trait))

    subprocess.check_call([
        sys.executable,
        "ldsc/munge_sumstats.py",
        "--sumstats", input_file,
        "--out", os.path.join("data", "munging", trait),
        "--N-cas", str(info["ncase"]),
        "--N-con", str(info["ncontrol"]),
        "--merge-alleles", hm3,
        "--chunksize", "50000"
        #"--ignore", "BETA"
    ])
