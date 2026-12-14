"""
collect_gsem_results.py

Collects the results of every Genomic SEM model set (A to F) into ONE Excel
workbook, so nothing has to be copied by hand.

Input  : outputs/gsem_models*/model_fit_comparison.csv   (fit per model)
         outputs/gsem_models*/modelN_results.csv         (estimates per model)
Output : results/gsem_summary/gsem_all_models.xlsx with the sheets
           Fit         one row per model: chi2, df, AIC, CFI, SRMR + admissibility checks
           Estimates   one row per parameter per model (long format, use Excel filters)
           A ... F     one sheet per set: parameters as rows, models as columns
                       (standardized estimates, STD_Genotype)

Run from the pipeline folder after any model rerun:
    python3 scripts/03_genomicSEM/collect_gsem_results.py
"""

from pathlib import Path
import numpy as np
import pandas as pd

OUTPUTS = Path("outputs")
OUTFILE = Path("results/gsem_summary/gsem_all_models.xlsx")

# Set letter -> output folder (same letters as in the report)
SETS = {
    "A": "gsem_models",
    "B": "gsem_models_tia_crossload",
    "C": "gsem_models_subtypes",
    "D": "gsem_models_subtypes_tia_crossload",
    "E": "gsem_models_subtypes_noTIA",
    "F": "gsem_models_subtypes_alt",
}

NUMERIC = ["Unstand_Est", "Unstand_SE", "STD_Genotype", "STD_Genotype_SE", "STD_All", "p_value"]
BOUND = 0.001  # lower bound used for residual variances in the configs
# A trait whose residual sits at the bound gets a standardized loading slightly above 1
# (e.g. TIA 1.011 in A5). Only loadings above 1 + TOL are flagged as Heywood cases.
TOL = 0.02


def read_estimates(folder, set_letter):
    """Read all modelN_results.csv files of one set into one long table."""
    tables = []
    for f in sorted(folder.glob("model*_results.csv"), key=lambda p: int(p.stem[5:-8])):
        df = pd.read_csv(f, dtype=str)
        df.insert(0, "Model", f"{set_letter}{f.stem[5:-8]}")   # model3_results -> B3
        df.insert(0, "Set", set_letter)
        tables.append(df)
    est = pd.concat(tables, ignore_index=True)
    # "< 5e-300" is how genomicSEM writes very small p values; keep it as 5e-300
    est["p_value"] = est["p_value"].str.replace("<", "", regex=False).str.strip()
    for col in NUMERIC:
        est[col] = pd.to_numeric(est[col], errors="coerce")       # "NaN", "" -> empty cell
    est.insert(2, "Parameter", est["lhs"] + " " + est["op"] + " " + est["rhs"])
    return est


def admissibility(est_model):
    """Simple checks per model, following the admissibility rules in the Methods."""
    load = est_model[est_model["op"] == "=~"]
    var = est_model[(est_model["op"] == "~~") & (est_model["lhs"] == est_model["rhs"])]
    resid = var[var["lhs"].str.islower()]                       # traits are lower case, factors capitalized
    cov = est_model[(est_model["op"] == "~~") & (est_model["lhs"] != est_model["rhs"])]

    # residual correlation = covariance / sqrt(var1 * var2), only for trait-trait covariances
    rvar = dict(zip(resid["lhs"], resid["Unstand_Est"]))
    res_cor = [r.Unstand_Est / np.sqrt(rvar[r.lhs] * rvar[r.rhs])
               for r in cov.itertuples() if r.lhs in rvar and r.rhs in rvar
               and rvar[r.lhs] > 0 and rvar[r.rhs] > 0]
    factor_cor = cov[~cov["lhs"].str.islower()]["STD_Genotype"]

    return pd.Series({
        "negative_residual": ", ".join(resid.loc[resid["Unstand_Est"] < 0, "lhs"]),
        "std_loading_above_1": ", ".join(load.loc[load["STD_Genotype"].abs() > 1 + TOL, "Parameter"]),
        "residual_cor_above_1": any(abs(x) > 1 for x in res_cor),
        "factor_cor_above_1": bool((factor_cor.abs() > 1).any()),
        "residual_at_bound": ", ".join(resid.loc[np.isclose(resid["Unstand_Est"], BOUND), "lhs"]),
    })


all_est, all_fit = [], []
for letter, folder_name in SETS.items():
    folder = OUTPUTS / folder_name
    est = read_estimates(folder, letter)
    fit = pd.read_csv(folder / "model_fit_comparison.csv")
    fit["Model"] = letter + fit["model"].str.replace("model", "")
    fit = fit.drop(columns="model")
    # models with estimates but without fit statistics (e.g. failed or df < 0) still get a row
    checks = est.groupby("Model")[["Parameter", "lhs", "op", "rhs", "Unstand_Est", "STD_Genotype"]].apply(admissibility).reset_index()
    fit = checks.merge(fit, on="Model", how="left")
    fit.insert(0, "Set", letter)
    fit["admissible"] = ((fit["negative_residual"] == "") & (fit["std_loading_above_1"] == "")
                         & ~fit["residual_cor_above_1"] & ~fit["factor_cor_above_1"]
                         & (fit["df"] >= 0))
    all_est.append(est)
    all_fit.append(fit)

est = pd.concat(all_est, ignore_index=True)
fit = pd.concat(all_fit, ignore_index=True)
fit["model_nr"] = fit["Model"].str[1:].astype(int)
fit = fit.sort_values(["Set", "model_nr"]).drop(columns="model_nr")
fit = fit[["Set", "Model", "chisq", "df", "p_chisq", "AIC", "CFI", "SRMR", "admissible",
           "negative_residual", "std_loading_above_1", "residual_cor_above_1",
           "factor_cor_above_1", "residual_at_bound"]]

OUTFILE.parent.mkdir(parents=True, exist_ok=True)
with pd.ExcelWriter(OUTFILE, engine="openpyxl") as xl:
    fit.to_excel(xl, sheet_name="Fit", index=False)
    est.to_excel(xl, sheet_name="Estimates", index=False)
    # one wide sheet per set: parameters x models, standardized estimates
    for letter in SETS:
        sub = est[est["Set"] == letter]
        order = sorted(sub["Model"].unique(), key=lambda m: int(m[1:]))
        wide = sub.pivot_table(index="Parameter", columns="Model", values="STD_Genotype",
                               aggfunc="first", sort=False)[order]
        wide.to_excel(xl, sheet_name=letter)
    # freeze the header row and widen columns a bit, so the sheets are readable
    for ws in xl.book.worksheets:
        ws.freeze_panes = "B2"
        for col in ws.columns:
            ws.column_dimensions[col[0].column_letter].width = 16

print(f"Wrote {OUTFILE}: {len(fit)} models, {len(est)} estimates")
