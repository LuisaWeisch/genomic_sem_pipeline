#!/usr/bin/env python3
"""
fuma_significant_genes.py
=========================

Summarises downloaded FUMA results offline (no FUMA website needed).

WHAT FUMA GIVES YOU (two independent ways of linking a GWAS to genes)
--------------------------------------------------------------------
1. SNP2GENE  (files: GenomicRiskLoci.txt, genes.txt)
   Starts from genome-wide significant SNPs (p < 5e-8), groups them into
   "genomic risk loci" and maps each locus to nearby genes. In your runs only
   positional mapping was switched on (eQTL and chromatin mapping = off), so a
   gene is "mapped" when a significant SNP lies within 10 kb of it.
   -> Answers: "which genes sit under my GWAS peaks?"

2. MAGMA     (files: magma.genes.out, magma.gsa.out, magma_exp_*.gsa.out)
   Uses ALL SNPs, not only the top hits. For each gene it combines the
   p-values of the SNPs inside it into one gene-level test. Because ~17,500
   genes are tested, a gene counts as significant only after Bonferroni
   correction: p < 0.05 / number_of_genes  (about 2.9e-6).
   The gene results are then reused for
     - gene-set analysis    (are genes of a pathway jointly associated?)
     - tissue analysis      (are genes expressed in a GTEx tissue more
                             associated than other genes?)
   -> Answers: "which genes, pathways and tissues carry the signal?"

INPUT
-----
A folder containing one sub-folder per FUMA job (the unzipped download).
Only sub-folders that contain magma.genes.out are analysed, because the
non-MAGMA downloads hold identical SNP2GENE files.

OUTPUT  (written to <fuma_folder>/summary/)
------
  <trait>_magma_significant_genes.tsv   Bonferroni-significant MAGMA genes
  <trait>_mapped_genes.tsv              SNP2GENE positional genes + locus info
  <trait>_risk_loci.tsv                 one row per genomic risk locus
  <trait>_genesets.tsv                  top gene sets (significant ones flagged)
  <trait>_tissues.tsv                   GTEx tissue results (significant flagged)
  <trait>_magma_manhattan.png           gene-level Manhattan plot
  <trait>_tissues.png                   tissue enrichment bar plot
  shared_genes.tsv                      genes significant/mapped in >1 trait
  SUMMARY.md                            human-readable overview

USAGE
-----
  python3 fuma_significant_genes.py /path/to/04_fuma
"""

import sys
from pathlib import Path

import pandas as pd
import matplotlib
matplotlib.use("Agg")          # draw to files, no window needed
import matplotlib.pyplot as plt

ALPHA = 0.05                   # family-wise error rate used for Bonferroni


# --------------------------------------------------------------------------
# Small helpers
# --------------------------------------------------------------------------
def trait_name(folder: Path) -> str:
    """'FUMA_MigraineMAGMA' -> 'Migraine'."""
    return folder.name.replace("FUMA_", "").replace("MAGMA", "")


def read_magma_table(path: Path) -> pd.DataFrame:
    """MAGMA .gsa.out files are whitespace separated with '#' comment lines."""
    return pd.read_csv(path, sep=r"\s+", comment="#")


def bonferroni(df: pd.DataFrame, p_col: str = "P") -> pd.DataFrame:
    """Add the Bonferroni threshold and a True/False 'significant' column."""
    threshold = ALPHA / len(df)
    df = df.copy()
    df["bonferroni_threshold"] = threshold
    df["significant"] = df[p_col] < threshold
    return df.sort_values(p_col)


# --------------------------------------------------------------------------
# 1. MAGMA gene-based results
# --------------------------------------------------------------------------
def magma_genes(folder: Path, mapped: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Read magma.genes.out (one row per gene, column P = gene p-value).
    Returns (all genes with significance flag, significant genes only).
    Significant genes are annotated with whether SNP2GENE also mapped them.
    """
    genes = pd.read_csv(folder / "magma.genes.out", sep="\t")
    genes = bonferroni(genes)

    # Is the gene also a positional (SNP2GENE) gene? Then both methods agree.
    locus_of = dict(zip(mapped["ensg"], mapped["GenomicLocus"]))
    genes["also_SNP2GENE_mapped"] = genes["GENE"].isin(locus_of)
    genes["GenomicLocus"] = genes["GENE"].map(locus_of)

    cols = ["SYMBOL", "GENE", "CHR", "START", "STOP", "NSNPS", "ZSTAT", "P",
            "bonferroni_threshold", "also_SNP2GENE_mapped", "GenomicLocus"]
    significant = genes.loc[genes["significant"], cols]
    return genes, significant


# --------------------------------------------------------------------------
# 2. SNP2GENE: risk loci and mapped genes
# --------------------------------------------------------------------------
def snp2gene(folder: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    loci = pd.read_csv(folder / "GenomicRiskLoci.txt", sep="\t")
    mapped = pd.read_csv(folder / "genes.txt", sep="\t")

    # Collect the mapped gene symbols per locus, so each locus row lists its genes
    genes_per_locus = (mapped.assign(GenomicLocus=mapped["GenomicLocus"].astype(str).str.split(":"))
                             .explode("GenomicLocus")           # a gene can span 2 loci ("3:4")
                             .assign(GenomicLocus=lambda d: d["GenomicLocus"].astype(int))
                             .groupby("GenomicLocus")["symbol"]
                             .apply(lambda s: ";".join(sorted(set(s)))))
    loci["mapped_genes"] = loci["GenomicLocus"].map(genes_per_locus).fillna("-")
    loci = loci[["GenomicLocus", "rsID", "chr", "pos", "p", "start", "end",
                 "nIndSigSNPs", "mapped_genes"]].rename(columns={"rsID": "top_SNP"})

    mapped = mapped[["symbol", "ensg", "chr", "start", "end", "type", "pLI",
                     "minGwasP", "IndSigSNPs", "GenomicLocus"]].sort_values("minGwasP")
    return loci, mapped


# --------------------------------------------------------------------------
# 3. Gene-set and tissue analyses (both built on the MAGMA gene results)
# --------------------------------------------------------------------------
def gene_sets(folder: Path) -> pd.DataFrame:
    sets = bonferroni(read_magma_table(folder / "magma.gsa.out"))
    return sets[["FULL_NAME", "NGENES", "BETA", "SE", "P",
                 "bonferroni_threshold", "significant"]]


def tissues(folder: Path) -> pd.DataFrame:
    """Combine the 54 detailed and 30 general GTEx v8 tissue tests."""
    out = []
    for f, label in [("magma_exp_gtex_v8_ts_avg_log2TPM.gsa.out", "54 tissues"),
                     ("magma_exp_gtex_v8_ts_general_avg_log2TPM.gsa.out", "30 general tissues")]:
        if (folder / f).exists():
            t = bonferroni(read_magma_table(folder / f))   # correct within each panel
            t["panel"] = label
            out.append(t[["panel", "VARIABLE", "BETA", "SE", "P",
                          "bonferroni_threshold", "significant"]])
    return pd.concat(out).rename(columns={"VARIABLE": "tissue"})


# --------------------------------------------------------------------------
# 4. Plots
# --------------------------------------------------------------------------
def manhattan(genes: pd.DataFrame, trait: str, out: Path) -> None:
    """Gene-level Manhattan: x = genome position, y = -log10(MAGMA p)."""
    import numpy as np
    g = genes.copy()
    g["CHR"] = pd.to_numeric(g["CHR"], errors="coerce")
    g = g.dropna(subset=["CHR"]).sort_values(["CHR", "START"])
    # cumulative position so chromosomes sit side by side
    offsets = g.groupby("CHR")["STOP"].max().cumsum().shift(fill_value=0)
    g["x"] = g["START"] + g["CHR"].map(offsets)
    g["logp"] = -np.log10(g["P"])

    fig, ax = plt.subplots(figsize=(12, 4))
    for chrom, d in g.groupby("CHR"):
        ax.scatter(d["x"], d["logp"], s=4, color="#4C72B0" if chrom % 2 else "#A1B5D8")
    thr = -np.log10(genes["bonferroni_threshold"].iloc[0])
    ax.axhline(thr, color="crimson", lw=1, ls="--", label="Bonferroni")
    for _, r in g[g["significant"]].nsmallest(15, "P").iterrows():   # label top genes
        ax.annotate(r["SYMBOL"], (r["x"], r["logp"]), fontsize=7, xytext=(2, 2),
                    textcoords="offset points")
    centers = g.groupby("CHR")["x"].median()
    ax.set_xticks(centers.values, [int(c) for c in centers.index], fontsize=7)
    ax.set_xlabel("Chromosome"); ax.set_ylabel("-log10(P)")
    ax.set_title(f"MAGMA gene-based test: {trait}"); ax.legend(frameon=False)
    fig.tight_layout(); fig.savefig(out, dpi=200); plt.close(fig)


def tissue_plot(t: pd.DataFrame, trait: str, out: Path) -> None:
    import numpy as np
    d = t[t["panel"] == "54 tissues"].sort_values("P", ascending=False)
    fig, ax = plt.subplots(figsize=(6, 11))
    colors = ["crimson" if s else "#8C8C8C" for s in d["significant"]]
    ax.barh(d["tissue"].str.replace("_", " "), -np.log10(d["P"]), color=colors)
    ax.axvline(-np.log10(d["bonferroni_threshold"].iloc[0]), color="crimson", ls="--", lw=1)
    ax.set_xlabel("-log10(P)"); ax.set_title(f"GTEx v8 tissue enrichment: {trait}")
    ax.tick_params(axis="y", labelsize=7)
    fig.tight_layout(); fig.savefig(out, dpi=200); plt.close(fig)


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------
def main(fuma_dir: Path) -> None:
    out_dir = fuma_dir / "summary"
    out_dir.mkdir(exist_ok=True)
    jobs = sorted(p.parent for p in fuma_dir.glob("*/magma.genes.out"))
    if not jobs:
        sys.exit("No sub-folder with magma.genes.out found.")

    report = ["# FUMA results summary\n",
              f"Bonferroni correction at alpha = {ALPHA} within each analysis.\n"]
    per_trait_genes = {}       # trait -> set of genes (MAGMA significant or mapped)

    for folder in jobs:
        trait = trait_name(folder)
        print(f"Analysing {trait} ({folder.name})")

        loci, mapped = snp2gene(folder)
        all_genes, sig_genes = magma_genes(folder, mapped)
        sets = gene_sets(folder)
        tis = tissues(folder)

        loci.to_csv(out_dir / f"{trait}_risk_loci.tsv", sep="\t", index=False)
        mapped.to_csv(out_dir / f"{trait}_mapped_genes.tsv", sep="\t", index=False)
        sig_genes.to_csv(out_dir / f"{trait}_magma_significant_genes.tsv", sep="\t", index=False)
        sets.head(100).to_csv(out_dir / f"{trait}_genesets.tsv", sep="\t", index=False)
        tis.to_csv(out_dir / f"{trait}_tissues.tsv", sep="\t", index=False)
        manhattan(all_genes, trait, out_dir / f"{trait}_magma_manhattan.png")
        tissue_plot(tis, trait, out_dir / f"{trait}_tissues.png")

        per_trait_genes[trait] = {
            "MAGMA": set(sig_genes["SYMBOL"]),
            "SNP2GENE": set(mapped["symbol"]),
        }

        # ---- text summary for this trait --------------------------------
        n_tested = len(all_genes)
        thr = all_genes["bonferroni_threshold"].iloc[0]
        both = sig_genes[sig_genes["also_SNP2GENE_mapped"]]["SYMBOL"].tolist()
        report += [
            f"\n## {trait}\n",
            f"- Genomic risk loci: **{len(loci)}**",
            f"- SNP2GENE positionally mapped genes: **{len(mapped)}**",
            f"- MAGMA genes tested: {n_tested:,}; Bonferroni threshold p < {thr:.2e}",
            f"- MAGMA significant genes: **{len(sig_genes)}**",
            f"- Supported by both MAGMA and SNP2GENE: {', '.join(both) or 'none'}",
            f"- Significant gene sets: {int(sets['significant'].sum())} of {len(sets):,}",
            f"- Significant tissues (54-tissue panel): "
            f"{', '.join(tis[(tis['panel'] == '54 tissues') & tis['significant']]['tissue']) or 'none'}\n",
            "### Risk loci\n",
            loci[["GenomicLocus", "top_SNP", "chr", "pos", "p", "mapped_genes"]]
                .to_markdown(index=False, floatfmt=".2e"),
            "\n### MAGMA significant genes\n",
            sig_genes[["SYMBOL", "CHR", "NSNPS", "ZSTAT", "P", "also_SNP2GENE_mapped"]]
                .to_markdown(index=False, floatfmt=".2e") if len(sig_genes) else "None.",
            "\n### Top 10 gene sets\n",
            sets.head(10)[["FULL_NAME", "NGENES", "P", "significant"]]
                .to_markdown(index=False, floatfmt=".2e"),
            "",
        ]

    # ---- genes shared between traits (core question of the project) -----
    rows = []
    traits = list(per_trait_genes)
    all_symbols = set().union(*(s["MAGMA"] | s["SNP2GENE"] for s in per_trait_genes.values()))
    for gene in sorted(all_symbols):
        hits = {t: [m for m in ("MAGMA", "SNP2GENE") if gene in per_trait_genes[t][m]]
                for t in traits}
        if sum(bool(v) for v in hits.values()) > 1:
            rows.append({"gene": gene, **{t: "+".join(v) or "-" for t, v in hits.items()}})
    shared = pd.DataFrame(rows, columns=["gene", *traits])
    shared.to_csv(out_dir / "shared_genes.tsv", sep="\t", index=False)
    report += ["\n## Genes implicated in more than one trait\n",
               shared.to_markdown(index=False) if len(shared) else "None.", ""]

    (out_dir / "SUMMARY.md").write_text("\n".join(report))
    print(f"\nDone. Results written to {out_dir}")


if __name__ == "__main__":
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(".")
    main(folder.resolve())
