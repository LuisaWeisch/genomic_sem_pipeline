#!/usr/bin/env python3
# =============================================================================
# Report figures and numbers for the multivariate GWAS and Q_SNP
# =============================================================================
# Reads the finished pipeline output (nothing is re-estimated):
#   data/mvgwas/mvgwas_Migraine.tsv, mvgwas_Vascular.tsv   (script 05)
#   data/mvgwas/{ma,mo,is,tia}_clean.tsv                    (script 01, input GWAS)
#   outputs/04_mvgwas/loci_*.tsv                            (script 06)
#
# QC: the same filter as scripts 06 and 07. A SNP is kept only if it is in
# both migraine input files after script 01, which already removed SNPs with
# study MAF <= 1% (the rare-variant artefacts).
#
# Naming: in the code and file names the second factor is still called
# "Vascular"; in the report it is the "Cortical factor".
#
# Output: outputs/04_mvgwas/ (figures in figures/)  (one PDF + PNG per figure, and
#         mvgwas_report_numbers.tsv / lead_snp_table.tsv for the tables)
#
# Usage: python3 scripts/00_helpers_plotting/04_mvgwas_report_figures.py [project_root]
# =============================================================================
import sys, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from scipy import stats

root = sys.argv[1] if len(sys.argv) > 1 else os.getcwd()
out = os.path.join(root, "outputs/04_mvgwas")
fig_dir = os.path.join(out, "figures")
os.makedirs(fig_dir, exist_ok=True)

GW = 5e-8                                   # genome-wide significance
COL = {"Migraine": "#534AB7", "Vascular": "#0F6E56", "het": "#C0392B",
       "grey1": "#B4B2A9", "grey2": "#5F5E5A"}
LABEL = {"Migraine": "Migraine factor", "Vascular": "Cortical factor"}
plt.rcParams.update({"font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "pdf.fonttype": 42})

def save(fig, name):
    fig.savefig(os.path.join(fig_dir, name + ".pdf"), bbox_inches="tight", dpi=300)
    fig.savefig(os.path.join(fig_dir, name + ".png"), bbox_inches="tight", dpi=200)
    plt.close(fig)
    print("saved", name)

# Short gene labels for the lead SNPs (taken from the FUMA positional mapping;
# loci without a mapped gene are labelled by position)
GENE = {
 "rs2651899": "PRDM16", "rs12470426": "TRPM8", "rs9349379": "PHACTR1",
 "rs9398148": "FHL5/UFL1", "rs4759277": "LRP1",
 "rs880315": "CASZ1", "rs6702619": "chr1:100.0 Mb", "rs602633": "CELSR2/PSRC1",
 "rs887953": "PMF1/SEMA4A", "rs1275982": "KCNK3", "rs1541853": "WDR12",
 "rs4611994": "PITX2", "rs6825454": "FGA/FGB/FGG", "rs4253399": "F11/KLKB1",
 "rs9112": "ZNF474", "rs12524544": "FOXF2", "rs2074633": "HDAC9/TWIST1",
 "rs42377": "CDK6", "rs12705390": "chr7:106.4 Mb", "rs10738607": "CDKN2A/B",
 "rs495828": "chr9:136.2 Mb", "rs805649": "SLK/COL17A1", "rs10886430": "GRK5",
 "rs93139": "SWAP70", "rs3905542": "RAB38", "rs2276109": "MMP3/MMP13",
 "rs10774625": "SH2B3/ATXN2", "rs17696736": "ALDH2/NAA25", "rs16975492": "COL4A1",
 "rs4932370": "FURIN/FES", "rs12445022": "chr16:87.6 Mb", "rs8068175": "SREBF1/TOM1L2",
 "rs17608766": "GOSR2", "rs2632509": "RNF43/HSF5", "rs7258189": "LDLR/SMARCA4",
 "rs676388": "FUT2"}

# -----------------------------------------------------------------------------
# 1. Load factor GWAS and apply QC
# -----------------------------------------------------------------------------
cols = ["SNP", "CHR", "BP", "MAF", "A1", "A2", "est", "SE", "Z_Estimate",
        "Pval_Estimate", "Q_SNP_p"]
fac = {f: pd.read_csv(os.path.join(root, f"data/mvgwas/mvgwas_{f}.tsv"),
                      sep="\t", usecols=cols) for f in ["Migraine", "Vascular"]}
n_raw = len(fac["Migraine"])

traits = ["ma", "mo", "is", "tia"]
inp = {t: pd.read_csv(os.path.join(root, f"data/mvgwas/{t}_clean.tsv"), sep="\t")
       for t in traits}
ok = set(inp["ma"].SNP) & set(inp["mo"].SNP)
for f in fac:
    fac[f] = fac[f][fac[f].SNP.isin(ok)].reset_index(drop=True)
n_qc = len(fac["Migraine"])

loci = {f: pd.read_csv(os.path.join(root, f"outputs/04_mvgwas/loci_{f}.tsv"), sep="\t")
        for f in ["Migraine", "Vascular"]}

# -----------------------------------------------------------------------------
# 2. Headline numbers (used in the Results text)
# -----------------------------------------------------------------------------
num = [("SNPs analysed (userGWAS)", n_raw), ("SNPs after study-MAF QC", n_qc)]
for f, d in fac.items():
    lam = np.median(d.Z_Estimate ** 2) / stats.chi2.ppf(0.5, 1)
    sig = d.Pval_Estimate < GW
    num += [(f"{f}: lambda_GC", round(lam, 3)),
            (f"{f}: genome-wide significant SNPs", int(sig.sum())),
            (f"{f}: of these Q_SNP p < 5e-8", int((sig & (d.Q_SNP_p < GW)).sum())),
            (f"{f}: loci", len(loci[f])),
            (f"{f}: heterogeneous loci", int(loci[f].heterogeneous.sum()))]
num.append(("All SNPs with Q_SNP p < 5e-8", int((fac["Migraine"].Q_SNP_p < GW).sum())))

# -----------------------------------------------------------------------------
# 3. Input GWAS Z scores at the lead SNPs, aligned to the factor
# -----------------------------------------------------------------------------
# For every lead SNP the input Z (BETA/SE) of each trait is flipped so that it
# refers to the allele that INCREASES the factor (sign of the factor effect).
# Positive = the trait moves with the factor. No model is involved.
lead = pd.concat([loci[f].assign(factor=f) for f in loci], ignore_index=True)
lead["gene"] = lead.lead_SNP.map(GENE).fillna(lead.lead_SNP)
pos = fac["Migraine"][["SNP", "CHR", "BP"]]
for t in traits:
    d = inp[t].merge(fac["Migraine"][["SNP", "A1"]], on="SNP", suffixes=("", "_f"))
    flip = np.where(d.A1 == d.A1_f, 1, -1)
    d["Z"] = flip * d.BETA / d.SE
    m = lead.merge(d[["SNP", "Z"]], left_on="lead_SNP", right_on="SNP", how="left")
    lead[f"Z_{t}"] = (m.Z * np.sign(lead.est)).values
    # minimum input p within +/- 500 kb of the lead SNP (HapMap3 SNPs analysed)
    dp = inp[t][["SNP", "P"]].merge(pos, on="SNP")
    lead[f"minP_{t}"] = [dp[(dp.CHR == c) & (abs(dp.BP - b) < 5e5)].P.min()
                         for c, b in zip(lead.CHR, lead.BP)]
lead["minP_input"] = lead[[f"minP_{t}" for t in traits]].min(axis=1)
lead["multivariate_only"] = lead.minP_input >= GW

# effect of each lead SNP on the OTHER factor (aligned the same way)
for f in fac:
    m = lead.merge(fac[f][["SNP", "Z_Estimate", "Pval_Estimate"]],
                   left_on="lead_SNP", right_on="SNP", how="left")
    lead[f"Z_on_{f}"] = (m.Z_Estimate * np.sign(lead.est)).values
    lead[f"P_on_{f}"] = m.Pval_Estimate.values

cort = lead[lead.factor == "Vascular"]
num += [("Cortical loci where MA moves with the factor", int((cort.Z_ma > 0).sum())),
        ("Cortical loci where MO moves with the factor", int((cort.Z_mo > 0).sum())),
        ("Cortical loci: mean aligned Z, MA", round(cort.Z_ma.mean(), 2)),
        ("Cortical loci: mean aligned Z, MO", round(cort.Z_mo.mean(), 2)),
        ("Cortical loci: sign test p, MA", stats.binomtest(int((cort.Z_ma > 0).sum()), len(cort)).pvalue),
        ("Cortical loci: sign test p, MO", stats.binomtest(int((cort.Z_mo > 0).sum()), len(cort)).pvalue),
        ("Cortical loci with opposite sign on Migraine factor", int((cort.Z_on_Migraine < 0).sum())),
        ("Loci not genome-wide significant in any input GWAS", int(lead.multivariate_only.sum()))]
pd.DataFrame(num, columns=["quantity", "value"]).to_csv(
    os.path.join(out, "mvgwas_report_numbers.tsv"), sep="\t", index=False)
lead.to_csv(os.path.join(out, "lead_snp_table.tsv"), sep="\t", index=False)
print(pd.DataFrame(num).to_string(index=False, header=False))

# -----------------------------------------------------------------------------
# Figure 1. Miami plot: Migraine factor up, Cortical factor down
# -----------------------------------------------------------------------------
d = fac["Migraine"][["CHR", "BP"]].copy()
d["lpM"] = -np.log10(fac["Migraine"].Pval_Estimate.clip(lower=1e-300))
d["lpV"] = -np.log10(fac["Vascular"].Pval_Estimate.clip(lower=1e-300))
d["het"] = fac["Migraine"].Q_SNP_p < GW
chr_len = d.groupby("CHR").BP.max()
offset = chr_len.cumsum().shift(fill_value=0)
d["x"] = d.BP + d.CHR.map(offset)
ticks = (offset + chr_len / 2).values

# manual label offsets (in points) where neighbouring labels would collide
LABEL_OFFSET = {"rs9349379": (-22, 4), "rs9398148": (18, 4), "rs2651899": (14, 4),
                "rs42377": (-14, -4), "rs12705390": (22, -4), "rs2074633": (0, -14),
                "rs6825454": (14, -4), "rs4611994": (-16, -4)}
fig, ax = plt.subplots(figsize=(10, 5.2))
for sign, col_lp, f in [(1, "lpM", "Migraine"), (-1, "lpV", "Vascular")]:
    for c in range(1, 23):
        s = d[d.CHR == c]
        ax.scatter(s.x, sign * s[col_lp], s=1.5, rasterized=True, lw=0,
                   c=COL["grey1"] if c % 2 else COL["grey2"])
    s = d[d[col_lp] > -np.log10(GW)]
    ax.scatter(s.x, sign * s[col_lp], s=4, c=COL[f], lw=0, rasterized=True)
    ax.axhline(sign * -np.log10(GW), color="#999", lw=0.6, ls="--")
    for _, r in loci[f].iterrows():
        xr = r.BP + offset[r.CHR]
        y = sign * -np.log10(r.P)
        if f == "Migraine" or r.P < 1e-12 or r.heterogeneous:
            dx, dy = LABEL_OFFSET.get(r.lead_SNP, (0, 4 * sign))
            ax.annotate(GENE.get(r.lead_SNP, r.lead_SNP), (xr, y),
                        xytext=(dx, dy), textcoords="offset points",
                        ha="center", va="bottom" if sign > 0 else "top", fontsize=6.5,
                        style="italic", color=COL["het"] if r.heterogeneous else "black")
s = d[d.het & ((d.lpM > -np.log10(GW)) | (d.lpV > -np.log10(GW)))]
ax.scatter(s.x, np.where(s.lpM > s.lpV, s.lpM, -s.lpV), s=14, facecolors="none",
           edgecolors=COL["het"], lw=0.8, label="Q$_{SNP}$ p < 5e-8 (heterogeneous)")
ax.set_xticks(ticks); ax.set_xticklabels([str(c) if c < 18 or c % 2 else "" for c in range(1, 23)])
ax.set_xlim(d.x.min(), d.x.max())
yt = np.arange(-25, 21, 5)
ax.set_yticks(yt); ax.set_yticklabels([str(abs(v)) for v in yt])
ax.set_ylim(-28, 22)
ax.set_xlabel("Chromosome"); ax.set_ylabel(r"$-\log_{10}(p)$")
ax.text(0.01, 0.97, "Migraine factor", transform=ax.transAxes, color=COL["Migraine"], va="top", weight="bold")
ax.text(0.01, 0.03, "Cortical factor", transform=ax.transAxes, color=COL["Vascular"], va="bottom", weight="bold")
ax.axhline(0, color="black", lw=0.5)
ax.legend(loc="upper right", frameon=False, fontsize=7)
save(fig, "fig_mvgwas_miami")

# -----------------------------------------------------------------------------
# Figure 2. QQ plots
# -----------------------------------------------------------------------------
ldsc_int = {"Migraine": "1.008 (0.007)", "Vascular": "1.004 (0.009)"}
fig, axes = plt.subplots(1, 2, figsize=(7, 3.4))
for ax, f in zip(axes, fac):
    p = np.sort(fac[f].Pval_Estimate.clip(lower=1e-300).values)
    n = len(p)
    e = -np.log10((np.arange(1, n + 1) - 0.5) / n)
    o = -np.log10(p)
    keep = np.r_[np.arange(min(n, 5000)), np.arange(5000, n, 50)] if n > 5000 else np.arange(n)
    ax.scatter(e[keep], o[keep], s=3, c=COL[f], lw=0, rasterized=True)
    ax.plot([0, e.max()], [0, e.max()], color="black", lw=0.7)
    lam = np.median(fac[f].Z_Estimate ** 2) / stats.chi2.ppf(0.5, 1)
    ax.set_title(LABEL[f], color=COL[f], fontsize=10)
    ax.text(0.04, 0.96, f"$\\lambda_{{GC}}$ = {lam:.3f}\nLDSC intercept = {ldsc_int[f]}",
            transform=ax.transAxes, va="top", fontsize=8)
    ax.set_xlabel(r"Expected $-\log_{10}(p)$")
axes[0].set_ylabel(r"Observed $-\log_{10}(p)$")
fig.tight_layout()
save(fig, "fig_mvgwas_qq")

# -----------------------------------------------------------------------------
# Figure 3. Q_SNP: factor association vs heterogeneity for significant SNPs
# -----------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(6, 4.2))
for f in fac:
    s = fac[f][fac[f].Pval_Estimate < GW]
    ax.scatter(-np.log10(s.Pval_Estimate), -np.log10(s.Q_SNP_p), s=10, alpha=0.7,
               c=COL[f], lw=0, label=f"{LABEL[f]} ({len(s)} SNPs)")
ax.axhline(-np.log10(GW), color=COL["het"], ls="--", lw=0.8)
ax.text(25.5, -np.log10(GW) + 0.3, "Q$_{SNP}$ p = 5e-8", color=COL["het"], fontsize=7, ha="right")
for snp in ["rs4611994", "rs12524544", "rs6825454", "rs10774625", "rs10738607", "rs4759277"]:
    r = lead[lead.lead_SNP == snp].iloc[0]
    f = r.factor
    qq = fac[f].loc[fac[f].SNP == snp, "Q_SNP_p"].iloc[0]
    off = {"rs12524544": (-30, 6), "rs6825454": (4, 6)}.get(snp, (4, 3))
    ax.annotate(GENE[snp], (-np.log10(r.P), -np.log10(qq)), xytext=off,
                textcoords="offset points", fontsize=7, style="italic")
ax.set_xlabel(r"Factor association, $-\log_{10}(p)$")
ax.set_ylabel(r"Heterogeneity, $-\log_{10}(p_{Q_{SNP}})$")
ax.legend(frameon=False, fontsize=7, loc="center right")
save(fig, "fig_mvgwas_qsnp")

# -----------------------------------------------------------------------------
# Figure 4. Input-trait direction at every lead SNP (heatmap of aligned Z)
# -----------------------------------------------------------------------------
h = pd.concat([lead[lead.factor == "Migraine"].sort_values("P"),
               lead[lead.factor == "Vascular"].sort_values("P")])
Z = h[[f"Z_{t}" for t in traits]].values
fig, ax = plt.subplots(figsize=(4.2, 9.5))
im = ax.imshow(np.clip(Z, -8, 8), cmap="RdBu_r", norm=TwoSlopeNorm(0, -8, 8), aspect="auto")
for i in range(Z.shape[0]):
    for j in range(Z.shape[1]):
        ax.text(j, i, f"{Z[i, j]:.1f}", ha="center", va="center", fontsize=6,
                color="white" if abs(Z[i, j]) > 5 else "black")
ax.set_xticks(range(4)); ax.set_xticklabels(["MA", "MO", "IS", "TIA"])
ax.xaxis.tick_top()
ax.set_yticks(range(len(h)))
ax.set_yticklabels([g + (" *" if het else "") for g, het in zip(h.gene, h.heterogeneous)],
                   fontsize=7, style="italic")
nm = (h.factor == "Migraine").sum()
ax.axhline(nm - 0.5, color="black", lw=1.2)
ax.text(4.0, (nm - 1) / 2, "Migraine\nfactor", color=COL["Migraine"], va="center", fontsize=8, weight="bold")
ax.text(4.0, nm + (len(h) - nm) / 2, "Cortical\nfactor", color=COL["Vascular"], va="center", fontsize=8, weight="bold")
for spine in ax.spines.values(): spine.set_visible(False)
cb = fig.colorbar(im, ax=ax, orientation="horizontal", fraction=0.025, pad=0.02)
cb.set_label("Input GWAS Z, aligned to the factor-increasing allele", fontsize=7)
save(fig, "fig_mvgwas_direction_heatmap")

# Horizontal version of Figure 4: traits as rows, loci as columns
fig, ax = plt.subplots(figsize=(13, 3))
im = ax.imshow(np.clip(Z.T, -8, 8), cmap="RdBu_r", norm=TwoSlopeNorm(0, -8, 8), aspect="auto")
for i in range(Z.shape[0]):
    for j in range(Z.shape[1]):
        ax.text(i, j, f"{Z[i, j]:.1f}", ha="center", va="center", fontsize=6.5,
                color="white" if abs(Z[i, j]) > 5 else "black")
ax.set_yticks(range(4)); ax.set_yticklabels(["MA", "MO", "IS", "TIA"])
ax.set_xticks(range(len(h)))
ax.set_xticklabels([g + (" *" if het else "") for g, het in zip(h.gene, h.heterogeneous)],
                   fontsize=7.5, style="italic", rotation=45, ha="right", rotation_mode="anchor")
ax.axvline(nm - 0.5, color="black", lw=1.2)
ax.text((nm - 1) / 2, -0.65, "Migraine factor", color=COL["Migraine"], ha="center", va="bottom", fontsize=8, weight="bold")
ax.text(nm + (len(h) - nm - 1) / 2, -0.65, "Cortical factor", color=COL["Vascular"], ha="center", va="bottom", fontsize=8, weight="bold")
for spine in ax.spines.values(): spine.set_visible(False)
cb = fig.colorbar(im, ax=ax, orientation="vertical", fraction=0.015, pad=0.01)
cb.set_label("Input GWAS Z, aligned to the\nfactor-increasing allele", fontsize=7)
save(fig, "fig_mvgwas_direction_heatmap_horizontal")

# -----------------------------------------------------------------------------
# Figure 4b. Input p values: at the lead SNP vs best SNP within +/- 500 kb
# -----------------------------------------------------------------------------
# Question: does the strongest input signal at a locus come from the lead SNP
# itself, or from another SNP nearby?
#   left  panel = p value of each input GWAS AT the lead SNP
#   right panel = smallest p value of each input GWAS within +/- 500 kb
# If a trait is strong on the right but weak on the left, its signal comes from
# a different SNP and may belong to a neighbouring locus.
# Input:  h (lead SNPs sorted as in Figure 4), inp (input GWAS), pos (positions)
# Output: fig_mvgwas_lead_vs_window.pdf/.png and lead_vs_window_p.tsv
WINDOW = 5e5                                # same window as minP_* above

# 1. For every locus and trait: p at the lead SNP, best SNP in the window,
#    its p value and its distance to the lead SNP
rows = []
for t in traits:
    dp = inp[t][["SNP", "P"]].merge(pos, on="SNP")
    p_at = dp.set_index("SNP").P
    for _, r in h.iterrows():
        w = dp[(dp.CHR == r.CHR) & (abs(dp.BP - r.BP) < WINDOW)]
        best = w.loc[w.P.idxmin()]
        rows.append({"factor": LABEL[r.factor], "lead_SNP": r.lead_SNP, "gene": r.gene,
                     "trait": t.upper(), "p_lead": p_at[r.lead_SNP],
                     "best_SNP": best.SNP, "p_window": best.P,
                     "distance_kb": round((best.BP - r.BP) / 1000, 1)})
cmp_p = pd.DataFrame(rows)

# 2. Reshape to loci x traits, in the same order as Figure 4
order = [t.upper() for t in traits]
P_lead = cmp_p.pivot(index="lead_SNP", columns="trait", values="p_lead").loc[h.lead_SNP, order].values
P_win = cmp_p.pivot(index="lead_SNP", columns="trait", values="p_window").loc[h.lead_SNP, order].values

# 3. Flag surprises: a trait that does NOT belong to the factor (MA/MO for the
#    Cortical factor, IS/TIA for the Migraine factor) is the strongest trait at
#    the locus, or is genome-wide significant.
#    (MA cross-loads on the Cortical factor, so a flagged MA is not an error.)
is_mig = (h.factor == "Migraine").values
other = np.where(is_mig[:, None], [False, False, True, True], [True, True, False, False])
def surprise(P):
    strongest = P == P.min(axis=1, keepdims=True)
    return other & (strongest | (P < GW))
flag_lead, flag_win = surprise(P_lead), surprise(P_win)

tab = cmp_p.copy()
key = {(s, t): (i, j) for i, s in enumerate(h.lead_SNP) for j, t in enumerate(order)}
tab["surprise_lead"] = [flag_lead[key[k]] for k in zip(tab.lead_SNP, tab.trait)]
tab["surprise_window"] = [flag_win[key[k]] for k in zip(tab.lead_SNP, tab.trait)]
tab.to_csv(os.path.join(out, "lead_vs_window_p.tsv"), sep="\t", index=False)
print("Surprising signals at the lead SNP:", int(flag_lead.sum()),
      "| within the window:", int(flag_win.sum()))
print(tab[tab.surprise_lead | tab.surprise_window].to_string(index=False))

# 4. Draw both heatmaps side by side (colour = -log10 p, capped at 12)
fig, axes = plt.subplots(1, 2, figsize=(7, 9.5), sharey=True)
for ax, P, flag, title in [(axes[0], P_lead, flag_lead, "At the lead SNP"),
                           (axes[1], P_win, flag_win, r"Best SNP within $\pm$500 kb")]:
    lp = -np.log10(P)
    im = ax.imshow(np.clip(lp, 0, 12), cmap="Blues", vmin=0, vmax=12, aspect="auto")
    for i in range(lp.shape[0]):
        for j in range(lp.shape[1]):
            ax.text(j, i, f"{lp[i, j]:.1f}", ha="center", va="center", fontsize=7,
                    color="white" if lp[i, j] > 7.2 else "black",
                    weight="bold" if P[i, j] < GW else "normal")
            if flag[i, j]:
                ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False,
                                           edgecolor=COL["het"], lw=2, zorder=5))
    ax.set_xticks(range(4)); ax.set_xticklabels(order)
    ax.xaxis.tick_top()
    ax.set_title(title, fontsize=9)
    ax.axhline(is_mig.sum() - 0.5, color="black", lw=1.2)
    for spine in ax.spines.values(): spine.set_visible(False)
axes[0].set_yticks(range(len(h)))
axes[0].set_yticklabels([g + (" *" if het else "") for g, het in zip(h.gene, h.heterogeneous)],
                        fontsize=7, style="italic")
axes[1].tick_params(axis="y", length=0)
axes[1].text(3.65, (is_mig.sum() - 1) / 2, "Migraine\nfactor", color=COL["Migraine"],
             va="center", fontsize=8, weight="bold")
axes[1].text(3.65, is_mig.sum() + (~is_mig).sum() / 2, "Cortical\nfactor", color=COL["Vascular"],
             va="center", fontsize=8, weight="bold")
cb = fig.colorbar(im, ax=axes, orientation="horizontal", fraction=0.025, pad=0.02)
cb.set_label(r"Input GWAS $-\log_{10}(p)$. Bold: p < 5e-8. Red box: trait of the other factor "
             "is strongest or p < 5e-8", fontsize=7)
save(fig, "fig_mvgwas_lead_vs_window")

# -----------------------------------------------------------------------------
# Figure 5. Cross-factor lookup: effect of each lead SNP on both factors
# -----------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(5.2, 4.2))
bonf = stats.norm.isf(0.05 / len(lead) / 2)
for f in fac:
    s = lead[lead.factor == f]
    other = "Vascular" if f == "Migraine" else "Migraine"
    ax.scatter(s[f"Z_on_{f}"], s[f"Z_on_{other}"], s=22, c=COL[f], lw=0,
               label=f"{LABEL[f]} loci")
    for _, r in s.iterrows():
        if abs(r[f"Z_on_{other}"]) > bonf:
            ax.annotate(r.gene, (r[f"Z_on_{f}"], r[f"Z_on_{other}"]), xytext=(4, -3),
                        textcoords="offset points", fontsize=7, style="italic")
for v in [bonf, -bonf]:
    ax.axhline(v, color="#999", ls=":", lw=0.8)
ax.axhline(0, color="black", lw=0.5)
ax.text(ax.get_xlim()[1] if False else 10.4, bonf + 0.15, "Bonferroni (36 loci)", fontsize=6.5, color="#666", ha="right")
ax.set_xlabel("Z on own factor (aligned, always positive)")
ax.set_ylabel("Z on the other factor (same allele)")
ax.legend(frameon=False, fontsize=7)
save(fig, "fig_mvgwas_cross_factor")

# -----------------------------------------------------------------------------
# Figure 6. Loci found only by the multivariate GWAS
# -----------------------------------------------------------------------------
# For every locus that is not genome-wide significant in any input GWAS, show
# the best p value of each input trait within +/- 500 kb next to the factor p.
mv = lead[lead.multivariate_only].sort_values("P", ascending=False)
TCOL = {"ma": "#D85A30", "mo": "#7F77DD", "is": "#1D9E75", "tia": "#185FA5"}
fig, ax = plt.subplots(figsize=(6.2, 3.6))
y = np.arange(len(mv))
for t, mk in zip(traits, ["o", "s", "^", "v"]):
    ax.scatter(-np.log10(mv[f"minP_{t}"]), y, marker=mk, s=28, c=TCOL[t],
               label=t.upper(), zorder=3)
ax.scatter(-np.log10(mv.P), y, marker="D", s=40, c="black", label="Factor GWAS", zorder=4)
for yi, (_, r) in zip(y, mv.iterrows()):
    lo = -np.log10(r[[f"minP_{t}" for t in traits]].astype(float)).min()
    ax.plot([lo, -np.log10(r.P)], [yi, yi], color="#ccc", lw=1, zorder=1)
ax.axvline(-np.log10(GW), color=COL["het"], ls="--", lw=0.8)
ax.set_yticks(y)
ax.set_yticklabels([f"{g} ({LABEL[f].split()[0]})" for g, f in zip(mv.gene, mv.factor)],
                   style="italic", fontsize=8)
ax.set_xlabel(r"$-\log_{10}(p)$, best SNP within $\pm$500 kb of the lead SNP")
ax.legend(frameon=False, fontsize=7, loc="lower right", ncol=1)
save(fig, "fig_mvgwas_multivariate_gain")

print("All figures in", fig_dir)
