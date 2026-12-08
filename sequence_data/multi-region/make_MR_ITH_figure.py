"""Supplementary figure: R vs existing ITH indices in the multi-regional data.

MATH is computed from VAF (Mroz & Rocco 2013; studies with read counts only, not Saito),
Shannon entropy from the CCF distribution of each region (10 equal bins on
[0.05, 1]); both are averaged over regions (R_vs_MATH_Shannon.ipynb, exported
by export_ITH_indices.py). Spearman rho with a two-sided permutation p.
Rows: Fig. S2c R vs MATH, S2d R vs Shannon, S2e MATH vs Shannon.
Also tests each index for association with subclonal driver mutations
(Wilcoxon p, and AUC = U/(n_yes n_no) with a 95% bootstrap CI).
Writes fig_manuscript/FigS2cde_MR_ITH_indices.pdf and MR_ITH_stats.tsv.
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from matplotlib.gridspec import GridSpec

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "fig_manuscript")
plt.rcParams.update({"pdf.fonttype": 42, "font.family": "DejaVu Sans"})
RNG = np.random.default_rng(20261104)
NPERM = 10000
BRNG = np.random.default_rng(20261105)  # bootstrap CI of AUC
NBOOT = 2000
TITLES = {0: "Lung cancer (NSCLC)\nJamal-Hanjani et al. 2017", 1: "Lung cancer (SCLC)\nZhou et al. 2021",
          2: "Colorectal cancer\nSaito et al. 2018", 3: "Colorectal cancer\nSiraj et al. 2020", 4: "Breast cancer\nBarry et al. 2018",
          5: "Breast cancer\nCaswell-Jin et al. 2019", 6: "Hepatocellular carcinoma\nLin et al. 2017",
          7: "Mesothelioma\nZhang et al. 2021"}
LAB = {"IndexDispersion": "$R$", "MATH_VAF": "MATH (VAF)", "Shannon_CCF": "Shannon entropy (CCF)"}

res = pd.read_csv(os.path.join(HERE, "results", "MR_ITH_indices_per_tumor.tsv"), sep="\t")


def perm_spearman(x, y):
    rho = stats.spearmanr(x, y).correlation
    null = np.array([stats.spearmanr(x, RNG.permutation(y)).correlation for _ in range(NPERM)])
    return rho, (np.sum(np.abs(null) >= abs(rho)) + 1) / (NPERM + 1)


rows = []
pairs = [("MATH_VAF", "IndexDispersion"), ("Shannon_CCF", "IndexDispersion"), ("MATH_VAF", "Shannon_CCF")]
fig = plt.figure(figsize=(16, 9.6))
gs = GridSpec(3, 8, figure=fig, left=0.065, right=0.99, top=0.92, bottom=0.06, hspace=0.75, wspace=0.42)
for r, (x, y) in enumerate(pairs):
    for c, oid in enumerate(TITLES):
        ax = fig.add_subplot(gs[r, c])
        if r == 0:
            ax.set_title(TITLES[oid], fontsize=8.5)
        d = res[res.orderID == oid].dropna(subset=[x, y])
        if len(d) < 4:
            ax.text(0.5, 0.5, "No data", ha="center", va="center", fontsize=12, transform=ax.transAxes)
            ax.set_xticks([]); ax.set_yticks([])
            continue
        ax.scatter(d[x], d[y], s=12, color="#4C72B0")
        if y == "IndexDispersion":
            ax.set_yscale("log")
        rho, p = perm_spearman(d[x].values, d[y].values)
        ptxt = f"={p:.3f}" if p >= 0.001 else "<0.001"
        ax.text(0.03, 0.97, f"$\\rho$={rho:.2f}\n$p${ptxt}", transform=ax.transAxes, va="top", fontsize=8.5,
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.8, pad=1))
        ax.set_xlabel(LAB[x], fontsize=8.5); ax.tick_params(labelsize=7.5)
        if c == 0 or (r == 0 and c == 0):
            ax.set_ylabel(LAB[y], fontsize=11)
        rows.append(dict(test="spearman", x=x, y=y, study=TITLES[oid].split("\n")[1], n=len(d), rho=rho, p=p))
    fig.text(0.005, 0.95 - r * 0.315, "cde"[r], fontsize=22, weight="bold")
fig.savefig(os.path.join(OUT, "FigS2cde_MR_ITH_indices.pdf"))

# pooled across studies on within-study percentiles
pc = res.copy()
for c in ["IndexDispersion", "MATH_VAF", "Shannon_CCF"]:
    pc[c + "_pct"] = pc.groupby("orderID")[c].rank(pct=True)
for x, y in pairs:
    d = pc.dropna(subset=[x, y])
    rho, p = stats.spearmanr(d[x + "_pct"], d[y + "_pct"])
    rows.append(dict(test="spearman_pooled_percentile", x=x, y=y, study="pooled", n=len(d), rho=rho, p=p))
# subclonal driver association (Wilcoxon two-sided)
for c in ["IndexDispersion", "MATH_VAF", "Shannon_CCF"]:
    for oid in TITLES:
        d = res[res.orderID == oid].dropna(subset=[c, "subclonal_driver"])
        a, b = d[d.subclonal_driver == "yes"][c], d[d.subclonal_driver == "no"][c]
        if len(a) < 2 or len(b) < 2:
            continue
        u = stats.mannwhitneyu(a, b, alternative="two-sided")
        auc = u.statistic / (len(a) * len(b))  # P(index of a driver-positive case > driver-negative case)
        bs = [stats.mannwhitneyu(BRNG.choice(a.values, len(a)), BRNG.choice(b.values, len(b)),
                                 alternative="two-sided").statistic / (len(a) * len(b)) for _ in range(NBOOT)]
        lo, hi = np.percentile(bs, [2.5, 97.5])
        rows.append(dict(test="driver_mannwhitney", x=c, y="subclonal_driver", study=TITLES[oid].split("\n")[1],
                         n=len(d), n_yes=len(a), n_no=len(b), mean_yes=a.mean(), mean_no=b.mean(),
                         p=u.pvalue, auc=auc, auc_lo=lo, auc_hi=hi))
st = pd.DataFrame(rows)
st.to_csv(os.path.join(OUT, "MR_ITH_stats.tsv"), sep="\t", index=False)
pd.set_option("display.width", 200)
print(st.to_string())
