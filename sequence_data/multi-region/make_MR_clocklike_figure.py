"""Fig. S2b: clock-like weighted R_w for the multi-regional data.

x: R from all mutations (results/MR_R_per_tumor.tsv, as in Fig. 3)
y: R_w from mutations weighted by their probability of clock-like signatures
   (SBS1, SBS5, SBS40), corrected by kappa = E(w^2)/E(w)
   (signature_clocklike_multiregion/weighted_R_outputs/multiregion_clocklike_weighted_R.tsv,
   written by merged_clocklike_weighted_Rplot.ipynb).
Writes fig_manuscript/FigS2b_MR_clocklike_R.pdf and FigS2b_MR_clocklike_summary.tsv.
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "fig_manuscript")
plt.rcParams.update({"pdf.fonttype": 42, "font.family": "DejaVu Sans"})

STUDIES = [
    ("NSCLC_JamalHanjani2017", 0, "Lung cancer (NSCLC)\nJamal-Hanjani et al. 2017"),
    ("SCLC_Zhou2021", 1, "Lung cancer (SCLC)\nZhou et al. 2021"),
    ("CRC_Saito2018", 2, "Colorectal cancer\nSaito et al. 2018"),
    ("CRC_Siraj2020", 3, "Colorectal cancer\nSiraj et al. 2020"),
    ("Breast_Barry2018", 4, "Breast cancer\nBarry et al. 2018"),
    ("Breast_CaswellJin2019", 5, "Breast cancer\nCaswell-Jin et al. 2019"),
    ("HCC_Lin2017", 6, "Hepatocellular carcinoma\nLin et al. 2017"),
    ("Mesothelioma_Zhang2021", 7, "Mesothelioma\nZhang et al. 2021"),
]

r = pd.read_csv(os.path.join(HERE, "results", "MR_R_per_tumor.tsv"), sep="\t")
w = pd.read_csv(os.path.join(HERE, "signature_clocklike_multiregion", "weighted_R_outputs",
                             "multiregion_clocklike_weighted_R.tsv"), sep="\t")
w = w[w.Type != "Metastasis"].copy()
w["SampleID"] = w.SampleID.str.replace("_Primary", "", regex=False)
w = w.rename(columns={"IndexDispersion": "R_w", "p": "p_w"})

rows = []
fig, axes = plt.subplots(2, 4, figsize=(14, 7.4))
for study, oid, title in STUDIES:
    ax = axes[oid % 2, oid // 2]
    d = r[r.orderID == oid].merge(w[w.Study == study][["SampleID", "R_w", "p_w", "Kappa"]], on="SampleID", how="inner")
    sig = d.p_w < 0.05
    ax.scatter(d.IndexDispersion[~sig], d.R_w[~sig], s=18, color="#9e9e9e", label="$R_w$ n.s.")
    ax.scatter(d.IndexDispersion[sig], d.R_w[sig], s=22, marker="D", color="#2166ac", label="$R_w$, $p<0.05$")
    lo = min(d.IndexDispersion.min(), d.R_w.min()) * 0.5
    hi = max(d.IndexDispersion.max(), d.R_w.max()) * 2
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.plot([lo, hi], [lo, hi], color="k", lw=0.8, ls=":")
    ax.axvline(1, color="k", lw=0.8, ls="--"); ax.axhline(1, color="k", lw=0.8, ls="--")
    rho = stats.spearmanr(d.IndexDispersion, d.R_w).correlation
    n_ge1 = int((d.R_w >= 1).sum())
    ax.text(0.04, 0.96, f"$\\rho$ = {rho:.2f}\n$R_w\\geq1$: {n_ge1}/{len(d)}\n$p<0.05$: {int(sig.sum())}/{len(d)}",
            transform=ax.transAxes, va="top", fontsize=8.5)
    ax.set_title(title, fontsize=10)
    rows.append(dict(study=study, n=len(d), n_Rw_ge1=n_ge1, n_Rw_sig=int(sig.sum()),
                     n_R_ge1=int((d.IndexDispersion >= 1).sum()), n_R_sig=int((d.p < 0.05).sum()),
                     median_Rw_over_R=float((d.R_w / d.IndexDispersion).median()), spearman_rho=rho,
                     median_kappa=float(d.Kappa.median())))
axes[0, 0].legend(loc="lower right", fontsize=7.5, frameon=False)
fig.tight_layout(rect=(0.03, 0.03, 1, 0.95))
fig.text(0.005, 0.965, "b", fontsize=22, weight="bold")
fig.text(0.5, 0.01, "$R$ (all mutations)", ha="center", fontsize=13)
fig.text(0.008, 0.5, "$R_w$ (clock-like)", rotation=90, va="center", fontsize=13)
fig.savefig(os.path.join(OUT, "FigS2b_MR_clocklike_R.pdf"))

summ = pd.DataFrame(rows)
tot = summ[["n", "n_Rw_ge1", "n_Rw_sig", "n_R_ge1", "n_R_sig"]].sum()
allm = r.merge(w[["SampleID", "R_w"]], on="SampleID")
print(summ.to_string())
print(tot.to_dict())
print("overall median R_w/R", (allm.R_w / allm.IndexDispersion).median(),
      "spearman", stats.spearmanr(allm.IndexDispersion, allm.R_w).correlation)
summ.to_csv(os.path.join(OUT, "FigS2b_MR_clocklike_summary.tsv"), sep="\t", index=False)
