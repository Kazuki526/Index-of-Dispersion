"""Supplementary Fig. S1 (CML clock-like R_w), with the one-sided null 95% range.
Derived from cell 3 of singlecell/CML_singlecell_main_figure.ipynb; only the gray bars changed
(from the central 2.5-97.5% interval to 0 - 95th percentile of chi2_{n-1}/(n-1))."""
from pathlib import Path
import shutil, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
plt.rcParams.update({"pdf.fonttype": 42, "font.size": 9})
W = Path("/Users/kaztak/Library/CloudStorage/Dropbox/innan/Cancer Dispersion Index/Notes kazuki/DispersionIndexCancer/old/kazuki/singlecell")
OUT = Path("/Users/kaztak/work/IoD/manuscript/MBE_ITHindex2/Supplementary")
raw = pd.read_csv(W/"R_outputs_BCRABL1pos"/"CML_R.tsv", sep="\t")
clock = pd.read_csv(W/"signature_clocklike"/"weighted_R_outputs_BCRABL1pos"/"CML_R.tsv", sep="\t")
d = raw[["SampleID","n","R","p"]].merge(clock[["SampleID","R","p"]].rename(columns={"R":"R_w","p":"p_w"}), on="SampleID")
C_R, C_W = "#b2182b", "#2166ac"
o = d.sort_values("R").reset_index(drop=True)
fig = plt.figure(figsize=(5.8, 2.8))
gs = fig.add_gridspec(1, 2, width_ratios=[1.55, 1], wspace=0.4)
ax = fig.add_subplot(gs[0])
hi = stats.chi2.ppf(0.95, o["n"]-1)/(o["n"]-1)
ax.vlines(o.index, 0, hi, color="0.85", lw=9, zorder=1, label="Null 95% range (one-sided)")
ax.axhline(1, color="k", ls="--", lw=0.8, zorder=1)
ax.vlines(o.index, o["R"], o["R_w"], color="0.6", lw=0.8, zorder=2)
ax.scatter(o.index, o["R"], color=C_R, alpha=0.3, s=30, zorder=2, label=r"$R$ (all SNVs)")
ax.scatter(o.index, o["R_w"], color=C_W, marker="D", s=26, zorder=3, label=r"$R_w$ (clock-like)")
ax.set_xticks(o.index)
ax.set_xticklabels([f"{s.split('_')[0]}\n({s.split('_')[1]} y; n={n})" for s, n in zip(o["SampleID"], o["n"])], rotation=90, fontsize=7)
ax.set_ylim(0, o[["R_w","R"]].max().max()*1.15); ax.set_ylabel("Index of dispersion")
ax.legend(frameon=False, fontsize=7, loc="upper left")
axb = fig.add_subplot(gs[1])
lim = [0, max(d["R"].max(), d["R_w"].max())*1.1]
axb.plot(lim, lim, color="0.5", lw=1, ls=":", zorder=1)
axb.axhline(1, color="k", ls="--", lw=0.8); axb.axvline(1, color="k", ls="--", lw=0.8)
axb.scatter(d["R"], d["R_w"], color=C_W, marker="D", s=26, zorder=3)
axb.set_xlim(lim); axb.set_ylim(lim); axb.set_aspect("equal")
rho_w, _ = stats.spearmanr(d["R"], d["R_w"])
axb.text(0.26, 0.96, rf"$\rho$ = {rho_w:.2f}", transform=axb.transAxes, va="top")
axb.set_xlabel(r"$R$ (all SNVs)"); axb.set_ylabel(r"$R_w$ (clock-like)")
ax.text(-0.3, 1.04, "a", transform=ax.transAxes, fontweight="bold", fontsize=11)
axb.text(-0.42, 1.04, "b", transform=axb.transAxes, fontweight="bold", fontsize=11)
dst = OUT/"FigS1_CML_clocklike_R.pdf"; bk = OUT/"FigS1_CML_clocklike_R_before_onesided.pdf"
if not bk.exists(): shutil.copy(dst, bk)
fig.savefig(dst, bbox_inches="tight"); fig.savefig(Path(__file__).with_suffix(".png"), dpi=200, bbox_inches="tight")
print("rho", round(rho_w,2), "max p_w", d.p_w.max(), "max p", d.p.max())
