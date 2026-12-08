from pathlib import Path
import shutil, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
plt.rcParams.update({"pdf.fonttype": 42, "font.size": 9})
W = Path("/Users/kaztak/Library/CloudStorage/Dropbox/innan/Cancer Dispersion Index/Notes kazuki/DispersionIndexCancer/old/kazuki/singlecell")
OUT = Path("/Users/kaztak/work/IoD/manuscript/MBE_ITHindex2/figures")
raw = pd.read_csv(W/"R_outputs_BCRABL1pos"/"CML_R.tsv", sep="\t")
clin = pd.read_csv(W/"R_outputs_BCRABL1pos"/"drivers_treatment_R.tsv", sep="\t")
d = raw[["SampleID","n","R","p"]].merge(clin[["SampleID","MMR_at_FU"]], on="SampleID")
C_R = "#b2182b"; YLIM = (0, 6); YT = np.arange(0, 7, 1)
o = d.sort_values("R").reset_index(drop=True)

fig = plt.figure(figsize=(6.3, 2.8))
gs = fig.add_gridspec(1, 2, width_ratios=[1.45, 1.35], wspace=0.4)
ax = fig.add_subplot(gs[0])
hi = stats.chi2.ppf(0.95, o["n"]-1)/(o["n"]-1)  # one-sided (upper-tail) 5% critical value
ax.vlines(o.index, 0, hi, color="0.85", lw=9, zorder=1, label="Null 95% range (one-sided)")
ax.axhline(1, color="k", ls="--", lw=0.8, zorder=1)
ax.scatter(o.index, o["R"], color=C_R, s=32, zorder=3, label=r"$R$")
ax.set_xticks(o.index)
ax.set_xticklabels([f"{s.split('_')[0]}\n({s.split('_')[1]} y; n={n})" for s, n in zip(o["SampleID"], o["n"])], rotation=90, fontsize=7)
ax.set_ylim(YLIM); ax.set_yticks(YT); ax.set_ylabel(r"$R$")
ax.legend(frameon=False, fontsize=7, loc="upper left")

axb = fig.add_subplot(gs[1])
groups = [(True, "Responders"), (False, "Non-responders")]
XP = [0, 1.75]  # x positions; spaced so the one-line labels do not overlap
rng = np.random.default_rng(1)
for k, (mmr, name) in enumerate(groups):
    t = d[d["MMR_at_FU"] == mmr].sort_values("R")
    x = XP[k] + rng.uniform(-0.12, 0.12, len(t))
    axb.scatter(x, t["R"], color=C_R, s=32, zorder=3)
    if not mmr:
        for xi, (_, row) in zip(x, t.iterrows()):
            pid, age = row["SampleID"].split("_")
            axb.annotate(f"{pid} ({age} y)", xy=(xi, row["R"]), xytext=(XP[k]+0.4, row["R"]),
                         fontsize=5.5, va="center", ha="left",
                         arrowprops=dict(arrowstyle="-", color="0.6", lw=0.5, shrinkA=0, shrinkB=3))
p_mw = stats.mannwhitneyu(d.loc[d["MMR_at_FU"], "R"], d.loc[~d["MMR_at_FU"], "R"], alternative="two-sided")[1]
top = 5.25
axb.plot([XP[0], XP[0], XP[1], XP[1]], [top-0.15, top, top, top-0.15], color="k", lw=0.8)
axb.text(sum(XP)/2, top+0.1, f"$p$ = {p_mw:.2f}", ha="center", fontsize=7)
axb.axhline(1, color="k", ls="--", lw=0.8)
axb.set_xticks(XP); axb.set_xticklabels([g[1] for g in groups], fontsize=7)
axb.set_xlim(-0.7, 3.6); axb.set_ylim(YLIM); axb.set_yticks(YT)
axb.set_xlabel("Response to TKI"); axb.set_ylabel(r"$R$")
ax.text(-0.3, 1.04, "a", transform=ax.transAxes, fontweight="bold", fontsize=11)
axb.text(-0.5, 1.04, "b", transform=axb.transAxes, fontweight="bold", fontsize=11)
assert d["R"].max() < YLIM[1]
dst = OUT/"fig_singlecell.pdf"
bk = OUT/"fig_singlecell_before_20261130.pdf"
if not bk.exists(): shutil.copy(dst, bk)
fig.savefig(dst, bbox_inches="tight"); fig.savefig(Path(__file__).with_suffix(".png"), dpi=200, bbox_inches="tight")
print("p =", round(p_mw, 3))
