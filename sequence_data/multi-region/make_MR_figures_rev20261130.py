"""Manuscript figures for the multi-regional bulk sequencing analysis.

Reads results/MR_R_per_tumor.tsv and results/MR_R_Siraj_metastasis.tsv
(written by export_MR_results.py) and writes to fig_manuscript/:
  R_all.pdf      Fig. 3  distribution of R per study
  R_driver.pdf   manuscript Fig. 5  (a) subclonal drivers, (b, c) comparison with MATH / Shannon
  R_feature.pdf  Fig. 5  smoking status (A) and tumor size (B)
  FigS2a_MR_WGD.pdf      Fig. S2a WGD (stacked into Fig. S2 by compose_FigS2.py)
  FigS3_MR_clinical.pdf  Fig. S3 stage, grade, survival, age, primary vs metastasis
  MR_association_stats.tsv  every test shown in the figures

Statistical tests are the same as in merged_Rplot.ipynb:
  * group comparisons: permutation test of the difference in mean R
    (10,000 permutations; one-sided p of the observed direction, i.e.
    min(p, 1 - p)) and the Wilcoxon rank-sum (Mann-Whitney U) test;
  * continuous variables: Pearson r with a permutation p of the same kind;
  * stage: Spearman rank correlation; survival: log-rank test (median split).
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "fig_manuscript_rev20261130")
OUT_ORIG = os.path.join(HERE, "fig_manuscript")
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"pdf.fonttype": 42, "font.family": "DejaVu Sans"})
RNG = np.random.default_rng(20261103)
NPERM = 10000

TITLES = {
    0: "Lung cancer (NSCLC)\nJamal-Hanjani et al. 2017",
    1: "Lung cancer (SCLC)\nZhou et al. 2021",
    2: "Colorectal cancer\nSaito et al. 2018",
    3: "Colorectal cancer\nSiraj et al. 2020",
    4: "Breast cancer\nBarry et al. 2018",
    5: "Breast cancer\nCaswell-Jin et al. 2019",
    6: "Hepatocellular carcinoma\nLin et al. 2017",
    7: "Mesothelioma\nZhang et al. 2021",
}
STUDY = {k: v.split("\n")[1] for k, v in TITLES.items()}

res = pd.read_csv(os.path.join(HERE, "results", "MR_R_per_tumor.tsv"), sep="\t")
res["Stage"] = res["Stage"].str.replace("\n", " ", regex=False)  # "Pre<newline>cancer" -> "Pre cancer"
met = pd.read_csv(os.path.join(HERE, "results", "MR_R_Siraj_metastasis.tsv"), sep="\t")
stats_rows = []


def ax_of(axes, oid):
    """Same panel layout as the notebook: column = oid // 2, row = oid % 2."""
    return axes[oid % 2, oid // 2]


def perm_p(x, y):
    """Permutation p for mean(y) - mean(x), as in merged_Rplot.ipynb."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    obs = y.mean() - x.mean()
    pool = np.concatenate([x, y])
    diffs = np.empty(NPERM)
    for i in range(NPERM):
        l = RNG.permutation(pool)
        diffs[i] = l[: len(y)].mean() - l[len(y):].mean()
    p = (diffs > obs).mean()
    return min(p, 1 - p)


def perm_corr_p(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    r = np.corrcoef(x, y)[0, 1]
    null = np.array([np.corrcoef(x, RNG.permutation(y))[0, 1] for _ in range(NPERM)])
    p = (null > r).mean()
    return r, min(p, 1 - p)


def fmt_p(p):
    return f"{p:.3f}" if p >= 0.001 else f"{p:.1e}"


def no_data(ax):
    ax.text(0.5, 0.5, "No data", ha="center", va="center", fontsize=16, transform=ax.transAxes)
    ax.set_xticks([]); ax.set_yticks([])


def strip(ax, groups, labels, colors, ref_index=0, figure="", category=""):
    """Strip plot with group means; tests each group against groups[ref_index]."""
    ymax = max([g.max() for g in groups if len(g)] + [1e-9])
    for i, (g, c) in enumerate(zip(groups, colors)):
        if len(g) == 0:
            continue
        x = i + RNG.uniform(-0.18, 0.18, len(g))
        ax.scatter(x, g, s=14, color=c, zorder=3)
        m = g.mean()
        ax.hlines(m, i - 0.35, i + 0.35, color="k", lw=1.2, zorder=4)
        ax.text(i + 0.38, m + ymax * 0.02, f"{m:.2f}", fontsize=8, va="bottom")
    ref = groups[ref_index]
    for i, g in enumerate(groups):
        if i == ref_index or len(g) == 0 or len(ref) == 0:
            continue
        p = perm_p(ref, g)
        pu = stats.mannwhitneyu(ref, g, alternative="two-sided").pvalue
        ax.text(i, ymax * 1.12, f"Permutation $p$ = {fmt_p(p)}\nWilcoxon $p$ = {fmt_p(pu)}", ha="center", va="bottom", fontsize=7.5)
        stats_rows.append(dict(figure=figure, category=category, comparison=f"{labels[i]} vs {labels[ref_index]}",
                               n_ref=len(ref), n=len(g), mean_ref=ref.mean(), mean=g.mean(),
                               perm_p=p, mannwhitney_p=pu))
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([f"{l}\n(n={len(g)})" for l, g in zip(labels, groups)], fontsize=8)
    ax.set_xlim(-0.6, len(groups) - 0.4)
    ax.set_ylim(bottom=min(0, ax.get_ylim()[0]), top=ymax * 1.45)


def scatter_corr(ax, x, y, figure="", category="", study=""):
    ax.scatter(x, y, s=14, color="#4C72B0", zorder=3)
    b, a = np.polyfit(x, y, 1)
    xs = np.array([x.min(), x.max()])
    ax.plot(xs, a + b * xs, color="k", lw=1)
    r, p = perm_corr_p(x, y)
    ax.text(0.97, 0.95, f"$r$={r:.3f}\n$p$={fmt_p(p)}", transform=ax.transAxes, ha="right", va="top", fontsize=9)
    stats_rows.append(dict(figure=figure, category=category, comparison=study, n=len(x), pearson_r=r, perm_p=p))


from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec  # noqa: E402


def block(fig, spec, nrows, ncols, hspace=0.7, wspace=0.3, width_ratios=None):
    g = GridSpecFromSubplotSpec(nrows, ncols, subplot_spec=spec, hspace=hspace, wspace=wspace, width_ratios=width_ratios)
    axes = np.empty((nrows, ncols), dtype=object)
    for r in range(nrows):
        for c in range(ncols):
            axes[r, c] = fig.add_subplot(g[r, c])
    return axes


def label_block(fig, axes, letter, ylabel=None, xlabel=None):
    """Panel letter and shared axis labels placed from the block's bounding box."""
    boxes = [a.get_position() for a in axes.ravel()]
    x0 = min(b.x0 for b in boxes); x1 = max(b.x1 for b in boxes)
    y0 = min(b.y0 for b in boxes); y1 = max(b.y1 for b in boxes)
    h = fig.get_figheight()  # offsets in inches, so they do not depend on figure height
    fig.text(0.005, y1 + 0.45 / h, letter, fontsize=22, weight="bold", va="bottom")
    if ylabel:
        fig.text(x0 - 0.045, (y0 + y1) / 2, ylabel, rotation=90, va="center", ha="center", fontsize=14)
    if xlabel:
        fig.text((x0 + x1) / 2, y0 - 0.6 / h, xlabel, ha="center", va="top", fontsize=13)


# ---------------------------------------------------------------- Fig. 3
fig, axes = plt.subplots(2, 4, figsize=(15, 7.5))
for oid in range(8):
    ax = ax_of(axes, oid)
    d = res[res.orderID == oid].sort_values("IndexDispersion").reset_index(drop=True)
    sig = d.p < 0.05
    ax.scatter(d.index[~sig], d.IndexDispersion[~sig], color="grey", s=22)
    ax.scatter(d.index[sig], d.IndexDispersion[sig], color="red", s=22)
    n_lt1 = (d.IndexDispersion < 1).sum()
    ymax = d.IndexDispersion.max() * 1.05
    ax.set_ylim(-0.04 * ymax, ymax)  # small margin so the R = 1 line is not hidden by the lower axis
    ax.axhline(1, color="k", ls="--", lw=1)
    ax.vlines(n_lt1 - 0.5, -0.04 * ymax, ymax * 0.82, color="k", ls="--", lw=1)
    n_ge1 = len(d) - n_lt1
    near_right = n_lt1 > 0.75 * len(d)  # keep the label clear of the highest points
    ax.text(n_lt1 - 1.0 if near_right else n_lt1 - 0.5, ymax * 0.97, f"$R$ > 1: {100 * n_ge1 / len(d):.1f}%\n({n_ge1}/{len(d)})",
            ha="right" if near_right else "center", va="top", fontsize=10)
    ax.set_xticks([])
    ax.set_title(TITLES[oid], fontsize=11)
fig.tight_layout(rect=(0.03, 0.07, 1, 1))
fig.text(0.01, 0.53, "$R$", rotation=90, va="center", fontsize=16)
fig.text(0.515, 0.055, "Tumors ordered by $R$", ha="center", va="center", fontsize=14)
fig.legend(handles=[plt.Line2D([], [], marker="o", ls="", color="red", markersize=7, label="Chi-square test: $p$ < 0.05"),
                    plt.Line2D([], [], marker="o", ls="", color="grey", markersize=7, label="$p$ \u2265 0.05")],
           loc="lower center", ncol=2, frameon=False, fontsize=12, bbox_to_anchor=(0.515, -0.005))
fig.savefig(os.path.join(OUT, "R_all.pdf"))
plt.close(fig)

# ---------------------------------------------------------------- Fig. 4 (manuscript Fig. 5)
# (a) R by subclonal driver mutation; (b) within-study Spearman rho between R,
# MATH (VAF) and Shannon entropy (CCF); (c) association of each index with
# subclonal driver mutations. (b, c) read fig_manuscript/MR_ITH_stats.tsv,
# written by make_MR_ITH_figure.py (run it first).
ITH_STUDY = {0: "Jamal-Hanjani et al. 2017 (NSCLC)", 1: "Zhou et al. 2021 (SCLC)",
             2: "Saito et al. 2018 (colorectal)", 3: "Siraj et al. 2020 (colorectal)", 4: "Barry et al. 2018 (breast)",
             5: "Caswell-Jin et al. 2019 (breast)", 6: "Lin et al. 2017 (HCC)",
             7: "Zhang et al. 2021 (mesothelioma)"}
ITH_COL = dict(zip(ITH_STUDY, ["#4269d0", "#efb118", "#ff8ab7", "#ff725c", "#6cc5b0", "#3ca951", "#a463f2", "#9c6b4e"]))
ith = pd.read_csv(os.path.join(OUT_ORIG, "MR_ITH_stats.tsv"), sep="\t")
ith["oid"] = ith.study.map({v: k for k, v in STUDY.items()})

fig = plt.figure(figsize=(15, 13))
gs = GridSpec(2, 1, figure=fig, left=0.07, right=0.98, top=0.93, bottom=0.115, hspace=0.32, height_ratios=[1.35, 1])
axA = block(fig, gs[0], 2, 4, hspace=1.0)
for oid in range(8):
    ax = ax_of(axA, oid)
    d = res[res.orderID == oid]
    groups = [d.loc[d.subclonal_driver == "no", "IndexDispersion"], d.loc[d.subclonal_driver == "yes", "IndexDispersion"]]
    strip(ax, groups, ["Absence", "Presence"], ["#67a9cf", "#ef8a62"], figure="Fig4", category=STUDY[oid])
    ax.set_title(TITLES[oid], fontsize=10)
label_block(fig, axA, "a", "$R$", "Subclonal driver mutation")

gB = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1], width_ratios=[1.5, 1], wspace=0.22)
order = list(ITH_STUDY)
# (b)
ax = fig.add_subplot(gB[0, 0])
sp = ith[ith.test == "spearman"]
pairs = [("MATH_VAF", "IndexDispersion", "$R$ vs MATH"), ("Shannon_CCF", "IndexDispersion", "$R$ vs Shannon"),
         ("MATH_VAF", "Shannon_CCF", "MATH vs Shannon")]
for j, (x, y, lab) in enumerate(pairs):
    for _, r in sp[(sp.x == x) & (sp.y == y)].iterrows():
        ax.scatter(j + (order.index(r.oid) - 3.5) * 0.07, r.rho, s=70 if r.p < 0.05 else 55, color=ITH_COL[r.oid],
                   marker="^" if r.p < 0.05 else "o", edgecolor="none", zorder=3)
    pooled = ith[(ith.test == "spearman_pooled_percentile") & (ith.x == x) & (ith.y == y)].rho.item()
    ax.hlines(pooled, j - 0.32, j + 0.32, color="k", lw=1.6, zorder=2)
ax.axhline(0, color="grey", lw=0.8, ls=":")
ax.set_xticks(range(3)); ax.set_xticklabels([q[2] for q in pairs], fontsize=11)
ax.set_xlim(-0.5, 2.5); ax.set_ylim(-1, 1)
ax.set_ylabel("Spearman's $\\rho$", fontsize=13)
# (c) AUC for subclonal driver mutations, connected within study
axc = fig.add_subplot(gB[0, 1])
dr = ith[ith.test == "driver_mannwhitney"]
dr = dr[dr.oid.isin(ITH_STUDY)]
idx = [("IndexDispersion", "$R$"), ("Shannon_CCF", "Shannon"), ("MATH_VAF", "MATH")]
for oid in order:
    pts = []
    for j_, (c, lab) in enumerate(idx):
        r = dr[(dr.x == c) & (dr.oid == oid)]
        if len(r) == 0:
            continue
        r = r.iloc[0]
        x = j_ + (order.index(oid) - 3.5) * 0.06
        axc.vlines(x, r.auc_lo, r.auc_hi, color=ITH_COL[oid], lw=0.9, alpha=0.45, zorder=2)
        axc.scatter(x, r.auc, s=40, color=ITH_COL[oid], zorder=4)
        pts.append((x, r.auc))
    if len(pts) > 1:
        axc.plot(*zip(*pts), color=ITH_COL[oid], lw=0.9, alpha=0.7, zorder=3)
axc.axhline(0.5, color="k", ls="--", lw=0.8)
axc.set_xticks(range(3)); axc.set_xticklabels([q[1] for q in idx], fontsize=11); axc.set_xlim(-0.5, 2.5)
axc.set_ylim(0, 1.02)
axc.set_ylabel("AUC (subclonal driver)", fontsize=13)
# legend
hs = [plt.Line2D([], [], marker="o", ls="", color=ITH_COL[o], markersize=8, label=ITH_STUDY[o]) for o in order]
hs += [plt.Line2D([], [], marker="^", ls="", color="0.45", markersize=9, label="(b) $p$ < 0.05"),
       plt.Line2D([], [], marker="o", ls="", color="0.45", markersize=8, label="(b) $p$ \u2265 0.05"),
       plt.Line2D([], [], color="k", lw=1.6, label="(b) Pooled correlation")]
fig.legend(handles=hs, loc="lower center", ncol=4, fontsize=10, frameon=False, bbox_to_anchor=(0.525, 0.005),
           columnspacing=1.2, handletextpad=0.3)
for ax_, letter in [(ax, "b"), (axc, "c")]:
    pos = ax_.get_position()
    fig.text(pos.x0 - 0.055 if letter == "b" else pos.x0 - 0.06, pos.y1 + 0.015, letter, fontsize=22, weight="bold")
fig.savefig(os.path.join(OUT, "R_driver.pdf"))
fig.savefig(os.path.join(OUT, "R_driver.png"), dpi=100)
plt.close(fig)

# ---------------------------------------------------------------- Fig. 5
fig = plt.figure(figsize=(15, 12))
gs = GridSpec(2, 1, figure=fig, left=0.07, right=0.98, top=0.93, bottom=0.07, hspace=0.4, height_ratios=[1, 1.7])
axA = block(fig, gs[0], 1, 3, wspace=0.2, width_ratios=[2, 1, 1])
smoke_order = {0: ["Never Smoked", "Ex-Smoker", "Recent Ex-Smoker", "Current Smoker"],
               1: ["Nonsmoker", "Smoker"],
               7: ["Never Smoked", "Ex-Smoker"]}
for ax, oid in zip(axA.ravel(), [0, 1, 7]):
    d = res[res.orderID == oid]
    lv = smoke_order[oid]
    groups = [d.loc[d["Smoking status"] == s, "IndexDispersion"] for s in lv]
    cols = ["#7fc97f", "#3b9ddd", "#a6d96a", "#fd8d3c"][: len(lv)]
    disp = {"Never Smoked": "Never\nsmoker", "Ex-Smoker": "Ex-\nsmoker", "Recent Ex-Smoker": "Recent\nex-smoker",
            "Current Smoker": "Current\nsmoker", "Nonsmoker": "Nonsmoker", "Smoker": "Smoker"}
    strip(ax, groups, [disp[s] for s in lv], cols, figure="Fig5A", category=STUDY[oid])
    ax.set_title(TITLES[oid], fontsize=10)
label_block(fig, axA, "a", "$R$", "Smoking status")
SIZE_LABEL = {0: "Tumor size (mm)", 1: "Tumor size (as reported)", 2: "Longest diameter (mm)",
              4: "Tumor size (mm)", 5: "Tumor size (mm)"}
axB = block(fig, gs[1], 2, 4, hspace=0.75)
for oid in range(8):
    ax = ax_of(axB, oid)
    d = res[res.orderID == oid].dropna(subset=["Tumor size"])
    ax.set_title(TITLES[oid], fontsize=10)
    if len(d) < 3:
        no_data(ax)
        continue
    scatter_corr(ax, d["Tumor size"].astype(float), d.IndexDispersion, figure="Fig5B", category="Tumor size", study=STUDY[oid])
    ax.set_xlabel(SIZE_LABEL[oid], fontsize=10)
label_block(fig, axB, "b", "$R$")
fig.savefig(os.path.join(OUT, "R_feature.pdf"))
plt.close(fig)


pd.DataFrame(stats_rows).to_csv(os.path.join(OUT, "MR_association_stats.tsv"), sep="\t", index=False)
