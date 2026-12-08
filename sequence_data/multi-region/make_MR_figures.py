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
OUT = os.path.join(HERE, "fig_manuscript")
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
        ax.text(i, ymax * 1.12, f"$p$={fmt_p(p)}\n$p(U)$={fmt_p(pu)}", ha="center", va="bottom", fontsize=7.5)
        stats_rows.append(dict(figure=figure, category=category, comparison=f"{labels[i]} vs {labels[ref_index]}",
                               n_ref=len(ref), n=len(g), mean_ref=ref.mean(), mean=g.mean(),
                               perm_p=p, mannwhitney_p=pu))
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([f"{l}\n({len(g)})" for l, g in zip(labels, groups)], fontsize=8)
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


def block(fig, spec, nrows, ncols, hspace=0.7, wspace=0.3):
    g = GridSpecFromSubplotSpec(nrows, ncols, subplot_spec=spec, hspace=hspace, wspace=wspace)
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
    ax.set_ylim(0, ymax)
    ax.axhline(1, color="k", ls="--", lw=1)
    ax.vlines(n_lt1 - 0.5, 0, ymax * 0.82, color="k", ls="--", lw=1)
    n_ge1 = len(d) - n_lt1
    ax.text(n_lt1 - 0.5, ymax * 0.97, f"{100 * n_ge1 / len(d):.1f}%\n({n_ge1}/{len(d)})", ha="center", va="top", fontsize=10)
    ax.set_xticks([])
    ax.set_title(TITLES[oid], fontsize=11)
fig.tight_layout(rect=(0.03, 0, 1, 1))
fig.text(0.01, 0.5, "$R$", rotation=90, va="center", fontsize=16)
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
ith = pd.read_csv(os.path.join(OUT, "MR_ITH_stats.tsv"), sep="\t")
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
        ax.scatter(j + (order.index(r.oid) - 3.5) * 0.07, r.rho, s=12 + 2.2 * r.n, color=ITH_COL[r.oid],
                   edgecolor="k" if r.p < 0.05 else "none", lw=1.3, zorder=3)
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
hs.append(plt.Line2D([], [], marker="o", ls="", color="w", markeredgecolor="k", markersize=8, label="$p < 0.05$ (b)"))
fig.legend(handles=hs, loc="lower center", ncol=5, fontsize=10, frameon=False, bbox_to_anchor=(0.525, 0.005),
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
axA = block(fig, gs[0], 1, 3)
smoke_order = {0: ["Never Smoked", "Ex-Smoker", "Recent Ex-Smoker", "Current Smoker"],
               1: ["Nonsmoker", "Smoker"],
               7: ["Never Smoked", "Ex-Smoker"]}
for ax, oid in zip(axA.ravel(), [0, 1, 7]):
    d = res[res.orderID == oid]
    lv = smoke_order[oid]
    groups = [d.loc[d["Smoking status"] == s, "IndexDispersion"] for s in lv]
    cols = ["#7fc97f", "#3b9ddd", "#a6d96a", "#fd8d3c"][: len(lv)]
    strip(ax, groups, [s.replace(" ", "\n", 1) for s in lv], cols, figure="Fig5A", category=STUDY[oid])
    ax.set_title(TITLES[oid], fontsize=10)
label_block(fig, axA, "a", "$R$", "Smoking status")
axB = block(fig, gs[1], 2, 4, hspace=0.6)
for oid in range(8):
    ax = ax_of(axB, oid)
    d = res[res.orderID == oid].dropna(subset=["Tumor size"])
    ax.set_title(TITLES[oid], fontsize=10)
    if len(d) < 3:
        no_data(ax)
        continue
    scatter_corr(ax, d["Tumor size"].astype(float), d.IndexDispersion, figure="Fig5B", category="Tumor size", study=STUDY[oid])
label_block(fig, axB, "b", "$R$", "Tumor size")
fig.savefig(os.path.join(OUT, "R_feature.pdf"))
plt.close(fig)

# ---------------------------------------------------------------- Fig. S2
from lifelines.statistics import logrank_test  # noqa: E402
from lifelines import KaplanMeierFitter  # noqa: E402

# Fig. S2a: WGD, non-subclonal WGD (non-WGD + clonal WGD) vs subclonal WGD
# (Fig. S2b, c-e come from make_MR_clocklike_figure.py and make_MR_ITH_figure.py;
#  compose_FigS2.py stacks them)
fig = plt.figure(figsize=(16, 4.6))
gs = GridSpec(1, 1, figure=fig, left=0.07, right=0.98, top=0.80, bottom=0.22)
axs = block(fig, gs[0], 1, 5, wspace=0.35)
for ax, oid in zip(axs.ravel(), [0, 1, 3, 4, 7]):
    d = res[res.orderID == oid]
    groups = [d.loc[d.WGD_status.isin(["Not WGD", "Clonal WGD"]), "IndexDispersion"],
              d.loc[d.WGD_status == "Subclonal WGD", "IndexDispersion"]]
    strip(ax, groups, ["Non-subclonal\nWGD", "Subclonal\nWGD"], ["#2c7bb6", "#d7191c"], figure="FigS2a", category=STUDY[oid])
    ax.set_title(TITLES[oid], fontsize=10)
label_block(fig, axs, "a", "$R$", "Whole-genome doubling")
fig.savefig(os.path.join(OUT, "FigS2a_MR_WGD.pdf"))
plt.close(fig)

# Fig. S3: (a) stage, (b) grade, (c) survival, (d) age, (e) primary vs metastasis
fig = plt.figure(figsize=(16, 27))
gs = GridSpec(5, 1, figure=fig, left=0.07, right=0.98, top=0.96, bottom=0.03, hspace=0.38,
              height_ratios=[2, 1, 2, 2, 1.1])
stage_rank = {"Pre cancer": 0, "IA": 1, "IB": 2, "II": 1.5, "IIA": 3, "IIB": 4, "IIIA": 5, "IIIB": 6, "IIIC": 7, "IV": 8, "IVA": 8}
axs = block(fig, gs[0], 2, 4, hspace=0.8)
for oid in range(8):
    ax = ax_of(axs, oid)
    d = res[res.orderID == oid].dropna(subset=["Stage"])
    ax.set_title(TITLES[oid], fontsize=10)
    if d.empty:
        no_data(ax)
        continue
    lv = [s for s in stage_rank if s in set(d.Stage)]
    groups = [d.loc[d.Stage == s, "IndexDispersion"] for s in lv]
    for i, g in enumerate(groups):
        ax.scatter(i + RNG.uniform(-0.18, 0.18, len(g)), g, s=12, color=plt.cm.viridis(i / max(1, len(lv) - 1)))
        ax.hlines(g.mean(), i - 0.35, i + 0.35, color="k")
    ax.set_xticks(range(len(lv)))
    ax.set_xticklabels([f"{s.replace(' ', chr(10))}\n({len(g)})" for s, g in zip(lv, groups)], fontsize=7)
    if len(lv) > 1:
        rho, p = stats.spearmanr(d.IndexDispersion, d.Stage.map(stage_rank))
        ax.text(0.97, 0.95, f"$\\rho$={rho:.3f}\n$p$={fmt_p(p)}", transform=ax.transAxes, ha="right", va="top", fontsize=9)
        stats_rows.append(dict(figure="FigS3a", category="Stage", comparison=STUDY[oid], n=len(d), spearman_rho=rho, p=p))
label_block(fig, axs, "a", "$R$", "Stage")
axs = block(fig, gs[1], 1, 3)
for ax, oid in zip(axs.ravel(), [3, 4, 5]):
    d = res[res.orderID == oid]
    lv = ["Grade 1", "Grade 2", "Grade 3"]
    groups = [d.loc[d.Grade == g_, "IndexDispersion"] for g_ in lv]
    strip(ax, groups, lv, ["#fee8c8", "#fdbb84", "#e34a33"], figure="FigS3b", category=STUDY[oid])
    ax.set_title(TITLES[oid], fontsize=10)
label_block(fig, axs, "b", "$R$", "Tumor grade")
axs = block(fig, gs[2], 2, 3, hspace=0.35, wspace=0.25)
kmf = KaplanMeierFitter()
for col, oid in enumerate([0, 1, 7]):
    d = res[res.orderID == oid].copy()
    d["grp"] = np.where(d.IndexDispersion > d.IndexDispersion.median(), "high $R$", "low $R$")
    for row, (time, event, lab) in enumerate([("DFS (months)", "Recurrence" if oid != 7 else "Status", "DFS"),
                                              ("OS (months)", "Status", "OS")]):
        ax = axs[row, col]
        if row == 0:
            ax.set_title(TITLES[oid], fontsize=10)
        dd = d.dropna(subset=[time, event])
        if dd.empty:
            no_data(ax)
            continue
        for name, gg in dd.groupby("grp"):
            kmf.fit(gg[time], event_observed=gg[event], label=name)
            kmf.plot(ax=ax, ci_show=False, show_censors=True)
        a, b = dd[dd.grp == "high $R$"], dd[dd.grp == "low $R$"]
        p = logrank_test(a[time], b[time], a[event], b[event]).p_value
        ax.text(0.95, 0.95, f"$p$={fmt_p(p)}", transform=ax.transAxes, ha="right", va="top", fontsize=9)
        ax.set_xlabel("Time (months)" if row == 1 else "")
        ax.set_ylabel(lab)
        stats_rows.append(dict(figure="FigS3c", category=lab, comparison=STUDY[oid], n=len(dd), logrank_p=p))
label_block(fig, axs, "c")
axs = block(fig, gs[3], 2, 4, hspace=0.6)
for oid in range(8):
    ax = ax_of(axs, oid)
    d = res[res.orderID == oid].dropna(subset=["Age"])
    ax.set_title(TITLES[oid], fontsize=10)
    if len(d) < 3:
        no_data(ax)
        continue
    scatter_corr(ax, d.Age.astype(float), d.IndexDispersion, figure="FigS3d", category="Age", study=STUDY[oid])
label_block(fig, axs, "d", "$R$", "Age at diagnosis")
g5 = GridSpecFromSubplotSpec(1, 3, subplot_spec=gs[4])
ax = fig.add_subplot(g5[0, 1])
prim = res[res.orderID == 3].IndexDispersion
strip(ax, [prim, met.IndexDispersion], ["Primary", "Metastasis"], ["#4C72B0", "#DD8452"], figure="FigS3e", category="Siraj")
ax.set_title(TITLES[3], fontsize=10)
ax.set_ylabel("$R$", fontsize=14)
label_block(fig, np.array([[ax]]), "e")
fig.savefig(os.path.join(OUT, "FigS3_MR_clinical.pdf"))
plt.close(fig)

# NSCLC age without the two oldest high-R outliers (text, Results)
d = res[(res.orderID == 0)].dropna(subset=["Age"])
top2 = d.nlargest(2, "IndexDispersion").index
r, p = perm_corr_p(d.drop(top2).Age.astype(float), d.drop(top2).IndexDispersion)
stats_rows.append(dict(figure="text", category="Age", comparison="NSCLC without 2 highest-R cases",
                       n=len(d) - 2, pearson_r=r, perm_p=p))

pd.DataFrame(stats_rows).to_csv(os.path.join(OUT, "MR_association_stats.tsv"), sep="\t", index=False)
print(pd.DataFrame(stats_rows).to_string())
