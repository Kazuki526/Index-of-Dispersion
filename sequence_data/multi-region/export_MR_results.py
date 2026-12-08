"""Run the R-computation cells of merged_Rplot.ipynb and save the per-tumor results.

Writes results/MR_R_per_tumor.tsv (primary tumors, with clinical annotation)
and results/MR_R_Siraj_metastasis.tsv. Used by make_MR_figures.py.
"""
import json
import os
import warnings

import matplotlib

matplotlib.use("Agg")
warnings.filterwarnings("ignore")

HERE = os.path.dirname(os.path.abspath(__file__))
nb = json.load(open(os.path.join(HERE, "merged_Rplot.ipynb")))
g = {}
# cells 0-17: data loading, R computation, merge with all_patient_info.tsv
for i in range(0, 18):
    c = nb["cells"][i]
    if c["cell_type"] != "code":
        continue
    exec("".join(c["source"]).replace("%matplotlib inline", ""), g)

out = os.path.join(HERE, "results")
os.makedirs(out, exist_ok=True)
cols = ["SampleID", "Type", "orderID", "RegNum", "AllSegSites", "NonSharedSites",
        "IndexDispersion", "RawIndexDisp", "chi-value", "p"]
res = g["df_res_all"]
keep = [c for c in res.columns if c not in ("BranchLen", "PloidyChange")]
res[keep].to_csv(os.path.join(out, "MR_R_per_tumor.tsv"), sep="\t", index=False)
g["df_res_siraj_metast"].drop(columns=["BranchLen", "PloidyChange"]).to_csv(
    os.path.join(out, "MR_R_Siraj_metastasis.tsv"), sep="\t", index=False)
print(res.groupby("orderID").agg(n=("p", "size"), sig=("p", lambda x: (x < 0.05).sum()),
                                 ge1=("IndexDispersion", lambda x: (x >= 1).sum()),
                                 mean=("IndexDispersion", "mean")))
