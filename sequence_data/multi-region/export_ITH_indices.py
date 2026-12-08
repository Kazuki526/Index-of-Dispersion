"""Run the computation cells of R_vs_MATH_Shannon.ipynb (cells 1-21) and save
per-tumor MATH / Shannon entropy (CCF) together with R. Writes
results/MR_ITH_indices_per_tumor.tsv."""
import json, os, warnings
import matplotlib
matplotlib.use("Agg"); warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
nb = json.load(open(os.path.join(HERE, "R_vs_MATH_Shannon.ipynb")))
g = {}
for i in range(1, 22):
    c = nb["cells"][i]
    if c["cell_type"] != "code": continue
    src = "".join(c["source"]).replace("%matplotlib inline", "")
    src = src.replace('os.environ[\'HOME\']+"/Dropbox/innan', '"/Users/kaztak/Library/CloudStorage/Dropbox/innan')
    exec(src, g)
os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
g["res"].to_csv(os.path.join(HERE, "results", "MR_ITH_indices_per_tumor.tsv"), sep="\t", index=False)
print(g["res"].groupby("orderID")[["IndexDispersion","MATH_CCF","Shannon_CCF","MATH_VAF"]].count())
