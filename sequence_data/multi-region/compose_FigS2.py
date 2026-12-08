"""Stack Fig. S2 panels into one PDF with pdflatex.

a   fig_manuscript/FigS2a_MR_WGD.pdf            (make_MR_figures.py)
b   fig_manuscript/FigS2b_MR_clocklike_R.pdf    (make_MR_clocklike_figure.py)
c-e fig_manuscript/FigS2cde_MR_ITH_indices.pdf  (make_MR_ITH_figure.py)
Writes fig_manuscript/FigS2_MR_WGD_clocklike_ITH.pdf.
"""
import os, shutil, subprocess, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "fig_manuscript")
parts = ["FigS2a_MR_WGD.pdf", "FigS2b_MR_clocklike_R.pdf", "FigS2cde_MR_ITH_indices.pdf"]
body = "\n\\par\\vspace{4mm}\n".join(f"\\noindent\\includegraphics[width=\\linewidth]{{{p}}}" for p in parts)
tex = ("\\documentclass{article}\n\\usepackage[paperwidth=17cm,paperheight=40cm,margin=3mm]{geometry}\n"
       "\\usepackage{graphicx}\n\\pagestyle{empty}\n\\begin{document}\n" + body + "\n\\end{document}\n")
with tempfile.TemporaryDirectory() as tmp:
    for p in parts:
        shutil.copy(os.path.join(OUT, p), tmp)
    open(os.path.join(tmp, "s2.tex"), "w").write(tex)
    subprocess.run(["pdflatex", "-interaction=nonstopmode", "s2.tex"], cwd=tmp, check=True, stdout=subprocess.DEVNULL)
    subprocess.run(["pdfcrop", "--margins", "8", "s2.pdf", "s2c.pdf"], cwd=tmp, check=True, stdout=subprocess.DEVNULL)
    shutil.copy(os.path.join(tmp, "s2c.pdf"), os.path.join(OUT, "FigS2_MR_WGD_clocklike_ITH.pdf"))
print("wrote FigS2_MR_WGD_clocklike_ITH.pdf")
