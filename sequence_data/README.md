# Code for "Interpreting intratumor heterogeneity with the index of dispersion"

This directory contains the analysis scripts used for the tumor sequencing data in the manuscript.
Data files are not included. All datasets are published and were obtained from the original studies
cited in the manuscript (Table 1 and Table S2).

Jupyter notebooks are provided with their outputs cleared.

## singlecell/ — chronic myeloid leukemia (single-cell-derived colonies)

Data: somatic mutation calls and colony annotations of Kamizela et al. (2025).

Run in this order:

| Step | File | Purpose |
|---|---|---|
| 1 | `cml_singlecell_signature_assignment.py` | Builds per-sample VCFs and runs SigProfilerAssignment (COSMIC SBS) to obtain per-mutation posterior probabilities for SBS1, SBS5, and SBS40 |
| 2 | `CML_singlecell_first.ipynb` | Filters *BCR::ABL1*-positive colonies, removes mutations shared by all colonies or with missing genotypes, and calculates $R$ and the one-sided chi-square test for each sample; adds clinical information |
| 3 | `CML_singlecell_clocklike_weighted_R.ipynb` | Calculates the clock-like weighted index $R_w$ |
| 4 | `CML_singlecell_main_figure.ipynb` | Summary tables and exploratory versions of the figures |
| 5 | `fig_singlecell.py` | Fig. 3 (final version) |
| 6 | `figS1_CML_clocklike_R.py` | Fig. S1 (final version) |

## multi-region/ — multiregion bulk sequencing data (eight datasets)

Data: mutation, cancer cell fraction (CCF), copy number, and clinical data from the eight studies listed in Table 1.

Run in this order:

| Step | File | Purpose |
|---|---|---|
| 1 | `Patient_info_list.ipynb` | Compiles clinical information and subclonal driver annotations for all tumors (`all_patient_info.tsv`, `subclonal_driver.tsv`); uses the COSMIC Cancer Gene Census |
| 2 | `merged_Rplot.ipynb` | Main analysis: loads each dataset, excludes truncal mutations (CCF ≥ 0.95 in every region), applies the copy-number correction, and calculates $R$ and the one-sided chi-square test for each tumor |
| 3 | `export_MR_results.py` | Runs the computation cells of `merged_Rplot.ipynb` and writes `results/MR_R_per_tumor.tsv` and `results/MR_R_Siraj_metastasis.tsv` |
| 4 | `multiregion_signature_assignment.py` | Normalizes SNVs from each study and runs SigProfilerAssignment |
| 5 | `merged_clocklike_weighted_Rplot.ipynb` | Calculates the clock-like weighted index $R_w$ |
| 6 | `R_vs_MATH_Shannon.ipynb` | Calculates MATH (from VAFs) and Shannon entropy (from CCFs) for each region |
| 7 | `export_ITH_indices.py` | Runs the computation cells of `R_vs_MATH_Shannon.ipynb` and writes `results/MR_ITH_indices_per_tumor.tsv` |
| 8 | `make_MR_ITH_figure.py` | Fig. S2c–e and `MR_ITH_stats.tsv` (Spearman correlations and AUCs) |
| 9 | `make_MR_clocklike_figure.py` | Fig. S2b |
| 10 | `make_MR_figures.py` | Fig. S2a (whole-genome doubling) and Fig. S3 (clinical variables) |
| 11 | `make_MR_figures_rev20261130.py` | Figs. 4–6 (final versions of `R_all.pdf`, `R_driver.pdf`, and `R_feature.pdf`); reads `MR_ITH_stats.tsv` from step 8 |
| 12 | `compose_FigS2.py` | Combines the Fig. S2 panels (requires `pdflatex` and `pdfcrop`) |

Statistical tests in the figure scripts use 10,000 permutations with fixed random seeds.

## Software

Python 3 with numpy, pandas, scipy, matplotlib, seaborn, scikit-learn, statsmodels, lifelines, and openpyxl;
SigProfilerAssignment (run in a separate conda environment).

## Notes

- File paths in the scripts point to the authors' local directories and must be edited to match the location of the downloaded data.
- Tumor growth simulations were run with *tumopp* (Iwasaki and Innan 2017); the simulation scripts are not included in this directory.
