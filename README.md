# Does Tumor SULT1A1 Expression Correlate with Immune Cell Infiltration in Breast Cancer?

**Bioinformatics analysis of SULT1A1 gene expression and tumor-infiltrating immune cell composition in TCGA breast cancer (BRCA) samples, using CIBERSORT immune deconvolution and Spearman correlation with FDR correction.**

[![Python](https://img.shields.io/badge/Python-3.10-blue.svg)](https://www.python.org/)
[![Pandas](https://img.shields.io/badge/pandas-data%20analysis-150458.svg)](https://pandas.pydata.org/)
[![SciPy](https://img.shields.io/badge/SciPy-statistics-8CAAE6.svg)](https://scipy.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

---

## Overview

This project investigates whether tumor expression of **SULT1A1** (Sulfotransferase Family 1A Member 1), a phase II drug-metabolizing enzyme increasingly studied for its role in cancer biology, is associated with the composition of immune cells infiltrating the tumor microenvironment in **breast invasive carcinoma (TCGA-BRCA)**.

Using publicly available TCGA RNA-seq expression data and CIBERSORT-derived immune cell fraction estimates, this analysis quantifies the relationship between SULT1A1 expression and 22 immune cell subtypes, identifying which immune populations are significantly correlated with SULT1A1 levels after multiple-testing correction.

**Key skills demonstrated:** bioinformatics data wrangling, TCGA data integration, immune deconvolution analysis (CIBERSORT), non-parametric correlation statistics (Spearman), multiple hypothesis testing correction (Benjamini-Hochberg FDR), data visualization (Matplotlib/Seaborn), and reproducible Python-based computational biology workflows.

---

## Research Question

> Does tumor SULT1A1 mRNA expression correlate with the relative abundance of specific tumor-infiltrating immune cell populations in breast cancer, and does this relationship vary by PAM50 molecular subtype?

---

## Data Sources

| Dataset | Description | Source |
|---|---|---|
| `denseDataOnlyDownload.tsv` | SULT1A1 gene expression (RNA-seq) and PAM50 subtype annotation per TCGA-BRCA sample | [UCSC Xena / TCGA Pan-Cancer Atlas](https://xenabrowser.net/) |
| `TCGA.Kallisto.fullIDs.cibersort.relative.tsv` | CIBERSORT-estimated relative fractions of 22 immune cell types across TCGA tumor samples | [TCGA Pan-Cancer Immune Landscape (Thorsson et al., 2018)](https://gdc.cancer.gov/about-data/publications/panimmune) |

> **Note:** Raw data files are not included in this repository due to size and TCGA data-sharing conventions. Both files are freely available from the sources linked above. See [Reproducing This Analysis](#reproducing-this-analysis) below.

---

## Methodology

1. **Data loading & cleaning** — Imported SULT1A1 expression and PAM50 subtype data; renamed and validated the Ensembl gene ID column (`ENSG00000196502.12`) as `SULT1A1_expression`.
2. **Immune profile integration** — Loaded CIBERSORT relative immune fraction data, filtered to BRCA samples only, and standardized TCGA barcodes (`TCGA-XX-XXXX-01A` format) to enable merging.
3. **Dataset merge** — Inner-joined expression and immune infiltration data on sample barcode (n = 1,256 matched samples).
4. **Quality filtering** — Removed samples with unreliable CIBERSORT deconvolution (CIBERSORT `P.value ≥ 0.05`), retaining **864 high-confidence samples**.
5. **Correlation analysis** — Computed Spearman's rank correlation (ρ) between SULT1A1 expression and each of the 22 immune cell fractions.
6. **Multiple testing correction** — Applied Benjamini-Hochberg FDR correction across all 22 tests.
7. **Subtype stratification** — Repeated the top correlation within each PAM50 molecular subtype (LumA, LumB, Her2, Basal) with sufficient sample size (n > 20).
8. **Visualization** — Generated a ranked correlation bar chart (all immune cell types) and a scatter plot with regression line for the strongest association.

---

## Key Findings

Out of 864 quality-filtered TCGA-BRCA samples, SULT1A1 expression showed statistically significant correlations (FDR < 0.05) with **12 of 22** immune cell populations.

| Immune Cell Type | Spearman ρ | FDR | Direction |
|---|---|---|---|
| **Resting Mast Cells** | **0.249** | **2.65 × 10⁻¹²** | Strongest positive |
| T cells CD4 memory activated | −0.181 | 1.01 × 10⁻⁶ | Negative |
| Macrophages M0 | −0.166 | 6.32 × 10⁻⁶ | Negative |
| Dendritic cells (activated) | −0.141 | 1.81 × 10⁻⁴ | Negative |
| NK cells (activated) | 0.131 | 4.79 × 10⁻⁴ | Positive |
| T cells CD4 memory resting | −0.107 | 5.96 × 10⁻³ | Negative |
| T follicular helper cells | 0.104 | 6.81 × 10⁻³ | Positive |
| CD8 T cells | 0.097 | 1.15 × 10⁻² | Positive |

- **Resting mast cell fraction** showed the strongest and most significant positive correlation with SULT1A1 expression across the entire cohort.
- SULT1A1 expression was **negatively** associated with several activated/memory adaptive immune populations (activated CD4 memory T cells, M0 macrophages, activated dendritic cells), suggesting a potential link between SULT1A1 activity and a less-activated local immune profile.
- The mast cell association held up in PAM50 subtype-stratified analysis, though effect sizes varied by subtype (see notebook for full breakdown).

*(Full ranked results for all 22 immune cell types, exact p-values, and subtype-specific statistics are available in the notebook output.)*

---

## Visualizations

This repository includes two generated figures:

- `sult1a1_immune_correlations.png` — Ranked bar chart of Spearman ρ for all 22 immune cell types, colored by FDR significance.
- <img width="790" height="989" alt="sult1a1_immune_correlations" src="https://github.com/user-attachments/assets/94a1d0b0-35b8-482e-8234-21b243faec95" />

- `sult1a1_mastcells_scatter.png` — Scatter plot with regression line for SULT1A1 expression vs. resting mast cell fraction (the top hit).
<img width="536" height="491" alt="sult1a1_mastcells_scatter" src="https://github.com/user-attachments/assets/59d8e672-dfc1-4bfb-8829-3da08f277774" />

---

## Repository Structure

```
sult1a1-immune-infiltration-brca/
├── SULT1A1_immune_infiltration_BRCA.ipynb   # Main analysis notebook
├── figures/
│   ├── sult1a1_immune_correlations.png
│   └── sult1a1_mastcells_scatter.png
├── requirements.txt                          # Python dependencies
├── README.md
└── LICENSE
```

---

## Tech Stack

- **Language:** Python 3
- **Data manipulation:** pandas
- **Statistics:** SciPy (`scipy.stats.spearmanr`), statsmodels (`multipletests` / Benjamini-Hochberg FDR)
- **Visualization:** Matplotlib, Seaborn
- **Environment:** Google Colab / Jupyter Notebook

---

## Reproducing This Analysis

1. Download the two source data files from UCSC Xena / the TCGA Pan-Cancer Immune Landscape publication (links above).
2. Open `SULT1A1_immune_infiltration_BRCA.ipynb` in Google Colab or Jupyter.
3. Install dependencies: `pip install -r requirements.txt`
4. Upload both `.tsv` files when prompted in the notebook.
5. Run all cells sequentially to reproduce the merged dataset, correlation results, and figures.

---

## Background & Motivation

SULT1A1 is a cytosolic sulfotransferase primarily known for its role in phase II xenobiotic and hormone metabolism. Beyond its metabolic function, emerging evidence suggests tumor-intrinsic SULT1A1 activity may influence the tumor microenvironment, though its relationship with immune infiltration in breast cancer had not been systematically characterized using large-scale TCGA immune deconvolution data. This project was designed to address that gap using a fully reproducible, publicly-auditable computational pipeline.

---

## Author

**Muhammad Ibrahim (Abey)**
Biotechnology Undergraduate — NUST
Background in peer mentoring and academic tutoring across the sciences.

---

## License

This project is licensed under the MIT License — see [LICENSE](LICENSE) for details.

---

## Citation / Data Attribution

If referencing this work, please also cite the original data sources:
- TCGA Research Network — [https://www.cancer.gov/tcga](https://www.cancer.gov/tcga)
- Thorsson, V. et al. (2018). *The Immune Landscape of Cancer.* Immunity, 48(4), 812–830.
