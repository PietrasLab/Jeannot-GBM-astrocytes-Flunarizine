# JEANNOT-GBM-ASTROCYTES-FLUNARIZINE

**Repository:** https://github.com/PietrasLab/JEANNOT-GBM-ASTROCYTES-FLUNARIZINE  
**Preprint:** Jeannot P. *et al.* bioRxiv (2025)  
https://doi.org/10.1101/2025.07.12.664538

<!-- Add Zenodo badge once you mint a DOI:
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.xxxxxxx.svg)](https://doi.org/10.5281/zenodo.xxxxxxx)
-->

---

## Overview
This repository contains analysis code and figures presented in the the study:

> Jeannot P., Rosberg R., Lindgren D., Dawson J.C., Pracucci E., Börjesson-Freitag C., Martinez J., Pantazopoulou V., Malmberg M., Smolag K.I., Manou D., Elliott R.J.R., Ceberg C., Berg T.J., Ahlenius H., Carragher N.O., Pietras A. (2025).  
> *Phenotypic Screening Identifies Flunarizine as an Inhibitor of Radiotherapy-Induced Astrocyte Reactivity with Therapeutic Potential in Glioblastoma.*  
> **bioRxiv**. https://doi.org/10.1101/2025.07.12.664538


---


## Repository contents
- `data/` — processed data and metadata  
- `results/` — figures and figure data of figures in manuscript
- `scripts/` — analysis scripts to reproduce manuscript figures
- `LICENSE`, `CITATION.cff`, `README.md`  

---

## Panels, scripts and files

Figure numbers follow the manuscript. Result files in `results/` are named by the panel
they belong to.

### Imaging and drug screens

| Panel | Script | Files in `results/` |
|---|---|---|
| Fig. 1f | `scripts/Morphological_Analysis_Fig1.R` | `Fig1f_PCA_3Gy_hAstro_iPSC.pdf` |
| Fig. 2b, 2e | `scripts/DrugScreen_DistanceScore_4_libraries.R` | `Fig2b_DistanceScore_All_Libraries.pdf`, `Fig2e_DistanceScore_Confirmation_Screening.pdf` |
| Fig. 2c | `scripts/DrugScreen_Pie_Charts_SCR1-3.R` | `Fig2c_SCR*_PieChart*.pdf` |
| Fig. 2f | `scripts/DrugScreen_ConfScreen_Hit_List.R` | `Fig2f_SCR4_PieChart_*.pdf` |
| Supp. Fig. 5b-g | `scripts/DrugScreen_PCAs.R` | `SuppFig5b-c_PCA_SCR1_*.pdf`, `SuppFig5d-e_PCA_SCR2_*.pdf`, `SuppFig5f-g_PCA_SCR3_*.pdf` |
| Supp. Fig. 9a-d | `scripts/DrugScreen_PCAs.R` | `SuppFig9a-d_PCA_SCR4_*.pdf` |
| Supp. Fig. 9e | `scripts/DrugScreen_ConfScreen_Hit_List.R` | `SuppFig9e_SCR4_hist_DS_AllBatches_noJ.pdf` |
| Supp. Data Files 3-5 | `scripts/DrugScreen_DistanceScore_4_libraries.R` | `SuppData3_SCR1_PKE_Library.csv`, `SuppData4_SCR2_AntiCancer_Drug_Library.csv`, `SuppData5_SCR3_FDA_Approved_Compounds_Library.csv` |
| Supp. Data File 6 | `scripts/DrugScreen_ConfScreen_Hit_List.R` | `SuppData6_SCR4_Confirmation_screening.csv` |

### RNA-seq and single-cell RNA-seq

Each of these scripts runs from the repository root (`Rscript scripts/<name>.R`) and
writes to `results/`.

| Panel | Script | Files in `results/` |
|---|---|---|
| Fig. 5a | `scripts/rnaseq-figures.R` | `Fig5a_heatmap_top_bottom_32genes.*`, `Fig5a_heatmap_top_bottom_32genes_DESeq2_stats.csv` |
| Fig. 5b | `scripts/rnaseq-figures.R` | `Fig5b_PROGENy_IR-effect-DMSO.*` |
| Fig. 5c | `scripts/rnaseq-figures.R` | `Fig5c_PROGENy_FlunarizineEffect-on-IR.*` |
| Fig. 5d | `scripts/rnaseq-pathway-figures.R` | `Fig5d_PROGENy_TGFB_per_sample.*`, `Fig5d_PROGENy_TGFB_stats.csv` |
| Fig. 6b | `scripts/external-data-figures.R` | `Fig6b_InVivo_TGFB_per_sample.*`, `Fig6b_InVivo_TGFB_stats.csv` |
| Supp. Fig. 19a | `scripts/rnaseq-figures.R` | `SuppFig19a_PCA.pdf`, `SuppFig19a_PCA_data.csv` |
| Supp. Fig. 19b | `scripts/rnaseq-figures.R` | `SuppFig19b_heatmap_GOBP_POSITIVE_REGULATION_OF_CALCIUM_MEDIATED_SIGNALING.*` |
| Supp. Fig. 19c | `scripts/rnaseq-figures.R` | `SuppFig19c_heatmap_GOBP_CALMODULIN_DEPENDENT_KINASE_SIGNALING_PATHWAY.*` |
| Supp. Fig. 20a | `scripts/rnaseq-pathway-figures.R` | `SuppFig20a_TGFB_pathway_heatmap.*`, `SuppFig20a_TGFB_pathway_heatmap_zscores.csv` |
| Supp. Fig. 20b | `scripts/rnaseq-pathway-figures.R` | `SuppFig20b_GSEA_Hallmark_dotplot.*`, `SuppFig20b_GSEA_Hallmark_all.csv` |
| Supp. Fig. 20c | `scripts/rnaseq-pathway-figures.R` | `SuppFig20c_GSEA_GOBP_top20_barplot.*`, `SuppFig20c_GSEA_GOBP_top20.csv`, `SuppFig20c_GSEA_GOBP_all.csv` |
| Supp. Fig. 21a-c | `scripts/rnaseq-pathway-figures.R` | `SuppFig21a-c_TGFB_ligands.*`, `SuppFig21a-c_TGFB_ligands_expression.csv`, `SuppFig21a-c_TGFB_ligands_stats.csv` |

Supporting files without a figure number:

- `PROGENy_network_full.csv`, `PROGENy_TGFB_signature.csv`: the PROGENy network as
  downloaded, saved so that reruns use a fixed network.
- `InVivo_TGFB_*`: per-cell scores, gene list and the reactive versus homeostatic astrocyte
  comparison from the single-cell analysis.
- `sessionInfo-*.txt`: R and package versions for each script.

Data:

- Bulk RNA-seq (Fig. 5a-D, Supp. Fig. 19-21): processed objects in `data/rnaseq/`; raw data
  at ArrayExpress, E-MTAB-15215. See `data/rnaseq/README.md`.
- Mouse single-cell RNA-seq (Fig. 6b): downloaded from Zenodo,
  https://doi.org/10.5281/zenodo.21607378. See `data/external/README.md`.

Release `v2.0.2` holds the repository before the result files were named by the current
figure numbers.

---

This repository is licensed under the GNU General Public License v3.0 (GPLv3).
See the LICENSE file for details.
