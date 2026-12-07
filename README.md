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

## RNA-seq and single-cell figures: panel, script and files

Figure numbers follow the second revision of the manuscript. Each script runs from the
repository root (`Rscript scripts/<name>.R`) and writes to `results/`.

| Panel | Script | Files in `results/` |
|---|---|---|
| Fig. 4A | `scripts/rnaseq-figures.R` | `Fig4A_heatmap_top_bottom_32genes.*`, `Fig4A_heatmap_top_bottom_32genes_DESeq2_stats.csv` |
| Fig. 4B | `scripts/rnaseq-figures.R` | `Fig4B_PROGENy_IR-effect-DMSO.*` |
| Fig. 4C | `scripts/rnaseq-figures.R` | `Fig4C_PROGENy_FlunarizineEffect-on-IR.*` |
| Fig. 4D | `scripts/rnaseq-pathway-figures.R` | `Fig4D_PROGENy_TGFB_per_sample.*`, `Fig4D_PROGENy_TGFB_stats.csv` |
| Fig. 4F | `scripts/external-data-figures.R` | `Fig4F_InVivo_TGFB_per_sample.*`, `Fig4F_InVivo_TGFB_stats.csv` |
| Supp. Fig. 19A | `scripts/rnaseq-figures.R` | `SuppFig19A_PCA.pdf`, `SuppFig19A_PCA_data.csv` |
| Supp. Fig. 19B | `scripts/rnaseq-figures.R` | `SuppFig19B_heatmap_GOBP_POSITIVE_REGULATION_OF_CALCIUM_MEDIATED_SIGNALING.*` |
| Supp. Fig. 19C | `scripts/rnaseq-figures.R` | `SuppFig19C_heatmap_GOBP_CALMODULIN_DEPENDENT_KINASE_SIGNALING_PATHWAY.*` |
| Supp. Fig. 20A | `scripts/rnaseq-pathway-figures.R` | `SuppFig20A_TGFB_pathway_heatmap.*`, `SuppFig20A_TGFB_pathway_heatmap_zscores.csv` |
| Supp. Fig. 20B | `scripts/rnaseq-pathway-figures.R` | `SuppFig20B_GSEA_Hallmark_dotplot.*`, `SuppFig20B_GSEA_Hallmark_all.csv` |
| Supp. Fig. 20C | `scripts/rnaseq-pathway-figures.R` | `SuppFig20C_GSEA_GOBP_top20_barplot.*`, `SuppFig20C_GSEA_GOBP_top20.csv`, `SuppFig20C_GSEA_GOBP_all.csv` |
| Supp. Fig. 21A-C | `scripts/rnaseq-pathway-figures.R` | `SuppFig21A-C_TGFB_ligands.*`, `SuppFig21A-C_TGFB_ligands_expression.csv`, `SuppFig21A-C_TGFB_ligands_stats.csv` |

Supporting files without a figure number:

- `PROGENy_network_full.csv`, `PROGENy_TGFB_signature.csv`: the PROGENy network as
  downloaded, saved so that reruns use a fixed network.
- `InVivo_TGFB_*`: per-cell scores, gene list and the reactive versus homeostatic astrocyte
  comparison from the single-cell analysis.
- `sessionInfo-*.txt`: R and package versions for each script.

Data:

- Bulk RNA-seq (Fig. 4A-D, Supp. Fig. 19-21): processed objects in `data/rnaseq/`; raw data
  at ArrayExpress, E-MTAB-15215. See `data/rnaseq/README.md`.
- Mouse single-cell RNA-seq (Fig. 4F): downloaded from Zenodo,
  https://doi.org/10.5281/zenodo.21607378. See `data/external/README.md`.

The state of the repository at the second revision, before files were renamed by figure
number, is tagged `v2.0.2`.

---

This repository is licensed under the GNU General Public License v3.0 (GPLv3).
See the LICENSE file for details.
