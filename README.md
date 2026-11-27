# Pediatric *ETV6-RUNX1* B-ALL: Six-Antigen PMA Axis & Bone Marrow Niche Remodeling

Reproducible multi-omics analysis pipeline accompanying the manuscript submitted to ***Cancer Science***:

> **A Primitive Myeloid-Anchored Immunophenotypic State Links Genetic Bifurcation, Bone Marrow Niche Remodeling, Relapse Evolution, and Drug Vulnerability in Pediatric *ETV6-RUNX1* B-ALL**  
> ChengKan Du†, JiaShi Zhu†, SiJian Wang, Yue Zheng, Min Liu & Hong Li*  
> *Shanghai Children's Hospital, School of Medicine, Shanghai Jiao Tong University, Shanghai, China*

---

## Overview

This repository provides all R and Python code required to reproduce the three-phase translational pipeline:

- **Phase A (Institutional Flow Cytometry, Survival & Genetic Architecture):**
  - Long-term Kaplan-Meier EFS/OS and multivariable Cox regression (`N = 108`), verified CD33 survival stratification (`N = 61`), continuous 12-antigen Spearman clustering, clinical ecological anchors (`CD10` vs marrow blasts/platelets, `CD34` vs `CD9`), and secondary *PAX5*/*BTG1* mutual exclusivity (`N = 42`).
  - Scripts: `scripts/reproduce_figure1.py`, `scripts/phaseA_clinical_anchors.py`
- **Phase B (Pediatric Bone Marrow scRNA-seq Atlas & Cell-Cell Communication):**
  - Two-tier Harmony integration and 11-lineage ecosystem annotation of `GSE132509` (24,838 cells: 4 diagnostic *ETV6-RUNX1* B-ALL + 3 healthy pediatric controls) and independent validation in `GSE154109` (15,817 cells).
  - Six-marker `UCell` `PMA_Score = UCell(CD33, CD34, IL3RA) - UCell(CD38, CD9, HLA-DRA)`, `CytoTRACE2` developmental stemness, `monocle3` pseudotime, non-overlapping `MHC_II_NoDRA`, residual hematopoietic stress modules, and comparative `CellChat` (`PMA-high` vs `CM-high`) across six priority axes (`MIF`, `GALECTIN/LGALS9`, `TGFb`, `MHC-II`, `CXCL`, `IL3`).
  - Scripts: `scripts/download_sc_gsms.py`, `scripts/phaseB1_scRNA_qc_annotation.R`, `scripts/phaseB2_pma_stemness_niche.R`, `scripts/polish_phaseB2_figs.R`, `scripts/phaseB3_cellchat_signaling.R`, `scripts/phaseB4_gse154109_validation.R`
- **Phase C (TARGET-ALL External Validation, `BayesPrism` Deconvolution, Paired Relapse & `oncoPredict`):**
  - Bulk replication of 6-CD co-expression and *PAX5*/*BTG1* polarization in `TARGET-ALL Phase II` (`all_phase2_target_2018_pub`) and `GSE13351`.
  - `BayesPrism` Bayesian bulk deconvolution of 138 primary TARGET RNA-seq marrows using the `GSE132509` reference, day-29 MRD and EFS/OS Cox modeling.
  - Longitudinal paired diagnosis-relapse analysis in `GSE28460` (`N = 49` pairs) and GDSC2-trained `oncoPredict` pharmacogenomic vulnerability profiling across 40 curated hematologic and targeted agents.
  - Scripts: `scripts/download_public_data.py`, `scripts/fetch_gdsc2_from_osf.py`, `scripts/phaseC1_target_validation_deconv.R`, `scripts/phaseC2_relapse_oncopredict.R`

---

## Repository Structure

```text
.
├── README.md
├── LICENSE
├── .gitignore
└── scripts/
    ├── install_r_packages.R               # Core R/Bioconductor dependency installer
    ├── finish_r_packages.R                # Additional GitHub/Bioconductor packages
    ├── install_monocle3.R                 # Monocle3 installation helper
    ├── download_public_data.py            # Automated cBioPortal TARGET-ALL & GEO bulk downloads
    ├── download_sc_gsms.py                # Automated GEO GSE132509 & GSE154109 10x downloads
    ├── fetch_gdsc2_from_osf.py            # Official OSF GDSC2 oncoPredict training matrices
    ├── reproduce_figure1.py               # Figure 1: Institutional cohort, KM EFS/OS, CD33/PAX5-BTG1
    ├── phaseA_clinical_anchors.py         # Figure 2: 12-antigen Spearman clustering & clinical anchors
    ├── phaseB1_scRNA_qc_annotation.R      # Figure 3A: GSE132509 QC, Harmony & 11-lineage annotation
    ├── phaseB2_pma_stemness_niche.R       # Figures 3B, 4AB, 5AB: PMA_Score, CytoTRACE2, Monocle3 & niche
    ├── polish_phaseB2_figs.R              # Publication-grade polishing for Phase B figures
    ├── phaseB3_cellchat_signaling.R       # Figures 4C, 5C, S1: Comparative CellChat 6-axis rewiring
    ├── phaseB4_gse154109_validation.R     # Figure S2: Independent GSE154109 scRNA-seq NK validation
    ├── phaseC1_target_validation_deconv.R # Figures 4D, 5D, S3: TARGET/GSE13351 & BayesPrism deconvolution
    └── phaseC2_relapse_oncopredict.R      # Figure 6: GSE28460 paired relapse & GDSC2 oncoPredict
```

---

## Software Environment

- **R** (`v4.6.2`): `Seurat` (`v6.0.0`), `harmony` (`v2.0.5`), `UCell` (`v2.16.0`), `CytoTRACE2` (`v1.1.0`), `monocle3` (`v1.4.27`), `CellChat` (`v2.2.0.9001`), `BayesPrism` (`v2.2.3`), `GSVA` (`v2.6.15`), `oncoPredict` (`v1.3.1`), `survival` (`v3.8.12`), `survminer` (`v0.5.2`), `ComplexHeatmap` (`v2.28.0`), `hgu133plus2.db` (`v3.13.0`).
- **Python** (`v3.12.10`): `pandas`, `numpy`, `scipy`, `statsmodels`, `lifelines`, `matplotlib`, `seaborn`, `openpyxl`.

---

## Quick Start (Public Cohorts Reproduction)

```bash
# 1. Install R dependencies
Rscript scripts/install_r_packages.R
Rscript scripts/finish_r_packages.R
Rscript scripts/install_monocle3.R

# 2. Download public datasets (GEO, cBioPortal TARGET-ALL, OSF GDSC2)
python scripts/download_sc_gsms.py
python scripts/download_public_data.py
python scripts/fetch_gdsc2_from_osf.py

# 3. Execute Phase B (scRNA-seq + CellChat + GSE154109 validation)
Rscript scripts/phaseB1_scRNA_qc_annotation.R
Rscript scripts/phaseB2_pma_stemness_niche.R
Rscript scripts/polish_phaseB2_figs.R
Rscript scripts/phaseB3_cellchat_signaling.R
Rscript scripts/phaseB4_gse154109_validation.R

# 4. Execute Phase C (TARGET BayesPrism + GSE28460 relapse + oncoPredict)
Rscript scripts/phaseC1_target_validation_deconv.R
Rscript scripts/phaseC2_relapse_oncopredict.R
```

---

## Data Availability & Ethics Statement

- **Public Datasets:** All public datasets are openly accessible via GEO (`GSE132509`, `GSE154109`, `GSE13351`, `GSE28460`), cBioPortal (`all_phase2_target_2018_pub`), and the Open Science Framework GDSC2 `oncoPredict` repository.
- **Institutional Cohort Privacy:** In accordance with institutional privacy restrictions and the Ethics Review Committee of Shanghai Children's Hospital (approval nos. `2015R037-F01`, `2025R023-F01`, `2025R050-F01`; subsequent approval `2025R050-E02`), individual patient-level clinical records (`TELAML1_Merged_Master_N129_Analysis.xlsx`) are **not** included in this public repository. De-identified institutional summary matrices are available from the corresponding author upon reasonable request and institutional authorization.

## License

This code is released under the [MIT License](LICENSE).
