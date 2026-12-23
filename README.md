# Multi-Omics Prioritization and Cross-Cohort Proteomic Validation of Combination Partners for KRAS-Inhibitor Resistance in PDAC

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25578833.svg)](https://doi.org/10.5281/zenodo.25578833)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

> **Disclaimer:** This repository contains an open-data *in silico* computational oncology analysis and reproducible hypothesis draft—not medical advice or clinical validation. All findings require prospective experimental (organoid/in vivo) and clinical validation.

## Manuscripts (White-Paper A4 PDF)
- **Archived Preprint on Zenodo (DOI):** [https://doi.org/10.5281/zenodo.25578833](https://doi.org/10.5281/zenodo.25578833) ([Zenodo Record](https://zenodo.org/records/25578833))
- **English Manuscript (6 pages):** [`PDAC_KRAS_Combinations_EN.pdf`](PDAC_KRAS_Combinations_EN.pdf)
- **Turkish Manuscript (5 pages):** [`PDAC_KRAS_Kombinasyonlar_TR.pdf`](PDAC_KRAS_Kombinasyonlar_TR.pdf)
- **Ranked 32-Target Table:** [`pdac_ranked_targets.csv`](pdac_ranked_targets.csv)
- **Full Release Archive (with JSON snapshots & SVGs):** [`pdac-kras-resistance-v1.0.zip`](pdac-kras-resistance-v1.0.zip)

## Overview

Direct RAS(ON) inhibitors (such as daraxonrasib / RMC-6236 in Phase 3 RASolute 302) have substantially improved overall survival in previously treated metastatic pancreatic ductal adenocarcinoma (PDAC), yet polyclonal adaptive and acquired resistance remains the primary bottleneck.

This zero-dependency Node.js (≥20) pipeline queries live public biomedical APIs to prioritize rational combination targets across **three strictly non-overlapping human PDAC cohorts** (verified zero shared patients), functional CRISPR screens, structural pocket coordinates, and post-marketing pharmacovigilance data:

- **Patient Cohorts (cBioPortal API, 0 shared patients):**
  - `TCGA-PAAD` (`paad_tcga_pan_can_atlas_2018`, *n* = 184; 117 *KRAS*-mutant; 102 with complete age/stage/sex)
  - `CPTAC-2021` (`paad_cptac_2021`, *n* = 140 mass-spec proteomics + RNA-seq; 130 *KRAS*-mutant OS; 105 complete stage)
  - `MSK-2024` (`pdac_msk_2024`, *n* = 2,336 samples; 2,125 unique *KRAS*-mutant OS)
- **Functional & Clinical APIs:** Open Targets Platform v4 (DepMap CRISPR *n* = 50 pancreas lines), ClinicalTrials.gov API v2 (*n* = 99 active PDAC KRAS trials), ChEMBL, RCSB PDB (`5EOB`, `2GVJ`, `5L2S`), openFDA FAERS/Labels, Cellosaurus, and Europe PMC.

## Key Summary Findings (December 2026 Snapshot)

| Target / Axis | TCGA mRNA aHR (Age+Stage+Sex) | CPTAC Protein aHR / KM | Functional / Biomarker Evidence | openFDA / Clinical Landscape |
| :--- | :---: | :---: | :--- | :--- |
| **MET** (& **MET+YAP1**) | **2.61** (*p* = 0.00056) / **2.42** (*p* = 0.004) | **1.85** (*p* = 0.029) / KM *p* = 0.0031 | mRNA–Protein *r* = 0.867; stromal HGF-driven | Capmatinib (0.7 nM, FDA); lead-in + P-gp/ALT check |
| **NAMPT** (+ B3 Rescue) | 1.48 (*p* = 0.158) | KM *p* = 0.012; mRNA aHR **1.76** (*p* = 0.035) | **33.6%** CPTAC tumors NAPRT-low (vitamin B3 rescue window) | **0** active PDAC KRAS-combo trials; Daporinad 6 nM |
| **CDK6** | 1.39 (*p* = 0.217) | mRNA aHR **2.35** (*p* = 0.0016) | DepMap −0.832 (+0.21 selectivity) | Abemaciclib has **6,577** FAERS diarrhea reports (GI clash → favor Ribociclib) |
| **MTAP → PRMT5** | 29.1% *MTAP* homdel | DepMap Δ = −0.56 (*p* = 0.0010) | Tumor-selective MTA-cooperative lethality | BMS-986504 / AMG 193 (5 early KRAS-combo trials) |
| **ERBB3** (HER3) | Classical subtype | DepMap *r* = −0.379 w/ *KRAS* (*p* = 0.0081) | Top KRAS-tolerant escape correlate | **0** active HER3–KRAS trials; Zenocutuzumab has **0** CYP3A4 clash |
| *ATR* (Eliminated) | 1.99 (*p* = 0.012) | **0.60** (*p* = 0.17, **failed**) | mRNA–Protein *r* = 0.105 (discordant) | Eliminated as single-cohort transcriptomic artifact |

## Reproduce End-to-End (Node.js ≥ 20, Zero npm Dependencies)

```bash
node 01_fetch_all_data.mjs
node 02_analyze_and_score.mjs
node 03_validate_and_visualize.mjs
node 05_fetch_and_validate_external.mjs
node 06_chembl_drugs_and_naprt.mjs
node 08_fetch_pdb_and_fda.mjs
node 09_wetlab_celllines_and_ddi.mjs
node 11_cox_and_overlap_audit.mjs
node 12_generate_whitepaper_figures.mjs
node 13_build_manuscript_and_pdf.mjs
```

## License
MIT License (code and scripts) / CC-BY-4.0 (manuscript and figures).
