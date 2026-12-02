# Network Proximity to Liver-Disease Genes for Predicting Drug-Induced Liver Injury (DILI)

[![Python 3.9+](https://img.shields.io/badge/python-3.9+-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](https://opensource.org/licenses/MIT)

A controlled, reproducible computational framework evaluating whether the network proximity of drug targets to drug-independent liver-disease gene sets adds predictive value beyond chemical structure and target count for predicting drug-induced liver injury (DILI).

---

## Table of Contents
- [Background & Motivation](#background--motivation)
- [Key Findings Summary](#key-findings-summary)
- [Pipeline Architecture](#pipeline-architecture)
- [Repository Structure](#repository-structure)
- [Installation & Requirements](#installation--requirements)
- [Usage & Reproduction](#usage--reproduction)
- [Data Sources](#data-sources)
- [Outputs Description](#outputs-description)
- [Author & Contact](#author--contact)

---

## Background & Motivation

Idiosyncratic drug-induced liver injury (DILI) remains a major cause of acute liver failure, regulatory withdrawal, and late-stage drug attrition. Machine learning models trained on molecular descriptors and chemical fingerprints achieve moderate accuracy on curated benchmarks such as **DILIrank**, but their apparent performance is frequently inflated by:
1. **Shared target leakage:** Test compounds sharing protein targets with training compounds.
2. **Degree bias in protein-protein interaction (PPI) networks:** Highly connected hub proteins sit artificially close to most disease modules unless standardized against a degree-matched null distribution.
3. **Study-bias confounding:** Well-studied drugs have more annotated targets, which can act as a proxy for hepatotoxicity reporting.

This repository provides an end-to-end evaluation pipeline (`dili_network_proximity_faers.py`) that isolates the true added predictive value of mechanism-based network proximity under strict validation splits and multi-layered negative and external controls.

---

## Key Findings Summary

- **Modest, Target-Disjoint Signal:** Adding degree-matched network proximity to a `chemistry + log(n_targets)` Random Forest baseline improved AUPRC across all evaluation schemes, peaking under strict **target-disjoint splits** where zero test drugs share a target with training drugs ($\Delta\text{AUPRC} = +0.030$, 95% CI: $0.007\text{ to }0.049$) and under **Murcko scaffold splits** ($\Delta\text{AUPRC} = +0.012$, 95% CI: $0.002\text{ to }0.024$).
- **Gene-Set Specificity:** The observed scaffold-split gain ($+0.0123$) exceeded 500 size- and degree-matched random gene sets (mean $-0.0003$, empirical $p = 0.008$) and non-hepatic organ disease-gene controls.
- **Importance of Degree Matching:** Roughly 40% of the apparent scaffold-split gain under a naive uniform null ($+0.021$) disappeared once node degree was controlled ($+0.012$).
- **Driver Gene Set & Target Robustness:** The signal was driven primarily by the HPO hepatocellular injury gene set rather than the cholestasis gene set, and remained consistent when expanding drug targets to ChEMBL bioactivities ($\text{pChEMBL} \ge 6.0$).
- **External & Pharmacovigilance Checks:** No statistically conclusive gain was confirmed on 64 external LiverTox drugs outside DILIrank ($\Delta\text{AUROC} = +0.006$, 95% CI: $-0.024\text{ to }0.038$) or in a temporal split ($\Delta\text{AUPRC} = +0.021$, 95% CI: $-0.017\text{ to }0.061$). In FDA FAERS spontaneous reports ($n = 312$ drugs), closeness correlated weakly with broad liver reporting ($\rho = +0.13$, attenuating to $0.09\text{–}0.10$ after chemistry adjustment) and showed no pattern specificity between cholestatic and hepatocellular events ($D = +0.004$).

---

## Pipeline Architecture

The analysis workflow in `dili_network_proximity_faers.py` is organized into 15 sequential, cached modules:

1. **Setup & Configuration:** Environment setup (local Python/WSL or Google Colab) and global hyperparameter/seed configuration.
2. **Core Cheminformatics & Network Utilities:** RDKit salt stripping (`LargestFragmentChooser`), 1,024-bit Morgan count fingerprints + physicochemical descriptors, Murcko scaffold grouping, connected-component target grouping, and Dijkstra shortest-path closest-distance proximity with 1,000 degree-bin permutations.
3. **Data Retrieval Helpers:** Fault-tolerant PubChem SMILES resolver and synthetic data generator (`SYNTHETIC = True`) for offline testing.
4. **DILIrank Curation:** Processing FDA DILIrank v2.0 (`vMost` + `vLess` = positive; `vNo` = negative; ambiguous drugs excluded).
5. **ChEMBL Target Extraction:** Automated querying of human mechanism-of-action targets (and bioactivity targets $\text{pChEMBL} \ge 6.0$ for sensitivity analyses).
6. **Interactome & HPO Liver Seed Sets:** Construction of the human STRING v12.0 largest connected component ($\text{combined score} \ge 700$; 15,882 nodes, 236,712 edges) and drug-independent HPO gene sets (`hpo_cholestasis` and `hpo_hepatocellular`).
7. **Feature Assembly:** Merging structural features, $\log(1 + n_{\text{targets}})$, and degree-matched proximity $z$-scores ($n = 375$ analysis drugs).
8. **Primary Split Evaluation:** 10×5-fold repeated cross-validation across random, Murcko scaffold, and target-grouped splits ($K \in \{\text{None}, 30, 15, 8, 4\}$) with 5,000 paired group-bootstrap resamples.
9. **Degree-Matched Random Gene-Set Null:** Negative control comparing real liver seed sets against 500 random degree-matched gene sets.
10. **Single-Seed-Set Exploratory Analysis:** Individual vs. combined contribution of cholestasis and hepatocellular gene sets.
11. **Expanded Bioactivity Targets Sensitivity:** Re-evaluation including ChEMBL bioactivity targets ($\text{pChEMBL} \ge 6.0$, capped at top 25 per drug).
12. **External LiverTox Validation:** Out-of-dataset evaluation on LiverTox compounds absent from DILIrank (`A/B/C` vs. `E`), deduplicated by InChIKey connectivity layer.
13. **FAERS Pharmacovigilance Validation:** Quarterly case deduplication (`caseid` latest version), Reporting Odds Ratio (ROR) calculation across MedDRA preferred-term groups, pattern-specific dissociation index ($D$), positive controls (e.g., immune checkpoint inhibitors, acetaminophen, isoniazid), and stepwise chemistry-adjusted partial Spearman correlations.
14. **Secondary & Post-Review Extensions:** Alternative proximity definitions (minimum single-target distance, Random Walk with Restart $\alpha = 0.5$), temporal validation (ChEMBL first-approval year split), subgroup and drug-level probability shifts, stronger baselines (literature counts, ATC codes, target degree, Logistic Regression), non-hepatic organ controls (kidney, heart, brain, blood), STRING thresholds (400 vs. 900), and alternative interactomes/target databases (BioGRID, HuRI, DGIdb).
15. **Result Aggregation:** Exporting summary tables (`.csv`) and diagnostic figures (`.png`).

---

## Repository Structure

```text
Dili-network-proximity/
├── dili_network_proximity_faers.py   # Main end-to-end analysis script
├── README.md                         # Project documentation
├── data/                             # Curated inputs & precomputed features
│   ├── drugs.csv                     # Curated DILIrank compounds with SMILES & labels
│   ├── drug_targets.csv              # ChEMBL mechanism-of-action targets
│   ├── drug_targets_expanded.csv     # ChEMBL mechanism + bioactivity targets (pChEMBL >= 6)
│   ├── external_drugs.csv            # Deduplicated LiverTox external validation drugs
│   ├── external_targets.csv          # ChEMBL targets for external LiverTox drugs
│   ├── proximity_features_s700.csv   # Degree-matched proximity z-scores (STRING >= 700)
│   └── seeds/
│       ├── hpo_cholestasis.txt       # HPO cholestasis liver seed genes
│       └── hpo_hepatocellular.txt    # HPO hepatocellular injury seed genes
└── results/                          # Output tables and publication figures
    ├── main_results.csv              # Cross-validated AUPRC/AUROC across all splits
    ├── main_deltas.csv               # Paired group-bootstrap ΔAUPRC and ΔAUROC
    ├── seed_null.csv                 # 500 degree-matched random seed-set null distribution
    ├── per_seed_set.csv              # Exploratory single-seed-set performance
    ├── expanded_targets.csv          # Sensitivity analysis with expanded targets
    ├── external_livertox.csv         # External validation metrics on LiverTox
    ├── temporal_validation.csv       # Temporal split results by first-approval year
    ├── faers_controls.csv            # Positive control RORs in FAERS
    ├── faers_dissociation.csv        # Pattern-specific dissociation index D & sensitivity grid
    ├── faers_partial_corr.csv        # Stepwise chemistry-adjusted FAERS correlations
    ├── stronger_baselines.csv        # RF/LR comparison against extended baseline features
    ├── organ_control.csv             # Non-hepatic organ disease-gene negative controls
    ├── sensitivity_extra.csv         # STRING thresholds, label definitions, and DGIdb checks
    ├── drug_level_effects.csv        # Drug-level predicted probability shifts
    ├── leakage_curve.png             # Performance vs. shared-target overlap across splits
    ├── seed_null.png                 # Empirical null distribution plot
    ├── faers_validation.png          # FAERS correlation heatmap & dissociation forest plot
    ├── organ_control.png             # Boxplot of non-hepatic organ controls
    └── pipeline.png                  # Workflow overview diagram
