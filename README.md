# Metabolite-Aware DILI Prediction

## Overview

This project investigates whether incorporating metabolite information can improve DILI prediction compared with using the parent drug structure alone. Specifically, it examines the contribution of known and predicted metabolites to toxicity prediction and evaluates whether metabolite-aware models provide additional predictive value over parent-only baselines.

## Workflow

The project follows a five-stage workflow, with the repository organized accordingly:

1. **Data Preparation:** Merge and deduplicate DILIrank and DILIst into a unified labeled dataset, perform data cleaning, and generate the cross-validation folds.
2. **Metabolite Collection and Processing:** Collect known and predicted drug metabolites, clean and standardize their structures, and resolve their metabolic phases.
3. **Evidence Tier Construction:** Build two metabolite evidence tiers based on the available metabolite information and apply a per-drug metabolite cap.
4. **Model Development:** Train parent-only and metabolite-aware models using the same cross-validation folds to ensure a fair comparison.
5. **Evaluation and Analysis:** Compare predictive performance statistically and investigate results across different drug subgroups to understand when and to what extent metabolite information contributes to DILI prediction.

## Study summary

- **Data pool:** DILIrank and DILIst merged into 1,389 unique compounds (name normalization, InChIKey and skeleton matching, canonical SMILES matching).
- **Metabolites:**
  - *Known:* DrugBank, MetXBioDB/MetaTox, KEGG, PharmMet, MetaboLights, GLORYx reference data.
  - *Predicted:* BioTransformer, SyGMa, GLORYx. A predicted metabolite is kept only if at least 2 of the 3 tools agree.
  - Every metabolite is tagged with phase (I/II), enzyme, provenance (known/predicted) and source.
- **Metabolite cap N:** the smallest value that covers ~90-95% of drugs without truncating any of them, derived from the metabolites-per-drug histogram. The same cap is applied to known and predicted metabolites, and drugs with fewer than N metabolites are padded with a mask.
- **Dataset tiers:**

| Tier | Contents | Approx. size | Role |
|---|---|---|---|
| **A (gold)** | Drugs with experimentally documented metabolites only | ~664 drugs | Primary, cleanest comparison |
| **B (full)** | Known + consensus-predicted metabolites, capped at N | ~1,364 drugs | Robustness check |

- **Models:**
  - **V0:** parent only (baseline).
  - **V1:** parent + metabolites, naive fusion (pooled metabolite embeddings concatenated with the parent embedding, MLP head).
  - **V2:** parent + metabolites, attention fusion (shared-weight metabolite encoder, attention pooling, gated fusion with the parent).
  - **Ablations and references:** V2 with Phase I only and Phase II only, a metabolite-only branch, and Liu-12 structural alerts.
- **Evaluation:** 5 repeats x 5 folds of stratified, scaffold-aware group CV (seed `42`), saved once and reused by every model. Metrics: AUROC, average precision, accuracy, F1, MCC. Paired tests on identical folds with Holm-Bonferroni correction. Hyperparameter tuning (Optuna) is nested: inner folds for tuning, outer folds for evaluation.
- **Subgroup analysis** (on the best model): bioactivation status, metabolic route, number of metabolites, provenance, therapeutic/structural class.

## Repository layout

```text
dili_data_prep_and_split.ipynb     Stage 1: dedup, merged pool, scaffold-aware folds
metabolite_data_cleanup.ipynb      Stage 2: clean known + predicted metabolites
filling_missing_phase.ipynb        Stage 2: resolve missing/inconsistent phases
tier_phase_cap_rank.ipynb          Stage 3: phase patching, ranking, per-drug caps, tiers
structural_alerts_tiers.ipynb      Stage 3: Liu-12 structural-alert features (Tier A/B)

data/                              Source, cleaned and final datasets
  Final_datasets/                  Tier A/B parquet files, folds, cleaned variants
data_analysis/                     Deduplication and feature-quality analyses
known_metabolites/                 Known-metabolite extraction and merging
generated_metabolites/             SyGMa / GLORYx / BioTransformer predictions + integration
<!-- Biotransformer/                    Vendored BioTransformer (third-party) -->
baselineModels/                    Descriptor, fingerprint, graph and SMILES baselines
modeling/                          Stage 4-5
  modeling_tierA/                  Fingerprint V0/V1/V2 on Tier A
  modeling_tierB/                  Fingerprint V0/V1/V2 on Tier B
  modeling_descriptor/             Descriptor-based experiments
  modeling_descriptor_capN/        Descriptor experiments with per-drug metabolite cap
  plot_modeling_experiments.ipynb  Aggregates results and makes plots
```

## Data files

**Labels and baseline inputs (`data/`)**

| File | Description |
|---|---|
| `DILIrank_raw.xlsx`, `DILIst_raw.xlsx` | Raw source tables |
| `dilirank_with_smiles.csv` | DILIrank with SMILES (DILIrank training baselines) |
| `dilist_deduplicated_with_smiles.csv` | Deduplicated DILIst with SMILES (external test set in cross-dataset baselines) |
| `dilirank_descriptor.csv`, `dilist_descriptor.csv` | Descriptor matrices for cross-dataset baselines |
| `dilirank_dilist_combined.csv` | Combined DILIrank/DILIst table |

**Modeling datasets (`data/Final_datasets/`)**

| File | Description |
|---|---|
| `tierA_gold.parquet` | Tier A compounds and labels (full-tier and structural-alert experiments) |
| `tierB_full.parquet` | Tier B compounds and labels (baselines and broad modeling) |
| `tierA_small.parquet`, `tierB_small.parquet` | Metabolite-profile-filtered tiers for the main fingerprint and neural V0/V1/V2 runs |
| `tierA_ranked.parquet`, `tierB_ranked.parquet` | Priority-ranked datasets |
| `tierA_cap5.parquet`, `tierB_cap33.parquet` | Per-drug metabolite-capped variants (`*_descriptor_capN` notebooks) |
| `folds_tierA.parquet`, `folds_tierB.parquet` | Shared 5x5 scaffold-aware fold assignments |
| `cleaned_metabolites_final_phase_resolved.parquet` | Cleaned known + predicted metabolites with resolved phases |
| `structural_alert_features_12_tier{A,B}.{csv,parquet}` | Liu-12 alert features per parent molecule |

The small and capped variants are in `data/Final_datasets/cleaned/`. Modeling notebooks read these directly and do not rebuild folds or labels.

**Record schema:** one record per drug, containing drug ID, parent canonical SMILES, a list of metabolite entries (SMILES, phase, enzyme, provenance, source), the DILI label, the fold assignment and a padding mask.

## Getting started

Python 3.11/3.12 and Jupyter.

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install jupyter ipykernel numpy pandas rdkit scikit-learn torch optuna scipy \
            matplotlib seaborn xgboost joblib pyarrow
```

Launch Jupyter **from the repository root** (notebooks use repo-relative paths).

- **Use the provided data:** go straight to `modeling/` or `baselineModels/`.
- **Rebuild from scratch:** run the five root notebooks in the order listed above, then the modeling notebooks.

Some baseline notebooks (TensorFlow, DeepChem) need additional packages. A GPU is optional.

## Reproducibility notes

- Always reuse the saved folds. Results are only comparable on identical splits.
- When reading results, distinguish: untuned vs. nested-tuned runs; full vs. per-drug-capped metabolite coverage; fingerprint vs. descriptor vs. graph vs. structural-alert representations; Tier A vs. Tier B; cross-validation vs. external validation.



## Third-party software

Predicted metabolites were generated with BioTransformer 3.0 (together with SyGMa and GLORYx). BioTransformer is developed by the Wishart Lab and is not included in this repository. It is distributed under its own license, so please download it from the original source and follow its terms:

Repository: https://bitbucket.org/wishartlab/biotransformer3.0jar
Please cite: Wishart DS, et al. BioTransformer 3.0: a web server for accurately predicting metabolic transformation products. Nucleic Acids Research, 2022.

The notebooks in generated_metabolites/ document how BioTransformer was run and how its output was integrated. To re-run them you need your own local installation. The resulting predictions used in the paper are already included in the processed metabolite files in data/Final_datasets/.

