
| File | Rows | What it is | Has folds? | Has metabolites? |
|---|---|---|---|---|
| `dilirank_dilist_combined.csv` | 1,389 | The full merged, deduplicated drug pool (DILIrank + DILIst) | No | No |
| `cv_fold_assignments.parquet` | 1,389 | 5×5 repeated CV fold assignment per drug (near-duplicate grouped) | — (this **is** the folds) | No |
| `cv_folds_5x5.json` | 25 splits | Same folds as above, in `{repeat, fold, val_ids}` form | — | No |
| `tierA_gold.parquet` | 663 | Drugs with ≥1 experimentally documented metabolite, + their metabolite records | No (join to fold file) | Yes — known only |
| `tierB_full.parquet` | 1,364 | Known + consensus-predicted metabolites, capped at N=41 | No (join to fold file) | Yes — known + predicted |

Every file is keyed by the same drug identifier: `source_id` in the pool CSV, `drug_id`
everywhere else. They're the same ID space — e.g. `LT00040` is Abacavir sulfate in all
four files.

---

## 1. `dilirank_dilist_combined.csv` — the drug pool

The base population: DILIrank + DILIst, deduplicated (name normalization, InChIKey
matching, skeleton review, canonical SMILES matching). This is what the CV folds were
built over, and what Tier A / Tier B were filtered down from. No fold or metabolite
information lives here — this is the "who's in the study" file.

**Schema**

| Column | Type | Notes |
|---|---|---|
| `source` | string | `"DILIrank"` or `"DILIst"` |
| `source_id` | string | **Primary key.** Join key for every other file (`drug_id` elsewhere). |
| `CompoundName` | string | |
| `label_binary` | int | 0 = not DILI, 1 = DILI-positive |
| `label_original` | string | Original label text before binarization |
| `name_norm` | string | Normalized compound name, used during dedup |
| `inchikey` | string | Full InChIKey of the parent structure |
| `inchikey_skeleton` | string | First block of the InChIKey (skeleton only, ignores stereochemistry/salt) |
| `smiles` | string | **Desalted, canonical parent SMILES.** This is the structure to featurize. |
| `SeverityClass` | float | May be `NaN` (not populated for the DILIst-only portion) |
| `Routes of Administration` | string | |
| `original_smiles` | string | Pre-desalting SMILES, kept for traceability only — don't featurize this one |

**Load**

```python
import pandas as pd
pool = pd.read_csv("dilirank_dilist_combined.csv")
# pool["smiles"] is the field to pass to RDKit / any featurizer
```

---

## 2. Fold files — `cv_fold_assignments.parquet` + `cv_folds_5x5.json`

Both describe the **same** 5 repeats × 5 folds (25 splits total), stratified on
`label_binary`, grouped so that **no near-duplicate molecule pair (Tanimoto ≥ 0.85)
straddles train/val** in any split. This is the frozen CV protocol — every model in
Part 2 must reuse these exact splits; never re-split per model or per tier.

Two formats, same content, verified identical:

### 2a. `cv_fold_assignments.parquet` — use this one for modeling

One row per drug, wide format. This is the file to join against your feature table.

| Column | Type | Notes |
|---|---|---|
| `drug_id` | string | **Primary key**, joins to `source_id` in the pool CSV |
| `compound_name` | string | |
| `dataset_source` | string | |
| `label_binary` | int | |
| `group_id` | int | Leftover integer group id — **do not use this**, see caveat below |
| `near_dup_group_id` | int | The grouping actually used to build these folds (Tanimoto ≥ 0.85 near-duplicate clusters) |
| `rep0_fold` … `rep4_fold` | int (0–4) | Which fold this drug sits in, for each of the 5 repeats |
| `in_tierA` | bool | Whether this drug is in Tier A |
| `in_tierB` | bool | Whether this drug is in Tier B |

**Load + a standard train/val split for one repeat/fold:**

```python
import pandas as pd
folds = pd.read_parquet("cv_fold_assignments.parquet")

rep, fold = 0, 0
val_mask   = folds[f"rep{rep}_fold"] == fold
train_mask = ~val_mask
```

### 2b. `cv_folds_5x5.json` — human-readable / portability copy

Same 25 splits as explicit ID lists. Useful for handing folds to a non-pandas tool or
for a quick audit; not what you'd loop over in normal training code.

```json
{
  "meta": {
    "n_splits": 5, "n_repeats": 5, "seed": 42,
    "fold_source": "rebuild",
    "group_definition": "near-duplicate groups (Tanimoto>=0.85)",
    "analog_tanimoto": 0.85, "stratify": "label_binary"
  },
  "splits": [ {"repeat": 0, "fold": 0, "val_ids": ["LT00040", "..."]}, ... ],
  "note": "train_ids = all pool drug_ids not in val_ids for the same (repeat, fold)"
}
```

```python
import json
d = json.load(open("cv_folds_5x5.json"))
val_ids = set(d["splits"][0]["val_ids"])   # repeat 0, fold 0
```

**These two files were verified to agree exactly** — reconstructing each of the 25
splits from the parquet and comparing to the JSON's `val_ids` gives zero mismatches.

---

## 3. `tierA_gold.parquet` and `tierB_full.parquet` — metabolite-aware modeling data

One record per drug (not per drug–metabolite pair). Both files share **identical
schema**; they only differ in which drugs are included and which metabolites are
attached to each.

- **Tier A (gold, 663 drugs):** only drugs with ≥1 *experimentally documented*
  (`provenance == "known"`) metabolite. Cleanest signal, no prediction noise. This is
  the primary tier for the main model comparison.
- **Tier B (full, 1,364 drugs):** known metabolites plus consensus-predicted metabolites
  (agreed on by ≥2 of 3 prediction tools), capped at the same N as Tier A. Robustness
  check on a larger, noisier population. **Tier A is a strict subset of Tier B**
  (verified).

**Top-level schema (both files)**

| Column | Type | Notes |
|---|---|---|
| `drug_id` | string | **Primary key**, joins to `source_id` / `drug_id` elsewhere |
| `compound_name` | string | |
| `parent_smiles` | string | Same value as `smiles` in the pool CSV (verified identical) |
| `parent_inchikey` | string | |
| `label_binary` | int8 | |
| `dataset_source` | string | `"DILIrank"` or `"DILIst_novel"` |
| `cap_N` | int32 | The metabolite cap in force for this build (currently **41**) — same value in every row of both files |
| `n_metabolites_total` | int32 | How many metabolites this drug actually has, before capping |
| `n_metabolites_kept` | int32 | `min(n_metabolites_total, cap_N)` — how many are actually in `metabolites` below |
| `padding_mask` | list\<int8\> | Length always `cap_N`; `1` for a real (kept) metabolite slot, `0` for padding |
| `metabolites` | list\<struct\> | The kept metabolite records — see below |

**`metabolites` struct fields (per entry)**

| Field | Type | Notes |
|---|---|---|
| `metabolite_inchikey` | string | |
| `smiles` | string | Featurize this the same way as `parent_smiles` |
| `name` | string | |
| `phase` | string | `"I"`, `"II"`, or `"Unassigned"` (~128 drugs have at least one Unassigned metabolite — see caveats) |
| `phase_raw` | string | Original reaction-class text before normalization (e.g. `"Decarboxylation"`) |
| `phase_source` | string | `"explicit"`, `"reaction_map"`, or `"none"` |
| `enzyme` | string or null | Only populated for `known` metabolites |
| `provenance` | string | `"known"` (Tier A + Tier B) or `"predicted"` (Tier B only) |
| `source` | string | e.g. `"MetXBioDB"`, `"KEGG"`, `"sygma; biotransformer; gloryx"` |
| `n_tools` | int or null | Only for predicted metabolites — how many of the 3 tools agreed (always ≥2) |
| `score` | float or null | Only for predicted metabolites — consensus confidence score |
| `pathway` | string or null | Only for predicted metabolites |
| `also_predicted` | bool | Whether a known metabolite was independently also predicted |

**Load**

```python
import pyarrow.parquet as pq
tierA = pq.read_table("tierA_gold.parquet").to_pylist()   # list of dicts, one per drug
tierB = pq.read_table("tierB_full.parquet").to_pylist()

# or, keep it as a dataframe if you don't need the nested list expanded:
import pandas as pd
tierA_df = pd.read_parquet("tierA_gold.parquet")
```

**Working with the nested `metabolites` list** — e.g. building a parent + mean-pooled
metabolite feature per drug:

```python
import numpy as np

def parent_and_pooled_metabolite_features(records, featurize_smiles):
    """featurize_smiles: SMILES string -> np.ndarray, same shape for every call."""
    rows = []
    for r in records:
        parent_vec = featurize_smiles(r["parent_smiles"])
        if r["metabolites"]:
            met_vecs = np.stack([featurize_smiles(m["smiles"]) for m in r["metabolites"]])
            met_pooled = met_vecs.mean(axis=0)
        else:
            met_pooled = np.zeros_like(parent_vec)
        rows.append(dict(drug_id=r["drug_id"], y=r["label_binary"],
                          parent=parent_vec, metabolite_pooled=met_pooled))
    return rows
```

---

## 4. Joining tiers to folds — do this, not a fresh split

Tier A and Tier B don't carry their own fold columns. **Restrict** the global folds to
the tier's drug_ids — never re-split a tier on its own, or its results stop being
comparable to the other tier and to the full-pool baseline models.

```python
import pandas as pd

folds = pd.read_parquet("cv_fold_assignments.parquet")
tierA_df = pd.read_parquet("tierA_gold.parquet")

folds_A = folds[folds.in_tierA].set_index("drug_id").loc[tierA_df.drug_id]

rep, fold = 0, 0
val_mask   = folds_A[f"rep{rep}_fold"].values == fold
train_mask = ~val_mask
# now index tierA_df / your feature matrix with train_mask / val_mask (same row order)
```
