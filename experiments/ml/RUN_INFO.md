# Step 1 ML Re-Ranker Run Info

- **Timestamp (UTC):** 2026-11-30T07:21:24Z
- **Database SHA-256 (`drugrepo_oct6.db`):** `D88A2333743AF2DBE859B3717764B6A645B9786CAA6F059CC9558E29C7FF0DA7`
- **Runtime:** 501.68 seconds
- **Python:** 3.14.5 (Windows-11-10.0.26300-SP0)
- **Package Versions:**
  - `numpy`: 2.4.6
  - `pandas`: 3.0.3
  - `scipy`: 1.17.1
  - `scikit-learn`: 1.9.0
  - `xgboost`: 3.4.1
  - `rdkit`: 2026.03.6
- **Seeds:** [42, 43, 44] (primary: 42; bootstrap seed: 42, n_boot: 1000)
- **Headline Features (10):** S, T, E, S_x_T, both_have_target, both_have_se, n_shared_targets, n_shared_se, hubness_percentile_c, penalty_c
- **Candidate-Degree Ablation Extra Features (4):** n_targets_c, n_se_c, has_target_c, has_se_c

## Frozen Config (`experiments/ml/config.json`)

```json
{
  "expected_db_sha256": "D88A2333743AF2DBE859B3717764B6A645B9786CAA6F059CC9558E29C7FF0DA7",
  "seeds": [
    42,
    43,
    44
  ],
  "primary_seed": 42,
  "n_folds": 5,
  "negatives_per_query": 50,
  "bootstrap_resamples": 1000,
  "bootstrap_seed": 42,
  "protocols": [
    "P1_dn",
    "P2a_dn_0.4",
    "P3_dn",
    "P4",
    "P4b"
  ],
  "atc_holdout_protocols": [
    "P3_dn",
    "P4",
    "P4b"
  ],
  "headline_features": [
    "S",
    "T",
    "E",
    "S_x_T",
    "both_have_target",
    "both_have_se",
    "n_shared_targets",
    "n_shared_se",
    "hubness_percentile_c",
    "penalty_c"
  ],
  "ablation_extra_features": [
    "n_targets_c",
    "n_se_c",
    "has_target_c",
    "has_se_c"
  ],
  "logreg": {
    "C": 1.0,
    "penalty": "l2",
    "solver": "lbfgs",
    "max_iter": 1000
  },
  "xgb_ranker": {
    "objective": "rank:pairwise",
    "n_estimators": 400,
    "learning_rate": 0.05,
    "max_depth": 3,
    "min_child_weight": 10,
    "subsample": 0.8,
    "colsample_bytree": 0.8,
    "reg_lambda": 5.0,
    "early_stopping_rounds": 30,
    "eval_metric": "ndcg@10",
    "tree_method": "hist",
    "n_jobs": 4
  }
}
```
