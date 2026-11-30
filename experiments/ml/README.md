# Experimental Supervised Re-Ranker Study (`experiments/ml`)

## Question

Can a supervised ML model beat the fixed **M7** score under the same frozen evaluation protocols (**P1-dn**, **P3-dn**, **P4**, **P4b**; with **P2a-dn (0.4)** tracked as a labelled extra) without modifying the frozen production pipeline or evaluation harness?

**Answer:** Negative under leak-controlled protocols. No leak-free linear or tree ranker passes the pre-registered success rule on **P3-dn**, **P4**, or **P4b**.

---

## Run Order & What Each Step Tests

All scripts expect the frozen primary database at `experiments/data/drugrepo_oct6.db` (opened read-only, SHA-256 verified) and are run from the repository root:

1. `python experiments/ml/cache_atc.py`
   Queries DrugCentral (CC BY-SA 4.0) to cache ATC level-3 and level-1 mappings for the 2,192 primary pool drugs into `atc_cache.json` (`n_with_l3 = 1900`, `n_with_l1 = 1900`) without touching `experiments/eval_engine.py` or `drugrepo_oct6.db`.
2. `python experiments/ml/run_step1.py`
   Runs the initial Step 1 benchmark (`LogReg` and `XGBRanker` with `rank:pairwise`, `max_depth=3`, `reg_lambda=5.0`) across `config.json` protocols using 10 pairwise/hubness features (`S, T, E, S_x_T, both_have_target, both_have_se, n_shared_targets, n_shared_se, hubness_percentile_c, penalty_c`), a 14-feature candidate-degree ablation (`+ n_targets_c, n_se_c, has_target_c, has_se_c`), leave-one-ATC-L1-out holdouts, and sanity controls.
3. `python experiments/ml/run_step1b.py`
   Runs the Step 1b leakage audit (`config_step1b.json`): strips `hubness_percentile_c` and `penalty_c` into the 8-feature `hub_free_headline` variant vs `hub_included (candidate-ID risk)`, adds an `identity_mem_rand_cand_id` test (`P4`, `P4b`) supplying only a fixed seeded uniform random ID per candidate drug, runs 20-seed within-query label shuffles (`seeds 0..19`), and runs full leave-one-ATC-L1-out holdout evaluations.
4. `python experiments/ml/run_step1c.py`
   Runs the Step 1c fair linear baseline (`config_step1c.json`, no XGBoost, no candidate-only or hubness features):
   - `PairwiseLogReg_Raw3`: conditional logit (`fit_intercept=false`) on unscaled `(S, T, E)` using mirrored within-query `(pos - neg, 1)` / `(neg - pos, 0)` pairs.
   - `PairwiseLogReg_HubFree8`: conditional logit (`fit_intercept=false`) on the 8 fold-standardised hub-free pairwise features.
   - `BalancedPointwise_HubFree8`: pooled `LogReg` on the 8 hub-free features with 5 negatives per positive (positives capped at 50 per query) and equal per-query sample weights.
   - Controls: 20-seed within-query label shuffle (`seeds 0..19`) and unfitted `EqualZScore_STE` (fold z-score sum of `S, T, E`, zero labels).

---

## Pre-Registered Success Rule

Quoted verbatim from `evaluate_success_rule` in `run_step1.py`:

> Pre-registered success rule:
> - Beats M7: positive mean dMRR and dHit@10, CI lower bound > 0 on >= 1 of {MRR, Hit@10},
>   and neither CI lower bound < -0.005.
> - Beats M8 on cross-class protocols (P3_dn, P4, P4b): positive dMRR and dHit@10 vs M8
>   with 95% CI lower bound > 0 on both.

In addition, a fitted model must pass across at least 2 of the 3 outer grouped-CV seeds (`42, 43, 44`), using 1,000-resample paired bootstrap (`bootstrap_seed = 42`) on the primary seed (`42`) against `M7` and `M8`.

---

## Step 1c Results Summary (`seed = 42`, Full Candidate Pool)

| Protocol (`n_queries`) | M7 (Hit@10 / MRR) | M8 (Hit@10 / MRR) | `PairwiseLogReg_Raw3` (Hit@10 / MRR) | `EqualZScore_STE` (Hit@10 / MRR) | `Raw3` Pass Rule |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **P1-dn** (`1659`) | `0.7541` / `0.5870` | `0.2682` / `0.1540` | `0.7703` / `0.6254` | `0.7697` / `0.6231` | **PASS** (`3/3`) |
| **P3-dn** (`1240`) | `0.2476` / `0.1223` | `0.2935` / `0.1547` | `0.2992` / `0.1174` | `0.2694` / `0.1090` | **FAIL** (`0/3`) |
| **P4** (`965`) | `0.1223` / `0.0692` | `0.1637` / `0.0683` | `0.1316` / `0.0625` | `0.1275` / `0.0624` | **FAIL** (`0/3`) |
| **P4b** (`965`) | `0.1948` / `0.1326` | `0.2435` / `0.1006` | `0.2425` / `0.1553` | `0.2269` / `0.1484` | **FAIL** (`0/3`) |

---

## Conclusions

1. **The XGBoost gain on `P4`/`P4b` was candidate memorisation.** In Step 1b, `XGBRanker` with `hub_included` passed `3/3` on `P4` (`0.2611` Hit@10, `0.1260` MRR) and `P4b` (`0.2870`, `0.1613`), and replacing hub features with an uninformative constant seeded per-candidate random ID (`identity_mem_rand_cand_id`) still passed `2/3` on `P4` (`0.2021`, `0.0958`) and `3/3` on `P4b` (`0.2933`, `0.1731`). Once candidate-identifying hubness features were removed (`hub_free_headline`), `XGBRanker` fell below `M7` (`0/3` FAIL: `0.0984` / `0.0446` on `P4`, `0.1917` / `0.0923` on `P4b`).
2. **The `P1-dn` gain of the fair linear model is matched by unfitted `EqualZScore_STE`.** On `P1-dn`, `PairwiseLogReg_Raw3` (`0.7703` Hit@10, `0.6254` MRR) improves on `M7` by almost the exact same margin as `EqualZScore_STE` (`0.7697` Hit@10, `0.6231` MRR), showing the gain comes from fold z-score scaling and removing the hub penalty rather than supervised label fitting.
3. **No model passes the rule on `P3-dn`, `P4`, or `P4b`.** Across all hub-free tree and fair linear variants (`step1b_summary_paired.csv` and `step1c_summary_paired.csv`), zero models pass `evaluate_success_rule` on any cross-class protocol (`0/3` seeds).

---

## Caveats

- **Database not included:** `drugrepo_oct6.db` (verified SHA-256 `D88A2333743AF2DBE859B3717764B6A645B9786CAA6F059CC9558E29C7FF0DA7`) is not committed to this repository and must be supplied at `experiments/data/drugrepo_oct6.db` (opened read-only) to reproduce the runs.
- **Cached DrugCentral ATC data:** `atc_cache.json` is a cached extract from DrugCentral (CC BY-SA 4.0, queried `2026-11`), covering `1,900` of `2,192` primary pool drugs for ATC level-3 and level-1.
- **Shuffle control for linear models is not a flat `M1` baseline:** Under 20-seed within-query label shuffles, the fitted linear models have tiny noise weights centered near zero (`mean |coef|` ~ `0.01-0.09` on `P1-P3`), yet `PairwiseLogReg_Raw3` averages `0.4642 ± 0.0936` Hit@10 on `P1-dn` (vs `M1 = 0.1449`). With 3 similarity features `(S, T, E)`, random symmetric sign noise falls in one of the **7 out of 8 sign octants** ($87.5\%$) where at least one weight is positive (`+`); because `S`, `T`, and `E` are each individually enriched for positives in `P1-dn`, any weight vector outside the all-negative `(-, -, -)` octant ranks an enriched tail near the top, producing high variance and a mean well above `M1`.
- **`P2a-dn (0.4)` excluded from conclusions:** `P2a_dn_0.4` is threshold-defined and recorded in the result CSVs solely as an extra sanity check (`threshold-defined; not counted toward conclusions`).

---

## Runtimes & Environment (`RUN_INFO*.md`)

- **Python:** `3.14.5` (`Windows-11-10.0.26300-SP0`)
- **Packages:** `numpy=2.4.6`, `pandas=3.0.3`, `scipy=1.17.1`, `scikit-learn=1.9.0`, `xgboost=3.4.1` (Steps 1 & 1b), `rdkit=2026.03.6`
- **Runtimes:**
  - `run_step1.py`: `501.68s` (`2026-11-30T07:21:24Z`, [RUN_INFO.md](RUN_INFO.md))
  - `run_step1b.py`: `940.78s` (`2026-11-30T07:43:52Z`, [RUN_INFO_STEP1B.md](RUN_INFO_STEP1B.md))
  - `run_step1c.py`: `663.76s` (`2026-11-30T08:08:49Z`, [RUN_INFO_STEP1C.md](RUN_INFO_STEP1C.md))
