# Step 1c Fair Linear Baseline Run Info

- **Timestamp (UTC):** 2026-11-30T08:08:49Z
- **Database SHA-256 (`drugrepo_oct6.db`):** `D88A2333743AF2DBE859B3717764B6A645B9786CAA6F059CC9558E29C7FF0DA7`
- **Runtime:** 663.76 seconds
- **Python:** 3.14.5 (Windows-11-10.0.26300-SP0)
- **Packages:** numpy=2.4.6, pandas=3.0.3, scipy=1.17.1, scikit-learn=1.9.0, rdkit=2026.03.6
- **Seeds:** [42, 43, 44] (primary: 42; shuffle_seeds: 20 seeds 0..19)
- **Variants:** PairwiseLogReg_Raw3 (unscaled S,T,E, no intercept), PairwiseLogReg_HubFree8 (8 features fold-standardised, no intercept), BalancedPointwise_HubFree8 (1:5 pos:neg per query capped at 50 pos, equal per-query sample weights), EqualZScore_STE (unfitted z-score sum of S,T,E)
