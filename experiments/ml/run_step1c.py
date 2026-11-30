"""
experiments/ml/run_step1c.py

Step 1c fair linear baseline (no XGBoost, no candidate-only or hub features):
1. PairwiseLogReg_Raw3: conditional logit on (S, T, E) unscaled, no intercept.
2. PairwiseLogReg_HubFree8: conditional logit on 8 hub-free features, fold-standardised, no intercept.
3. BalancedPointwise_HubFree8: pooled LogReg with exact 1:5 pos:neg ratio per query (capped)
   and equal per-query sample weights.
4. Control (a): 20-seed within-query label shuffle for all three variants.
5. Control (b): Equal-weight z-score sum of (S, T, E) with nothing fitted.
"""

import csv
import json
import platform
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import rdkit
import scipy
import sklearn
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parent.parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.eval_engine import (
    bootstrap_ci,
    compute_average_ranks,
    compute_m1_random,
)
from experiments.ml.data_prep import (
    build_protocol_queries,
    extract_pair_features,
    load_all_inputs,
)

ML_DIR = Path(__file__).resolve().parent
CONFIG_PATH = ML_DIR / "config_step1c.json"
RESULTS_DIR = ML_DIR / "results"
RUN_INFO_PATH = ML_DIR / "RUN_INFO_STEP1C.md"

RAW3_IDX = [0, 1, 2]
HUB_FREE_IDX = [0, 1, 2, 3, 4, 5, 6, 7]


def make_r_strata(queries: list[dict]) -> np.ndarray:
    r_vals = np.array([q["R"] for q in queries], dtype=np.int32)
    qs = np.quantile(r_vals, [0.25, 0.5, 0.75])
    return np.searchsorted(qs, r_vals, side="right")


def extract_8_features(q_idx: int, cand_idx: np.ndarray, matrices: dict, overlaps: dict) -> np.ndarray:
    return extract_pair_features(q_idx, cand_idx, matrices, overlaps, include_ablation=False)[:, HUB_FREE_IDX]


def build_fold_candidate_pools(
    queries: list[dict],
    train_pos: list[int],
    test_clusters: set[int],
    clusters: np.ndarray,
    matrices: dict,
    overlaps: dict,
    max_pos: int,
    neg_per_pos: int,
    seed: int,
) -> list[dict]:
    """
    For each training query in a fold, drop reverse pairs touching test_clusters,
    cap positives at min(R_avail, len(neg_avail)//neg_per_pos, max_pos), and sample
    exact neg_per_pos negatives per positive so every query has the exact same pos:neg ratio.
    """
    max_cluster = int(np.max(clusters)) + 1
    allowed_cluster = np.ones(max_cluster, dtype=bool)
    for c_id in test_clusters:
        allowed_cluster[c_id] = False

    q_pools = []
    for pos_i in train_pos:
        q = queries[pos_i]
        q_idx = q["q_idx"]
        cands = q["cand_indices"]
        keep_mask = allowed_cluster[clusters[cands]]
        rel_mask = q["rel_mask"]

        pos_cands = cands[keep_mask & rel_mask]
        neg_cands = cands[keep_mask & (~rel_mask)]
        if len(pos_cands) == 0 or len(neg_cands) < neg_per_pos:
            continue

        n_pos = min(len(pos_cands), len(neg_cands) // neg_per_pos, max_pos)
        n_neg = n_pos * neg_per_pos
        rng = np.random.RandomState(seed * 10007 + q_idx)

        if len(pos_cands) > n_pos:
            chosen_pos = rng.choice(pos_cands, size=n_pos, replace=False)
        else:
            chosen_pos = pos_cands
        chosen_neg = rng.choice(neg_cands, size=n_neg, replace=False)

        chosen = np.concatenate([chosen_pos, chosen_neg])
        labels = np.concatenate([
            np.ones(n_pos, dtype=np.int32),
            np.zeros(n_neg, dtype=np.int32),
        ])
        order = np.argsort(chosen)
        chosen = chosen[order]
        labels = labels[order]

        x8 = extract_8_features(q_idx, chosen, matrices, overlaps)
        q_pools.append({
            "q_idx": q_idx,
            "x8": x8,
            "y": labels,
            "n_pos": n_pos,
            "n_neg": n_neg,
        })
    return q_pools


def build_pairwise_diffs_from_pools(
    q_pools: list[dict],
    cols: list[int],
    scaler: StandardScaler | None,
    neg_per_pos: int,
    shuffle_rng: np.random.RandomState | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Build within-query (pos - neg, 1) and mirrored (neg - pos, 0) feature differences.
    If shuffle_rng is provided, permutes y within each query pool first.
    """
    diff_parts = []
    label_parts = []

    for qp in q_pools:
        x_sub = qp["x8"][:, cols]
        if scaler is not None:
            x_sub = scaler.transform(x_sub)

        y_q = shuffle_rng.permutation(qp["y"]) if shuffle_rng is not None else qp["y"]
        pos_idx = np.flatnonzero(y_q == 1)
        neg_idx = np.flatnonzero(y_q == 0)

        # Pair each positive with neg_per_pos distinct negatives (since len(neg) == neg_per_pos * len(pos))
        # Shuffle neg_idx deterministically if not already randomized, then reshape
        n_p = len(pos_idx)
        n_n = len(neg_idx)
        if n_p == 0 or n_n == 0:
            continue

        if n_n >= n_p * neg_per_pos:
            neg_paired = neg_idx[: n_p * neg_per_pos].reshape(n_p, neg_per_pos)
            pos_mat = np.repeat(x_sub[pos_idx], neg_per_pos, axis=0)
            neg_mat = x_sub[neg_paired.ravel()]
        else:
            # Fallback if truncated
            pos_mat = np.repeat(x_sub[pos_idx], n_n, axis=0)
            neg_mat = np.tile(x_sub[neg_idx], (n_p, 1))

        diffs_pos = pos_mat - neg_mat
        diffs_neg = -diffs_pos
        diff_parts.append(diffs_pos)
        diff_parts.append(diffs_neg)
        label_parts.append(np.ones(len(diffs_pos), dtype=np.int32))
        label_parts.append(np.zeros(len(diffs_neg), dtype=np.int32))

    return np.vstack(diff_parts), np.concatenate(label_parts)


def build_balanced_pointwise_from_pools(
    q_pools: list[dict],
    cols: list[int],
    shuffle_rng: np.random.RandomState | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Concatenate per-query balanced (1:5) pools with equal total weight per query."""
    x_parts, y_parts, w_parts = [], [], []
    n_queries = len(q_pools)
    for qp in q_pools:
        x_parts.append(qp["x8"][:, cols])
        y_q = shuffle_rng.permutation(qp["y"]) if shuffle_rng is not None else qp["y"]
        y_parts.append(y_q)
        n_rows_q = len(y_q)
        w_parts.append(np.full(n_rows_q, 1.0 / n_rows_q, dtype=np.float64))

    x_all = np.vstack(x_parts)
    y_all = np.concatenate(y_parts)
    w_all = np.concatenate(w_parts)
    # Rescale weights so mean weight = 1.0 (preserving relative equality across queries)
    w_all = w_all * (len(w_all) / n_queries)
    return x_all, y_all, w_all


def score_queries_metrics(queries: list[dict], per_query_scores: dict[int, np.ndarray]) -> dict[str, np.ndarray]:
    n_q = len(queries)
    out = {
        "hit@10": np.empty(n_q, dtype=np.float64),
        "hit@20": np.empty(n_q, dtype=np.float64),
        "precision@10": np.empty(n_q, dtype=np.float64),
        "mrr": np.empty(n_q, dtype=np.float64),
        "percentile_rank": np.empty(n_q, dtype=np.float64),
        "rand_hit10": np.empty(n_q, dtype=np.float64),
    }

    for pos_i, q in enumerate(queries):
        cands = q["cand_indices"]
        scores = per_query_scores[pos_i]
        local_idx = np.arange(len(cands), dtype=np.int32)
        rank_map = compute_average_ranks(scores, local_idx)
        rel_positions = np.flatnonzero(q["rel_mask"])
        rel_ranks = [rank_map[int(j)] for j in rel_positions]
        r_min = min(rel_ranks)
        n_rel_top10 = sum(1 for r in rel_ranks if r <= 10.0)

        out["hit@10"][pos_i] = 1.0 if r_min <= 10.0 else 0.0
        out["hit@20"][pos_i] = 1.0 if r_min <= 20.0 else 0.0
        out["precision@10"][pos_i] = n_rel_top10 / 10.0
        out["mrr"][pos_i] = 1.0 / r_min
        out["percentile_rank"][pos_i] = r_min / q["M"]
        out["rand_hit10"][pos_i] = q["rand_hit10"]

    return out


def compute_baseline_metrics(queries: list[dict], matrices: dict, pop_scores: np.ndarray, seed: int = 42) -> dict[str, dict[str, np.ndarray]]:
    n_q = len(queries)
    m1 = {k: np.empty(n_q, dtype=np.float64) for k in ("hit@10", "hit@20", "precision@10", "mrr", "percentile_rank", "rand_hit10")}
    m7_scores, m8_scores = {}, {}
    rng_m1 = np.random.RandomState(seed)

    S, T, E, penalties = matrices["S"], matrices["T"], matrices["E"], matrices["penalties"]
    for pos_i, q in enumerate(queries):
        q_idx, cands = q["q_idx"], q["cand_indices"]
        res = compute_m1_random(q["M"], q["R"], rng_m1, n_permutations=100)
        m1["hit@10"][pos_i] = res["hit10"]
        m1["hit@20"][pos_i] = res["hit20"]
        m1["precision@10"][pos_i] = res["prec10"]
        m1["mrr"][pos_i] = res["mrr"]
        m1["percentile_rank"][pos_i] = res["pct_rank"]
        m1["rand_hit10"][pos_i] = q["rand_hit10"]

        m6_vec = 0.4 * S[q_idx, cands] + 0.4 * T[q_idx, cands] + 0.2 * E[q_idx, cands]
        m7_scores[pos_i] = m6_vec / penalties[cands]
        m8_scores[pos_i] = pop_scores[cands]

    return {
        "M1": m1,
        "M7": score_queries_metrics(queries, m7_scores),
        "M8": score_queries_metrics(queries, m8_scores),
    }


def paired_diff_ci(arr_a: np.ndarray, arr_b: np.ndarray, n_boot: int = 1000, seed: int = 42) -> tuple[float, float, float]:
    rng = np.random.RandomState(seed)
    n = len(arr_a)
    diff = arr_a - arr_b
    boot_indices = rng.randint(0, n, size=(n_boot, n))
    boot_diffs = np.array([np.mean(diff[idx]) for idx in boot_indices], dtype=np.float64)
    return float(np.mean(diff)), float(np.percentile(boot_diffs, 2.5)), float(np.percentile(boot_diffs, 97.5))


def evaluate_success_rule(
    protocol: str,
    ml_qm: dict[str, np.ndarray],
    m7_qm: dict[str, np.ndarray],
    m8_qm: dict[str, np.ndarray],
    n_boot: int,
    boot_seed: int,
) -> tuple[bool, dict]:
    m7_mrr = paired_diff_ci(ml_qm["mrr"], m7_qm["mrr"], n_boot, boot_seed)
    m7_h10 = paired_diff_ci(ml_qm["hit@10"], m7_qm["hit@10"], n_boot, boot_seed)
    m8_mrr = paired_diff_ci(ml_qm["mrr"], m8_qm["mrr"], n_boot, boot_seed)
    m8_h10 = paired_diff_ci(ml_qm["hit@10"], m8_qm["hit@10"], n_boot, boot_seed)

    beats_m7 = (
        m7_mrr[0] > 0
        and m7_h10[0] > 0
        and (m7_mrr[1] > 0 or m7_h10[1] > 0)
        and m7_mrr[1] >= -0.005
        and m7_h10[1] >= -0.005
    )
    is_cross_class = protocol in ("P3_dn", "P4", "P4b")
    beats_m8 = (m8_mrr[0] > 0 and m8_mrr[1] > 0 and m8_h10[0] > 0 and m8_h10[1] > 0) if is_cross_class else True

    return bool(beats_m7 and beats_m8), {
        "m7_mrr": m7_mrr,
        "m7_h10": m7_h10,
        "m8_mrr": m8_mrr,
        "m8_h10": m8_h10,
    }


def main() -> int:
    t_start = time.time()
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    with open(CONFIG_PATH, "r", encoding="utf-8") as f:
        cfg = json.load(f)

    print("Loading read-only DB and precomputing matrices...")
    inputs = load_all_inputs(cfg["expected_db_sha256"])
    pool_cids = inputs["pool_cids"]
    matrices = inputs["matrices"]
    overlaps = inputs["overlaps"]
    clusters = inputs["clusters"]
    drug_inds = inputs["drug_inds"]
    cid_atc_l3 = inputs["cid_atc_l3"]
    cid_atc_l1 = inputs["cid_atc_l1"]
    pop_scores = inputs["pop_scores"]
    duplicates_of = inputs["duplicates_of"]

    n_boot = cfg["bootstrap_resamples"]
    boot_seed = cfg["bootstrap_seed"]
    primary_seed = cfg["primary_seed"]

    per_seed_rows = []
    summary_rows = []
    weight_rows = []
    shuffle_rows = []

    for proto in cfg["protocols"]:
        t_p = time.time()
        p2a_note = "threshold-defined; not counted toward conclusions" if proto == "P2a_dn_0.4" else ""
        print(f"\n=== Protocol {proto} ===")
        queries = build_protocol_queries(
            proto, pool_cids, matrices, drug_inds, cid_atc_l3, cid_atc_l1, duplicates_of
        )
        baselines = compute_baseline_metrics(queries, matrices, pop_scores, seed=primary_seed)
        x_te_all = [extract_8_features(q["q_idx"], q["cand_indices"], matrices, overlaps) for q in queries]

        n_q = len(queries)
        strata = make_r_strata(queries)
        q_clusters = np.array([int(clusters[q["q_idx"]]) for q in queries], dtype=np.int32)

        seed_results = {}
        seed42_folds_pools = None
        seed42_coefs = {"PairwiseLogReg_Raw3": [], "PairwiseLogReg_HubFree8": [], "BalancedPointwise_HubFree8": []}

        for seed in cfg["seeds"]:
            sgkf = StratifiedGroupKFold(n_splits=cfg["n_folds"], shuffle=True, random_state=seed)
            preds_raw3 = {}
            preds_pw8 = {}
            preds_bal8 = {}
            preds_ez3 = {}

            fold_pools_list = []
            for tr_idx, te_idx in sgkf.split(np.zeros(n_q), strata, groups=q_clusters):
                train_pos = tr_idx.tolist()
                test_pos = te_idx.tolist()
                test_clusters = {int(clusters[queries[i]["q_idx"]]) for i in test_pos}

                q_pools = build_fold_candidate_pools(
                    queries=queries,
                    train_pos=train_pos,
                    test_clusters=test_clusters,
                    clusters=clusters,
                    matrices=matrices,
                    overlaps=overlaps,
                    max_pos=cfg["balanced_max_pos_per_query"],
                    neg_per_pos=cfg["balanced_neg_per_pos"],
                    seed=seed,
                )
                if seed == primary_seed:
                    fold_pools_list.append((test_pos, q_pools))

                # Build fold scalers (fit only on training rows)
                x_bal_raw, y_bal, w_bal = build_balanced_pointwise_from_pools(q_pools, HUB_FREE_IDX)
                scaler_8 = StandardScaler()
                x_bal_s = scaler_8.fit_transform(x_bal_raw)

                scaler_3 = StandardScaler()
                scaler_3.fit(x_bal_raw[:, RAW3_IDX])

                # 1. PairwiseLogReg_Raw3 (unscaled S, T, E, no intercept)
                x_diff3, y_diff3 = build_pairwise_diffs_from_pools(q_pools, RAW3_IDX, None, cfg["pairwise_neg_per_pos"])
                lr_raw3 = LogisticRegression(**cfg["logreg_pairwise"], random_state=seed)
                lr_raw3.fit(x_diff3, y_diff3)

                # 2. PairwiseLogReg_HubFree8 (8 features standardised inside fold, no intercept)
                x_diff8, y_diff8 = build_pairwise_diffs_from_pools(q_pools, HUB_FREE_IDX, scaler_8, cfg["pairwise_neg_per_pos"])
                lr_pw8 = LogisticRegression(**cfg["logreg_pairwise"], random_state=seed)
                lr_pw8.fit(x_diff8, y_diff8)

                # 3. BalancedPointwise_HubFree8 (pooled with 1:5 per query + equal query weights)
                lr_bal8 = LogisticRegression(**cfg["logreg_balanced"], random_state=seed)
                lr_bal8.fit(x_bal_s, y_bal, sample_weight=w_bal)

                if seed == primary_seed:
                    seed42_coefs["PairwiseLogReg_Raw3"].append(lr_raw3.coef_[0])
                    seed42_coefs["PairwiseLogReg_HubFree8"].append(lr_pw8.coef_[0])
                    seed42_coefs["BalancedPointwise_HubFree8"].append(lr_bal8.coef_[0])

                for pos_i in test_pos:
                    x8_te = x_te_all[pos_i]
                    x8_te_s = scaler_8.transform(x8_te)
                    preds_raw3[pos_i] = x8_te[:, RAW3_IDX] @ lr_raw3.coef_[0]
                    preds_pw8[pos_i] = x8_te_s @ lr_pw8.coef_[0]
                    preds_bal8[pos_i] = lr_bal8.predict_proba(x8_te_s)[:, 1]
                    if seed == primary_seed:
                        # Control (b): Equal-weight z-score sum of S, T, E (nothing fitted)
                        z3 = scaler_3.transform(x8_te[:, RAW3_IDX])
                        preds_ez3[pos_i] = np.sum(z3, axis=1)

            if seed == primary_seed:
                seed42_folds_pools = fold_pools_list
                qm_ez3 = score_queries_metrics(queries, preds_ez3)
                seed_results[("EqualZScore_STE", primary_seed)] = (
                    qm_ez3,
                    *evaluate_success_rule(proto, qm_ez3, baselines["M7"], baselines["M8"], n_boot, boot_seed),
                )

            for m_name, pdict in (
                ("PairwiseLogReg_Raw3", preds_raw3),
                ("PairwiseLogReg_HubFree8", preds_pw8),
                ("BalancedPointwise_HubFree8", preds_bal8),
            ):
                qm = score_queries_metrics(queries, pdict)
                passed, dinfo = evaluate_success_rule(proto, qm, baselines["M7"], baselines["M8"], n_boot, boot_seed)
                seed_results[(m_name, seed)] = (qm, passed, dinfo)
                per_seed_rows.append({
                    "protocol": proto,
                    "note": p2a_note,
                    "model": m_name,
                    "seed": seed,
                    "n_queries": n_q,
                    "hit10": round(float(np.mean(qm["hit@10"])), 6),
                    "mrr": round(float(np.mean(qm["mrr"])), 6),
                    "diff_m7_hit10": round(dinfo["m7_h10"][0], 6),
                    "diff_m7_mrr": round(dinfo["m7_mrr"][0], 6),
                    "diff_m8_hit10": round(dinfo["m8_h10"][0], 6),
                    "diff_m8_mrr": round(dinfo["m8_mrr"][0], 6),
                    "success_rule": "PASS" if passed else "FAIL",
                })

        # Record summary rows (baselines + 3 linear variants + EqualZScore_STE)
        for b_name in ("M1", "M7", "M8"):
            qm_b = baselines[b_name]
            h10_m, h10_l, h10_u = bootstrap_ci(qm_b["hit@10"], n_boot=n_boot, seed=boot_seed)
            mrr_m, mrr_l, mrr_u = bootstrap_ci(qm_b["mrr"], n_boot=n_boot, seed=boot_seed)
            summary_rows.append({
                "protocol": proto,
                "note": p2a_note,
                "model": b_name,
                "n_queries": n_q,
                "hit10_ci": f"{h10_m:.4f} [{h10_l:.4f}, {h10_u:.4f}]",
                "mrr_ci": f"{mrr_m:.4f} [{mrr_l:.4f}, {mrr_u:.4f}]",
                "diff_m7_hit10": "",
                "diff_m7_mrr": "",
                "diff_m8_hit10": "",
                "diff_m8_mrr": "",
                "seeds_passed": "",
                "success_rule": "",
            })

        for m_name in ("PairwiseLogReg_Raw3", "PairwiseLogReg_HubFree8", "BalancedPointwise_HubFree8", "EqualZScore_STE"):
            qm42, pass42, d42 = seed_results[(m_name, primary_seed)]
            h10_m, h10_l, h10_u = bootstrap_ci(qm42["hit@10"], n_boot=n_boot, seed=boot_seed)
            mrr_m, mrr_l, mrr_u = bootstrap_ci(qm42["mrr"], n_boot=n_boot, seed=boot_seed)
            seeds_str = (
                f"{sum(1 for s in cfg['seeds'] if seed_results[(m_name, s)][1])}/3"
                if m_name != "EqualZScore_STE"
                else "1/1 (unfitted)"
            )
            summary_rows.append({
                "protocol": proto,
                "note": p2a_note,
                "model": m_name,
                "n_queries": n_q,
                "hit10_ci": f"{h10_m:.4f} [{h10_l:.4f}, {h10_u:.4f}]",
                "mrr_ci": f"{mrr_m:.4f} [{mrr_l:.4f}, {mrr_u:.4f}]",
                "diff_m7_hit10": f"{d42['m7_h10'][0]:+.4f} [{d42['m7_h10'][1]:+.4f}, {d42['m7_h10'][2]:+.4f}]",
                "diff_m7_mrr": f"{d42['m7_mrr'][0]:+.4f} [{d42['m7_mrr'][1]:+.4f}, {d42['m7_mrr'][2]:+.4f}]",
                "diff_m8_hit10": f"{d42['m8_h10'][0]:+.4f} [{d42['m8_h10'][1]:+.4f}, {d42['m8_h10'][2]:+.4f}]",
                "diff_m8_mrr": f"{d42['m8_mrr'][0]:+.4f} [{d42['m8_mrr'][1]:+.4f}, {d42['m8_mrr'][2]:+.4f}]",
                "seeds_passed": seeds_str,
                "success_rule": "PASS" if pass42 else "FAIL",
            })

        # Fitted weights summary (seed 42 mean across 5 folds)
        raw3_mean = np.mean(seed42_coefs["PairwiseLogReg_Raw3"], axis=0)
        raw3_sum = float(np.sum(raw3_mean))
        raw3_norm = raw3_mean / raw3_sum if abs(raw3_sum) > 1e-12 else raw3_mean
        pw8_mean = np.mean(seed42_coefs["PairwiseLogReg_HubFree8"], axis=0)
        bal8_mean = np.mean(seed42_coefs["BalancedPointwise_HubFree8"], axis=0)

        weight_rows.append({
            "protocol": proto,
            "note": p2a_note,
            "model": "PairwiseLogReg_Raw3",
            "raw_weights": json.dumps({k: round(float(v), 4) for k, v in zip(cfg["raw3_features"], raw3_mean)}),
            "normalized_sum1": json.dumps({k: round(float(v), 4) for k, v in zip(cfg["raw3_features"], raw3_norm)}),
        })
        weight_rows.append({
            "protocol": proto,
            "note": p2a_note,
            "model": "PairwiseLogReg_HubFree8",
            "raw_weights": json.dumps({k: round(float(v), 4) for k, v in zip(cfg["hub_free_features"], pw8_mean)}),
            "normalized_sum1": "",
        })
        weight_rows.append({
            "protocol": proto,
            "note": p2a_note,
            "model": "BalancedPointwise_HubFree8",
            "raw_weights": json.dumps({k: round(float(v), 4) for k, v in zip(cfg["hub_free_features"], bal8_mean)}),
            "normalized_sum1": "",
        })

        # Control (a): 20-seed within-query label shuffle for all three linear variants
        shuf_h10 = {m: [] for m in ("PairwiseLogReg_Raw3", "PairwiseLogReg_HubFree8", "BalancedPointwise_HubFree8")}
        shuf_mrr = {m: [] for m in shuf_h10}
        shuf_abs_coefs = {m: [] for m in shuf_h10}

        for shuf_seed in cfg["shuffle_seeds"]:
            preds_s = {m: {} for m in shuf_h10}
            for f_idx, (test_pos, q_pools) in enumerate(seed42_folds_pools):
                rng_raw3 = np.random.RandomState(shuf_seed * 100003 + f_idx)
                rng_pw8 = np.random.RandomState(shuf_seed * 100003 + f_idx)
                rng_bal8 = np.random.RandomState(shuf_seed * 100003 + f_idx)

                x_bal_raw, y_bal_s, w_bal = build_balanced_pointwise_from_pools(q_pools, HUB_FREE_IDX, shuffle_rng=rng_bal8)
                scaler_8 = StandardScaler()
                x_bal_s = scaler_8.fit_transform(x_bal_raw)

                x_diff3_s, y_diff3_s = build_pairwise_diffs_from_pools(q_pools, RAW3_IDX, None, cfg["pairwise_neg_per_pos"], shuffle_rng=rng_raw3)
                lr_raw3 = LogisticRegression(**cfg["logreg_pairwise"], random_state=primary_seed)
                lr_raw3.fit(x_diff3_s, y_diff3_s)

                x_diff8_s, y_diff8_s = build_pairwise_diffs_from_pools(q_pools, HUB_FREE_IDX, scaler_8, cfg["pairwise_neg_per_pos"], shuffle_rng=rng_pw8)
                lr_pw8 = LogisticRegression(**cfg["logreg_pairwise"], random_state=primary_seed)
                lr_pw8.fit(x_diff8_s, y_diff8_s)

                lr_bal8 = LogisticRegression(**cfg["logreg_balanced"], random_state=primary_seed)
                lr_bal8.fit(x_bal_s, y_bal_s, sample_weight=w_bal)

                shuf_abs_coefs["PairwiseLogReg_Raw3"].append(np.abs(lr_raw3.coef_[0]))
                shuf_abs_coefs["PairwiseLogReg_HubFree8"].append(np.abs(lr_pw8.coef_[0]))
                shuf_abs_coefs["BalancedPointwise_HubFree8"].append(np.abs(lr_bal8.coef_[0]))

                for pos_i in test_pos:
                    x8_te = x_te_all[pos_i]
                    x8_te_s = scaler_8.transform(x8_te)
                    preds_s["PairwiseLogReg_Raw3"][pos_i] = x8_te[:, RAW3_IDX] @ lr_raw3.coef_[0]
                    preds_s["PairwiseLogReg_HubFree8"][pos_i] = x8_te_s @ lr_pw8.coef_[0]
                    preds_s["BalancedPointwise_HubFree8"][pos_i] = lr_bal8.predict_proba(x8_te_s)[:, 1]

            for m_name in shuf_h10:
                qm_s = score_queries_metrics(queries, preds_s[m_name])
                shuf_h10[m_name].append(float(np.mean(qm_s["hit@10"])))
                shuf_mrr[m_name].append(float(np.mean(qm_s["mrr"])))

        m1_h10 = float(np.mean(baselines["M1"]["hit@10"]))
        m1_mrr = float(np.mean(baselines["M1"]["mrr"]))
        for m_name in shuf_h10:
            mean_abs = np.mean(shuf_abs_coefs[m_name], axis=0)
            feat_list = cfg["raw3_features"] if m_name == "PairwiseLogReg_Raw3" else cfg["hub_free_features"]
            shuffle_rows.append({
                "protocol": proto,
                "note": p2a_note,
                "model": m_name,
                "n_shuffle_seeds": len(cfg["shuffle_seeds"]),
                "hit10_mean": round(float(np.mean(shuf_h10[m_name])), 6),
                "hit10_std": round(float(np.std(shuf_h10[m_name])), 6),
                "m1_random_hit10": round(m1_h10, 6),
                "mrr_mean": round(float(np.mean(shuf_mrr[m_name])), 6),
                "mrr_std": round(float(np.std(shuf_mrr[m_name])), 6),
                "m1_random_mrr": round(m1_mrr, 6),
                "mean_abs_coef_overall": round(float(np.mean(mean_abs)), 6),
                "mean_abs_coefs": json.dumps({fn: round(float(v), 6) for fn, v in zip(feat_list, mean_abs)}),
            })

        print(f"Protocol {proto} done in {time.time() - t_p:.2f}s")

    def write_csv(path: Path, rows: list[dict]) -> None:
        if not rows:
            return
        with open(path, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    write_csv(RESULTS_DIR / "step1c_summary_paired.csv", summary_rows)
    write_csv(RESULTS_DIR / "step1c_per_seed.csv", per_seed_rows)
    write_csv(RESULTS_DIR / "step1c_fitted_weights.csv", weight_rows)
    write_csv(RESULTS_DIR / "step1c_label_shuffle_20seeds.csv", shuffle_rows)

    total_runtime = time.time() - t_start
    run_info = f"""# Step 1c Fair Linear Baseline Run Info

- **Timestamp (UTC):** {datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")}
- **Database SHA-256 (`drugrepo_oct6.db`):** `{inputs['db_sha256']}`
- **Runtime:** {total_runtime:.2f} seconds
- **Python:** {platform.python_version()} ({platform.platform()})
- **Packages:** numpy={np.__version__}, pandas={pd.__version__}, scipy={scipy.__version__}, scikit-learn={sklearn.__version__}, rdkit={rdkit.__version__}
- **Seeds:** {cfg['seeds']} (primary: {primary_seed}; shuffle_seeds: 20 seeds 0..19)
- **Variants:** PairwiseLogReg_Raw3 (unscaled S,T,E, no intercept), PairwiseLogReg_HubFree8 (8 features fold-standardised, no intercept), BalancedPointwise_HubFree8 (1:5 pos:neg per query capped at 50 pos, equal per-query sample weights), EqualZScore_STE (unfitted z-score sum of S,T,E)
"""
    with open(RUN_INFO_PATH, "w", encoding="utf-8", newline="\n") as f:
        f.write(run_info)

    print(f"\nAll Step 1c outputs written to {RESULTS_DIR} in {total_runtime:.2f}s.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
