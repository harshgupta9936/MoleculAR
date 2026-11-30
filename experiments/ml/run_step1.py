"""
experiments/ml/run_step1.py

Step 1 experimental ML re-ranker benchmark under frozen protocols:
P1-dn, P2a-dn (0.4), P3-dn, P4, P4b.
Evaluates LogisticRegression and XGBRanker (headline + candidate-degree ablation)
with strict duplicate-cluster grouping, reverse-pair removal, ATC-L1 holdout,
paired bootstrap against M7 and M8, and label-shuffle + leaky-split controls.
"""

import csv
import json
import platform
import sys
import time
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import rdkit
import scipy
import sklearn
import xgboost as xgb
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parent.parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.eval_engine import (
    bootstrap_ci,
    bootstrap_enrichment,
    compute_average_ranks,
    compute_m1_random,
)
from experiments.ml.data_prep import (
    build_protocol_queries,
    extract_pair_features,
    load_all_inputs,
)

ML_DIR = Path(__file__).resolve().parent
CONFIG_PATH = ML_DIR / "config.json"
RESULTS_DIR = ML_DIR / "results"
RUN_INFO_PATH = ML_DIR / "RUN_INFO.md"


def make_r_strata(queries: list[dict]) -> np.ndarray:
    r_vals = np.array([q["R"] for q in queries], dtype=np.int32)
    qs = np.quantile(r_vals, [0.25, 0.5, 0.75])
    return np.searchsorted(qs, r_vals, side="right")


def build_train_samples(
    queries: list[dict],
    train_pos_indices: list[int],
    excluded_clusters: set[int],
    clusters: np.ndarray,
    matrices: dict,
    overlaps: dict,
    neg_per_query: int,
    seed: int,
    include_ablation: bool,
    excluded_cands_extra: set[int] | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Build training (X, y, qid) for train queries.
    Drops any candidate whose duplicate cluster is in excluded_clusters (reverse-pair removal)
    or in excluded_cands_extra (used for ATC-L1 holdouts).
    """
    max_cluster = int(np.max(clusters)) + 1
    allowed_cluster = np.ones(max_cluster, dtype=bool)
    for c_id in excluded_clusters:
        allowed_cluster[c_id] = False

    allowed_cand = None
    if excluded_cands_extra:
        allowed_cand = np.ones(len(clusters), dtype=bool)
        for c_idx in excluded_cands_extra:
            allowed_cand[c_idx] = False

    x_parts = []
    y_parts = []
    qid_parts = []

    for pos_idx in train_pos_indices:
        q = queries[pos_idx]
        q_idx = q["q_idx"]
        cands = q["cand_indices"]

        # Filter out candidates touching test/validation clusters (or held-out ATC L1)
        keep_mask = allowed_cluster[clusters[cands]]
        if allowed_cand is not None:
            keep_mask = keep_mask & allowed_cand[cands]

        rel_mask = q["rel_mask"]
        pos_cands = cands[keep_mask & rel_mask]
        neg_cands = cands[keep_mask & (~rel_mask)]
        if len(pos_cands) == 0 or len(neg_cands) == 0:
            continue

        rng = np.random.RandomState(seed * 10007 + q_idx)
        n_neg = min(neg_per_query, len(neg_cands))
        sampled_neg = rng.choice(neg_cands, size=n_neg, replace=False)

        chosen = np.concatenate([pos_cands, sampled_neg])
        labels = np.concatenate([
            np.ones(len(pos_cands), dtype=np.float32),
            np.zeros(len(sampled_neg), dtype=np.float32),
        ])

        order = np.argsort(chosen)
        chosen = chosen[order]
        labels = labels[order]

        x_q = extract_pair_features(q_idx, chosen, matrices, overlaps, include_ablation=include_ablation)
        x_parts.append(x_q)
        y_parts.append(labels)
        qid_parts.append(np.full(len(chosen), q_idx, dtype=np.int32))

    if not x_parts:
        return np.empty((0, 1), dtype=np.float32), np.empty(0, dtype=np.float32), np.empty(0, dtype=np.int32)

    x_all = np.vstack(x_parts)
    y_all = np.concatenate(y_parts)
    qid_all = np.concatenate(qid_parts)
    qid_order = np.argsort(qid_all, kind="stable")
    return x_all[qid_order], y_all[qid_order], qid_all[qid_order]


def fit_and_predict_fold(
    queries: list[dict],
    train_pos: list[int],
    test_pos: list[int],
    clusters: np.ndarray,
    matrices: dict,
    overlaps: dict,
    cfg: dict,
    seed: int,
    include_ablation: bool,
    shuffle_labels: bool = False,
    excluded_cands_extra: set[int] | None = None,
) -> tuple[dict[int, np.ndarray], dict[int, np.ndarray]]:
    """
    Fit LogReg and XGBRanker on train_pos (with reverse-pair & duplicate-cluster isolation)
    and predict full candidate scores for every query in test_pos.
    """
    test_clusters = {int(clusters[queries[i]["q_idx"]]) for i in test_pos}

    # Outer LogReg training data
    x_tr, y_tr, qid_tr = build_train_samples(
        queries=queries,
        train_pos_indices=train_pos,
        excluded_clusters=test_clusters,
        clusters=clusters,
        matrices=matrices,
        overlaps=overlaps,
        neg_per_query=cfg["negatives_per_query"],
        seed=seed,
        include_ablation=include_ablation,
        excluded_cands_extra=excluded_cands_extra,
    )

    # Inner grouped split for XGBRanker early stopping (no tuning on outer folds)
    tr_strata = make_r_strata([queries[i] for i in train_pos])
    tr_clusters = np.array([int(clusters[queries[i]["q_idx"]]) for i in train_pos], dtype=np.int32)
    inner_sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=seed)
    in_tr_local, in_val_local = next(inner_sgkf.split(np.zeros(len(train_pos)), tr_strata, groups=tr_clusters))
    in_tr_pos = [train_pos[idx] for idx in in_tr_local]
    in_val_pos = [train_pos[idx] for idx in in_val_local]
    in_val_clusters = test_clusters | {int(clusters[queries[i]["q_idx"]]) for i in in_val_pos}

    x_in_tr, y_in_tr, qid_in_tr = build_train_samples(
        queries=queries,
        train_pos_indices=in_tr_pos,
        excluded_clusters=in_val_clusters,
        clusters=clusters,
        matrices=matrices,
        overlaps=overlaps,
        neg_per_query=cfg["negatives_per_query"],
        seed=seed,
        include_ablation=include_ablation,
        excluded_cands_extra=excluded_cands_extra,
    )
    x_in_val, y_in_val, qid_in_val = build_train_samples(
        queries=queries,
        train_pos_indices=in_val_pos,
        excluded_clusters=test_clusters,
        clusters=clusters,
        matrices=matrices,
        overlaps=overlaps,
        neg_per_query=cfg["negatives_per_query"],
        seed=seed,
        include_ablation=include_ablation,
        excluded_cands_extra=excluded_cands_extra,
    )

    if shuffle_labels:
        rng_shuf = np.random.RandomState(seed + 999)
        y_tr = rng_shuf.permutation(y_tr)
        # Permute within each query so pairwise ranker keeps valid query groups
        for q_val in np.unique(qid_in_tr):
            m = qid_in_tr == q_val
            y_in_tr[m] = rng_shuf.permutation(y_in_tr[m])
        for q_val in np.unique(qid_in_val):
            m = qid_in_val == q_val
            y_in_val[m] = rng_shuf.permutation(y_in_val[m])

    # 1. L2 Logistic Regression (standardised within fold)
    scaler = StandardScaler()
    x_tr_scaled = scaler.fit_transform(x_tr)
    lr_cfg = cfg["logreg"]
    lr_model = LogisticRegression(
        C=lr_cfg["C"],
        solver=lr_cfg["solver"],
        max_iter=lr_cfg["max_iter"],
        random_state=seed,
    )
    lr_model.fit(x_tr_scaled, y_tr)

    # 2. XGBRanker (pairwise, fixed hyperparameters, inner-val early stopping)
    xgb_cfg = cfg["xgb_ranker"]
    ranker = xgb.XGBRanker(
        objective=xgb_cfg["objective"],
        n_estimators=xgb_cfg["n_estimators"],
        learning_rate=xgb_cfg["learning_rate"],
        max_depth=xgb_cfg["max_depth"],
        min_child_weight=xgb_cfg["min_child_weight"],
        subsample=xgb_cfg["subsample"],
        colsample_bytree=xgb_cfg["colsample_bytree"],
        reg_lambda=xgb_cfg["reg_lambda"],
        early_stopping_rounds=xgb_cfg["early_stopping_rounds"],
        eval_metric=xgb_cfg["eval_metric"],
        tree_method=xgb_cfg["tree_method"],
        n_jobs=xgb_cfg["n_jobs"],
        random_state=seed,
    )
    ranker.fit(
        x_in_tr,
        y_in_tr,
        qid=qid_in_tr,
        eval_set=[(x_in_val, y_in_val)],
        eval_qid=[qid_in_val],
        verbose=False,
    )

    lr_preds: dict[int, np.ndarray] = {}
    xgb_preds: dict[int, np.ndarray] = {}

    for pos_i in test_pos:
        q = queries[pos_i]
        x_te = extract_pair_features(
            q["q_idx"],
            q["cand_indices"],
            matrices,
            overlaps,
            include_ablation=include_ablation,
        )
        lr_preds[pos_i] = lr_model.predict_proba(scaler.transform(x_te))[:, 1]
        xgb_preds[pos_i] = ranker.predict(x_te)

    return lr_preds, xgb_preds


def score_queries_metrics(
    queries: list[dict],
    per_query_scores: dict[int, np.ndarray],
) -> dict[str, np.ndarray]:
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
        rel_set = q["rel_set"]
        scores = per_query_scores[pos_i]
        local_idx = np.arange(len(cands), dtype=np.int32)
        rank_map = compute_average_ranks(scores, local_idx)
        rel_ranks = [rank_map[j] for j, c in enumerate(cands) if int(c) in rel_set]
        r_min = min(rel_ranks)
        n_rel_top10 = sum(1 for r in rel_ranks if r <= 10.0)

        out["hit@10"][pos_i] = 1.0 if r_min <= 10.0 else 0.0
        out["hit@20"][pos_i] = 1.0 if r_min <= 20.0 else 0.0
        out["precision@10"][pos_i] = n_rel_top10 / 10.0
        out["mrr"][pos_i] = 1.0 / r_min
        out["percentile_rank"][pos_i] = r_min / q["M"]
        out["rand_hit10"][pos_i] = q["rand_hit10"]

    return out


def compute_baseline_metrics(
    queries: list[dict],
    matrices: dict,
    pop_scores: np.ndarray,
    seed: int = 42,
) -> dict[str, dict[str, np.ndarray]]:
    n_q = len(queries)
    m1 = {k: np.empty(n_q, dtype=np.float64) for k in ("hit@10", "hit@20", "precision@10", "mrr", "percentile_rank", "rand_hit10")}
    m7_scores = {}
    m8_scores = {}
    rng_m1 = np.random.RandomState(seed)

    S = matrices["S"]
    T = matrices["T"]
    E = matrices["E"]
    penalties = matrices["penalties"]

    for pos_i, q in enumerate(queries):
        q_idx = q["q_idx"]
        cands = q["cand_indices"]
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


def summarize_metrics(protocol: str, method: str, seed: int, qm: dict[str, np.ndarray], n_boot: int, boot_seed: int) -> list[dict]:
    rows = []
    n_q = len(qm["mrr"])
    for metric in ("hit@10", "hit@20", "precision@10", "mrr", "percentile_rank", "enrichment"):
        if metric == "enrichment":
            mean_val, ci_low, ci_high = bootstrap_enrichment(qm["hit@10"], qm["rand_hit10"], n_boot=n_boot, seed=boot_seed)
        else:
            mean_val, ci_low, ci_high = bootstrap_ci(qm[metric], n_boot=n_boot, seed=boot_seed)
        rows.append({
            "protocol": protocol,
            "seed": seed,
            "method": method,
            "n_queries": n_q,
            "metric": metric,
            "mean": round(mean_val, 6),
            "ci_low": round(ci_low, 6),
            "ci_high": round(ci_high, 6),
        })
    return rows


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
    """
    Pre-registered success rule:
    - Beats M7: positive mean dMRR and dHit@10, CI lower bound > 0 on >= 1 of {MRR, Hit@10},
      and neither CI lower bound < -0.005.
    - Beats M8 on cross-class protocols (P3_dn, P4, P4b): positive dMRR and dHit@10 vs M8
      with 95% CI lower bound > 0 on both.
    """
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

    passed = bool(beats_m7 and beats_m8)
    return passed, {
        "m7_mrr": m7_mrr,
        "m7_h10": m7_h10,
        "m8_mrr": m8_mrr,
        "m8_h10": m8_h10,
        "beats_m7": beats_m7,
        "beats_m8": beats_m8,
    }


def run_grouped_cv(
    queries: list[dict],
    clusters: np.ndarray,
    matrices: dict,
    overlaps: dict,
    cfg: dict,
    seed: int,
    include_ablation: bool,
    shuffle_labels: bool = False,
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    n_q = len(queries)
    strata = make_r_strata(queries)
    q_clusters = np.array([int(clusters[q["q_idx"]]) for q in queries], dtype=np.int32)
    sgkf = StratifiedGroupKFold(n_splits=cfg["n_folds"], shuffle=True, random_state=seed)

    lr_all: dict[int, np.ndarray] = {}
    xgb_all: dict[int, np.ndarray] = {}

    for tr_idx, te_idx in sgkf.split(np.zeros(n_q), strata, groups=q_clusters):
        lr_fold, xgb_fold = fit_and_predict_fold(
            queries=queries,
            train_pos=tr_idx.tolist(),
            test_pos=te_idx.tolist(),
            clusters=clusters,
            matrices=matrices,
            overlaps=overlaps,
            cfg=cfg,
            seed=seed,
            include_ablation=include_ablation,
            shuffle_labels=shuffle_labels,
        )
        lr_all.update(lr_fold)
        xgb_all.update(xgb_fold)

    return score_queries_metrics(queries, lr_all), score_queries_metrics(queries, xgb_all)


def run_leaky_row_split_demo(
    queries: list[dict],
    matrices: dict,
    overlaps: dict,
    cfg: dict,
    seed: int = 42,
) -> dict:
    """
    LEAKY-SPLIT DEMONSTRATION:
    Samples positives + 50 negatives/query across all queries, then splits rows
    with row-level StratifiedKFold (no drug grouping, no reverse-pair isolation).
    """
    x_parts, y_parts = [], []
    for q in queries:
        q_idx = q["q_idx"]
        cands = q["cand_indices"]
        rel_set = q["rel_set"]
        pos_cands = np.array([c for c in cands if int(c) in rel_set], dtype=np.int32)
        neg_cands = np.array([c for c in cands if int(c) not in rel_set], dtype=np.int32)
        rng = np.random.RandomState(seed * 10007 + q_idx)
        n_neg = min(cfg["negatives_per_query"], len(neg_cands))
        sampled_neg = rng.choice(neg_cands, size=n_neg, replace=False)
        chosen = np.concatenate([pos_cands, sampled_neg])
        labels = np.concatenate([
            np.ones(len(pos_cands), dtype=np.int32),
            np.zeros(len(sampled_neg), dtype=np.int32),
        ])
        x_parts.append(extract_pair_features(q_idx, chosen, matrices, overlaps, include_ablation=False))
        y_parts.append(labels)

    x_all = np.vstack(x_parts)
    y_all = np.concatenate(y_parts)

    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=seed)
    oof_lr = np.empty(len(y_all), dtype=np.float64)
    oof_xgb = np.empty(len(y_all), dtype=np.float64)

    for tr_idx, te_idx in skf.split(x_all, y_all):
        scaler = StandardScaler()
        x_tr_s = scaler.fit_transform(x_all[tr_idx])
        x_te_s = scaler.transform(x_all[te_idx])
        lr = LogisticRegression(
            C=cfg["logreg"]["C"],
            solver=cfg["logreg"]["solver"],
            max_iter=cfg["logreg"]["max_iter"],
            random_state=seed,
        )
        lr.fit(x_tr_s, y_all[tr_idx])
        oof_lr[te_idx] = lr.predict_proba(x_te_s)[:, 1]

        clf = xgb.XGBClassifier(
            n_estimators=150,
            max_depth=cfg["xgb_ranker"]["max_depth"],
            learning_rate=cfg["xgb_ranker"]["learning_rate"],
            reg_lambda=cfg["xgb_ranker"]["reg_lambda"],
            subsample=cfg["xgb_ranker"]["subsample"],
            colsample_bytree=cfg["xgb_ranker"]["colsample_bytree"],
            tree_method=cfg["xgb_ranker"]["tree_method"],
            n_jobs=cfg["xgb_ranker"]["n_jobs"],
            random_state=seed,
            eval_metric="logloss",
        )
        clf.fit(x_all[tr_idx], y_all[tr_idx])
        oof_xgb[te_idx] = clf.predict_proba(x_all[te_idx])[:, 1]

    return {
        "n_rows": len(y_all),
        "n_pos": int(np.sum(y_all)),
        "leaky_row_auc_logreg": float(roc_auc_score(y_all, oof_lr)),
        "leaky_row_auc_xgb": float(roc_auc_score(y_all, oof_xgb)),
    }


def run_clean_sampled_auc(
    queries: list[dict],
    clusters: np.ndarray,
    matrices: dict,
    overlaps: dict,
    cfg: dict,
    seed: int = 42,
) -> dict:
    """Compute clean grouped OOF ROC-AUC on the exact same sampled pairs for apples-to-apples comparison."""
    strata = make_r_strata(queries)
    q_clusters = np.array([int(clusters[q["q_idx"]]) for q in queries], dtype=np.int32)
    sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=seed)

    y_all_list, lr_all_list, xgb_all_list = [], [], []
    for tr_idx, te_idx in sgkf.split(np.zeros(len(queries)), strata, groups=q_clusters):
        test_clusters = {int(clusters[queries[i]["q_idx"]]) for i in te_idx}
        x_tr, y_tr, qid_tr = build_train_samples(
            queries, tr_idx.tolist(), test_clusters, clusters, matrices, overlaps,
            cfg["negatives_per_query"], seed, include_ablation=False,
        )
        # Same sampled pairs for test queries
        x_te, y_te, _ = build_train_samples(
            queries, te_idx.tolist(), set(), clusters, matrices, overlaps,
            cfg["negatives_per_query"], seed, include_ablation=False,
        )
        scaler = StandardScaler()
        lr = LogisticRegression(
            C=cfg["logreg"]["C"],
            solver=cfg["logreg"]["solver"],
            max_iter=cfg["logreg"]["max_iter"],
            random_state=seed,
        )
        lr.fit(scaler.fit_transform(x_tr), y_tr)
        lr_pred = lr.predict_proba(scaler.transform(x_te))[:, 1]

        tr_s = make_r_strata([queries[i] for i in tr_idx])
        tr_c = np.array([int(clusters[queries[i]["q_idx"]]) for i in tr_idx], dtype=np.int32)
        in_sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=seed)
        in_tr_l, in_val_l = next(in_sgkf.split(np.zeros(len(tr_idx)), tr_s, groups=tr_c))
        in_tr_p = [tr_idx[k] for k in in_tr_l]
        in_val_p = [tr_idx[k] for k in in_val_l]
        in_val_c = test_clusters | {int(clusters[queries[i]["q_idx"]]) for i in in_val_p}
        x_itr, y_itr, q_itr = build_train_samples(queries, in_tr_p, in_val_c, clusters, matrices, overlaps, cfg["negatives_per_query"], seed, False)
        x_ival, y_ival, q_ival = build_train_samples(queries, in_val_p, test_clusters, clusters, matrices, overlaps, cfg["negatives_per_query"], seed, False)

        ranker = xgb.XGBRanker(**cfg["xgb_ranker"], random_state=seed)
        ranker.fit(x_itr, y_itr, qid=q_itr, eval_set=[(x_ival, y_ival)], eval_qid=[q_ival], verbose=False)
        xgb_pred = ranker.predict(x_te)

        y_all_list.append(y_te)
        lr_all_list.append(lr_pred)
        xgb_all_list.append(xgb_pred)

    y_cat = np.concatenate(y_all_list)
    return {
        "clean_grouped_auc_logreg": float(roc_auc_score(y_cat, np.concatenate(lr_all_list))),
        "clean_grouped_auc_xgb": float(roc_auc_score(y_cat, np.concatenate(xgb_all_list))),
    }


def run_atc_l1_holdout(
    protocol: str,
    queries: list[dict],
    pool_cids: list[str],
    cid_atc_l1: dict[str, set[str]],
    clusters: np.ndarray,
    matrices: dict,
    overlaps: dict,
    cfg: dict,
    seed: int = 42,
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray], dict[str, int]]:
    """
    Leave-one-ATC-L1-letter-out holdout:
    Partition queries by primary ATC-L1 letter (sorted min), and exclude any
    training query or training candidate whose ATC-L1 set contains the held-out letter.
    """
    letter_to_pos = defaultdict(list)
    for pos_i, q in enumerate(queries):
        l1_set = cid_atc_l1.get(q["q_cid"], set())
        if not l1_set:
            continue
        primary_l1 = min(l1_set)
        letter_to_pos[primary_l1].append(pos_i)

    lr_all: dict[int, np.ndarray] = {}
    xgb_all: dict[int, np.ndarray] = {}
    letter_counts = {}

    for letter in sorted(letter_to_pos.keys()):
        test_pos = letter_to_pos[letter]
        test_set = set(test_pos)
        train_pos = [
            pos_i for pos_i, q in enumerate(queries)
            if pos_i not in test_set and letter not in cid_atc_l1.get(q["q_cid"], set())
        ]
        excluded_cands = {
            i for i, cid in enumerate(pool_cids)
            if letter in cid_atc_l1.get(cid, set())
        }
        if not train_pos or not test_pos:
            continue
        letter_counts[letter] = len(test_pos)
        lr_fold, xgb_fold = fit_and_predict_fold(
            queries=queries,
            train_pos=train_pos,
            test_pos=test_pos,
            clusters=clusters,
            matrices=matrices,
            overlaps=overlaps,
            cfg=cfg,
            seed=seed,
            include_ablation=False,
            shuffle_labels=False,
            excluded_cands_extra=excluded_cands,
        )
        lr_all.update(lr_fold)
        xgb_all.update(xgb_fold)

    evaluated_pos = sorted(lr_all.keys())
    sub_queries = [queries[i] for i in evaluated_pos]
    lr_sub = {new_i: lr_all[old_i] for new_i, old_i in enumerate(evaluated_pos)}
    xgb_sub = {new_i: xgb_all[old_i] for new_i, old_i in enumerate(evaluated_pos)}
    return (
        score_queries_metrics(sub_queries, lr_sub),
        score_queries_metrics(sub_queries, xgb_sub),
        letter_counts,
        evaluated_pos,
    )


def main() -> int:
    t_start = time.time()
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    with open(CONFIG_PATH, "r", encoding="utf-8") as f:
        cfg = json.load(f)

    print("Loading read-only database and precomputing matrices...")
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

    metric_rows = []
    diff_rows = []
    holdout_rows = []
    control_rows = []

    n_boot = cfg["bootstrap_resamples"]
    boot_seed = cfg["bootstrap_seed"]
    primary_seed = cfg["primary_seed"]

    for proto in cfg["protocols"]:
        t_p = time.time()
        print(f"\n=== Protocol {proto} ===")
        queries = build_protocol_queries(
            proto, pool_cids, matrices, drug_inds, cid_atc_l3, cid_atc_l1, duplicates_of
        )
        print(f"Queries: {len(queries)}, Total pairs: {sum(q['M'] for q in queries)}, Positives: {sum(q['R'] for q in queries)}")

        baselines = compute_baseline_metrics(queries, matrices, pop_scores, seed=primary_seed)
        for b_name in ("M1", "M7", "M8"):
            metric_rows.extend(summarize_metrics(proto, b_name, primary_seed, baselines[b_name], n_boot, boot_seed))

        # 1. Headline models across seeds 42, 43, 44
        for seed in cfg["seeds"]:
            lr_qm, xgb_qm = run_grouped_cv(queries, clusters, matrices, overlaps, cfg, seed, include_ablation=False)
            metric_rows.extend(summarize_metrics(proto, "LogReg_Headline", seed, lr_qm, n_boot, boot_seed))
            metric_rows.extend(summarize_metrics(proto, "XGBRanker_Headline", seed, xgb_qm, n_boot, boot_seed))

            for m_label, qm in (("LogReg_Headline", lr_qm), ("XGBRanker_Headline", xgb_qm)):
                passed, dinfo = evaluate_success_rule(proto, qm, baselines["M7"], baselines["M8"], n_boot, boot_seed)
                for cmp_name, tup in (
                    (f"{m_label} - M7", dinfo["m7_h10"]),
                    (f"{m_label} - M8", dinfo["m8_h10"]),
                ):
                    diff_rows.append({
                        "protocol": proto,
                        "seed": seed,
                        "model": m_label,
                        "comparison": cmp_name,
                        "metric": "hit@10",
                        "mean_diff": round(tup[0], 6),
                        "ci_low": round(tup[1], 6),
                        "ci_high": round(tup[2], 6),
                        "success_rule": "PASS" if passed else "FAIL",
                    })
                for cmp_name, tup in (
                    (f"{m_label} - M7", dinfo["m7_mrr"]),
                    (f"{m_label} - M8", dinfo["m8_mrr"]),
                ):
                    diff_rows.append({
                        "protocol": proto,
                        "seed": seed,
                        "model": m_label,
                        "comparison": cmp_name,
                        "metric": "mrr",
                        "mean_diff": round(tup[0], 6),
                        "ci_low": round(tup[1], 6),
                        "ci_high": round(tup[2], 6),
                        "success_rule": "PASS" if passed else "FAIL",
                    })

        # 2. Candidate-degree ablation (may rediscover popularity) on primary seed 42
        lr_abl, xgb_abl = run_grouped_cv(queries, clusters, matrices, overlaps, cfg, primary_seed, include_ablation=True)
        metric_rows.extend(summarize_metrics(proto, "LogReg_CandDegreeAblation", primary_seed, lr_abl, n_boot, boot_seed))
        metric_rows.extend(summarize_metrics(proto, "XGBRanker_CandDegreeAblation", primary_seed, xgb_abl, n_boot, boot_seed))
        for m_label, qm in (("LogReg_CandDegreeAblation", lr_abl), ("XGBRanker_CandDegreeAblation", xgb_abl)):
            passed, dinfo = evaluate_success_rule(proto, qm, baselines["M7"], baselines["M8"], n_boot, boot_seed)
            for metric_key, m7_t, m8_t in (
                ("hit@10", dinfo["m7_h10"], dinfo["m8_h10"]),
                ("mrr", dinfo["m7_mrr"], dinfo["m8_mrr"]),
            ):
                diff_rows.append({
                    "protocol": proto,
                    "seed": primary_seed,
                    "model": m_label,
                    "comparison": f"{m_label} - M7",
                    "metric": metric_key,
                    "mean_diff": round(m7_t[0], 6),
                    "ci_low": round(m7_t[1], 6),
                    "ci_high": round(m7_t[2], 6),
                    "success_rule": "PASS" if passed else "FAIL",
                })
                diff_rows.append({
                    "protocol": proto,
                    "seed": primary_seed,
                    "model": m_label,
                    "comparison": f"{m_label} - M8",
                    "metric": metric_key,
                    "mean_diff": round(m8_t[0], 6),
                    "ci_low": round(m8_t[1], 6),
                    "ci_high": round(m8_t[2], 6),
                    "success_rule": "PASS" if passed else "FAIL",
                })

        # 3. Label-shuffle control (seed 42)
        lr_shuf, xgb_shuf = run_grouped_cv(
            queries, clusters, matrices, overlaps, cfg, primary_seed, include_ablation=False, shuffle_labels=True
        )
        for m_label, qm in (("LogReg_LabelShuffle", lr_shuf), ("XGBRanker_LabelShuffle", xgb_shuf)):
            h10_m, h10_l, h10_u = bootstrap_ci(qm["hit@10"], n_boot=n_boot, seed=boot_seed)
            mrr_m, mrr_l, mrr_u = bootstrap_ci(qm["mrr"], n_boot=n_boot, seed=boot_seed)
            rand_m = float(np.mean(qm["rand_hit10"]))
            control_rows.append({
                "protocol": proto,
                "control": "label_shuffle",
                "model": m_label,
                "hit10_mean": round(h10_m, 6),
                "hit10_ci_low": round(h10_l, 6),
                "hit10_ci_high": round(h10_u, 6),
                "mrr_mean": round(mrr_m, 6),
                "rand_hit10": round(rand_m, 6),
                "auc_clean": "",
                "auc_leaky_row": "",
            })

        # 4. Leaky-split demonstration vs clean grouped AUC (on P1_dn, P2a_dn_0.4, P3_dn)
        if proto in ("P1_dn", "P2a_dn_0.4", "P3_dn"):
            clean_auc = run_clean_sampled_auc(queries, clusters, matrices, overlaps, cfg, seed=primary_seed)
            leaky_auc = run_leaky_row_split_demo(queries, matrices, overlaps, cfg, seed=primary_seed)
            control_rows.append({
                "protocol": proto,
                "control": "leaky_row_split_demo",
                "model": "LogReg_Headline",
                "hit10_mean": "",
                "hit10_ci_low": "",
                "hit10_ci_high": "",
                "mrr_mean": "",
                "rand_hit10": "",
                "auc_clean": round(clean_auc["clean_grouped_auc_logreg"], 6),
                "auc_leaky_row": round(leaky_auc["leaky_row_auc_logreg"], 6),
            })
            control_rows.append({
                "protocol": proto,
                "control": "leaky_row_split_demo",
                "model": "XGB_LeakyVsClean",
                "hit10_mean": "",
                "hit10_ci_low": "",
                "hit10_ci_high": "",
                "mrr_mean": "",
                "rand_hit10": "",
                "auc_clean": round(clean_auc["clean_grouped_auc_xgb"], 6),
                "auc_leaky_row": round(leaky_auc["leaky_row_auc_xgb"], 6),
            })

        # 5. Leave-one-ATC-L1-letter-out holdout (P3_dn, P4, P4b)
        if proto in cfg["atc_holdout_protocols"]:
            lr_ho, xgb_ho, letter_counts, eval_pos = run_atc_l1_holdout(
                proto, queries, pool_cids, cid_atc_l1, clusters, matrices, overlaps, cfg, seed=primary_seed
            )
            b_m7_sub = {k: v[eval_pos] for k, v in baselines["M7"].items()}
            b_m8_sub = {k: v[eval_pos] for k, v in baselines["M8"].items()}
            for m_label, qm in (("LogReg_ATC_L1_Holdout", lr_ho), ("XGBRanker_ATC_L1_Holdout", xgb_ho)):
                passed, dinfo = evaluate_success_rule(proto, qm, b_m7_sub, b_m8_sub, n_boot, boot_seed)
                h10_m, h10_l, h10_u = bootstrap_ci(qm["hit@10"], n_boot=n_boot, seed=boot_seed)
                mrr_m, mrr_l, mrr_u = bootstrap_ci(qm["mrr"], n_boot=n_boot, seed=boot_seed)
                holdout_rows.append({
                    "protocol": proto,
                    "model": m_label,
                    "n_queries": len(qm["mrr"]),
                    "n_atc_l1_classes": len(letter_counts),
                    "hit10": f"{h10_m:.4f} [{h10_l:.4f}, {h10_u:.4f}]",
                    "mrr": f"{mrr_m:.4f} [{mrr_l:.4f}, {mrr_u:.4f}]",
                    "diff_m7_hit10": f"{dinfo['m7_h10'][0]:+.4f} [{dinfo['m7_h10'][1]:+.4f}, {dinfo['m7_h10'][2]:+.4f}]",
                    "diff_m7_mrr": f"{dinfo['m7_mrr'][0]:+.4f} [{dinfo['m7_mrr'][1]:+.4f}, {dinfo['m7_mrr'][2]:+.4f}]",
                    "diff_m8_hit10": f"{dinfo['m8_h10'][0]:+.4f} [{dinfo['m8_h10'][1]:+.4f}, {dinfo['m8_h10'][2]:+.4f}]",
                    "diff_m8_mrr": f"{dinfo['m8_mrr'][0]:+.4f} [{dinfo['m8_mrr'][1]:+.4f}, {dinfo['m8_mrr'][2]:+.4f}]",
                    "success_rule": "PASS" if passed else "FAIL",
                })

        print(f"Protocol {proto} done in {time.time() - t_p:.2f}s")

    # Write CSV outputs
    def write_csv(path: Path, rows: list[dict]) -> None:
        if not rows:
            return
        with open(path, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    write_csv(RESULTS_DIR / "step1_protocol_metrics.csv", metric_rows)
    write_csv(RESULTS_DIR / "step1_paired_diffs.csv", diff_rows)
    write_csv(RESULTS_DIR / "step1_atc_l1_holdout.csv", holdout_rows)
    write_csv(RESULTS_DIR / "step1_controls.csv", control_rows)

    total_runtime = time.time() - t_start

    # Write RUN_INFO.md
    run_info = f"""# Step 1 ML Re-Ranker Run Info

- **Timestamp (UTC):** {datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")}
- **Database SHA-256 (`drugrepo_oct6.db`):** `{inputs['db_sha256']}`
- **Runtime:** {total_runtime:.2f} seconds
- **Python:** {platform.python_version()} ({platform.platform()})
- **Package Versions:**
  - `numpy`: {np.__version__}
  - `pandas`: {pd.__version__}
  - `scipy`: {scipy.__version__}
  - `scikit-learn`: {sklearn.__version__}
  - `xgboost`: {xgb.__version__}
  - `rdkit`: {rdkit.__version__}
- **Seeds:** {cfg['seeds']} (primary: {primary_seed}; bootstrap seed: {boot_seed}, n_boot: {n_boot})
- **Headline Features ({len(cfg['headline_features'])}):** {", ".join(cfg['headline_features'])}
- **Candidate-Degree Ablation Extra Features ({len(cfg['ablation_extra_features'])}):** {", ".join(cfg['ablation_extra_features'])}

## Frozen Config (`experiments/ml/config.json`)

```json
{json.dumps(cfg, indent=2)}
```
"""
    with open(RUN_INFO_PATH, "w", encoding="utf-8", newline="\n") as f:
        f.write(run_info)

    print(f"\nAll Step 1 outputs written to {RESULTS_DIR} in {total_runtime:.2f}s.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
