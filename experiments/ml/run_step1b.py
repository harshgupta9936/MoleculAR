"""
experiments/ml/run_step1b.py

Step 1b leakage & stability check:
1. Hub-free headline (8 pairwise features) vs Hub-included (candidate-ID risk, 10 features)
   across P1-dn, P2a-dn (0.4), P3-dn, P4, P4b and seeds 42, 43, 44.
2. Identity-memorisation test on P4 & P4b: XGBRanker with hub-free + fixed random per-candidate float.
3. 20-seed within-query label-shuffle control for both LogReg and XGBRanker (+ LogReg |coef|
   and P1-dn tie/split diagnostic).
4. Complete leave-one-ATC-L1-letter-out holdout with paired bootstrap CIs vs M7 & M8
   for both models and both variants.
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
from sklearn.model_selection import StratifiedGroupKFold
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
CONFIG_PATH = ML_DIR / "config_step1b.json"
RESULTS_DIR = ML_DIR / "results"
RUN_INFO_PATH = ML_DIR / "RUN_INFO_STEP1B.md"

HUB_FREE_IDX = [0, 1, 2, 3, 4, 5, 6, 7]
HUB_INCL_IDX = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9]
RAND_ID_IDX = [0, 1, 2, 3, 4, 5, 6, 7, 10]


def make_r_strata(queries: list[dict]) -> np.ndarray:
    r_vals = np.array([q["R"] for q in queries], dtype=np.int32)
    qs = np.quantile(r_vals, [0.25, 0.5, 0.75])
    return np.searchsorted(qs, r_vals, side="right")


def extract_11_features(
    q_idx: int,
    cand_idx: np.ndarray,
    matrices: dict,
    overlaps: dict,
    rand_cand_vec: np.ndarray,
) -> np.ndarray:
    """
    Cols 0..7: S, T, E, S*T, both_have_target, both_have_se, n_shared_targets, n_shared_se
    Cols 8..9: hubness_percentile_c, penalty_c
    Col 10:    rand_cand_id (seeded fixed float per candidate)
    """
    base10 = extract_pair_features(q_idx, cand_idx, matrices, overlaps, include_ablation=False)
    rc = rand_cand_vec[cand_idx].reshape(-1, 1)
    return np.hstack([base10, rc]).astype(np.float32)


def build_train_samples_11(
    queries: list[dict],
    train_pos_indices: list[int],
    excluded_clusters: set[int],
    clusters: np.ndarray,
    matrices: dict,
    overlaps: dict,
    rand_cand_vec: np.ndarray,
    neg_per_query: int,
    seed: int,
    excluded_cands_extra: set[int] | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    max_cluster = int(np.max(clusters)) + 1
    allowed_cluster = np.ones(max_cluster, dtype=bool)
    for c_id in excluded_clusters:
        allowed_cluster[c_id] = False

    allowed_cand = None
    if excluded_cands_extra:
        allowed_cand = np.ones(len(clusters), dtype=bool)
        for c_idx in excluded_cands_extra:
            allowed_cand[c_idx] = False

    x_parts, y_parts, qid_parts = [], [], []
    for pos_idx in train_pos_indices:
        q = queries[pos_idx]
        q_idx = q["q_idx"]
        cands = q["cand_indices"]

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

        x_parts.append(extract_11_features(q_idx, chosen, matrices, overlaps, rand_cand_vec))
        y_parts.append(labels)
        qid_parts.append(np.full(len(chosen), q_idx, dtype=np.int32))

    if not x_parts:
        return np.empty((0, 11), dtype=np.float32), np.empty(0, dtype=np.float32), np.empty(0, dtype=np.int32)

    x_all = np.vstack(x_parts)
    y_all = np.concatenate(y_parts)
    qid_all = np.concatenate(qid_parts)
    qid_order = np.argsort(qid_all, kind="stable")
    return x_all[qid_order], y_all[qid_order], qid_all[qid_order]


def prepare_folds_11(
    queries: list[dict],
    clusters: np.ndarray,
    matrices: dict,
    overlaps: dict,
    rand_cand_vec: np.ndarray,
    cfg: dict,
    seed: int,
) -> list[dict]:
    """Prebuild 5 outer CV folds (train, inner-train, inner-val) once per (protocol, seed)."""
    n_q = len(queries)
    strata = make_r_strata(queries)
    q_clusters = np.array([int(clusters[q["q_idx"]]) for q in queries], dtype=np.int32)
    sgkf = StratifiedGroupKFold(n_splits=cfg["n_folds"], shuffle=True, random_state=seed)

    folds = []
    for tr_idx, te_idx in sgkf.split(np.zeros(n_q), strata, groups=q_clusters):
        train_pos = tr_idx.tolist()
        test_pos = te_idx.tolist()
        test_clusters = {int(clusters[queries[i]["q_idx"]]) for i in test_pos}

        x_tr, y_tr, qid_tr = build_train_samples_11(
            queries, train_pos, test_clusters, clusters, matrices, overlaps,
            rand_cand_vec, cfg["negatives_per_query"], seed,
        )

        tr_strata = make_r_strata([queries[i] for i in train_pos])
        tr_clusters = np.array([int(clusters[queries[i]["q_idx"]]) for i in train_pos], dtype=np.int32)
        in_sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=seed)
        in_tr_l, in_val_l = next(in_sgkf.split(np.zeros(len(train_pos)), tr_strata, groups=tr_clusters))
        in_tr_pos = [train_pos[k] for k in in_tr_l]
        in_val_pos = [train_pos[k] for k in in_val_l]
        in_val_clusters = test_clusters | {int(clusters[queries[i]["q_idx"]]) for i in in_val_pos}

        x_itr, y_itr, qid_itr = build_train_samples_11(
            queries, in_tr_pos, in_val_clusters, clusters, matrices, overlaps,
            rand_cand_vec, cfg["negatives_per_query"], seed,
        )
        x_ival, y_ival, qid_ival = build_train_samples_11(
            queries, in_val_pos, test_clusters, clusters, matrices, overlaps,
            rand_cand_vec, cfg["negatives_per_query"], seed,
        )

        folds.append({
            "test_pos": test_pos,
            "x_tr": x_tr,
            "y_tr": y_tr,
            "qid_tr": qid_tr,
            "x_itr": x_itr,
            "y_itr": y_itr,
            "qid_itr": qid_itr,
            "x_ival": x_ival,
            "y_ival": y_ival,
            "qid_ival": qid_ival,
        })
    return folds


def fit_logreg(x_tr: np.ndarray, y_tr: np.ndarray, cfg: dict, seed: int) -> tuple[StandardScaler, LogisticRegression]:
    scaler = StandardScaler()
    x_tr_s = scaler.fit_transform(x_tr)
    lr = LogisticRegression(
        C=cfg["logreg"]["C"],
        solver=cfg["logreg"]["solver"],
        max_iter=cfg["logreg"]["max_iter"],
        random_state=seed,
    )
    lr.fit(x_tr_s, y_tr)
    return scaler, lr


def fit_xgbranker(
    x_itr: np.ndarray,
    y_itr: np.ndarray,
    qid_itr: np.ndarray,
    x_ival: np.ndarray,
    y_ival: np.ndarray,
    qid_ival: np.ndarray,
    cfg: dict,
    seed: int,
) -> xgb.XGBRanker:
    ranker = xgb.XGBRanker(**cfg["xgb_ranker"], random_state=seed)
    ranker.fit(
        x_itr,
        y_itr,
        qid=qid_itr,
        eval_set=[(x_ival, y_ival)],
        eval_qid=[qid_ival],
        verbose=False,
    )
    return ranker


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
        "beats_m7": beats_m7,
        "beats_m8": beats_m8,
    }


def permute_within_qid(y: np.ndarray, qid: np.ndarray, rng: np.random.RandomState) -> np.ndarray:
    """Permute labels strictly within each query group so LogReg & XGBRanker see identical shuffled data."""
    y_out = y.copy()
    # qid is sorted ascending
    _, start_idx, counts = np.unique(qid, return_index=True, return_counts=True)
    for start, cnt in zip(start_idx, counts):
        y_out[start : start + cnt] = rng.permutation(y_out[start : start + cnt])
    return y_out


def run_atc_l1_holdout_both_variants(
    queries: list[dict],
    pool_cids: list[str],
    cid_atc_l1: dict[str, set[str]],
    clusters: np.ndarray,
    matrices: dict,
    overlaps: dict,
    rand_cand_vec: np.ndarray,
    cfg: dict,
    seed: int = 42,
) -> dict[str, tuple[dict[str, np.ndarray], list[int], int]]:
    letter_to_pos = defaultdict(list)
    for pos_i, q in enumerate(queries):
        l1_set = cid_atc_l1.get(q["q_cid"], set())
        if l1_set:
            letter_to_pos[min(l1_set)].append(pos_i)

    preds = {
        ("LogReg", "hub_free"): {},
        ("XGBRanker", "hub_free"): {},
        ("LogReg", "hub_included"): {},
        ("XGBRanker", "hub_included"): {},
    }
    n_classes = len(letter_to_pos)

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
        test_clusters = {int(clusters[queries[i]["q_idx"]]) for i in test_pos}

        x_tr, y_tr, _ = build_train_samples_11(
            queries, train_pos, test_clusters, clusters, matrices, overlaps,
            rand_cand_vec, cfg["negatives_per_query"], seed, excluded_cands_extra=excluded_cands,
        )

        tr_strata = make_r_strata([queries[i] for i in train_pos])
        tr_clusters = np.array([int(clusters[queries[i]["q_idx"]]) for i in train_pos], dtype=np.int32)
        in_sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=seed)
        in_tr_l, in_val_l = next(in_sgkf.split(np.zeros(len(train_pos)), tr_strata, groups=tr_clusters))
        in_tr_pos = [train_pos[k] for k in in_tr_l]
        in_val_pos = [train_pos[k] for k in in_val_l]
        in_val_clusters = test_clusters | {int(clusters[queries[i]["q_idx"]]) for i in in_val_pos}

        x_itr, y_itr, qid_itr = build_train_samples_11(
            queries, in_tr_pos, in_val_clusters, clusters, matrices, overlaps,
            rand_cand_vec, cfg["negatives_per_query"], seed, excluded_cands_extra=excluded_cands,
        )
        x_ival, y_ival, qid_ival = build_train_samples_11(
            queries, in_val_pos, test_clusters, clusters, matrices, overlaps,
            rand_cand_vec, cfg["negatives_per_query"], seed, excluded_cands_extra=excluded_cands,
        )

        # Build test matrices once per test query in this ATC holdout fold
        x_te_map = {
            pos_i: extract_11_features(
                queries[pos_i]["q_idx"], queries[pos_i]["cand_indices"], matrices, overlaps, rand_cand_vec
            )
            for pos_i in test_pos
        }

        for v_name, cols in (("hub_free", HUB_FREE_IDX), ("hub_included", HUB_INCL_IDX)):
            scaler, lr = fit_logreg(x_tr[:, cols], y_tr, cfg, seed)
            ranker = fit_xgbranker(
                x_itr[:, cols], y_itr, qid_itr, x_ival[:, cols], y_ival, qid_ival, cfg, seed
            )
            for pos_i in test_pos:
                x_te_sub = x_te_map[pos_i][:, cols]
                preds[("LogReg", v_name)][pos_i] = lr.predict_proba(scaler.transform(x_te_sub))[:, 1]
                preds[("XGBRanker", v_name)][pos_i] = ranker.predict(x_te_sub)

    out = {}
    for key, pdict in preds.items():
        eval_pos = sorted(pdict.keys())
        sub_qs = [queries[i] for i in eval_pos]
        sub_p = {new_i: pdict[old_i] for new_i, old_i in enumerate(eval_pos)}
        out[key] = (score_queries_metrics(sub_qs, sub_p), eval_pos, n_classes)
    return out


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

    # Fixed per-candidate seeded random Uniform(0, 1) feature for identity-memorisation test
    rand_cand_vec = np.random.RandomState(cfg["rand_cand_seed"]).uniform(0.0, 1.0, size=len(pool_cids)).astype(np.float32)

    n_boot = cfg["bootstrap_resamples"]
    boot_seed = cfg["bootstrap_seed"]
    primary_seed = cfg["primary_seed"]

    per_seed_rows = []
    summary_paired_rows = []
    atc_holdout_rows = []
    shuffle_rows = []
    p1_diag_info = {}

    for proto in cfg["protocols"]:
        t_p = time.time()
        p2a_note = "threshold-defined; not counted toward conclusions" if proto == "P2a_dn_0.4" else ""
        print(f"\n=== Protocol {proto} ===")
        queries = build_protocol_queries(
            proto, pool_cids, matrices, drug_inds, cid_atc_l3, cid_atc_l1, duplicates_of
        )
        baselines = compute_baseline_metrics(queries, matrices, pop_scores, seed=primary_seed)

        # Precompute test 11-feature matrices once per protocol so all seeds/variants/shuffles share them
        x_te_all = [
            extract_11_features(q["q_idx"], q["cand_indices"], matrices, overlaps, rand_cand_vec)
            for q in queries
        ]

        variants = [
            ("hub_free_headline", HUB_FREE_IDX, ("LogReg", "XGBRanker")),
            ("hub_included (candidate-ID risk)", HUB_INCL_IDX, ("LogReg", "XGBRanker")),
        ]
        if proto in ("P4", "P4b"):
            variants.append(("identity_mem_rand_cand_id", RAND_ID_IDX, ("XGBRanker",)))

        # Store per-(model, variant, seed) metrics for cross-seed summary & seed 42 paired bootstrap
        seed_metrics = {}
        seed42_folds = None

        for seed in cfg["seeds"]:
            folds = prepare_folds_11(queries, clusters, matrices, overlaps, rand_cand_vec, cfg, seed)
            if seed == primary_seed:
                seed42_folds = folds

            for v_label, cols, models_to_run in variants:
                lr_preds, xgb_preds = {}, {}
                for fold in folds:
                    if "LogReg" in models_to_run:
                        scaler, lr = fit_logreg(fold["x_tr"][:, cols], fold["y_tr"], cfg, seed)
                    if "XGBRanker" in models_to_run:
                        ranker = fit_xgbranker(
                            fold["x_itr"][:, cols], fold["y_itr"], fold["qid_itr"],
                            fold["x_ival"][:, cols], fold["y_ival"], fold["qid_ival"],
                            cfg, seed,
                        )
                    for pos_i in fold["test_pos"]:
                        x_sub = x_te_all[pos_i][:, cols]
                        if "LogReg" in models_to_run:
                            lr_preds[pos_i] = lr.predict_proba(scaler.transform(x_sub))[:, 1]
                        if "XGBRanker" in models_to_run:
                            xgb_preds[pos_i] = ranker.predict(x_sub)

                for m_name, pdict in (("LogReg", lr_preds), ("XGBRanker", xgb_preds)):
                    if m_name not in models_to_run:
                        continue
                    qm = score_queries_metrics(queries, pdict)
                    passed, dinfo = evaluate_success_rule(proto, qm, baselines["M7"], baselines["M8"], n_boot, boot_seed)
                    seed_metrics[(m_name, v_label, seed)] = (qm, passed, dinfo)
                    per_seed_rows.append({
                        "protocol": proto,
                        "note": p2a_note,
                        "model": m_name,
                        "variant": v_label,
                        "seed": seed,
                        "n_queries": len(queries),
                        "hit10": round(float(np.mean(qm["hit@10"])), 6),
                        "mrr": round(float(np.mean(qm["mrr"])), 6),
                        "diff_m7_hit10": round(dinfo["m7_h10"][0], 6),
                        "diff_m7_mrr": round(dinfo["m7_mrr"][0], 6),
                        "diff_m8_hit10": round(dinfo["m8_h10"][0], 6),
                        "diff_m8_mrr": round(dinfo["m8_mrr"][0], 6),
                        "success_rule": "PASS" if passed else "FAIL",
                    })

        # Baseline rows + Seed 42 summary with full 95% CIs
        for b_name in ("M1", "M7", "M8"):
            qm_b = baselines[b_name]
            h10_m, h10_l, h10_u = bootstrap_ci(qm_b["hit@10"], n_boot=n_boot, seed=boot_seed)
            mrr_m, mrr_l, mrr_u = bootstrap_ci(qm_b["mrr"], n_boot=n_boot, seed=boot_seed)
            summary_paired_rows.append({
                "protocol": proto,
                "note": p2a_note,
                "model": b_name,
                "variant": "baseline",
                "n_queries": len(queries),
                "hit10_ci": f"{h10_m:.4f} [{h10_l:.4f}, {h10_u:.4f}]",
                "mrr_ci": f"{mrr_m:.4f} [{mrr_l:.4f}, {mrr_u:.4f}]",
                "diff_m7_hit10": "",
                "diff_m7_mrr": "",
                "diff_m8_hit10": "",
                "diff_m8_mrr": "",
                "seeds_passed": "",
                "success_rule": "",
            })

        for v_label, _, models_to_run in variants:
            for m_name in models_to_run:
                qm42, pass42, d42 = seed_metrics[(m_name, v_label, primary_seed)]
                h10_m, h10_l, h10_u = bootstrap_ci(qm42["hit@10"], n_boot=n_boot, seed=boot_seed)
                mrr_m, mrr_l, mrr_u = bootstrap_ci(qm42["mrr"], n_boot=n_boot, seed=boot_seed)
                n_pass = sum(1 for s in cfg["seeds"] if seed_metrics[(m_name, v_label, s)][1])
                summary_paired_rows.append({
                    "protocol": proto,
                    "note": p2a_note,
                    "model": m_name,
                    "variant": v_label,
                    "n_queries": len(queries),
                    "hit10_ci": f"{h10_m:.4f} [{h10_l:.4f}, {h10_u:.4f}]",
                    "mrr_ci": f"{mrr_m:.4f} [{mrr_l:.4f}, {mrr_u:.4f}]",
                    "diff_m7_hit10": f"{d42['m7_h10'][0]:+.4f} [{d42['m7_h10'][1]:+.4f}, {d42['m7_h10'][2]:+.4f}]",
                    "diff_m7_mrr": f"{d42['m7_mrr'][0]:+.4f} [{d42['m7_mrr'][1]:+.4f}, {d42['m7_mrr'][2]:+.4f}]",
                    "diff_m8_hit10": f"{d42['m8_h10'][0]:+.4f} [{d42['m8_h10'][1]:+.4f}, {d42['m8_h10'][2]:+.4f}]",
                    "diff_m8_mrr": f"{d42['m8_mrr'][0]:+.4f} [{d42['m8_mrr'][1]:+.4f}, {d42['m8_mrr'][2]:+.4f}]",
                    "seeds_passed": f"{n_pass}/3",
                    "success_rule": "PASS" if pass42 else "FAIL",
                })

        # 20-seed within-query label-shuffle control (hub-free headline)
        shuf_h10 = {"LogReg": [], "XGBRanker": []}
        shuf_mrr = {"LogReg": [], "XGBRanker": []}
        lr_abs_coefs = []
        xgb_best_iters = []
        xgb_tie_fracs = []

        for shuf_seed in cfg["shuffle_seeds"]:
            lr_preds_s, xgb_preds_s = {}, {}
            for f_idx, fold in enumerate(seed42_folds):
                rng_s = np.random.RandomState(shuf_seed * 100003 + f_idx)
                y_tr_s = permute_within_qid(fold["y_tr"], fold["qid_tr"], rng_s)
                y_itr_s = permute_within_qid(fold["y_itr"], fold["qid_itr"], rng_s)
                y_ival_s = permute_within_qid(fold["y_ival"], fold["qid_ival"], rng_s)

                scaler, lr = fit_logreg(fold["x_tr"][:, HUB_FREE_IDX], y_tr_s, cfg, primary_seed)
                lr_abs_coefs.append(np.abs(lr.coef_[0]))

                ranker = fit_xgbranker(
                    fold["x_itr"][:, HUB_FREE_IDX], y_itr_s, fold["qid_itr"],
                    fold["x_ival"][:, HUB_FREE_IDX], y_ival_s, fold["qid_ival"],
                    cfg, primary_seed,
                )
                if proto == "P1_dn" and shuf_seed == 0:
                    xgb_best_iters.append(int(getattr(ranker, "best_iteration", -1)))

                for pos_i in fold["test_pos"]:
                    x_sub = x_te_all[pos_i][:, HUB_FREE_IDX]
                    lr_preds_s[pos_i] = lr.predict_proba(scaler.transform(x_sub))[:, 1]
                    xgb_score = ranker.predict(x_sub)
                    xgb_preds_s[pos_i] = xgb_score
                    if proto == "P1_dn" and shuf_seed == 0:
                        n_uniq = len(np.unique(xgb_score))
                        xgb_tie_fracs.append(1.0 - (n_uniq / len(xgb_score)))

            qm_lr_s = score_queries_metrics(queries, lr_preds_s)
            qm_xgb_s = score_queries_metrics(queries, xgb_preds_s)
            shuf_h10["LogReg"].append(float(np.mean(qm_lr_s["hit@10"])))
            shuf_mrr["LogReg"].append(float(np.mean(qm_lr_s["mrr"])))
            shuf_h10["XGBRanker"].append(float(np.mean(qm_xgb_s["hit@10"])))
            shuf_mrr["XGBRanker"].append(float(np.mean(qm_xgb_s["mrr"])))

        if proto == "P1_dn":
            p1_diag_info = {
                "xgb_shuffle_seed0_best_iterations": xgb_best_iters,
                "xgb_shuffle_seed0_mean_tie_fraction": float(np.mean(xgb_tie_fracs)) if xgb_tie_fracs else 0.0,
                "xgb_shuffle_seed0_hit10": shuf_h10["XGBRanker"][0],
                "xgb_shuffle_20seed_mean_hit10": float(np.mean(shuf_h10["XGBRanker"])),
                "xgb_shuffle_20seed_std_hit10": float(np.std(shuf_h10["XGBRanker"])),
            }

        m1_h10 = float(np.mean(baselines["M1"]["hit@10"]))
        m1_mrr = float(np.mean(baselines["M1"]["mrr"]))
        mean_abs_coef_vec = np.mean(lr_abs_coefs, axis=0)

        for m_name in ("LogReg", "XGBRanker"):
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
                "lr_mean_abs_coef_overall": round(float(np.mean(mean_abs_coef_vec)), 6) if m_name == "LogReg" else "",
                "lr_max_abs_coef_feature_mean": round(float(np.max(mean_abs_coef_vec)), 6) if m_name == "LogReg" else "",
                "lr_abs_coefs_by_feature": json.dumps(
                    {fn: round(float(val), 6) for fn, val in zip(cfg["hub_free_features"], mean_abs_coef_vec)}
                ) if m_name == "LogReg" else "",
            })

        # Leave-one-ATC-L1-out holdout for P3_dn, P4, P4b (both models x both variants)
        if proto in cfg["atc_holdout_protocols"]:
            ho_results = run_atc_l1_holdout_both_variants(
                queries, pool_cids, cid_atc_l1, clusters, matrices, overlaps, rand_cand_vec, cfg, seed=primary_seed
            )
            for (m_name, v_short), (qm_ho, eval_pos, n_cls) in ho_results.items():
                v_label = "hub_free_headline" if v_short == "hub_free" else "hub_included (candidate-ID risk)"
                b_m7 = {k: v[eval_pos] for k, v in baselines["M7"].items()}
                b_m8 = {k: v[eval_pos] for k, v in baselines["M8"].items()}
                passed, d_ho = evaluate_success_rule(proto, qm_ho, b_m7, b_m8, n_boot, boot_seed)
                h10_m, h10_l, h10_u = bootstrap_ci(qm_ho["hit@10"], n_boot=n_boot, seed=boot_seed)
                mrr_m, mrr_l, mrr_u = bootstrap_ci(qm_ho["mrr"], n_boot=n_boot, seed=boot_seed)
                atc_holdout_rows.append({
                    "protocol": proto,
                    "model": m_name,
                    "variant": v_label,
                    "n_queries": len(eval_pos),
                    "n_atc_l1_classes": n_cls,
                    "hit10_ci": f"{h10_m:.4f} [{h10_l:.4f}, {h10_u:.4f}]",
                    "mrr_ci": f"{mrr_m:.4f} [{mrr_l:.4f}, {mrr_u:.4f}]",
                    "diff_m7_hit10": f"{d_ho['m7_h10'][0]:+.4f} [{d_ho['m7_h10'][1]:+.4f}, {d_ho['m7_h10'][2]:+.4f}]",
                    "diff_m7_mrr": f"{d_ho['m7_mrr'][0]:+.4f} [{d_ho['m7_mrr'][1]:+.4f}, {d_ho['m7_mrr'][2]:+.4f}]",
                    "diff_m8_hit10": f"{d_ho['m8_h10'][0]:+.4f} [{d_ho['m8_h10'][1]:+.4f}, {d_ho['m8_h10'][2]:+.4f}]",
                    "diff_m8_mrr": f"{d_ho['m8_mrr'][0]:+.4f} [{d_ho['m8_mrr'][1]:+.4f}, {d_ho['m8_mrr'][2]:+.4f}]",
                    "success_rule": "PASS" if passed else "FAIL",
                })

        print(f"Protocol {proto} done in {time.time() - t_p:.2f}s")

    def write_csv(path: Path, rows: list[dict]) -> None:
        if not rows:
            return
        with open(path, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    write_csv(RESULTS_DIR / "step1b_per_seed.csv", per_seed_rows)
    write_csv(RESULTS_DIR / "step1b_summary_paired.csv", summary_paired_rows)
    write_csv(RESULTS_DIR / "step1b_atc_l1_holdout.csv", atc_holdout_rows)
    write_csv(RESULTS_DIR / "step1b_label_shuffle_20seeds.csv", shuffle_rows)

    with open(RESULTS_DIR / "step1b_shuffle_diagnostic.json", "w", encoding="utf-8", newline="\n") as f:
        json.dump(p1_diag_info, f, indent=2)
        f.write("\n")

    total_runtime = time.time() - t_start
    run_info = f"""# Step 1b Leakage Check Run Info

- **Timestamp (UTC):** {datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")}
- **Database SHA-256 (`drugrepo_oct6.db`):** `{inputs['db_sha256']}`
- **Runtime:** {total_runtime:.2f} seconds
- **Python:** {platform.python_version()} ({platform.platform()})
- **Packages:** numpy={np.__version__}, pandas={pd.__version__}, scipy={scipy.__version__}, scikit-learn={sklearn.__version__}, xgboost={xgb.__version__}, rdkit={rdkit.__version__}
- **Seeds:** {cfg['seeds']} (primary: {primary_seed}; shuffle_seeds: 20 seeds 0..19; rand_cand_seed: {cfg['rand_cand_seed']})
- **Hub-free headline features (8):** {", ".join(cfg['hub_free_features'])}
- **Hub-included (candidate-ID risk) features (10):** {", ".join(cfg['hub_included_features'])}
- **Identity-memorisation test features (9):** {", ".join(cfg['rand_cand_id_features'])}
"""
    with open(RUN_INFO_PATH, "w", encoding="utf-8", newline="\n") as f:
        f.write(run_info)

    print(f"\nAll Step 1b outputs written to {RESULTS_DIR} in {total_runtime:.2f}s.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
