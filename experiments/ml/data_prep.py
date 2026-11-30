"""
experiments/ml/data_prep.py

Shared read-only data loaders, feature matrix construction, duplicate-cluster
grouping, protocol query builders, and leak-free fold builders for Step 1 ML.
"""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

ROOT = Path(__file__).resolve().parent.parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.eval_engine import (
    DB_A_PATH,
    GOLD_PRIMARY_PATH,
    load_database,
    load_duplicates,
    load_gold_pairs,
    precompute_matrices,
    rand_hit_at_k,
)

ML_DIR = Path(__file__).resolve().parent
ATC_CACHE_PATH = ML_DIR / "atc_cache.json"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest().upper()


def load_atc_cache(cache_path: Path = ATC_CACHE_PATH) -> tuple[dict[str, set[str]], dict[str, set[str]]]:
    with open(cache_path, "r", encoding="utf-8") as f:
        data = json.load(f)
    l3 = {cid: set(codes) for cid, codes in data["cid_atc_l3"].items()}
    l1 = {cid: set(codes) for cid, codes in data["cid_atc_l1"].items()}
    return l3, l1


def compute_overlap_matrices(drugs: dict, pool_cids: list[str]) -> dict[str, np.ndarray]:
    """Compute |Targets(q) & Targets(c)|, |SE(q) & SE(c)|, and per-drug degree arrays."""
    n = len(pool_cids)

    all_targets = sorted({u for cid in pool_cids for u in drugs[cid]["targets"]})
    t_to_col = {u: j for j, u in enumerate(all_targets)}
    t_rows, t_cols = [], []
    n_targets = np.zeros(n, dtype=np.float32)
    for i, cid in enumerate(pool_cids):
        ts = drugs[cid]["targets"]
        n_targets[i] = float(len(ts))
        for u in ts:
            t_rows.append(i)
            t_cols.append(t_to_col[u])
    b_t = csr_matrix(
        (np.ones(len(t_rows), dtype=np.int32), (t_rows, t_cols)),
        shape=(n, len(all_targets)),
    )
    target_overlap = (b_t @ b_t.T).toarray().astype(np.float32)

    all_ses = sorted({se for cid in pool_cids for se in drugs[cid]["side_effects"]})
    se_to_col = {se: j for j, se in enumerate(all_ses)}
    se_rows, se_cols = [], []
    n_se = np.zeros(n, dtype=np.float32)
    for i, cid in enumerate(pool_cids):
        ses = drugs[cid]["side_effects"]
        n_se[i] = float(len(ses))
        for se in ses:
            se_rows.append(i)
            se_cols.append(se_to_col[se])
    b_se = csr_matrix(
        (np.ones(len(se_rows), dtype=np.int32), (se_rows, se_cols)),
        shape=(n, len(all_ses)),
    )
    se_overlap = (b_se @ b_se.T).toarray().astype(np.float32)

    return {
        "target_overlap": target_overlap,
        "se_overlap": se_overlap,
        "n_targets": n_targets,
        "n_se": n_se,
    }


def build_duplicate_clusters(pool_cids: list[str], duplicates_of: dict) -> np.ndarray:
    """Connected components over duplicate graph so duplicate clusters stay together in CV."""
    cid_to_idx = {cid: i for i, cid in enumerate(pool_cids)}
    n = len(pool_cids)
    parent = list(range(n))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb

    for cid, dups in duplicates_of.items():
        if cid not in cid_to_idx:
            continue
        i = cid_to_idx[cid]
        for dup in dups:
            if dup in cid_to_idx:
                union(i, cid_to_idx[dup])

    return np.array([find(i) for i in range(n)], dtype=np.int32)


def build_protocol_queries(
    protocol_name: str,
    pool_cids: list[str],
    matrices: dict,
    drug_inds: dict,
    cid_atc_l3: dict,
    cid_atc_l1: dict,
    duplicates_of: dict,
) -> list[dict]:
    """Mirror eval_engine.py and step14_run_p4_p4b.py query/candidate definitions."""
    cid_to_idx = matrices["cid_to_idx"]
    S = matrices["S"]
    n = len(pool_cids)

    cids_with_inds = sorted([cid for cid in pool_cids if len(drug_inds[cid]) > 0])
    cid_ind_sets = {cid: drug_inds[cid] for cid in cids_with_inds}

    pool_with_l3 = {cid for cid in pool_cids if len(cid_atc_l3.get(cid, set())) > 0}
    l3_indices = np.array([cid_to_idx[cid] for cid in sorted(pool_with_l3)], dtype=np.int32)

    pool_with_l1 = {cid for cid in pool_cids if len(cid_atc_l1.get(cid, set())) > 0}
    l1_indices = np.array([cid_to_idx[cid] for cid in sorted(pool_with_l1)], dtype=np.int32)

    queries = []
    for q_cid in cids_with_inds:
        q_idx = cid_to_idx[q_cid]
        q_inds = cid_ind_sets[q_cid]
        dups_q = duplicates_of.get(q_cid, set())

        rel_p1 = [
            c for c in cids_with_inds
            if c != q_cid and not q_inds.isdisjoint(cid_ind_sets[c])
        ]
        if not rel_p1:
            continue

        if protocol_name == "P1_dn":
            rel_cids = [c for c in rel_p1 if c not in dups_q]
            if not rel_cids:
                continue
            cand_indices = np.array(
                [i for i in range(n) if i != q_idx and pool_cids[i] not in dups_q],
                dtype=np.int32,
            )

        elif protocol_name == "P2a_dn_0.4":
            rel_cids = [
                c for c in rel_p1
                if S[q_idx, cid_to_idx[c]] <= 0.4 and c not in dups_q
            ]
            if not rel_cids:
                continue
            cand_indices = np.array(
                [i for i in range(n) if i != q_idx and pool_cids[i] not in dups_q],
                dtype=np.int32,
            )

        elif protocol_name == "P3_dn":
            if q_cid not in pool_with_l3:
                continue
            q_l3 = cid_atc_l3[q_cid]
            rel_cids = [
                c for c in rel_p1
                if c in pool_with_l3 and q_l3.isdisjoint(cid_atc_l3[c]) and c not in dups_q
            ]
            if not rel_cids:
                continue
            cand_indices = np.array(
                [i for i in l3_indices if i != q_idx and pool_cids[i] not in dups_q],
                dtype=np.int32,
            )

        elif protocol_name == "P4":
            if q_cid not in pool_with_l1:
                continue
            q_l1 = cid_atc_l1[q_cid]
            rel_cids = [
                c for c in rel_p1
                if c in pool_with_l1 and q_l1.isdisjoint(cid_atc_l1[c]) and c not in dups_q
            ]
            if not rel_cids:
                continue
            cand_indices = np.array(
                [i for i in l1_indices if i != q_idx and pool_cids[i] not in dups_q],
                dtype=np.int32,
            )

        elif protocol_name == "P4b":
            if q_cid not in pool_with_l1:
                continue
            q_l1 = cid_atc_l1[q_cid]
            rel_cids = [
                c for c in rel_p1
                if c in pool_with_l1 and q_l1.isdisjoint(cid_atc_l1[c]) and c not in dups_q
            ]
            if not rel_cids:
                continue
            cand_indices = np.array(
                [
                    i for i in l1_indices
                    if i != q_idx
                    and pool_cids[i] not in dups_q
                    and q_l1.isdisjoint(cid_atc_l1[pool_cids[i]])
                ],
                dtype=np.int32,
            )

        else:
            raise ValueError(f"Unsupported protocol: {protocol_name}")

        rel_indices = np.array([cid_to_idx[c] for c in rel_cids], dtype=np.int32)
        rel_set = set(rel_indices.tolist())
        rel_mask = np.isin(cand_indices, rel_indices)
        m_q = len(cand_indices)
        r_q = len(rel_indices)
        queries.append({
            "q_cid": q_cid,
            "q_idx": q_idx,
            "cand_indices": cand_indices,
            "rel_indices": rel_indices,
            "rel_set": rel_set,
            "rel_mask": rel_mask,
            "M": m_q,
            "R": r_q,
            "rand_hit10": rand_hit_at_k(m_q, r_q, 10),
        })

    return queries


def extract_pair_features(
    q_idx: int,
    cand_idx: np.ndarray,
    matrices: dict,
    overlaps: dict,
    include_ablation: bool = False,
) -> np.ndarray:
    """
    Build (len(cand_idx), D) float32 matrix.
    Headline features (10): S, T, E, S*T, both_have_target, both_have_se,
        |Targets(q)&Targets(c)|, |SE(q)&SE(c)|, hubness_percentile(c), penalty(c).
    Ablation extra (4): |Targets(c)|, |SE(c)|, has_target(c), has_se(c).
    """
    s_vec = matrices["S"][q_idx, cand_idx].astype(np.float32)
    t_vec = matrices["T"][q_idx, cand_idx].astype(np.float32)
    e_vec = matrices["E"][q_idx, cand_idx].astype(np.float32)
    s_x_t = s_vec * t_vec

    has_t_q = bool(matrices["has_target"][q_idx])
    has_se_q = bool(matrices["has_se"][q_idx])
    has_t_c = matrices["has_target"][cand_idx].astype(np.float32)
    has_se_c = matrices["has_se"][cand_idx].astype(np.float32)

    both_t = has_t_c if has_t_q else np.zeros_like(has_t_c)
    both_se = has_se_c if has_se_q else np.zeros_like(has_se_c)

    n_shared_t = overlaps["target_overlap"][q_idx, cand_idx]
    n_shared_se = overlaps["se_overlap"][q_idx, cand_idx]
    hub_c = matrices["hub_pcts"][cand_idx].astype(np.float32)
    pen_c = matrices["penalties"][cand_idx].astype(np.float32)

    cols = [
        s_vec,
        t_vec,
        e_vec,
        s_x_t,
        both_t,
        both_se,
        n_shared_t,
        n_shared_se,
        hub_c,
        pen_c,
    ]
    if include_ablation:
        cols.extend([
            overlaps["n_targets"][cand_idx],
            overlaps["n_se"][cand_idx],
            has_t_c,
            has_se_c,
        ])

    return np.column_stack(cols).astype(np.float32)


def load_all_inputs(expected_sha: str) -> dict:
    actual_sha = sha256_file(DB_A_PATH)
    if actual_sha != expected_sha:
        raise RuntimeError(f"DB SHA-256 mismatch: expected {expected_sha}, got {actual_sha}")

    drugs = load_database(DB_A_PATH, exclude_inorganics=True)
    pool_cids = sorted(drugs.keys())
    pool_set = set(pool_cids)
    drug_inds, _ = load_gold_pairs(GOLD_PRIMARY_PATH, pool_set)
    duplicates_of, _ = load_duplicates(pool_cids, DB_A_PATH)
    matrices = precompute_matrices(drugs, pool_cids)
    overlaps = compute_overlap_matrices(drugs, pool_cids)
    clusters = build_duplicate_clusters(pool_cids, duplicates_of)
    cid_atc_l3, cid_atc_l1 = load_atc_cache()
    pop_scores = np.array([len(drug_inds[cid]) for cid in pool_cids], dtype=np.float64)

    return {
        "db_sha256": actual_sha,
        "drugs": drugs,
        "pool_cids": pool_cids,
        "drug_inds": drug_inds,
        "duplicates_of": duplicates_of,
        "matrices": matrices,
        "overlaps": overlaps,
        "clusters": clusters,
        "cid_atc_l3": cid_atc_l3,
        "cid_atc_l1": cid_atc_l1,
        "pop_scores": pop_scores,
    }
