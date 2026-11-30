"""
experiments/ml/cache_atc.py

Fetches and caches DrugCentral ATC level-3 and level-1 mappings for the
2,192 primary pool drugs into experiments/ml/atc_cache.json without modifying
experiments/eval_engine.py or drugrepo_oct6.db.
"""

import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT))

from experiments.eval_engine import DB_A_PATH, load_atc_l3, load_database
from experiments.step11_p4_protocol import load_atc_level1

EXPECTED_DB_SHA256 = "D88A2333743AF2DBE859B3717764B6A645B9786CAA6F059CC9558E29C7FF0DA7"
CACHE_PATH = Path(__file__).resolve().parent / "atc_cache.json"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest().upper()


def main() -> int:
    actual_sha = sha256_file(DB_A_PATH)
    if actual_sha != EXPECTED_DB_SHA256:
        raise RuntimeError(f"DB SHA-256 mismatch: expected {EXPECTED_DB_SHA256}, got {actual_sha}")

    drugs = load_database(DB_A_PATH, exclude_inorganics=True)
    pool_cids = set(drugs.keys())

    cid_atc_l3 = load_atc_l3(pool_cids)
    cid_atc_l1, cid_atc_full = load_atc_level1(pool_cids)

    payload = {
        "db_sha256": actual_sha,
        "n_pool": len(pool_cids),
        "n_with_l3": sum(1 for v in cid_atc_l3.values() if v),
        "n_with_l1": sum(1 for v in cid_atc_l1.values() if v),
        "cid_atc_l3": {cid: sorted(codes) for cid, codes in sorted(cid_atc_l3.items()) if codes},
        "cid_atc_l1": {cid: sorted(codes) for cid, codes in sorted(cid_atc_l1.items()) if codes},
        "cid_atc_full": {cid: sorted(codes) for cid, codes in sorted(cid_atc_full.items()) if codes},
    }

    with open(CACHE_PATH, "w", encoding="utf-8", newline="\n") as f:
        json.dump(payload, f, indent=2, sort_keys=True)
        f.write("\n")

    print(
        f"Cached ATC mappings to {CACHE_PATH} "
        f"(L3={payload['n_with_l3']}, L1={payload['n_with_l1']})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
