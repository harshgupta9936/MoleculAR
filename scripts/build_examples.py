"""
Build deterministic Drug Search and Target Search example lists (including quick chips)
from drugrepo.db and UniProt REST API (CC BY 4.0).

Usage:
    python scripts/build_examples.py [--source PATH_TO_DRUGREPO_DB]
"""

import argparse
import hashlib
import json
import shutil
import sqlite3
import sys
import urllib.error
import urllib.request
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
EXPECTED_DB_SHA256 = "D88A2333743AF2DBE859B3717764B6A645B9786CAA6F059CC9558E29C7FF0DA7"
OUTPUT_PATH = REPO_ROOT / "frontend" / "src" / "data" / "examples.json"
UNIPROT_BATCH_URL = "https://rest.uniprot.org/uniprotkb/accessions"

# Plain category mapping from drugrepo.db atc_category values
ATC_TO_CATEGORY = {
    "C09": "Cardiovascular",
    "C10": "Cardiovascular",
    "N03A": "CNS",
    "N05A": "CNS",
    "N06A": "CNS",
    "M01A": "Pain and inflammation",
    "A10": "Diabetes and metabolism",
    "G04C": "Other",
    "Other": "Other",
}

DRUG_CATEGORY_ORDER = [
    "Cardiovascular",
    "CNS",
    "Pain and inflammation",
    "Diabetes and metabolism",
    "Other",
]

# Quick chips (all verified against pipeline criteria)
QUICK_DRUG_NAMES = [
    "SILDENAFIL",
    "ASPIRIN",
    "MINOXIDIL",
    "THALIDOMIDE",
    "SIMVASTATIN",
    "CARBAMAZEPINE",
]

QUICK_TARGET_IDS = [
    "P35354",
    "P04150",
    "P14416",
    "P35367",
]

TARGET_CATEGORY_ORDER = [
    "Receptors",
    "Ion Channels",
    "Nuclear Receptors",
    "Enzymes & Transporters",
    "Bacterial Targets",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest().upper()


def classify_target(name: str) -> str:
    low = name.lower()
    if any(
        k in low
        for k in (
            "bacterial",
            "peptidoglycan",
            "ribosome",
            "ribosomal",
            "penicillin-binding",
            "carboxypeptidase dac",
            "transpeptidase",
        )
    ):
        return "Bacterial Targets"
    if any(k in low for k in ("glucocorticoid", "estrogen", "progesterone", "androgen")):
        return "Nuclear Receptors"
    if any(
        k in low
        for k in (
            "channel",
            "gaba-a",
            "gaba a",
            "gamma-aminobutyric",
            "sodium channel",
        )
    ):
        return "Ion Channels"
    if any(k in low for k in ("synthase", "cyclooxygenase", "transporter")):
        return "Enzymes & Transporters"
    return "Receptors"


def format_drug_label(name: str) -> str:
    # Preserve simple title casing while keeping hyphenated tokens readable
    return name.strip().title()


def fetch_uniprot_metadata(accessions: list[str]) -> tuple[dict[str, tuple[str | None, str | None]], str]:
    """Query rest.uniprot.org in batches for recommended protein name and primary gene symbol."""
    fetched: dict[str, tuple[str | None, str | None]] = {}
    retrieved_date = datetime.now(timezone.utc).date().isoformat()

    for idx in range(0, len(accessions), 50):
        chunk = accessions[idx : idx + 50]
        url = f"{UNIPROT_BATCH_URL}?accessions={','.join(chunk)}&format=json"
        req = urllib.request.Request(
            url,
            headers={"Accept": "application/json", "User-Agent": "MoleculAR/1.0"},
        )
        try:
            with urllib.request.urlopen(req, timeout=25) as resp:
                data = json.loads(resp.read().decode("utf-8"))
        except (urllib.error.URLError, TimeoutError, OSError, json.JSONDecodeError) as exc:
            print(f"WARNING: UniProt batch lookup failed for chunk {idx}: {exc}", file=sys.stderr)
            continue

        for entry in data.get("results", []):
            acc = str(entry.get("primaryAccession", "")).strip().upper()
            if not acc:
                continue
            pd_info = entry.get("proteinDescription", {}) or {}
            rec_name = (
                pd_info.get("recommendedName", {}).get("fullName", {}).get("value")
            )
            if not rec_name and pd_info.get("submissionNames"):
                rec_name = (
                    pd_info["submissionNames"][0].get("fullName", {}).get("value")
                )

            gene_symbol = None
            for g in entry.get("genes", []) or []:
                if g.get("geneName", {}).get("value"):
                    gene_symbol = str(g["geneName"]["value"]).strip()
                    break
                if g.get("orderedLocusNames"):
                    val = g["orderedLocusNames"][0].get("value")
                    if val:
                        gene_symbol = str(val).strip()
                        break

            if rec_name:
                rec_name = str(rec_name).strip()
            fetched[acc] = (gene_symbol, rec_name)

    return fetched, retrieved_date


def build_examples(db_path: Path) -> dict:
    if str(REPO_ROOT) not in sys.path:
        sys.path.insert(0, str(REPO_ROOT))

    from pipeline import (
        all_target_ids,
        drug_features,
        get_repurposing_candidates,
        get_target_candidates,
        resolve_chembl_id,
    )

    conn = sqlite3.connect(f"file:{db_path.as_posix()}?mode=ro", uri=True)
    cur = conn.cursor()

    cur.execute("SELECT chembl_id, atc_category FROM drugs")
    atc_by_cid = {row[0]: (row[1] or "Other") for row in cur.fetchall()}

    cur.execute(
        "SELECT uniprot_id, target_name FROM targets "
        "WHERE uniprot_id IS NOT NULL AND TRIM(uniprot_id) != ''"
    )
    uid_name_counts: dict[str, Counter] = {}
    name_uid_sets: dict[str, set[str]] = {}
    for raw_uid, raw_tname in cur.fetchall():
        uid = str(raw_uid).strip().upper()
        tname = str(raw_tname).strip() if raw_tname else ""
        if uid and tname:
            uid_name_counts.setdefault(uid, Counter())[tname] += 1
            name_uid_sets.setdefault(tname, set()).add(uid)
    conn.close()

    # ------------------------------------------------------------------
    # Drug examples (keep ALL qualifying drugs)
    # ------------------------------------------------------------------
    drugs_considered = len(drug_features)
    drugs_by_cat: dict[str, list[dict]] = {cat: [] for cat in DRUG_CATEGORY_ORDER}
    drug_by_base: dict[str, dict] = {}
    seen_drug_names = set()

    for cid in sorted(drug_features.keys()):
        feats = drug_features[cid]
        if feats.get("is_trivial", False):
            continue
        if not feats.get("targets") or not feats.get("side_effects"):
            continue

        base_name = feats.get("generic_base_name", "").strip().upper()
        if not base_name or base_name in seen_drug_names:
            continue
        if resolve_chembl_id(base_name) != cid:
            continue

        cands = get_repurposing_candidates(base_name, top_n=50)
        if len(cands) < 50 or cands[0]["score"] <= 0:
            continue

        seen_drug_names.add(base_name)
        atc_code = atc_by_cid.get(cid, "Other")
        category = ATC_TO_CATEGORY.get(atc_code, "Other")
        display_name = format_drug_label(base_name)
        item = {
            "name": display_name,
            "chembl_id": cid,
            "query": display_name,
        }
        drugs_by_cat[category].append(item)
        drug_by_base[base_name] = item

    drug_categories = []
    drugs_kept = 0
    for cat in DRUG_CATEGORY_ORDER:
        items = sorted(drugs_by_cat[cat], key=lambda x: (x["name"].lower(), x["chembl_id"]))
        if items:
            drug_categories.append({"name": cat, "items": items})
            drugs_kept += len(items)

    drug_quick = []
    for qname in QUICK_DRUG_NAMES:
        if qname not in drug_by_base:
            raise RuntimeError(f"Quick drug chip '{qname}' did not qualify under Phase 2 criteria.")
        entry = drug_by_base[qname]
        drug_quick.append({
            "label": entry["name"],
            "name": entry["name"],
            "chembl_id": entry["chembl_id"],
            "query": entry["query"],
        })

    # ------------------------------------------------------------------
    # Target examples (>= 20 candidates, UniProt recommended name + gene symbol)
    # ------------------------------------------------------------------
    targets_considered = len(all_target_ids)
    targets_eligible = []

    for uid in sorted(all_target_ids):
        cands = get_target_candidates(uid, top_n=50)
        if len(cands) < 20 or cands[0]["score"] <= 0:
            continue

        counts = uid_name_counts.get(uid)
        if not counts:
            continue

        db_best_name = min(
            counts.keys(),
            key=lambda n: (len(name_uid_sets.get(n, set())), -counts[n], -len(n), n),
        )
        targets_eligible.append({
            "id": uid,
            "db_name": db_best_name,
            "candidate_count": len(cands),
        })

    targets_eligible.sort(
        key=lambda t: (
            "70s ribosome" in t["db_name"].lower(),
            -t["candidate_count"],
            t["db_name"].lower(),
            t["id"],
        )
    )

    selected_targets = list(targets_eligible)

    # Ensure all quick targets are included
    selected_ids = {t["id"] for t in selected_targets}
    for qid in QUICK_TARGET_IDS:
        if qid not in selected_ids:
            raise RuntimeError(f"Quick target chip '{qid}' did not qualify (>= 20 candidates).")

    uniprot_map, retrieved_date = fetch_uniprot_metadata([t["id"] for t in selected_targets])

    fallback_target_ids = []
    targets_by_cat: dict[str, list[dict]] = {cat: [] for cat in TARGET_CATEGORY_ORDER}
    target_by_id: dict[str, dict] = {}
    seen_display_labels: dict[str, str] = {}
    duplicate_labels = []

    for entry in selected_targets:
        uid = entry["id"]
        gene, rec_name = uniprot_map.get(uid, (None, None))
        if rec_name:
            protein_name = rec_name
        else:
            protein_name = entry["db_name"]
            fallback_target_ids.append(uid)

        display_label = f"{gene} · {protein_name}" if gene else protein_name
        if display_label in seen_display_labels:
            duplicate_labels.append((uid, seen_display_labels[display_label], display_label))
        seen_display_labels[display_label] = uid

        cat = classify_target(f"{protein_name} {entry['db_name']}")
        item = {
            "id": uid,
            "gene": gene or "",
            "name": protein_name,
            "label": display_label,
            "query": uid,
        }
        targets_by_cat[cat].append(item)
        target_by_id[uid] = item

    if duplicate_labels:
        raise RuntimeError(f"Duplicate target display labels detected: {duplicate_labels}")

    target_categories = []
    targets_kept = 0
    for cat in TARGET_CATEGORY_ORDER:
        items = sorted(
            targets_by_cat[cat],
            key=lambda x: ((x["gene"] or x["id"]).lower(), x["name"].lower(), x["id"]),
        )
        if items:
            target_categories.append({"name": cat, "items": items})
            targets_kept += len(items)

    target_quick = []
    for qid in QUICK_TARGET_IDS:
        entry = target_by_id[qid]
        short_label = f"{entry['id']} ({entry['gene']})" if entry["gene"] else entry["id"]
        target_quick.append({
            "id": entry["id"],
            "gene": entry["gene"],
            "name": entry["name"],
            "label": short_label,
            "query": entry["query"],
        })

    print(
        f"Drugs: considered={drugs_considered}, eligible(pool+targets+se+>=50cands+score>0)={drugs_kept}, kept={drugs_kept}"
    )
    print(
        f"Targets: considered={targets_considered}, eligible(>=20cands)={len(targets_eligible)}, kept={targets_kept}"
    )
    print(f"UniProt fallback IDs: {fallback_target_ids}")

    return {
        "metadata": {
            "target_names_source": "UniProt (CC BY 4.0)",
            "target_names_retrieved_at": retrieved_date,
            "drug_grouping_source": "drugrepo.db atc_category",
            "fallback_target_ids": sorted(fallback_target_ids),
        },
        "drug": {
            "quick": drug_quick,
            "categories": drug_categories,
        },
        "target": {
            "quick": target_quick,
            "categories": target_categories,
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Build frontend/src/data/examples.json from drugrepo.db")
    parser.add_argument(
        "--source",
        type=Path,
        default=None,
        help="Optional path to read-only drugrepo.db to copy temporarily if not present in repo root.",
    )
    args = parser.parse_args()

    local_db = REPO_ROOT / "drugrepo.db"
    copied_temporarily = False

    try:
        if not local_db.exists():
            if args.source is None or not args.source.exists():
                print(
                    f"ERROR: {local_db} not found. Provide --source path to drugrepo.db.",
                    file=sys.stderr,
                )
                return 1
            shutil.copy2(args.source, local_db)
            copied_temporarily = True

        actual_sha = sha256_file(local_db)
        if actual_sha != EXPECTED_DB_SHA256:
            print(
                f"ERROR: SHA-256 mismatch for {local_db}: expected {EXPECTED_DB_SHA256}, got {actual_sha}",
                file=sys.stderr,
            )
            return 1

        payload = build_examples(local_db)
        OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
        with open(OUTPUT_PATH, "w", encoding="utf-8", newline="\n") as f:
            json.dump(payload, f, indent=2, ensure_ascii=False)
            f.write("\n")

        print(f"Wrote {OUTPUT_PATH}")
        return 0
    finally:
        if copied_temporarily and local_db.exists():
            local_db.unlink()


if __name__ == "__main__":
    raise SystemExit(main())
