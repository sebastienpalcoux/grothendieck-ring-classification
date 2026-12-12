#!/usr/bin/env python3
"""Move the two withdrawn rank-seven models to their permanent exclusion profiles.

Run after finalizing the rank-seven ledger and the all-rank summary. The detailed
profiles and their tensor downloads retain the proof basis, which differs from
the source basis. This script also checks the map in the corrected ledger.
"""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

SITE = Path(__file__).resolve().parent
ROOT = SITE.parent
DATA = SITE / "dist/data"
LEDGER = "supplements/rank7/output/rank7_ledger.json"
PROOF = "manuscripts/rank7/papers/inversion_orbifold_model.tex"
CASES = {"R7_4_35": "Klein four group", "R7_4_2665": "cyclic group of order four"}


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_basis(record, decision):
    rid = record["id"]
    p = decision["certificate"]["basis_permutation_proof_to_census"]
    tensor = record["fusion_tensor"]
    if sorted(p) != list(range(7)) or p[0] != 0 or any(
            tensor[i][j][k] != decision["tensor"][p[i]][p[j]][p[k]]
            for i, j, k in product(range(7), repeat=3)):
        raise ValueError("Rank-seven profile basis map failed for " + rid)
    if decision["id"] != rid or decision["status"] != "excluded" or (
            decision["criterion"] != "twist_order_obstruction" or
            decision["certificate"]["scope"] != "general_complex" or
            decision["certificate"]["proof"] != PROOF):
        raise ValueError("Unexpected rank-seven decision for " + rid)


def profile(old, decision):
    from build_cases import CONVENTION, GITHUB, HASH_CONVENTION, NUMERIC_ENCODING_NOTE
    check_basis(old, decision)
    rid = old["id"]
    proof = {"label": "Rank-seven manuscript · twist-order obstruction",
             "path": PROOF, "url": f"{GITHUB}/blob/main/{PROOF}", "sha256": digest(ROOT / PROOF)}
    summary = (f"The invertible objects form the {CASES[rid]}. "
               "The proposed quotient action fixes the generator, so the inversion construction fails. "
               "Independently, the indicator identities and the possible twist orders in the Drinfeld "
               "center are incompatible. This excludes every complex fusion category with these rules.")
    scope = {
        "general_status": "excluded",
        "level_status": dict.fromkeys(decision["existence"], "excluded"),
        "strongest_excluded": "general",
        "same_category_implications": [], "existence_implications": [],
        "audit_sources": [proof],
        "notes": ["The correction of 13 December 2026 withdraws the former realization claim. "
                  "The proof starts with an arbitrary complex fusion category."],
        "record_scope_note": "The tensor comparison checks all 343 coefficients. The manuscript gives the categorical proof.",
        "braided": {"status": "excluded", "explanation": "The exclusion applies with or without a braiding.",
                    "sources": [proof]},
    }
    return {
        "id": rid, "rank": 7, "multiplicity": 4, "status": "excluded",
        "summary": summary, "categorification_scope": scope, "existence": "excluded",
        "criterion": decision["criterion"], "fusion_tensor": old["fusion_tensor"],
        "tensor_sha256": old["tensor_sha256"], "basis": old["basis"], "unit_index": 0,
        "source": {"ledger": LEDGER, "source_line": decision["source_line"],
                   "basis_permutation_profile_to_ledger": decision["certificate"]["basis_permutation_proof_to_census"],
                   "proof_basis": ["1", "g", "h", "gh", "X", "U", "V"]},
        "tensor_convention": CONVENTION, "hash_convention": HASH_CONVENTION,
        "numeric_encoding_note": NUMERIC_ENCODING_NOTE, "invariants": old["invariants"],
        "research": [{"title": "Current accepted case decision", "source": PROOF,
                      "url": proof["url"], "source_sha256": proof["sha256"],
                      "data": {"criterion": decision["criterion"], **decision["certificate"]}}],
        "evidence": [proof], "download_url": f"./downloads/fusion-tensors/{rid}.txt",
        "source_file": PROOF, "source_url": proof["url"],
    }


def refresh(check=False):
    models = read(DATA / "realized_rings.json")
    resolved = read(DATA / "resolved_cases.json")
    scopes = read(SITE / "categorification_scope.json")
    records = models["records"] + resolved["cases"]
    decisions = {r["id"]: r for r in read(ROOT / LEDGER) if r["id"] in CASES}
    models["records"] = [r for r in models["records"] if r["id"] not in CASES]
    resolved["cases"] = [r for r in resolved["cases"] if r["id"] not in CASES]
    if Counter(r["multiplicity"] for r in models["records"] if r["rank"] == 7) != {
            1: 13, 2: 10, 3: 2, 4: 2, 5: 1}:
        raise ValueError("Unexpected rank-seven model counts")
    for rid in CASES:
        old, = (r for r in records if r["id"] == rid)
        updated = profile(old, decisions[rid])
        resolved["cases"].append(updated)
        scopes["closed_cases"][rid] = updated["categorification_scope"]
    config = read(SITE / "census_sources.json")
    summary = ROOT / "data/classification_summary_all_ranks.json"
    rows = [r for r in read(summary)["rows"] if r["rank"] == 7]
    if sum(r["excluded_general"] for r in rows) != 9978 or sum(r["realized_unitary"] for r in rows) != 28:
        raise ValueError("Rebuild the corrected all-rank summary first")
    config["classification_summary_sha256"] = digest(summary)
    # Several older dossiers cite this shared scope file. Rebind those links
    # after adding the two new entries, preserving the old scope records.
    scope_hash = sha256((json.dumps(scopes, indent=2, ensure_ascii=False) + "\n").encode()).hexdigest()
    for case in resolved["cases"]:
        for source in case.get("evidence", []):
            if source.get("path") == "site/categorification_scope.json":
                source["sha256"] = scope_hash
    for path, data in ((DATA / "realized_rings.json", models), (DATA / "resolved_cases.json", resolved),
                       (SITE / "categorification_scope.json", scopes), (SITE / "census_sources.json", config)):
        style = {"indent": 2} if path.parent == SITE else {"separators": (",", ":")}
        raw = (json.dumps(data, ensure_ascii=False, **style) + "\n").encode()
        if raw != path.read_bytes():
            if check:
                raise ValueError("Stale rank-seven publication file: " + str(path))
            path.write_bytes(raw)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Compare without writing")
    refresh(parser.parse_args().check)
