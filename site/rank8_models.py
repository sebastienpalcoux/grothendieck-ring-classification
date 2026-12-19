"""Verify the rank-eight identifications and publish the successor Atlas records.

The released census and the earlier research ledgers are immutable inputs.
The maps go from each Atlas profile basis to the corresponding paper basis.
"""
from collections import Counter
import hashlib
from itertools import product
import json
from pathlib import Path
from zipfile import ZipFile

PAPER = "manuscripts/revised/"
CATALOGUE = PAPER + "catalogues/rank8.json"
MAPS = PAPER + "catalogues/rank8-atlas.json"
MANUSCRIPT = PAPER + "rank8.tex"
PREVIOUS = PAPER + "rank7.tex"
DIGESTS = {
    CATALOGUE: "5c8664dd40ce8a280076b4a651b6cecc129ebf401d8bed67a5883cba6d7d3673",
    MAPS: "b405439153f734054e55c2e42563a2a9b24c0c171023e1708184011e702f263b",
    MANUSCRIPT: "3ea41856246b3d927e0bddc8510750ed17946df33dcb56f6f72781e93d3ca59e",
    PREVIOUS: "e3b0df68b248035e27291e29a5d8b0f9b6eb4b3145573a09f8931722c218dfd9",
}
EDITION = "8ba20153c86dc68f151ab46867966e7a60bfc06e"
BLOB = "https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/" + EDITION + "/"
THEOREM = BLOB + PAPER + "rank8.pdf#page=193"
UNITARY = "https://doi.org/10.1112/jlms.70532"
H4 = "R8_3_1154"
A1 = "R8_3_928"
OPEN = [A1, "R9_2_137"]
SCOPE_GUIDES = ("site/BRAIDED_CATEGORIFICATION.md", "site/CATEGORIFICATION_SCOPE.md")
MODELS = "site/dist/data/rank8_models.json"
DOWNLOAD = "site/dist/downloads/census-open-cases.py"
NAMES = {
    "H4": "H₄ · Fibonacci Hecke dual on four simples",
    "S5dual": "Subgroup bimodules for S₄ in S₅",
    "Q200": "Rep(𝔽₅² ⋊ Q₈)",
    "EH2": "Extended Haagerup EH₂",
    "EH4": "Extended Haagerup EH₄",
    "S1": "𝒮₁ · first even part",
    "M10": "Rep(M₁₀)",
    "AGL8": "Rep(𝔽₈ ⋊ 𝔽₈ˣ)",
    "C36e0": "(C₃ + 6)[1, 1]",
    "C36e1": "(C₃ + 6)[σ, 1]",
    "C36odd0m": "C₃ + 6 extension (0, −)",
    "C36odd0p": "C₃ + 6 extension (0, +)",
    "C36odd3m": "C₃ + 6 extension (3, −)",
    "C36odd3p": "C₃ + 6 extension (3, +)",
    "FibC3m6": "Fibonacci ⊠ (C₃ + 6)",
    "twins36": "Shared C₃ at levels 3 and 6",
    "Dic300": "Rep(𝔽₅² ⋊ Dic₃)",
    "twins66": "Shared C₃ at levels 6 and 6",
    "C7m7": "Near-group C₇ + 7",
    "EH3": "Extended Haagerup EH₃",
    "EE": "Two copies of ℰ sharing Fibonacci",
    "4442": "4442 even part",
    "GL32": "Twisted subgroup bimodules for A₄ in GL₃(2)",
    "S3": "𝒮₃ · bimodules over 1 + X₆",
    "S4": "𝒮₄ · signed cup construction",
    "S5": "𝒮₅ · second even part",
    "thirteen10R": "𝒬₁₀,ᴿ · bimodule construction",
    "L11dual": "Subgroup bimodules for A₅ in PSL₂(11)",
    "C7m14": "Near-group C₇ + 14",
    "thirteen16R": "𝒬₁₆,ᴿ · graph construction",
    "H8": "H₈ · Fibonacci Hecke dual on eight simples",
    "aff600": "Rep(𝔽₅² ⋊ SL₂(3))",
    "cubic-pair": "ℬ₂₇ · graph construction",
}


def require(test, message):
    if not test:
        raise ValueError("Rank-eight Atlas revision: " + message)


def compact(value):
    return json.dumps(value, ensure_ascii=False, separators=(",", ":")).encode()


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def guide_bindings(root):
    """Verify the two editions of each proof guide before updating its references."""
    from rank7_edition_identity import SERIES_PREDECESSOR, SERIES_RECEIPT

    receipt = json.loads((root / SERIES_RECEIPT).read_bytes())
    archive = root / SERIES_PREDECESSOR
    require(digest(archive.read_bytes()) == receipt["predecessor_sha256"], "guide archive")
    bindings = {}
    with ZipFile(archive) as prior:
        for path in SCOPE_GUIDES:
            entry = receipt["presentation"][path]
            require(digest(prior.read(path)) == entry["before_sha256"], "archived guide: " + path)
            require(digest((root / path).read_bytes()) == entry["after_sha256"], "current guide: " + path)
            bindings[path] = entry
    return bindings


def bind_scope_guides(root, records, scopes=()):
    """Transport citations in memory, preserving every deposited dossier on disk."""
    bindings = guide_bindings(root)

    def update(sources):
        for source in sources:
            path = source.get("path")
            if path in bindings:
                entry = bindings[path]
                require(source.get("sha256") == entry["before_sha256"], "prior guide citation: " + path)
                source["sha256"] = entry["after_sha256"]

    for scope in scopes:
        update(scope.get("braided", {}).get("sources", []))
    for record in records:
        update(record.get("evidence", []))
        update(record.get("categorification_scope", {}).get("braided", {}).get("sources", []))


def citation(path, name, anchor=""):
    return {"label": name, "path": path, "sha256": DIGESTS[path], "url": BLOB + path + anchor}


def edition(root):
    raw = {path: (root / path).read_bytes() for path in DIGESTS}
    require({p: digest(x) for p, x in raw.items()} == DIGESTS, "check the pinned paper or catalogue against the new edition")
    book, comparison = json.loads(raw[CATALOGUE]), json.loads(raw[MAPS])
    rings = book["realized"]
    require(book["rank"] == 8 and book["unit"] == 0, "catalogue basis")
    require([r["number"] for r in rings] == [str(i) for i in range(1, 128)], "row order")
    require([r["key"] for r in rings[94:]] == list(NAMES), "model names")
    require(Counter(str(r["mu"]) for r in rings) == comparison["realized_by_multiplicity"], "counts")
    require({r["number"]: r["mu"] for r in book["unresolved"]} == comparison["explicit_candidates"]
            == {"A1": 3, "A2": 15, "A3": 21, "A4": 42}, "candidate list")
    return book, comparison, raw[MANUSCRIPT].decode().splitlines()


def check_maps(book, comparison, profiles):
    table = {r["number"]: r for r in book["realized"] + book["unresolved"] if r["mu"] <= 3}
    maps = comparison["matches"]
    require(len(table) == len(maps) == 96 and {m["row"] for m in maps} == set(table), "row bijection")
    original = {rid for rid, r in profiles.items() if r["rank"] == 8 and r["status"] != "excluded"}
    require(len(original) == 96 and {m["atlas_id"] for m in maps} == original, "profile bijection")
    for m in maps:
        rid, p = m["atlas_id"], m["profile_to_paper"]
        profile, row = profiles[rid], table[m["row"]]
        require(sorted(p) == list(range(8)) and p[0] == 0, "pointed permutation " + rid)
        require(profile["multiplicity"] == m["mu"] == row["mu"], "multiplicity " + rid)
        tensor = profile["fusion_tensor"]
        require(digest(compact(tensor)) == profile["tensor_sha256"], "profile identity " + rid)
        require(all(tensor[i][j][k] == row["N"][p[i]][p[j]][p[k]]
                    for i, j, k in product(range(8), repeat=3)), "coefficient transport " + rid)
    by_id = {m["atlas_id"]: m for m in maps}
    require(by_id[H4]["row"] == "95" and by_id[A1]["row"] == "A1", "frontier identities")
    return by_id


def revise(root, profiles):
    book, comparison, lines = edition(root)
    matches = check_maps(book, comparison, profiles)
    bind_scope_guides(root, profiles.values())
    h4, a1 = profiles[H4], profiles[A1]
    require(h4["status"] == a1["status"] == "unresolved", "unexpected starting frontier")
    transport = citation(MAPS, "All 96 verified basis permutations")
    hecke = citation(MANUSCRIPT, "Theorem 26.1 · rank-eight Hecke duals", "#L16404")
    source = citation(PREVIOUS, "Unitary realization of the positive type A₃ source", "#L15575-L15586")
    corollary = {"label": "Chen–Ferrer–Hungar–Penneys–Sanford, Corollary 5.13", "url": UNITARY}
    refs = [hecke, transport, source, corollary]
    notes = [
        "Theorem 26.1 identifies the dual of the positive type A₃ Fibonacci Hecke category on a four-simple module. Its global dimension is 540 + 240√5.",
        "In the order (1, g, a, ga, b, gb, bg, gbg), the Atlas indices map to "
        + str(matches[H4]["profile_to_paper"]) + ". The map preserves all 512 structure constants.",
        "The rank-seven paper identifies the source with a unitary fusion category. Corollary 5.13 of Chen, Ferrer, Hungar, Penneys and Sanford gives unitarizability of its Morita dual.",
    ]
    h4.update(status="unitarily_realized", existence="unitary", name=NAMES["H4"],
              summary="Realized by H₄, row 95 in the rank-eight paper. This settles general existence.",
              model_reference="H₄ · Theorem 26.1, page 193, rank-eight paper", model_reference_url=THEOREM,
              source_file=MAPS, source_url=BLOB + MAPS, source_location="R8_3_1154 → row 95",
              report_label="Rank-eight paper · Theorem 26.1", report_url=THEOREM,
              construction_notes=notes, paper_match=matches[H4],
              evidence=refs + h4["evidence"])
    h4["source"]["earlier_status"] = h4["source"].pop("status")
    h4["research"] = [dict(item, historical=True) for item in h4["research"]]
    h4["categorification_scope"] = {
        "general_status": "realized", "strongest_excluded": None,
        "level_status": dict.fromkeys(("general", "pivotal", "spherical", "pseudo_unitary", "unitary"), "realized"),
        "same_category_implications": [], "existence_implications": [], "notes": [],
        "model_sources": refs, "audit_sources": refs, "braided": h4["categorification_scope"]["braided"],
    }
    uniqueness = citation(MANUSCRIPT, "A1 · uniqueness of the modular data", "#L82033-L82040")
    entry = citation(MANUSCRIPT, "A1 · comparison with Anyon Atlas B20-02148", "#L110952-L110958")
    a1["summary"] = (
        "A1 remains open. The rank-eight paper determines the auxiliary rank-20 modular data up to simultaneous permutation. "
        "They agree with Anyon Atlas B20-02148. It remains to realize the required modular category with a nontrivial connected étale algebra. "
        "The support of the candidate algebra in the Anyon Atlas numbering is {0, 7, 11, 18}.")
    a1["paper_match"] = matches[A1]
    a1["evidence"] = [uniqueness, entry, transport, {"label": "Anyon Atlas B20-02148",
                       "url": "https://anyonatlas.org/data/B20-02148"}] + a1["evidence"]
    report = {"title": "A1 · current rank-eight reduction", "source": MANUSCRIPT, "url": uniqueness["url"],
              "source_sha256": DIGESTS[MANUSCRIPT], "data": {"result": a1["summary"], **matches[A1]}}
    a1["research"] = [report] + [dict(item, historical=True) for item in a1["research"]]
    return book, comparison, lines


def revise_band(row):
    require((row["rank"], row["multiplicity"], row["rings"], row["excluded_general"], row["realized_unitary"],
             row["unresolved_general"], row["unassessed"]) == (8, 3, 3527, 3508, 17, 2, 0), "prior census partition")
    return dict(row, realized_unitary=18, unresolved_general=1)


def supplemental(row, lines):
    from build_cases import additional_invariants, exact_json_integers
    from build_realized import invariants
    from build_ring_properties import derive
    key, number, tensor, mu = row["key"], row["number"], row["N"], row["mu"]
    name = NAMES[key]
    rid = "Rank8-" + number
    require(len(tensor) == 8 and mu > 3 and max(x for a in tensor for b in a for x in b) == mu, rid)
    inv = invariants(tensor)
    require((inv["dual_indices"], inv["commutative"], inv["invertible_indices"]) ==
            (row["dual"], row["commutative"], row["invertibles"]), "invariants " + rid)
    inv.update(additional_invariants(tensor, inv))
    matches = [i for i, line in enumerate(lines, 1) if line.endswith("% @ring " + key)]
    require(len(matches) == 1 and lines[matches[0]-1].startswith(number), "table locator " + rid)
    ref = citation(MANUSCRIPT, name, "#L" + str(matches[0]))
    return {
        "id": rid, "atlas_id": None, "outside_census": True, "name": name,
        "rank": 8, "multiplicity": mu, "number": number, "key": key,
        "basis": ["X" + str(i) for i in range(8)], "unit_index": 0,
        "status": "unitarily_realized" if key == "H8" else "realized",
        "existence": "unitary" if key == "H8" else "complex",
        "fusion_tensor": tensor, "tensor_sha256": digest(compact(tensor)),
        "source_file": CATALOGUE, "source_url": BLOB + CATALOGUE,
        "source_location": f"Rank-eight table, row {number} ({key})",
        "model_reference": f"{name}, rank-eight paper, Table 1, row {number}",
        "model_reference_url": ref["url"], "report_url": BLOB + PAPER + "rank8.pdf",
        "report_label": "Rank-eight paper", "evidence": [ref],
        "census_membership": "Outside the published rank-eight census through multiplicity three",
        "invariants": exact_json_integers(inv), "properties": derive(tensor)["properties"],
    }


def open_file(profiles):
    remaining = sorted(k for k, p in profiles.items() if p["status"] == "unresolved")
    require(remaining == OPEN, "expected open IDs")
    metadata = {k: {f: profiles[k][f] for f in ("rank", "multiplicity", "tensor_sha256")} for k in remaining}
    duals = {k: profiles[k]["invariants"]["dual_indices"] for k in remaining}
    lines = ['"""Open cases in the bounded census. N[i][j][k] is the coefficient of X_k in X_i X_j. X_0 is the unit."""',
             f"METADATA = {metadata!r}", f"DUALS = {duals!r}"]
    for rid in remaining:
        tensor = profiles[rid]["fusion_tensor"]
        require(digest(compact(tensor)) == metadata[rid]["tensor_sha256"], "open download " + rid)
        lines.append(f"{rid} = {tensor!r}")
    lines.append("TENSORS = {" + ", ".join(f"{k!r}: {k}" for k in remaining) + "}")
    return ("\n\n".join(lines) + "\n").encode()


def build(site, check=False):
    from build_full_census import load_profiles
    root = site.parent
    profiles = load_profiles()
    book, comparison, lines = edition(root)
    h4 = profiles[H4]
    records = [{k: v for k, v in h4.items() if k not in ("research", "source", "evidence")}]
    records += [supplemental(row, lines) for row in book["realized"][95:]]
    require(len({r["id"] for r in records}) == 33 and not set(profiles).intersection(
            r["id"] for r in records[1:]), "model ID collision")
    payload = {
        "schema": "rank-eight-model-overlay/v1", "edition": EDITION,
        "scope_guides": guide_bindings(root),
        "source_sha256": DIGESTS, "remaining_ids": OPEN,
        "realized_by_multiplicity": comparison["realized_by_multiplicity"],
        "explicit_candidates": comparison["explicit_candidates"], "records": records,
        "a1": {k: profiles[A1][k] for k in ("summary", "tensor_sha256", "paper_match")},
    }
    for rel, data in [(MODELS, compact(payload) + b"\n"), (DOWNLOAD, open_file(profiles))]:
        path = root / rel
        if not check:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
        elif rel == DOWNLOAD:
            require(path.read_bytes() == data, "stale download")
        else:
            # Numerical approximations in the profile panels depend on the host LAPACK.
            # Compare the tensor, exact properties, identifiers, locators and counts.
            def exact(raw):
                obj = json.loads(raw)
                for r in obj["records"]:
                    inv = r["invariants"]
                    r["invariants"] = {k: inv[k] for k in (
                        "commutative", "dual_indices", "invertible_indices", "central_casimir_polynomial")}
                return obj
            require(exact(path.read_bytes()) == exact(data), "stale model supplement")
    return len(records)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    print(build(Path(__file__).resolve().parent, parser.parse_args().check),
          "rank-eight model profiles, 96 basis maps and both open census tensors verified")
