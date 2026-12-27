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
QUATERNION_CHECK = PAPER + "verification/rank8/checks/a1.py"
DIGESTS = {
    CATALOGUE: "9fce2a5cdad376f68123630c1ae9509f6617518b3539e4d8819aa69af131c014",
    MAPS: "b92aada3ecef5c434ccc26c9cf1ba53ace2b34730edaa109073f7000d54afb45",
    MANUSCRIPT: "f0d39acab81e67b95702abf382c23db670427cbb1da5907fad42f7de55c5ee3a",
    QUATERNION_CHECK: "50da67b5fc7e3e778c161af71f5fb90d2cb93bd9a4494a29f5693dc95f8fddc8",
    PREVIOUS: "21f9a521f62af320952b838ada8714a5fc0762c1d36627d0c0e5e832fb546dcf",
}
EDITION = "6679ca09c6c6eacda6356a4a9bbb8edab2ca6f32"
BLOB = "https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/" + EDITION + "/"
SUBFACTORS = PAPER + "rank8-subfactors/"
# The eight unitary models constructed by the seven inclusions.
INCLUSIONS = {
    "S1": ("5.1", 12, "silverpair"),
    "S5": ("5.1", 12, "silverpair"),
    "S4": ("6.1", 14, "silverfourth"),
    "S3": ("7.1(c)", 17, "s3"),
    "thirteen10R": ("7.1(a)", 17, "q10"),
    "thirteen17N": ("7.1(b)", 17, "q17"),
    "thirteen16R": ("4.1", 8, "q4"),
    "cubic-pair": ("3.1", 3, "b27"),
}
# Label, number and page for the unitary constructions cited in this guide.
THEOREMS = {
    "quat": ("quaternionconstruction", "321.1", 1294),
    "H4": ("hecke", "26.1", 217),
    "S1": ("silverpair", "217.1", 1038),
    "H40": ("heforty", "38.10", 292),
    "AGL8": ("seven", "8.1", 68),
    "C7m7": ("seven", "8.1", 68),
    "S3": ("silverthird", "218.1", 1038),
    "S4": ("silverfourth", "219.1", 1038),
    "S5": ("silverpair", "217.1", 1038),
    "thirteen10R": ("q2", "209.1", 1011),
    "C7m14": ("seven", "8.1", 68),
    "R15": ("a2", "326.1", 1307),
    "thirteen16R": ("q4", "208.1", 1010),
    "H8": ("hecke", "26.1", 217),
    "R": ("a3", "328.1", 1312),
    "cubic-pair": ("b27", "184.1", 930),
    "C7m42": ("a4", "334.1", 1331),
    "D10P": ("symfour", "59.17", 425),
    "thirteen17N": ("q17", "209.2", 1011),
}
UNITARY = "https://doi.org/10.1112/jlms.70532"
H4 = "R8_3_1154"
QUAT = "R8_3_928"
PROMOTIONS = {QUAT: "quat", H4: "H4"}
OPEN = ["R9_2_137"]
SCOPE_GUIDES = ("site/BRAIDED_CATEGORIFICATION.md", "site/CATEGORIFICATION_SCOPE.md")
MODELS = "site/dist/data/rank8_models.json"
DOWNLOAD = "site/dist/downloads/census-open-cases.py"
# The first supplement used paper row numbers as IDs. Keep each old ID
# attached to its model when the table is reordered, and use keys for new IDs.
LEGACY_IDS = {key: f"Rank8-{i}" for i, key in enumerate((
    "S5dual", "Q200", "EH2", "EH4", "S1", "M10", "AGL8", "C36e0", "C36e1",
    "C36odd0m", "C36odd0p", "C36odd3m", "C36odd3p", "FibC3m6", "twins36",
    "Dic300", "twins66", "C7m7", "EH3", "EE", "4442", "GL32", "S3", "S4", "S5",
    "thirteen10R", "L11dual", "C7m14", "thirteen16R", "H8", "aff600", "cubic-pair",
), 96)}
LEGACY_IDS["thirteen17N"] = "Rank8-Q17"
NAMES = {
    "quat": "Quaternion ring · unitary associator",
    "H4": "H₄ · Fibonacci Hecke dual on four simples",
    "S5dual": "Subgroup bimodules for S₄ in S₅",
    "D10P": "Liu’s fixed point planar algebra at N = 4 · even part",
    "Q200": "Rep(𝔽₅² ⋊ Q₈)",
    "EH2": "Extended Haagerup EH₂",
    "EH4": "Extended Haagerup EH₄",
    "S1": "𝒮₁ · first even part",
    "H40": "ℋ₄₀ · Fibonacci and semion",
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
    "R15": "ℛ₁₅ · unitary graph construction",
    "thirteen16R": "𝒬₁₆,ᴿ · graph construction",
    "thirteen17N": "𝒬₁₇,ᴺ · bimodules over 1 + U₇",
    "H8": "H₈ · Fibonacci Hecke dual on eight simples",
    "R": "ℛ · Morita dual of ℛ₁₅",
    "aff600": "Rep(𝔽₅² ⋊ SL₂(3))",
    "cubic-pair": "ℬ₂₇ · graph construction",
    "C7m42": "Near-group C₇ + 42",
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
    require([r["number"] for r in rings] == [str(i) for i in range(1, 135)], "row order")
    require([r["key"] for r in rings[93:96]] == ["quat", "L11", "H4"], "final census rows")
    require([r["key"] for r in rings if r["mu"] > 3 or r["key"] in PROMOTIONS.values()]
            == list(NAMES), "model names")
    require(rings[97]["key"] == "D10P" and rings[97]["mu"] == 4, "fixed point construction")
    he = rings[102]
    require(he["key"] == "H40" and he["mu"] == 5 and he["commutative"]
            and he["invertibles"] == [0, 2] and he["dual"][4] == 6
            and he["N"][4][4] == [0, 0, 1, 0, 1, 2, 1, 2]
            and he["degree"] == 4 and he["norm"] == 128000, "Fibonacci and semion")
    require(rings[128]["key"] == "thirteen17N" and rings[128]["mu"] == 17 and not rings[128]["commutative"], "bimodules over 1 + U7")
    require(Counter(str(r["mu"]) for r in rings) == comparison["realized_by_multiplicity"], "counts")
    require(book["unresolved"] == [] and comparison["explicit_candidates"] == {}, "candidate list")
    return book, comparison, raw[MANUSCRIPT].decode().splitlines()


def check_maps(book, comparison, profiles):
    table = {r["number"]: r for r in book["realized"] if r["mu"] <= 3}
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
    require(by_id[QUAT]["row"] == "94" and by_id[H4]["row"] == "96", "frontier identities")
    return by_id


def theorem_source(key, lines):
    label, number, page = THEOREMS[key]
    anchor = r"\label{thm:" + label + "}"
    matches = [i for i, line in enumerate(lines, 1) if anchor in line]
    require(len(matches) == 1, "theorem locator " + key)
    ref = citation(MANUSCRIPT, f"Theorem {number} · {NAMES[key]}", f"#L{matches[0]}")
    return ref, BLOB + PAPER + f"rank8.pdf#page={page}"


def morita_unitarity():
    return {"label": "Chen–Ferrer–Hungar–Penneys–Sanford, Corollary 5.13", "url": UNITARY}


def hecke_sources():
    return [citation(PREVIOUS, "Unitary realization of the positive type A₃ source", "#L14922-L14933"),
            morita_unitarity()]


def revise(root, profiles):
    book, comparison, lines = edition(root)
    matches = check_maps(book, comparison, profiles)
    bind_scope_guides(root, profiles.values())
    transport = citation(MAPS, "All 96 verified basis permutations")
    for rid, key in PROMOTIONS.items():
        profile, match = profiles[rid], matches[rid]
        require(profile["status"] == "unresolved", "unexpected starting status " + rid)
        row, permutation = match["row"], match["profile_to_paper"]
        _, theorem, page = THEOREMS[key]
        ref, report = theorem_source(key, lines)
        refs = [ref, transport]
        comparisons = []
        if key == "quat":
            refs.append(citation(QUATERNION_CHECK, "Integer checks for the quaternion associator"))
            entry = "https://anyonatlas.org/data/B20-02148"
            locations = [i for i, line in enumerate(lines, 1) if entry in line]
            require(len(locations) == 1, "rank-20 comparison locator")
            comparisons = [citation(MANUSCRIPT, "Independent comparison of the rank-20 modular data",
                                    f"#L{locations[0]}"),
                           {"label": "Anyon Atlas B20-02148", "url": entry}]
            summary = f"The quaternion ring, formerly A1, has a unitary realization in row {row} of the rank-eight paper."
            notes = [
                f"Theorem {theorem} constructs a unitary associator. Integer checks bound the errors of rational matrices, and the correction argument gives an exact solution of the pentagon.",
                f"In the order (1, a, b, c, g, ga, gb, gc), the Atlas indices map to {permutation}. The map preserves all 512 structure constants.",
                "The rank-20 modular data agree with Anyon Atlas B20-02148. The construction supplies the connected étale algebra, supported on {0, 7, 11, 18} in that numbering.",
            ]
        else:
            refs.extend(hecke_sources())
            summary = f"H₄, row {row} in the rank-eight paper, realizes this ring by a unitary category."
            notes = [
                f"Theorem {theorem} identifies the dual of the positive type A₃ Fibonacci Hecke category on a four-simple module. Its global dimension is 540 + 240√5.",
                f"In the order (1, g, a, ga, b, gb, bg, gbg), the Atlas indices map to {permutation}. The map preserves all 512 structure constants.",
                "The rank-seven paper identifies the source with a unitary fusion category. Corollary 5.13 of Chen, Ferrer, Hungar, Penneys and Sanford gives unitarizability of its Morita dual.",
            ]
        profile.update(status="unitarily_realized", existence="unitary", name=NAMES[key],
                       key=key, number=row, atlas_id=rid, outside_census=False, summary=summary,
                       model_reference=f"{NAMES[key]} · Theorem {theorem}, page {page}, rank-eight paper",
                       model_reference_url=report, source_file=MAPS, source_url=BLOB + MAPS,
                       source_location=f"{rid} → row {row}",
                       report_label=f"Rank-eight paper · Theorem {theorem}", report_url=report,
                       construction_notes=notes, paper_match=match, evidence=refs + comparisons + profile["evidence"])
        profile["source"]["earlier_status"] = profile["source"].pop("status")
        profile["research"] = [dict(item, historical=True) for item in profile["research"]]
        profile["categorification_scope"] = {
            "general_status": "realized", "strongest_excluded": None,
            "level_status": dict.fromkeys(("general", "pivotal", "spherical", "pseudo_unitary", "unitary"), "realized"),
            "same_category_implications": [], "existence_implications": [], "notes": [],
            "model_sources": refs, "audit_sources": refs + comparisons,
            "braided": profile["categorification_scope"]["braided"],
        }
    require(Counter(p["status"] for p in profiles.values() if p["rank"] == 8 and p["status"] != "excluded")
            == {"unitarily_realized": 96}, "bounded rank-eight models")
    return book, comparison, lines


def revise_band(row):
    require((row["rank"], row["multiplicity"], row["rings"], row["excluded_general"], row["realized_unitary"],
             row["unresolved_general"], row["unassessed"]) == (8, 3, 3527, 3508, 17, 2, 0), "prior census partition")
    return dict(row, realized_unitary=19, unresolved_general=0, classification_coverage="complete_classification")


def supplemental(row, lines):
    from build_cases import additional_invariants, exact_json_integers
    from build_realized import invariants
    from build_ring_properties import derive
    key, number, tensor, mu = row["key"], row["number"], row["N"], row["mu"]
    name = NAMES[key]
    rid = LEGACY_IDS.get(key, "Rank8-" + key)
    require(len(tensor) == 8 and mu > 3 and max(x for a in tensor for b in a for x in b) == mu, rid)
    inv = invariants(tensor)
    require((inv["dual_indices"], inv["commutative"], inv["invertible_indices"]) ==
            (row["dual"], row["commutative"], row["invertibles"]), "invariants " + rid)
    inv.update(additional_invariants(tensor, inv))
    matches = [i for i, line in enumerate(lines, 1) if line.endswith("% @ring " + key)]
    require(len(matches) == 1 and lines[matches[0]-1].startswith(number), "table locator " + rid)
    ref = citation(MANUSCRIPT, name, "#L" + str(matches[0]))
    evidence = [ref]
    report = BLOB + PAPER + "rank8.pdf"
    if key in THEOREMS:
        source, report = theorem_source(key, lines)
        evidence.append(source)
    if key in INCLUSIONS:
        statement, page, program = INCLUSIONS[key]
        evidence.extend([
            {"label": f"Subfactor construction · Theorem {statement}",
             "url": BLOB + SUBFACTORS + f"Seven_subfactors.pdf#page={page}"},
            {"label": "Construction data and exact calculations",
             "url": BLOB + SUBFACTORS + f"verification/{program}.gp"},
            {"label": "Comparison of all eight based rings",
             "url": BLOB + PAPER + "verification/rank8/evenparts/match_subfactors.py"},
        ])
    if key == "H40":
        evidence.extend([
            {"label": "Exact unitary associator and pentagon checks",
             "url": BLOB + PAPER + "verification/rank8/checks/he40.py"},
            {"label": "Algebraic coefficient data",
             "url": BLOB + PAPER + "verification/rank8/checks/he40.json"},
            {"label": "Exact arithmetic for the pentagon and the metric",
             "url": BLOB + PAPER + "verification/rank8/checks/he40.cc"},
        ])
    if key == "D10P":
        evidence.extend([
            {"label": "Zhengwei Liu, Theorem 9.8, third principal graph",
             "url": "https://arxiv.org/pdf/1507.06030v3#page=50"},
            {"label": "Feng Xu, §3.2, the conformal embedding and the rank-ten fusion rules",
             "url": "https://arxiv.org/pdf/1608.04119#page=9"},
        ])
    if key == "thirteen17N":
        evidence.extend([
            {"label": "Common center and the three inductions", "url": BLOB + PAPER + "verification/rank8/evenparts/README.md"},
            {"label": "Character inversion and multiplication", "url": BLOB + PAPER + "verification/rank8/checks/ncfour.py"},
            {"label": "Three inductions and restriction matrices", "url": BLOB + PAPER + "verification/rank8/rank26.json"},
        ])
    if key == "H8":
        evidence.extend(hecke_sources())
    if key == "R":
        evidence.extend([theorem_source("R15", lines)[0], morita_unitarity()])
    # Other records make only the general existence claim of Table 1.
    unitary = key in THEOREMS
    return {
        "id": rid, "atlas_id": None, "outside_census": True, "name": name,
        "rank": 8, "multiplicity": mu, "number": number, "key": key,
        "basis": ["X" + str(i) for i in range(8)], "unit_index": 0,
        "status": "unitarily_realized" if unitary else "realized",
        "existence": "unitary" if unitary else "complex",
        "fusion_tensor": tensor, "tensor_sha256": digest(compact(tensor)),
        "source_file": CATALOGUE, "source_url": BLOB + CATALOGUE,
        "source_location": f"Rank-eight table, row {number} ({key})",
        "model_reference": f"{name}, rank-eight paper, Table 1, row {number}",
        "model_reference_url": ref["url"], "report_url": report,
        "report_label": "Rank-eight paper", "evidence": evidence,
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


def model_guide(root, profiles):
    """Collect the two census realizations and the 38 supplementary models."""
    book, comparison, lines = edition(root)
    records = [{k: v for k, v in profiles[rid].items() if k not in ("research", "source", "evidence")}
               for rid in PROMOTIONS]
    records += [supplemental(row, lines) for row in book["realized"] if row["mu"] > 3]
    require(len({r["id"] for r in records}) == 40 and not set(profiles).intersection(
            r["id"] for r in records if r["outside_census"]), "model ID collision")
    return {
        "schema": "rank-eight-model-overlay/v2", "edition": EDITION,
        "scope_guides": guide_bindings(root),
        "source_sha256": DIGESTS, "remaining_ids": OPEN,
        "realized_by_multiplicity": comparison["realized_by_multiplicity"],
        "explicit_candidates": comparison["explicit_candidates"], "records": records,
    }


def build(site, check=False):
    from build_full_census import load_profiles
    root = site.parent
    profiles = load_profiles()
    payload = model_guide(root, profiles)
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
    return len(payload["records"])


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    print(build(Path(__file__).resolve().parent, parser.parse_args().check),
          "rank-eight model profiles, 96 basis maps and the one open census tensor verified")
