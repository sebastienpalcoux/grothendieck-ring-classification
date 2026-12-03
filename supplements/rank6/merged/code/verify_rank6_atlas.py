"""Audit the 57 originally modeled and two originally unmodeled atlas tables and their 45 matches.

Default: check the adjacent rank6_atlas_crosswalk.json and companion tables, then check the bundled upstream model registries.
Optional: --source-dir /path/to/supplements/rank6/data also checks all 64
published model-to-census identifications from the pinned source registries
and the original census.json. Run the source repository's tools/restore_data.py
to reconstruct census.json. Requires Python 3 standard library only.
"""
import argparse
import ast
import csv
import hashlib
import json
from collections import Counter
from itertools import permutations, product
from pathlib import Path

HERE = Path(__file__).resolve().parent
S = range(6)
FULL = list(S)
EXPECTED_ADDITIONS = {
    "R6_2_4", "R6_2_40", "R6_2_97", "R6_2_98", "R6_2_143", "R6_3_218",
    "R6_4_22", "R6_4_91", "R6_4_249", "R6_4_322", "R6_4_629", "R6_6_1712",
}


def require(condition, key, message):
    if not condition:
        raise ValueError(f"{key}: {message}")


def transport_matches(n, m, p):
    return sorted(p) == FULL and p[0] == 0 and all(
        n[i][j][k] == m[p[i]][p[j]][p[k]] for i,j,k in product(S,repeat=3))


def fingerprint(n):
    return min(bytes(n[i][j][k] for i in p for j in p for k in p)
               for tail in permutations(range(1,6)) for p in [(0,) + tail])


def inspect(r):
    key, n, dual = r["id"], r["N"], r["dual"]
    require(len(n) == len(dual) == 6, key, "six basis elements")
    require(all(len(row) == 6 and all(len(col) == 6 and all(type(v) is int and v >= 0 for v in col)
                                      for col in row) for row in n), key, "tensor shape and positivity")
    maximum = max(v for row in n for col in row for v in col)
    require(maximum == r["maximum_multiplicity"] == int(key.split("_")[1]), key, "multiplicity")
    for i,j,k in product(S,repeat=3):
        require(n[i][0][j] == n[0][i][j] == int(i==j), key, "unit")
        require(dual[dual[i]] == i and n[i][j][0] == int(dual[i]==j), key, "duality")
        require(n[i][j][k] == n[dual[j]][dual[i]][dual[k]], key, "based involution")
        require(n[i][j][k] == n[dual[i]][k][j] == n[k][dual[j]][i], key, "Frobenius reciprocity")
        for h in S:
            left = sum(n[i][j][a]*n[a][k][h] for a in S)
            right = sum(n[j][k][a]*n[i][a][h] for a in S)
            require(left==right, key, "associativity")
    comm = all(n[i][j] == n[j][i] for i,j in product(S,repeat=2))
    inv = [i for i in S if sum(n[i][dual[i]]) == 1]
    adj = {j for i in S for j in S if n[i][dual[i]][j]}
    while True:
        expanded = adj | {dual[i] for i in adj} | {k for i in adj for j in adj for k in S if n[i][j][k]}
        if expanded == adj:
            break
        adj = expanded
    require((comm, inv, sorted(adj)) == (r["commutative"], r["invertible_basis"], r["adjoint_basis"]),
            key, "commutativity, invertibles and adjoint subring")


def verify(data):
    rows, opened = data["modeled"], data["unresolved"]
    require(len(rows) == 57 and len(opened) == 2, "atlas", "57 originally modeled and two originally unmodeled")
    require({r["id"] for r in opened} == {"R6_4_155","R6_8_1660"}, "atlas", "unresolved indices")
    require(Counter(r["maximum_multiplicity"] for r in rows) == {1:21,2:22,3:3,4:5,5:1,6:3,7:2},
            "atlas", "modeled counts by multiplicity")
    require(len({r["id"] for r in rows+opened})==59, "atlas", "distinct indices")
    require(sum(len(r["atlas_models"]) for r in rows)==64, "atlas", "64 model identifications")
    require(all(r["atlas_status"]=="unresolved" for r in opened), "atlas", "open entries")
    require(Counter(r["atlas_status"] for r in rows)["unitarily_realized"]==56, "atlas", "unitary labels")
    canonical = {}
    for r in rows+opened:
        inspect(r)
        fp = fingerprint(r["N"])
        require(fp not in canonical, r["id"], "repeated based-isomorphism class")
        canonical[fp] = r["id"]
    expected, found = {}, set()
    for fn in ("classified_rank6_tables.json","known_rank6_examples.json"):
        for t in json.loads((HERE/fn).read_text(encoding="utf-8"))["rings"]:
            expected[fn,t["name"]] = t["N"]
    require(len(expected)==45, "companions", "expected 45 objects")
    for r in rows:
        if "companion_match" in r:
            match = r["companion_match"]
            key = match["file"], match["name"]
            require(key in expected and key not in found, r["id"], "unique companion name")
            require(transport_matches(r["N"], expected[key], match["census_to_companion_basis"]),
                    r["id"], "companion relabelling")
            found.add(key)
        else:
            require(r["commutative"] and r["adjoint_basis"] == FULL, r["id"], "additional sector")
    require(found == set(expected), "companions", "all 45 tables matched")
    require({r["id"] for r in rows if "companion_match" not in r} == EXPECTED_ADDITIONS,
            "atlas", "twelve additional modeled indices")


def git_blob(path):
    raw = path.read_bytes()
    return hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\x00"+raw).hexdigest()


def verify_sources(data, directory, full_census=True):
    original = None
    if full_census:
        cpath = directory/"census.json"
        require(hashlib.sha256(cpath.read_bytes()).hexdigest() == data["census_json_sha256"],
                "source", "census SHA-256")
        original = {r["id"]:r for r in json.loads(cpath.read_text(encoding="utf-8"))}
        require(len(original)==25421, "source", "complete imported census")
    catpath = directory/"model_catalog.csv"
    require(git_blob(catpath) == data["catalog_csv_git_blob"], "source", "catalogue Git blob")
    with catpath.open(encoding="utf-8",newline="") as f:
        source_catalogue = list(csv.DictReader(f))
    source_models = {}
    for fn, oid in data["registry_git_blobs"].items():
        path = directory/fn
        require(git_blob(path) == oid, fn, "registry Git blob")
        source_models[fn] = {(v["id"],v["name"]):v["N"] for v in json.loads(path.read_text(encoding="utf-8"))}
    consumed = Counter()
    for r in data["modeled"]+data["unresolved"]:
        key = r["id"]
        if original is not None:
            original_row = original[key]
            require(original_row["N"] == r["N"] and original_row["dual"] == r["dual"] and
                    original_row["m"] == r["maximum_multiplicity"], key, "exact census row")
        for m in r.get("atlas_models", []):
            name, fn, perm = m["name"], m["registry"], m["census_to_registry_basis"]
            require(transport_matches(r["N"],source_models[fn][key,name],perm), key, "source registry tensor")
            consumed[key,fn,name,r["atlas_status"],tuple(perm),m["reference"]] += 1
    expected = Counter((v["id"],v["registry"],v["constructor"],v["status"],
                        tuple(ast.literal_eval(v["basis_permutation"])),v["reference"]) for v in source_catalogue)
    require(consumed == expected, "source", "all 64 original catalogue entries")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, metavar="DIR", help="restored upstream supplements/rank6/data directory")
    args = parser.parse_args()
    record = json.loads((HERE/"rank6_atlas_crosswalk.json").read_text(encoding="utf-8"))
    verify(record)
    print("Verified 57 originally modeled and two originally unmodeled distinct tables, with exact matches for all 45 companion examples.")
    verify_sources(record, HERE / "model_sources", full_census=False)
    print("Verified all 64 model identifications against the 11 bundled, hash-pinned registries.")
    if args.source_dir:
        verify_sources(record,args.source_dir)
        print("Verified all 64 model relabellings against the 11 upstream registries and the pinned 25,421-row census.")
