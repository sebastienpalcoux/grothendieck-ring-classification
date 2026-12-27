"""Compare the construction table with the earlier Atlas profiles.

This optional check takes place after the construction of the rank-eight
catalogue. The manuscript and its reproduction package use no census.
Run from a repository checkout with Python 3.10 or later.
"""
from collections import Counter
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SITE = HERE.parents[2] / "site"
sys.path.insert(0, str(SITE))
from build_full_census import isomorphism


def comparison():
    paper = json.loads((HERE / "rank8.json").read_bytes())
    entries = paper["realized"]
    if (paper["rank"] != 8 or paper["unit"] != 0 or paper["unresolved"] != []
            or [row["number"] for row in entries] != [str(n) for n in range(1, 135)]):
        raise ValueError("Unexpected manuscript inventory")
    if entries[97]["key"] != "D10P" or entries[97]["mu"] != 4:
        raise ValueError("The symmetric square model must be No. 98 at multiplicity four")
    if entries[102]["key"] != "H40" or entries[102]["mu"] != 5:
        raise ValueError("Fibonacci and semion must give No. 103 at multiplicity five")
    if entries[128]["key"] != "thirteen17N" or entries[128]["mu"] != 17:
        raise ValueError("The noncommutative model at discriminant 13 must be No. 129")
    small = [row for row in entries if row["mu"] <= 3]
    if Counter(row["mu"] for row in small) != {1: 48, 2: 29, 3: 19}:
        raise ValueError("Expected 96 realized rings through multiplicity three")
    profiles = []
    for name, field in [("realized_rings", "records"), ("unresolved_cases", "cases")]:
        source = SITE / "dist/data" / (name + ".json")
        records = json.loads(source.read_bytes())[field]
        profiles.extend(r for r in records if r["rank"] == 8)
    if len(profiles) != 96 or len(small) != 96:
        raise ValueError("Expected 94 earlier realizations and two earlier candidates")
    matches = []
    for profile in profiles:
        source = profile["fusion_tensor"]
        found = []
        for row in small:
            if row["mu"] != profile["multiplicity"]:
                continue
            target = row["N"]
            p = isomorphism(source, target)
            if p is None:
                continue
            if p[0] != 0 or sorted(p) != list(range(8)) or any(
                source[i][j][k] != target[p[i]][p[j]][p[k]]
                for i, j, k in product(range(8), repeat=3)
            ):
                raise ValueError("Invalid basis map for " + profile["id"])
            found.append(dict(atlas_id=profile["id"], row=row["number"], mu=row["mu"],
                              profile_to_paper=p))
        if len(found) != 1:
            raise ValueError("Expected exactly one match for " + profile["id"])
        matches.extend(found)
    index = {r["atlas_id"]: r["row"] for r in matches}
    if len(index) != 96 or set(index.values()) != {row["number"] for row in small}:
        raise ValueError("Incomplete comparison")
    if (index["R8_3_928"], index["R8_3_724"], index["R8_3_1154"]) != ("94", "95", "96"):
        raise ValueError("Unexpected correspondence for the last three Atlas matches")
    return dict(
        convention="For each record and all i,j,k from 0 to 7, the Atlas profile "
                   "coefficient N[i][j][k] equals the paper coefficient N[p[i]][p[j]][p[k]], "
                   "where p = profile_to_paper. Both units have index 0.",
        realized_by_multiplicity=dict(sorted(Counter(x["mu"] for x in paper["realized"]).items())),
        explicit_candidates={r["number"]: r["mu"] for r in paper["unresolved"]},
        matches=sorted(matches, key=lambda x: int(x["row"])),
    )


def main():
    obj = comparison()
    target = HERE / "rank8-atlas.json"
    out = json.dumps(obj, ensure_ascii=False, indent=2) + "\n"
    if sys.argv[1:] == ["--write"]:
        target.write_text(out, encoding="utf8")
    elif sys.argv[1:]:
        raise SystemExit("Use --write to regenerate rank8-atlas.json, or no option to check it.")
    if target.read_text(encoding="utf8") != out:
        raise ValueError("Atlas comparison differs from the recorded basis maps")
    print("Verified 96 distinct profile identifications and 49,152 structure constants.")
    print("R8_3_928 = No. 94 (quaternion ring), R8_3_1154 = No. 96 (H4).")


if __name__ == "__main__":
    main()
