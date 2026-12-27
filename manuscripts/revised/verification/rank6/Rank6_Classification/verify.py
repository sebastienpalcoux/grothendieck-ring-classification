"""Check the rank-six manuscript data or inspect an individual ring.

Requires Python 3.10+ with assertions enabled. All the regular tests
are local, use the standard library and have no external data inputs.
"""

import json
import os
import subprocess
import sys
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.dont_write_bytecode = True
if not __debug__ or sys.version_info < (3, 10):
    raise SystemExit("Use Python 3.10 or later, with assertions enabled (no -O).")
from checks import catalog as c

ROOT = Path(__file__).resolve().parent
CASES = {
    "tables": (
        ("catalog", "Ring axioms, exact dimensions, Table 1 and all product tables"),
        ("consequences", "Subrings, order relations, sharp bounds and generators"),
        ("braided", "Modular and premodular upper bounds"),
    ),
    "classification": (
        ("integral", "Integral and one-object extensions"),
        ("descent", "Quadratic sphericality"),
        ("cubic", "Cubic orbits and fusion rules"),
        ("quartic", "Quartic fields, lattices and fusion rules"),
        ("sextic", "Sextic indices, trace forms and fusion rules"),
        ("quadratic/static", "One moving pair"),
        ("quadratic/two", "Two moving pairs"),
    ),
    "constructions": (
        ("klein4", "Klein associator blocks"),
        ("quartic_construction", "Half-E6 and Ising Morita constructions"),
        ("izumi", "Near-group equations on C5 with multiplicity 40"),
    ),
    "further": (
        ("kmor", "Rank-26 data, algebras and fermionic quotient"),
        ("kbraid", "Klein extensions, traces and braidings"),
        ("quartic_center", "Modular data for the quartic pair"),
        ("quartic_boundary", "Quartic local modules and boundary data"),
        ("near40", "Near-group center and tori"),
        ("rot40", "Rotation of the trivalent spaces"),
        ("charged40", "Charge multiplicities and paths"),
        ("assoc40", "Associator identities"),
        ("auto40", "Tensor symmetries of the explicit near-group solution"),
        ("fields40", "Field of moduli and descent relations for the explicit model"),
        ("frame40", "Frames and endpoint interference"),
        ("cap40", "Unitary local completions"),
    ),
}
TAKES_PATH = {
    "integral",
    "cubic",
    "quartic",
    "sextic",
    "quadratic/static",
    "quadratic/two",
}


def execute(item):
    name, title = item
    cmd = [sys.executable, "-B", "-E", "-S", "-X", "utf8", "checks/" + name + ".py"]
    if name in TAKES_PATH:
        cmd.append("rings.json")
    proc = subprocess.run(
        cmd, cwd=ROOT, capture_output=True, encoding="utf-8", errors="replace"
    )
    return item, proc


def run(group, jobs, verbose):
    suite = [t for key, g in CASES.items() if group in (None, key) for t in g]
    print(f"Rank six | {len(suite)} checks", flush=True)
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        results = {name: pool.submit(execute, (name, title)) for name, title in suite}
        failed = []
        for name, title in suite:
            _item, proc = results[name].result()
            if proc.returncode:
                failed.append(name)
            print(
                ("FAIL " if proc.returncode else "PASS ") + title + "  [" + name + "]",
                flush=True,
            )
            if verbose or proc.returncode:
                print(proc.stdout, end="")
                if proc.stderr:
                    print(proc.stderr, end="", file=sys.stderr)
    if failed:
        raise SystemExit("Failed: " + ", ".join(failed))
    print("All selected checks passed.")


def describe(v):
    lab = c.LABELS
    print("Ring", v["id"], "|", v["model_tex"])
    print(
        "Maximum multiplicity",
        v["mu"],
        "| M(2,6)",
        v["M26"],
        "|",
        "commutative" if v["commutative"] else "noncommutative",
    )
    print(
        "D is the largest root with descending coefficients", v["dimension_polynomial"]
    )
    print("Basis", ", ".join(lab), " | duals", ", ".join(lab[j] for j in v["dual"]))
    print("Simple generators", ", ".join(lab[j] for j in v["generators"]) or "none")
    print(
        "Closed subsets:", ", ".join("".join(lab[j] for j in s) for s in v["subrings"])
    )
    for i in range(1, 6):
        for j in range(i if v["commutative"] else 1, 6):
            print(lab[i] + lab[j], "=", c.linear_combination(v["N"][i][j]))
    print("Canonical SHA-256", v["canonical_sha256"])


def compare(path):
    obj = json.loads(path.read_text(encoding="utf-8"))
    if isinstance(obj, dict):
        obj = obj["rings"]
    local = {c.canonical(x["N"]): x for x in c.lookup()}
    seen = set()
    exact = 0
    for r in obj:
        k = c.canonical(r["N"])
        if k not in local:
            raise ValueError("Unmatched external ring")
        t = local[k]
        key = r.get("id")
        if key is None:
            name = r.get("atlas_id") or ""
            suffix = name.split("_")[-1] if name.startswith("R6_") else "-"
            key = str(r["maximum_multiplicity"]) + "." + suffix
        assert t["id"] == key and key not in seen, key
        exact += int(r["N"] == t["N"])
        seen.add(key)
    assert len(seen) == len(local) == 61
    print(
        "All 61 identifiers and based rings match.",
        exact,
        "have identical label order.",
    )


def identify(path):
    n = json.loads(path.read_text(encoding="utf-8"))
    if isinstance(n, dict):
        n = n["N"]
    if not (
        isinstance(n, list)
        and len(n) == 6
        and all(isinstance(a, list) and len(a) == 6 for a in n)
        and all(isinstance(b, list) and len(b) == 6 for a in n for b in a)
        and all(type(x) is int and x >= 0 for a in n for b in a for x in b)
    ):
        raise ValueError(
            "Expected a nonnegative integral 6 x 6 x 6 array with the unit first."
        )
    if any(v > 40 for m in n for row in m for v in row):
        raise ValueError("No rank-six model has a coefficient above 40.")
    key = c.canonical(n)
    for r in c.lookup():
        if key == c.canonical(r["N"]):
            p = next(
                p
                for p in c.ORDER
                if all(n[i][j][k] == r["N"][p[i]][p[j]][p[k]] for i, j, k in c.TRIPLES)
            )
            print("Input axes in catalogue labels:", ", ".join(c.LABELS[x] for x in p))
            describe(r)
            return
    raise ValueError(
        "No match among the 61 tensors. Check the order of axes and the unit index."
    )


def main():
    arg = ArgumentParser(description=__doc__)
    opt = arg.add_mutually_exclusive_group()
    opt.add_argument("--group", choices=sorted(CASES), help="run one group of tests")
    opt.add_argument(
        "--ring", metavar="ID", help="display the named ring, e.g. 4.155, 16.- or 40.-"
    )
    opt.add_argument(
        "--moment", type=int, metavar="M", help="look up an integer M(2,6)"
    )
    opt.add_argument(
        "--compare",
        type=Path,
        metavar="PATH",
        help="compare an external rank6_models.json",
    )
    opt.add_argument(
        "--identify",
        type=Path,
        metavar="PATH",
        help="match a 6 x 6 x 6 JSON tensor with unit 0 to a table",
    )
    arg.add_argument(
        "--jobs",
        type=int,
        default=min(3, os.cpu_count() or 1),
        help="maximum parallel checks, default up to three",
    )
    arg.add_argument(
        "--verbose", action="store_true", help="include the individual calculation logs"
    )
    a = arg.parse_args()
    if a.jobs < 1:
        arg.error("jobs must be positive")
    try:
        if a.compare is not None:
            return compare(a.compare)
        if a.identify is not None:
            return identify(a.identify)
        if a.ring is not None or a.moment is not None:
            for v in c.lookup():
                if v["id"] == a.ring or v["M26"] == a.moment:
                    return describe(v)
            arg.error("No matching row in the catalogue.")
        run(a.group, a.jobs, a.verbose)
    except (
        AssertionError,
        ValueError,
        KeyError,
        OSError,
        TypeError,
        IndexError,
    ) as error:
        arg.error(str(error) or "the input does not match the expected format or data")


if __name__ == "__main__":
    main()
