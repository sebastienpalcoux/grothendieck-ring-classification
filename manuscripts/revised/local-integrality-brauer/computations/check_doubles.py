"""Exact cross-checks for untwisted doubles, using only the two JSON files.

Python 3.10+. Run python3 check_doubles.py [directory-with-json-files].
The data supply permutations for the defect groups and integer powers
for the twists. We recompute the block partition from the supports of W,
and the numerical invariants from the vacuum row of S. No assertion about
a nontrivial cocycle is tested by this program.
"""
import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import json
from math import lcm
from pathlib import Path
import re


def valuation(n, p):
    assert n > 0 and p > 1
    a = 0
    while n % p == 0:
        a += 1
        n //= p
    return a


@lru_cache(None)
def group_data(names):
    # The small permutation models concatenate single digits, while
    # groups of degree above nine have comma-separated cycles.
    def cycles(name):
        if name == "1":
            return []
        words = re.findall(r"\(([^()]*)\)", name)
        assert "".join("(" + w + ")" for w in words) == name
        return [list(map(int, w.split(",") if "," in w else w)) for w in words]

    tables = [cycles(name) for name in names]
    degree = max((i for t in tables for c in t for i in c), default=0)
    perms = set()
    orders = []
    for t in tables:
        letters = [i for c in t for i in c]
        assert len(set(letters)) == len(letters)
        perm = list(range(degree + 1))
        for c in t:
            for i, j in zip(c, c[1:] + c[:1]):
                perm[i] = j
        perms.add(tuple(perm))
        orders.append(lcm(*(len(c) for c in t)))
    assert len(perms) == len(names) and tuple(range(degree + 1)) in perms
    abelian = True
    for x in perms:
        for y in perms:
            xy = tuple(x[j] for j in y)
            assert xy in perms
            if xy != tuple(y[j] for j in x):
                abelian = False
    return lcm(*orders), abelian


def components(W):
    # Every entry is a vector in an integral cyclotomic power basis.
    n = len(W)
    assert all(len(row) == n for row in W)
    assert all(W[i][j] == W[j][i] for i in range(n) for j in range(i))
    left = set(range(n))
    parts = set()
    while left:
        first = left.pop()
        todo = [first]
        part = {first}
        while todo:
            i = todo.pop()
            new = {j for j in left if any(W[i][j])}
            todo.extend(new)
            left.difference_update(new)
            part.update(new)
        parts.add(tuple(sorted(part)))
    return parts


def check(data):
    groups = json.loads((data / "blocks.json").read_text())["doubles"]
    matrices = json.loads((data / "matrices.json").read_text())
    assert groups.keys() == matrices.keys()
    counts = Counter()
    example = {}
    for group, info in groups.items():
        matrices_g = matrices[group]
        assert info["labels"] == matrices_g["labels"]
        assert info["labels"][0] in {"1|1", "1|l00", "1|z0"}
        order = matrices_g["denominator"]
        N = matrices_g["E"]
        assert (order, N) == (info["order"], info["exponent"])
        row = matrices_g["S"][0]
        assert all(x[0] > 0 and not any(x[1:]) for x in row)
        dims = [x[0] for x in row]
        assert dims == info["dimensions"] and sum(x*x for x in dims) == order**2
        assert all(order % x == 0 for x in dims)
        powers = info["twist_powers"]
        assert len(powers) == len(row) == len(info["labels"])
        for case in info["cases"]:
            p = case["prime"]
            counts["cases"] += 1
            W = matrices_g["W"][str(p)]
            parts = components(W)
            assert len(W) == len(dims) and len(parts) == len(case["blocks"])
            m = p ** valuation(N, p)
            n = N // m
            # If theta = zeta_N^a, then theta_p = zeta_m^(a/n mod m).
            inv = pow(n, -1, m)
            assert n * inv % N == case["crt"] % N
            for block in case["blocks"]:
                I = sorted(block["indices"])
                parts.remove(tuple(I))
                counts["blocks"] += 1
                exp, abelian = group_data(tuple(block["defect_group"]))
                size = len(block["defect_group"])
                delta = [valuation(order // dims[i], p) for i in I]
                d = max(delta)
                assert d == block["defect"] and p**d == size
                heights = Counter(d - x for x in delta)
                assert {str(h): count for h, count in heights.items()} == block["heights"]
                assert (heights[0] == len(I)) == abelian
                # A height-zero row meets every column of its block.
                assert all(any(W[i][j]) for i, x in zip(I, delta) if x == d for j in I)
                mass = sum(Fraction(1, p**(2*x)) for x in delta)
                assert mass == Fraction(block["mass"])
                weighted = sum(count * p**(2*h) for h, count in heights.items())
                assert len(I) <= weighted == mass * size**2 <= size**2
                # Untwisted spectrum equals all exp(D)-th roots of unity.
                assert exp == block["exponent"] and m % exp == 0
                twists = Counter(powers[i] * inv % m for i in I)
                assert set(twists) == set(range(0, m, m // exp))
                assert len({powers[i] % n for i in I}) == 1
                if d:
                    counts["positive"] += 1
                    counts["abelian"] += abelian
                    counts["mass_one"] += mass == 1
                    counts["max_rank"] += len(I) == size**2
                if group in ("S4", "D8") and p == 2 and 0 in I:
                    assert m == 4 and d == 3
                    example[group] = (len(I), heights[0], heights[1], mass,
                                      sum(delta), tuple(twists[i] for i in range(4)))
            assert not parts
    assert example == {
        "S4": (18, 8, 10, Fraction(3, 4), 44, (12, 1, 4, 1)),
        "D8": (22, 8, 14, Fraction(1), 52, (14, 1, 6, 1)),
    }
    print(f"PASS  {len(groups)} untwisted doubles, {counts['cases']} group-prime pairs, "
          f"{counts['blocks']} blocks.")
    print("PASS  Support components, defects, heights, weighted bounds and masses.")
    print("PASS  Constant prime-to-p twist and full p-part twist sets.")
    print("PASS  All heights vanish exactly for abelian defect groups.")
    print(f"Of {counts['positive']} positive-defect blocks, {counts['abelian']} have abelian "
          f"defect groups, {counts['mass_one']} have mass one and "
          f"{counts['max_rank']} have maximal rank.")
    print("Principal blocks at p = 2. Colength is normalized by the ramification index.")
    print("Group  rank  h=0  h=1  mass  colength  twist multiplicities (1, i, -1, -i)")
    for g in ("S4", "D8"):
        rank, h0, h1, mass, colength, spectrum = example[g]
        print(f"{g:<5}  {rank:4}  {h0:3}  {h1:3}  {str(mass):>4}  {colength:8}  {spectrum}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run Python with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?", default=Path(__file__).resolve().parent)
    check(parser.parse_args().directory)
