"""Identify the complete dimension profiles of the D <= 303 survivor matrices."""
import argparse
from collections import Counter
from pathlib import Path
import sys

import sympy as sp


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default_root = Path(__file__).resolve().parent.parent.parent / "code" / "classification"
    parser.add_argument("--classification-root", type=Path, default=default_root)
    source = parser.parse_args().classification_root / "window303"
    sys.path.insert(0, str(source))
    import verify as window

    profiles = Counter()
    with (source / "survivors.txt").open() as records:
        for line in records:
            key = tuple(map(int, line.split()))
            _, _, poly, dimension_poly, values = window.quick(key)
            poly = sp.Poly(poly, window.x, domain=sp.QQ)

            def reduce(value):
                return sp.Poly(value, window.x, domain=sp.QQ) % poly

            dims = [reduce(v) for v in values]
            actual = Counter(v.as_expr() for v in dims)
            dimension = reduce(sum(v * v for v in dims))

            def matches(*entries):
                return actual == Counter(reduce(e).as_expr() for e in entries)

            def roots(p, q):
                return [v for v in set(dims) if reduce(v * v - p * v - q).is_zero]

            if window.sign_at_largest(poly, dimension - 303) > 0:
                profiles["above 303"] += 1
                continue

            hits = []
            for p in (10, 12):
                if any(matches(1, 1, 1, 1, y, y) for y in roots(p, 2)):
                    hits.append(f"four invertibles, p={p}")
            for j in (2, 3):
                if any(matches(1, 1, j, j, y, y) for y in roots(10, 1 + j*j)):
                    hits.append(f"integral dimension {j}")
            if any(matches(1, 1, 1, b, b, 2*b + 3) for b in roots(4, 6)):
                hits.append("three invertibles")
            for b in roots(3, 2):
                if matches(1, 1, b, b, b, 3*b + 2):
                    hits.append("sqrt17")
                    assert reduce(3*b + 2) == dims[5]
                    matrix = window.matrix(key)
                    assert all(matrix[i, i] == 0 for i, dim in enumerate(dims) if dim == b)
            for k, ell in [(2, 5), (4, 3), (6, 2)]:
                if any(matches(1, 1, a, b, b, a*b) for a in roots(k, 2) for b in roots(ell, 1)):
                    hits.append(f"two independent quadratic fields, k={k}")
            if any(matches(1, s, s, s**2, s**2, s**3) for s in roots(2, 1)):
                hits.append("silver")
            t = sp.Symbol("T")
            if poly.as_expr() == window.x**4 - 130*window.x**2 + 13 and dimension_poly == t**2 - 286*t + 676:
                hits.append("quartic generator")
            assert len(hits) == 1, (key, hits)
            cap = 270 if window.sign_at_largest(poly, dimension - 270) <= 0 else 303
            profiles[cap, hits[0]] += 1

    assert profiles == {
        "above 303": 2,
        (270, "four invertibles, p=10"): 1,
        (270, "integral dimension 2"): 2,
        (270, "integral dimension 3"): 2,
        (270, "three invertibles"): 1,
        (270, "sqrt17"): 1,
        (270, "two independent quadratic fields, k=2"): 1,
        (270, "two independent quadratic fields, k=4"): 1,
        (303, "four invertibles, p=12"): 5,
        (303, "two independent quadratic fields, k=6"): 1,
        (303, "silver"): 1,
        (303, "quartic generator"): 1,
    }, profiles
    print("All 19 matrices verified: 9 through 270, 8 further through 303, 2 above 303.")


if __name__ == "__main__":
    main()
