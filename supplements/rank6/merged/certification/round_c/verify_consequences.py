"""Verify the Chapter 11 tensor statistics directly on the complete rank-six registry."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import json
import sys

from sympy import Matrix, Poly, Rational, cos, minpoly, pi, sqrt, symbols, zeros

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code" / "classification"))
from verify_subcategory_lattices import canon, subcategories

t = symbols("t")
TOL = Rational(1, 10**12)
FULL = (1 << 6) - 1
MODELS = json.loads((ROOT / "census" / "rank6_models.json").read_text())["rings"]


@lru_cache(maxsize=None)
def greatest_root_interval(coefficients):
    polynomial = Poly.from_list(coefficients, t)
    return tuple(polynomial.intervals(eps=TOL)[-1][0])


def largest_root(matrix):
    factors = matrix.charpoly(t).as_poly().factor_list()[1]
    roots = [tuple(f.all_coeffs()) for f, _ in factors]
    roots.sort(key=lambda f: greatest_root_interval(f)[1])
    chosen = roots[-1]
    assert all(greatest_root_interval(f)[1] < greatest_root_interval(chosen)[0]
               for f in roots[:-1])
    return chosen


def key(value):
    # Used only for real algebraic cutoffs that exceed their other conjugates.
    return tuple(Poly(minpoly(value, t), t).monic().all_coeffs())


def compare(left, right):
    if left == right:
        return 0
    lo1, hi1 = greatest_root_interval(left)
    lo2, hi2 = greatest_root_interval(right)
    assert hi1 < lo2 or hi2 < lo1
    return -1 if hi1 < lo2 else 1


def main():
    phi = (1 + sqrt(5)) / 2
    expected_proper = {key(2 * d) for d in
                       (1, sqrt(2), phi, 2*cos(pi/7), 2, 1+2*cos(2*pi/7),
                        1+sqrt(2), phi**2, 1+sqrt(3))}
    all_proper = set()
    rank_types = defaultdict(list)
    plain_types = set()
    groups = defaultdict(list)
    simple_bands = Counter()
    dimensions = {}
    max_coeff = {}
    for row in MODELS:
        tensor = row["N"]
        name = row["atlas_id"] or row["model_tex"]
        matrices = [Matrix(a) for a in tensor]
        dims = [largest_root(a + a.T) for a in matrices]   # 2 FPdim(X)
        dimensions[name] = largest_root(sum((a*a.T for a in matrices), zeros(6)))
        max_coeff[name] = max(n for a in tensor for b in a for n in b)
        assert max_coeff[name] == row["maximum_multiplicity"]
        subrings = subcategories(tensor)
        rank_types[canon(subrings, True)].append(name)
        plain_types.add(canon(subrings, False))
        proper = [m for m in subrings if m != FULL]
        maximal = [m for m in proper if not any(m != n and m & n == m for n in proper)]
        def generates(mask):
            return all(mask & m != mask for m in maximal)
        def record(label, condition):
            if condition:
                groups[label].append(name)
        singles = [i for i in range(1,6) if generates(1 << i)]
        joint = [i for i in range(1,6) if i not in singles]
        all_proper.update(dims[i] for i in [0, *joint])
        nonself = [i for i in range(1,6) if not tensor[i][i][0]]
        assert all(i in singles or dims[i] == key(2) for i in nonself)
        record("no generator", not singles)
        record("one generator", len(singles) == 1)
        record("multiple maxima", len(maximal) > 1)
        if len(maximal)>1:
            assert any(generates((1<<i)|(1<<j)) for i,j in combinations(joint,2))
        record("eight vertices", len(subrings)==8)
        assert len(subrings)<=8
        record("between phi and two", any(compare(key(2*phi),d)<0 and compare(d,key(4))<0 for d in dims))
        record("above half E6 through six", any(compare(key(2+2*sqrt(3)),d)<0 and compare(d,key(12))<=0 for d in dims))
        record("nonself strict", any(compare(dims[i],key(8+6*sqrt(2)))<0 for i in nonself if i in singles))
        record("nonself through", any(compare(dims[i],key(2*sqrt(79)))<=0 for i in nonself if i in singles))
        for cutoff in (3,4,5,6):
            allowed = [i for i in range(1,6) if compare(dims[i],key(2*cutoff))<=0]
            has_generator = any(i in singles for i in allowed)
            record(f"single {cutoff}", has_generator)
            record(f"no proper {cutoff}", has_generator and len(subrings)==2)
            record(f"joint {cutoff}", generates(sum(1<<i for i in allowed)))
            if cutoff==6 and has_generator:
                simple_bands[max_coeff[name]]+=1
        mf = [i for i in range(1,6) if max(matrices[i])==1]
        record("joint multiplicity-free", generates(sum(1<<i for i in mf)))
        record("single multiplicity-free", any(i in singles for i in mf))
    assert len(MODELS)==61 and len(dimensions)==61
    assert all_proper == expected_proper
    expected_counts = {"single 4":39,"single 5":45,"single 6":50,"no proper 3":4,"no proper 4":7,
                       "no proper 5":9,"no proper 6":9,"joint 4":45,"joint 5":50,"joint 6":55,
                       "multiple maxima":22,"eight vertices":1,"one generator":15,"no generator":4,
                       "joint multiplicity-free":33,"single multiplicity-free":29,"between phi and two":6,
                       "above half E6 through six":33,"nonself strict":13,"nonself through":14}
    for label,n in expected_counts.items():
        assert len(groups[label])==n,(label,groups[label])
    assert len(rank_types)==19 and len(plain_types)==14
    assert simple_bands==dict(enumerate([17,22,3,4,1,2,1],1))
    assert groups["eight vertices"]==["R6_1_20"]
    assert set(groups["nonself through"])-set(groups["nonself strict"])=={"R6_4_155"}
    for group in ("single 4","single 5","single 6"):
        winner = dimensions["R6_7_2274"]
        assert max(max_coeff[n] for n in groups[group])==7
        assert all(n=="R6_7_2274" or compare(dimensions[n],winner)<0 for n in groups[group])
    winner = "R6_4_322"
    assert dimensions[winner]==key((6+2*sqrt(3))*(4+2*sqrt(2)))
    assert max(max_coeff[n] for n in groups["multiple maxima"])==4
    assert all(n==winner or compare(dimensions[n],key(45))<0 for n in groups["multiple maxima"])
    print(json.dumps({"models":len(MODELS),"proper_dimension_polynomials":sorted(all_proper),
                      "ranked_lattice_types":[{"ranks":k[0],"covers":k[1],"models":v} for k,v in sorted(rank_types.items())],
                      "unlabelled_lattice_types":len(plain_types),"multiplicity_bands":simple_bands,"groups":dict(groups)},
                     indent=2,default=int))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    main()
