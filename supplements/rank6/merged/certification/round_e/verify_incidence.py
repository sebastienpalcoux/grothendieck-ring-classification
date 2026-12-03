"""Verify the integral and rational-power cases, simple rings and dimension cutoffs."""
import json
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import permutations, product
from pathlib import Path

from sympy import Matrix, Poly, Rational, symbols, zeros

ROOT = Path(__file__).resolve().parents[2]
X = symbols("x")


@lru_cache(maxsize=None)
def root_interval(factor):
    return Poly.from_list(factor, X).intervals(eps=Rational(1, 10**11))[-1][0]


def root_key(matrix):
    factors = matrix.charpoly(X).as_poly().factor_list()[1]
    keys = [tuple(map(int, f.all_coeffs())) for f, _ in factors]
    top = max(keys, key=lambda f: root_interval(f)[0])
    assert all(f == top or root_interval(f)[1] < root_interval(top)[0] for f in keys)
    return top


def key_max(keys):
    keys = set(keys)
    chosen = max(keys, key=lambda f: root_interval(f)[0])
    assert all(f == chosen or root_interval(f)[1] < root_interval(chosen)[0] for f in keys)
    return chosen


def protos():
    out = {}
    for name in ("C4", "V4", "D10", "Fib*C2"):
        r = [[[0]*4 for j in range(4)] for i in range(4)]
        for i, j in product(range(4), repeat=2):
            if name in ("C4", "V4"):
                k = (i+j)%4 if name == "C4" else i^j
                r[i][j][k] = 1
            elif name == "Fib*C2":
                a,b = divmod(i,2); c,d = divmod(j,2)
                for h in ((0,1) if a == c == 1 else (a+c,)):
                    r[i][j][2*h+(b^d)] = 1
            elif i < 2 or j < 2:
                r[i][j][max(i,j) if max(i,j)>1 else (i^j)] = 1
            elif i == j:
                for k in (0,1,5-i): r[i][j][k] = 1
            else:
                r[i][j][2] = r[i][j][3] = 1
        out[name] = r
    return out


def closed_subsets(N):
    dual = [next(j for j in range(6) if N[i][j][0]) for i in range(6)]
    for mask in range(1, 64, 2):
        subset = [i for i in range(6) if mask & (1 << i)]
        if all(dual[i] in subset for i in subset) and all(
            k in subset or not N[i][j][k] for i in subset for j in subset for k in range(6)
        ):
            yield subset


def main():
    models = json.loads((ROOT/"census/rank6_models.json").read_text())["rings"]
    templates = protos()
    integral, radical, four, simple = [], [], [], []
    squares_seen, all_four = set(), defaultdict(set)
    stats, result, bands = {}, [], Counter()
    least_nonunit = {}
    printed_simple = {
        "R6_1_34": ("1.942", "56.747"), "R6_2_124": ("2.879", "74.618"),
        "R6_2_140": ("2.879", "74.618"), "R6_3_47": ("3", "168"),
        "R6_7_2274": ("3.377", "570.247"), "R6_6_1764": ("3.562", "267.939"),
        "R6_2_144": ("3.791", "100.617"), "R6_2_143": ("4.193", "139.815"),
        "R6_4_629": ("4.574", "343.212")}
    def check_rounded(key, value, multiple):
        lo, hi = root_interval(key)
        tolerance = Rational(1,2000) if "." in value else 0
        assert Rational(value)-tolerance <= lo/multiple <= hi/multiple <= Rational(value)+tolerance
    for row in models:
        N = row["N"]; name = row["atlas_id"] or row["model_tex"]
        matrices = [Matrix(a) for a in N]
        sym = [a+a.T for a in matrices]
        dims = [root_key(a) for a in sym]
        # Squaring a symmetric nonnegative matrix squares its Perron root.
        sq = [root_key(a*a) for a in sym]
        intdims = [Rational(-f[1], 2) if len(f)==2 else None for f in dims]
        sqdims = [Rational(-f[1], 4) if len(f)==2 else None for f in sq]
        assert all(x is None or x.q == 1 for x in intdims+sqdims)
        squares_seen.update(int(n) for n in sqdims if n is not None)
        closed = list(closed_subsets(N))
        mu = max(v for mat in N for line in mat for v in line)
        dim = root_key(sum((a*a.T for a in matrices), zeros(6)))
        stats[name] = dim, mu
        if any(n is not None and n > 1 for n in intdims):
            integral.append(name)
            types = set()
            for subset in closed:
                if len(subset) != 4: continue
                matches = set()
                for perm in permutations(subset[1:]):
                    p = (0, *perm)
                    table = [[[N[i][j][k] for k in p] for j in p] for i in p]
                    matches.update(k for k,v in templates.items() if v == table)
                assert len(matches) == 1, (name,subset,matches)
                types.update(matches)
            for k in types: all_four[k].add(name)
            if types: four.append(name)
            if any(n is None for n in intdims):
                bands[(sum(n is not None for n in intdims),name)] += 1
        if any(n is not None and n>1 for n in sqdims):
            radical.append(name)
        if len(closed)==2:
            simple.append(name)
            dmin = min(dims[1:], key=lambda f:root_interval(f)[0])
            assert all(f==dmin or root_interval(dmin)[1]<root_interval(f)[0] for f in dims[1:])
            least_nonunit[name] = dmin
            a,b = printed_simple[name]
            check_rounded(dmin,a,2); check_rounded(dim,b,1)
        result.append({"name":name,"integral_dimensions":[int(v) if v is not None else None for v in intdims],
                       "integral_squares":[int(v) if v is not None else None for v in sqdims],
                       "closed_subsets":closed, "dimension_minpoly":dim, "multiplicity":mu})
    assert len(models)==len(stats)==61
    assert (len(integral),len(radical),len(four),len(simple))==(16,27,12,9)
    assert set(printed_simple)==set(simple)
    # dmin denotes twice the smallest nonunit dimension. Scale p(x/2) by 16.
    assert key_max(least_nonunit.values()) == least_nonunit["R6_4_629"] == (1,-10,0,80,-80)
    for cutoff, count in [(3,4),(4,7),(5,9),(6,9)]:
        eligibility = [root_interval(f) for f in least_nonunit.values()]
        assert all(hi<=2*cutoff or lo>2*cutoff for lo,hi in eligibility)
        assert sum(1 for lo,hi in eligibility if hi<=2*cutoff)==count
    assert squares_seen=={1,2,4,5,8,9,16,25,36,49,64}
    assert {k for k in bands}=={(3,"R6_1_37"),(4,"R6_1_10"),(4,"R6_1_26"),(4,"R6_3_218"),(5,"R6_2_69")}
    assert {n for n in integral if len(stats[n][0])>2}=={"R6_1_37","R6_3_218"}
    assert len(all_four["C4"] | all_four["V4"]) == 7
    assert all_four["D10"]=={"R6_1_10","R6_1_26","R6_2_105","R6_3_218"}
    assert all_four["Fib*C2"]=={"R6_1_37"}
    for group, max_model, target, mu in [
        (integral,"R6_3_47",(1,-168),7),(radical,"R6_8_1660",(1,-576,11520,-73728,147456),8),
        (four,"R6_3_218",(1,-90,900),7),(simple,"R6_7_2274",(1,-585,8450,-21125),7)]:
        assert key_max(stats[n][0] for n in group) == stats[max_model][0] == target
        assert max(stats[n][1] for n in group)==mu
    print(json.dumps({"models":result,"rank_four_types_in_integral_simple_class":
                     {k:sorted(v) for k,v in all_four.items()}, "simple_rings":sorted(simple)},indent=2))


if __name__=="__main__":
    if not __debug__: raise SystemExit("Run with assertions enabled.")
    main()
