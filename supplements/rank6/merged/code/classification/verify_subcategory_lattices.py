"""Enumerate all fusion subcategories of the finite rank-six census."""
from collections import defaultdict
from itertools import combinations, permutations, product
from pathlib import Path
import json
from sympy import Matrix, eye, symbols, expand, Poly

UNIT, FULL = 1, 63
X = symbols("x")

def indices(mask):
    return [i for i in range(6) if mask & (1 << i)]

def subcategories(tensor):
    result = []
    for mask in range(1, 64, 2):
        inside, outside = indices(mask), indices(FULL ^ mask)
        if any(not any(tensor[i][j][0] for j in inside) for i in inside):
            continue
        if any(tensor[i][j][k] for i in inside for j in inside for k in outside):
            continue
        result.append(mask)
    return result

def canon(poset, ranked):
    """Encode the proper interior of the poset by labels and Hasse edges."""
    interior = [q for q in poset if q not in (UNIT, FULL)]
    labels = sorted(set(q.bit_count() if ranked else 0 for q in interior))
    groups = [[q for q in interior if (q.bit_count() if ranked else 0) == l]
              for l in labels]
    covers = set()
    for q, r in permutations(interior, 2):
        if q & r == q and not any(s not in (q, r) and s & q == q and
                                  s & r == s for s in interior):
            covers.add((q, r))
    def edges(arrangement):
        return tuple((i+1, j+1) for i, q in enumerate(arrangement)
                     for j, r in enumerate(arrangement) if (q, r) in covers)
    ranked_order = tuple(q.bit_count() if ranked else 0 for group in groups for q in group)
    return ranked_order, min(edges(sum(orders, ()))
                             for orders in product(*(permutations(group) for group in groups)))

def near_five():
    tensor = [[[0]*6 for j in range(6)] for i in range(6)]
    for i in range(5):
        for j in range(5):
            tensor[i][j][(i+j) % 5] = 1
        tensor[i][5][5] = tensor[5][i][5] = 1
    tensor[5][5] = [1]*5 + [40]
    return tensor

def half_extension():
    # B[t] with t^2=1+(1+g+2*rho)t.
    group = Matrix([[0,1,0], [1,0,0], [0,0,1]])
    rho = Matrix([[0,0,1], [0,0,1], [1,1,2]])
    mats = [eye(3), group, rho]
    parameter = eye(3) + group + 2*rho
    def row(M, i):
        return list(map(int, M.row(i)))
    tensor = []
    for x in range(6):
        A = mats[x % 3]
        products = []
        for y in range(6):
            terms = row(A, y % 3)
            if x<3 and y<3:
                products.append(terms+[0]*3)
            elif x>=3 and y>=3:
                products.append(terms+row(A*parameter, y%3))
            else:
                products.append([0]*3+terms)
        tensor.append(products)
    return tensor

def below(M, cutoff):
    # M symmetric. A real-rooted monic polynomial has no positive root
    # exactly when all its coefficients are nonnegative.
    poly = M.charpoly(X).as_expr().subs(X, X+cutoff)
    return all(c>=0 for c in Poly(expand(poly), X).all_coeffs())

def census_path():
    base = Path(__file__).resolve().parent
    return next(path for path in (base.parent/"rank6_atlas_crosswalk.json",
                                  base/"rank6_atlas_crosswalk.json",
                                  base/"source"/"rank6_atlas_crosswalk.json") if path.exists())

def main():
    data = json.loads(census_path().read_text())
    models = data["modeled"]
    possible = data["unresolved"]+[{"id":"half-E6", "N":half_extension()},
                                  {"id":"C5+40", "N":near_five()}]
    assert len(models) == 57 and len(possible) == 4
    realizations = defaultdict(list)
    plain = set()
    projected = set()
    statistics = defaultdict(list)
    for entry in models+possible:
        name, N = entry["id"],entry["N"]
        P = subcategories(N)
        key = canon(P, True)
        maxima = [q for q in P if q != FULL and
                  not any(q!=p and p!=FULL and q&p==q for p in P)]
        union = UNIT
        for q in maxima:
            union |= q
        def generates(mask):
            return not any(mask&q==mask for q in maxima)
        if entry in models:
            realizations[key].append(name)
            plain.add(canon(P, False))
            for q in P:
                if q != FULL:
                    projected.add(canon([s for s in P if q&s==s]+[FULL], True))
        statistics["single "+str(6-union.bit_count())].append(name)
        if len(maxima)>1:
            statistics["multiple maxima"].append(name)
            assert any(generates((1<<i)|(1<<j)) for i,j in combinations(indices(union^UNIT),2))
            gram = sum((Matrix(a)*Matrix(a).T for a in N), Matrix.zeros(6))
            if not below(gram,45):
                assert name == "R6_4_322" and not below(gram,64)
                assert gram.charpoly(X).as_expr().factor().has(
                    X**4 - 96*X**3 + 2304*X**2 - 18432*X + 36864)
        if entry in possible:
            assert len(maxima)==1 and key in realizations
        if len(P)==8:
            statistics["eight vertices"].append(name)
        singles = [1<<i for i in range(1,6)]
        for m in (4,5,6):
            elig = [s for s in singles if below(Matrix(N[s.bit_length()-1])+
                                                Matrix(N[s.bit_length()-1]).T,2*m)]
            if generates(sum(elig)):
                statistics["joint "+str(m)].append(name)
        eligible = [s for s in singles if max(max(row) for row in N[s.bit_length()-1])==1]
        if generates(sum(eligible)):
            statistics["joint multiplicity-free"].append(name)
        if any(generates(s) for s in eligible):
            statistics["single multiplicity-free"].append(name)
    assert projected <= realizations.keys()
    assert len(plain)==14 and len(realizations)==19
    assert statistics["single 0"] == ["R6_1_3","R6_1_14","R6_1_20","R6_1_32"]
    assert len(statistics["single 1"]) == 15 and statistics["single 1"][-1] == "C5+40"
    assert len(statistics["multiple maxima"]) == 22
    assert statistics["eight vertices"] == ["R6_1_20"]
    assert [len(statistics["joint "+str(m)]) for m in (4,5,6)] == [45,50,55]
    assert [len(statistics[k+" multiplicity-free"]) for k in ("joint","single")] == [33,29]
    for key, names in sorted(realizations.items(),key=lambda row:(len(row[0][0]),row[0])):
        print(key, names)
    for key,names in statistics.items():
        print(key,len(names),", ".join(names))
if __name__=="__main__":
    main()
